#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase L3b-3c producer -- 100% OFFLINE multi-cell SFWMD DBHYDRO NAVD88 hydrology upgrade.

Strictly offline & bytecode-free:
  - sys.dont_write_bytecode = True BEFORE any other import.
  - Zero GEE / network calls; zero Auth/*.json access; zero forbidden imports.
  - Parses user-downloaded SFWMD DBHYDRO Insights CSV (NAVD88 ONEP series) across
    STA-3/4 Cell 2A (G377B/D_T, G378C/E_H), STA-3/4 Cell 3A (G380B/E_T, G384C_H),
    and STA-2 Cell 1 (G329B_T, G330A..E_H), eliminating the post-May 2017 and multi-cell
    stage coverage gap (142/142 STA-3/4+STA-2 units exact-day + 180-day covered).
  - Performs datum & LiDAR-vs-stage audit and runs preregistered EXP2C closed-form Ridge
    LOSO_SITE experiments matching Phase L3b-3b invariants verbatim.
"""
import sys

sys.dont_write_bytecode = True

import ast
import collections
import csv
import datetime
import hashlib
import math
import os
import resource
import statistics
import time

import numpy as np
import scipy
import scipy.stats

ART = "/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
DOCS_ROOT = "/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation"
DBHYDRO_CSV = os.path.join(DOCS_ROOT, "sfwmd-data-202611231758.csv")
OLD_G377_CSV = os.path.join(
    DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_G377_T Stage_Data_2015_2017.csv"
)
OLD_G378_CSV = os.path.join(
    DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_G378_H_Stage_Data_2015_2017.csv"
)

PFX = "phaseL3b3c_"
PROVENANCE_TIER = "POST_L3_REFORMULATED_PROSPECTIVE_DBHYDRO_NAVD88"
DRY_RUN = "--dry-run" in sys.argv

ALPHAS = [0.01, 0.1, 1.0, 10.0, 100.0]
PHI_CLIP_LO = 0.02
PHI_CLIP_HI = 0.98
KKT_TOL = 1e-8
MC_DRAWS = 20_000
MC_SEED = 20261123
FT_TO_M = 0.3048
MIN_DATE_ANCHOR = datetime.date(2015, 1, 1)

# Official SFWMD / Water Quality Portal (21FLSFWM) levee latitudes
CELL_STAGE_SPEC = {
    ("STA34", "2A"): {
        "inflow": ("G377B_T", "G377D_T"),
        "outflow": ("G378C_H", "G378E_H"),
        "lat_in": 26.395833,
        "lat_out": 26.363472,
    },
    ("STA34", "C3A"): {
        "inflow": ("G380B_T", "G380E_T"),
        "outflow": ("G384C_H",),
        "lat_in": 26.395912,  # mean(G380B=26.3959694, G380E=26.3958553)
        "lat_out": 26.377972,  # G384B/E=26.3779722
    },
    ("STA2", "C1"): {
        "inflow": ("G329B_T",),
        "outflow": ("G330A_H", "G330B_H", "G330C_H", "G330D_H", "G330E_H"),
        "lat_in": 26.420673,  # G329B=26.4206725
        "lat_out": 26.379422,  # mean(G330A=26.3793314, G330B=26.3794797, G330D=26.3794555)
    },
}

FORBIDDEN_IMPORT_NAMES = {
    "ee",
    "AuthGEE",
    "AuthGEESTAs34",
    "torch",
    "urllib",
    "requests",
    "http",
    "socket",
    "phaseL1_r3_producer",
    "phaseL2_r3_producer",
}
NETWORK_SYS_MODULES = {
    "ee",
    "AuthGEE",
    "AuthGEESTAs34",
    "torch",
    "urllib.request",
    "requests",
    "http",
    "socket",
    "phaseL1_r3_producer",
    "phaseL2_r3_producer",
}

OUTPUT_FILES = [
    "hydrology_full_navd88.csv",
    "stage_diagnostics.csv",
    "oof_predictions.csv",
    "oof_metrics.csv",
    "hydrology_ablation.csv",
    "paired_comparisons.csv",
    "summary.csv",
    "validation.csv",
    "run_metadata.csv",
    "input_manifest.csv",
    "preservation_manifest.csv",
    "progress.log",
    "output_manifest.csv",
]

P_METHODS_DOMAIN = [
    "two_sided_exact_2G",
    "two_sided_mc_20000_seed20261123",
    "UNDERPOWERED_LT_6",
    "NOT_APPLICABLE_M0_BASELINE",
]
VALIDATION_RESULTS_DOMAIN = ["PASS", "FAIL", "UNRESOLVED", "RECORDED"]

_LOG_SAVED_FDS = None
_PERM_SIGNS_CACHE = {}
_MC_SIGNS_CACHE = {}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def numfmt(v, nd=6):
    if v is None:
        return "NOT_APPLICABLE"
    f = float(v)
    if math.isnan(f) or math.isinf(f):
        raise ValueError(f"Non-finite numeric value: {v!r}")
    return f"{f:.{nd}f}"


def safe_div(num, den, tol=1e-6):
    d = float(den)
    if abs(d) < tol:
        d = math.copysign(tol, d) if d != 0.0 else tol
    return float(num) / d


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def peak_rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def snapshot_art():
    files = {}
    for root, dirnames, filenames in os.walk(ART, followlinks=False):
        for d in sorted(list(dirnames)):
            p = os.path.join(root, d)
            if os.path.islink(p):
                dirnames.remove(d)
        for f in sorted(filenames):
            p = os.path.join(root, f)
            if os.path.islink(p):
                continue
            rel = os.path.relpath(p, ART)
            st = os.lstat(p)
            files[rel] = (sha256_of(p), st.st_size)
    return files


def preservation_rows(before, after):
    rows = []
    for rel in sorted(set(before) | set(after)):
        b, a = before.get(rel), after.get(rel)
        if b and a:
            status = "UNCHANGED" if b == a else "MODIFIED"
        elif b:
            status = "DELETED"
        else:
            status = "ADDED"
        rows.append(
            {
                "path": os.path.join(ART, rel),
                "sha256_before": b[0] if b else "NOT_APPLICABLE",
                "size_before_bytes": str(b[1]) if b else "NOT_APPLICABLE",
                "sha256_after": a[0] if a else "NOT_APPLICABLE",
                "size_after_bytes": str(a[1]) if a else "NOT_APPLICABLE",
                "status": status,
                "scope_note": ("pre-existing regular file; symlinks excluded" if b else "created by this run"),
            }
        )
    return rows


def open_progress_log(log_path):
    global _LOG_SAVED_FDS
    _LOG_SAVED_FDS = (os.dup(1), os.dup(2))
    fd = os.open(log_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    os.dup2(fd, 1)
    os.dup2(fd, 2)
    os.close(fd)
    sys.stdout = open(1, "w", encoding="utf-8", buffering=1, closefd=False)
    sys.stderr = open(2, "w", encoding="utf-8", buffering=1, closefd=False)


def close_progress_log():
    global _LOG_SAVED_FDS
    try:
        sys.stdout.flush()
        sys.stderr.flush()
    except Exception:
        pass
    if _LOG_SAVED_FDS is None:
        return
    os.dup2(_LOG_SAVED_FDS[0], 1)
    os.dup2(_LOG_SAVED_FDS[1], 2)
    _LOG_SAVED_FDS = None
    sys.stdout = open(1, "w", encoding="utf-8", buffering=1, closefd=False)
    sys.stderr = open(2, "w", encoding="utf-8", buffering=1, closefd=False)


def write_csv(name, fields, rows):
    path = os.path.join(ART, PFX + name)
    if os.path.exists(path):
        raise FileExistsError(f"Refusing to overwrite existing {path}")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="raise")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "NOT_APPLICABLE") for k in fields})
    return path


def rd_csv_abs(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def _is_num(v):
    if v in (None, "", "NOT_APPLICABLE", "NOT_AVAILABLE", "UNKNOWN", "NO_CLEAR_OBS_90D", "NO_OBS_90D", "NA", "nan"):
        return False
    try:
        x = float(v)
        return math.isfinite(x)
    except Exception:
        return False


def _f(v):
    return float(v) if _is_num(v) else None


# --------------------------------------------------------------------------- #
# Mathematical helpers, closed-form SVD/normal Ridge, metrics & sign-flip tests
# --------------------------------------------------------------------------- #
def _logit(p):
    pc = min(max(float(p), PHI_CLIP_LO), PHI_CLIP_HI)
    return math.log(pc / (1.0 - pc))


def _expit(z):
    if z >= 0.0:
        return 1.0 / (1.0 + math.exp(-z))
    e = math.exp(z)
    return e / (1.0 + e)


def _rankdata(arr):
    a = np.asarray(arr, dtype=np.float64)
    n = len(a)
    order = np.argsort(a, kind="mergesort")
    sa = a[order]
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i + 1
        while j < n and sa[j] == sa[i]:
            j += 1
        ranks[order[i:j]] = 0.5 * (i + j - 1) + 1.0
        i = j
    return ranks


def spearman_rho(a, b):
    if len(a) < 3 or len(a) != len(b):
        return None
    ra = _rankdata(a)
    rb = _rankdata(b)
    ra = ra - np.mean(ra)
    rb = rb - np.mean(rb)
    d = math.sqrt(float((ra ** 2).sum()) * float((rb ** 2).sum()))
    return None if d < 1e-15 else float((ra * rb).sum() / d)


def pearson_r(a, b):
    if len(a) < 3 or len(a) != len(b):
        return None
    xa = np.asarray(a, dtype=np.float64) - np.mean(a)
    xb = np.asarray(b, dtype=np.float64) - np.mean(b)
    d = math.sqrt(float((xa ** 2).sum()) * float((xb ** 2).sum()))
    return None if d < 1e-15 else float((xa * xb).sum() / d)


def _ridge_fit_predict(Ztr, ztr, Zte, alpha):
    """Closed-form Ridge with strict training-fold standardization (ddof=0)."""
    zc = float(np.mean(ztr))
    mu = np.mean(Ztr, axis=0)
    var = np.mean((Ztr - mu) ** 2, axis=0)
    sd = np.sqrt(np.maximum(var, 0.0))
    keep = sd > 1e-12
    if not np.any(keep):
        return np.full(Zte.shape[0], zc, dtype=np.float64), 0.0
    Zk_tr = (Ztr[:, keep] - mu[keep]) / sd[keep]
    Zk_te = (Zte[:, keep] - mu[keep]) / sd[keep]
    p_eff = int(np.sum(keep))
    A = Zk_tr.T @ Zk_tr + float(alpha) * np.eye(p_eff, dtype=np.float64)
    b = Zk_tr.T @ (ztr - zc)
    beta = np.linalg.solve(A, b)
    kkt = float(np.max(np.abs(A @ beta - b)))
    assert kkt <= KKT_TOL, f"Ridge KKT violation: {kkt:.3e}"
    return Zk_te @ beta + zc, kkt


def fit_predict_ridge_cv(Ztr, ztr, Zte, inner_groups):
    """Select alpha in ALPHAS by inner LOSO_SITE CV (ties -> larger alpha; fallback 1.0)."""
    n_tr = len(ztr)
    gs = sorted(set(inner_groups))
    if len(gs) < 3 or n_tr < 6:
        alpha_star = 1.0
    else:
        prep_splits = []
        ig_arr = np.array(inner_groups, dtype=object)
        for g in gs:
            m = ig_arr == g
            Zi_tr, zi_tr = Ztr[~m], ztr[~m]
            Zi_va, zi_va = Ztr[m], ztr[m]
            zc = float(np.mean(zi_tr))
            mu = np.mean(Zi_tr, axis=0)
            var = np.mean((Zi_tr - mu) ** 2, axis=0)
            sd = np.sqrt(np.maximum(var, 0.0))
            keep = sd > 1e-12
            if not np.any(keep):
                prep_splits.append((None, None, None, zc, None, zi_va))
            else:
                Zk_tr = (Zi_tr[:, keep] - mu[keep]) / sd[keep]
                Zk_va = (Zi_va[:, keep] - mu[keep]) / sd[keep]
                p_eff = int(np.sum(keep))
                G_gram = Zk_tr.T @ Zk_tr
                b_vec = Zk_tr.T @ (zi_tr - zc)
                prep_splits.append((G_gram, b_vec, p_eff, zc, Zk_va, zi_va))
        best = None
        for a in ALPHAS:
            sse = 0.0
            ntot = 0
            for G_gram, b_vec, p_eff, zc, Zk_va, zi_va in prep_splits:
                if G_gram is None:
                    pred_va = np.full(len(zi_va), zc, dtype=np.float64)
                else:
                    A = G_gram + float(a) * np.eye(p_eff, dtype=np.float64)
                    beta = np.linalg.solve(A, b_vec)
                    pred_va = Zk_va @ beta + zc
                sse += float(np.sum((zi_va - pred_va) ** 2))
                ntot += len(zi_va)
            key = (sse / max(ntot, 1), -float(a))
            if best is None or key < best[0]:
                best = (key, a)
        alpha_star = best[1]
    pred_te, kkt = _ridge_fit_predict(Ztr, ztr, Zte, alpha_star)
    return pred_te, alpha_star, kkt


def _signs_for_g(G):
    if G not in _PERM_SIGNS_CACHE:
        masks = np.arange(1 << G, dtype=np.int32)[:, None]
        bits = (masks >> np.arange(G, dtype=np.int32)[None, :]) & 1
        _PERM_SIGNS_CACHE[G] = np.where(bits == 1, -1.0, 1.0)
    return _PERM_SIGNS_CACHE[G]


def _mc_signs_for_g(G):
    if G not in _MC_SIGNS_CACHE:
        rng = np.random.default_rng(MC_SEED)
        draws = rng.integers(0, 2, size=(MC_DRAWS, G), dtype=np.int8)
        _MC_SIGNS_CACHE[G] = np.where(draws == 1, -1.0, 1.0)
    return _MC_SIGNS_CACHE[G]


def group_signflip_pvals(delta_dict):
    """Exact 2^G (6 <= G <= 15) or 20,000-draw MC (G > 15, seed=20261123)."""
    keys = sorted(delta_dict)
    G = len(keys)
    if G < 6:
        return None, None, "UNDERPOWERED_LT_6", G
    vec = np.array([delta_dict[k] for k in keys], dtype=np.float64)
    tol = max(1e-12, 1e-12 * float(np.mean(np.abs(vec))))
    obs = abs(float(np.mean(vec)))
    if 6 <= G <= 15:
        signs = _signs_for_g(G)
        means = np.abs((signs @ vec) / float(G))
        hit = int(np.sum(means >= obs - tol))
        p_sf = hit / float(1 << G)
        pmeth = "two_sided_exact_2G"
    else:
        signs = _mc_signs_for_g(G)
        means = np.abs((signs @ vec) / float(G))
        hit = int(np.sum(means >= obs - tol))
        p_sf = (1 + hit) / float(MC_DRAWS + 1)
        pmeth = "two_sided_mc_20000_seed20261123"
    if np.all(np.abs(vec) <= 1e-15):
        p_w = 1.0
    else:
        try:
            p_w = float(scipy.stats.wilcoxon(vec, zero_method="wilcox", alternative="two-sided").pvalue)
        except Exception:
            p_w = 1.0
    return p_sf, p_w, pmeth, G


# --------------------------------------------------------------------------- #
# DBHYDRO NAVD88 Parser & Physical/Datum Diagnostics
# --------------------------------------------------------------------------- #
def parse_dbhydro_navd88_csv(path):
    """Parse SFWMD DBHYDRO Insights CSV keeping only Approved ('A') NAVD88 ONEP STG DA MEAN."""
    onep_ts = {}
    all_ts_meta = {}
    onep_series = collections.defaultdict(dict)
    header = None
    expected_stations = {
        "G329B_T", "G330A_H", "G330B_H", "G330C_H", "G330D_H", "G330E_H",
        "G377B_T", "G377D_T", "G378C_H", "G378E_H", "G380B_T", "G380E_T", "G384C_H",
    }
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                parts = s.lstrip("#").strip().split()
                if len(parts) >= 9 and parts[0] == "WMD":
                    tsid, st, param, fq, stat, _, rec = parts[1:8]
                    desc = " ".join(parts[8:])
                    all_ts_meta[tsid] = {
                        "station": st, "param": param, "fq": fq, "stat": stat, "rec": rec, "desc": desc
                    }
                    if rec == "ONEP":
                        assert param == "STG" and fq == "DA" and stat == "MEAN", (tsid, parts)
                        assert "NAVD88" in desc.upper(), (tsid, desc)
                        onep_ts[tsid] = st
                continue
            if header is None:
                header = [x.strip() for x in next(csv.reader([line]))]
                assert header[:6] == [
                    "TIMESERIESID", "STATION", "SOURCE_TIMESERIES", "PARAMETER", "TIMESTAMP", "VALUE"
                ], header
                continue
            r = next(csv.reader([line]))
            tsid = r[0].strip()
            if tsid not in onep_ts:
                continue
            st = r[1].strip()
            assert st == onep_ts[tsid], (tsid, st, onep_ts[tsid])
            param = r[3].strip()
            dt = r[4].strip()
            val = r[5].strip()
            qcode = r[8].strip()
            assert param == "STG" and qcode == "A", (tsid, st, param, dt, qcode)
            if val != "":
                onep_series[st][dt] = float(val)

    assert len(onep_ts) == 13 and set(onep_series.keys()) == expected_stations, (
        len(onep_ts), sorted(onep_series.keys())
    )
    return onep_series, onep_ts, all_ts_meta


def read_legacy_ngvd29_csv(path, stations):
    """Read legacy DD-Mon-YY NGVD29 stage CSV for datum verification."""
    out = collections.defaultdict(dict)
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for r in csv.reader(fh):
            if r and r[0].strip() in stations and len(r) >= 4 and r[3].strip():
                try:
                    dt = datetime.datetime.strptime(r[2].strip(), "%d-%b-%y").strftime("%Y-%m-%d")
                    out[r[0].strip()][dt] = float(r[3].strip())
                except ValueError:
                    pass
    return out


def build_hydrology_full_navd88(onep_series, hydro_r2_raw, targets_raw, sav_c1_rows):
    """Compute strictly causal DBHYDRO NAVD88 hydrology features for all 178 units."""
    # Precompute daily cell midpoint and cumulative trailing 365d medians per (STA, CELL)
    cell_daily = {}
    cell_inflow = {}
    cell_outflow = {}
    cell_trail_med = {}

    for sc, spec in CELL_STAGE_SPEC.items():
        all_dates = sorted(
            {d for st in (spec["inflow"] + spec["outflow"]) for d in onep_series[st]}
        )
        d_in, d_out, d_mid = {}, {}, {}
        for d in all_dates:
            vi = [onep_series[st][d] for st in spec["inflow"] if d in onep_series[st]]
            vo = [onep_series[st][d] for st in spec["outflow"] if d in onep_series[st]]
            if vi and vo:
                hi = sum(vi) / len(vi)
                ho = sum(vo) / len(vo)
                d_in[d] = hi
                d_out[d] = ho
                d_mid[d] = 0.5 * (hi + ho)
        cell_inflow[sc] = d_in
        cell_outflow[sc] = d_out
        cell_daily[sc] = d_mid

        tmed = {}
        dates_ok = sorted(d_mid)
        for d in dates_ok:
            d0 = datetime.date.fromisoformat(d)
            lo = max(MIN_DATE_ANCHOR, d0 - datetime.timedelta(days=365))
            vals = [
                d_mid[ds] for ds in dates_ok
                if lo <= datetime.date.fromisoformat(ds) <= d0
            ]
            tmed[d] = (float(statistics.median(vals)), len(vals))
        cell_trail_med[sc] = tmed

    tg_idx = {r["unit_id"]: r for r in targets_raw}
    enriched_rows = []
    cov_counts = collections.Counter()
    min_180_days = 999
    min_trail_days = 999
    mk_audit_pairs = []

    for hy in hydro_r2_raw:
        uid = hy["unit_id"]
        sc = (hy["STA"], hy["CELL"])
        d = hy["date"]
        lat = float(hy["lat"])
        dem_1m_c10 = float(hy["dem_1m_c10_mean"])
        dem_1m_c20 = float(hy["dem_1m_c20_mean"])
        tg = tg_idx[uid]
        awd_val = _f(tg["awd_cm"])
        if awd_val is None:
            awd_val = _f(hy["field_awd_cm"])

        rec = dict(hy)
        rec["stage_coverage_flag_l3b3a"] = hy["stage_coverage_flag"]

        if sc in CELL_STAGE_SPEC:
            spec = CELL_STAGE_SPEC[sc]
            assert d in cell_inflow[sc] and d in cell_outflow[sc], (uid, sc, d)
            f_pos = float(np.clip((spec["lat_in"] - lat) / (spec["lat_in"] - spec["lat_out"]), 0.0, 1.0))
            d0 = datetime.date.fromisoformat(d)
            d_in = cell_inflow[sc]
            d_out = cell_outflow[sc]

            def _interp_at(dt_iso):
                return (1.0 - f_pos) * d_in[dt_iso] + f_pos * d_out[dt_iso]

            h_in = d_in[d]
            h_out = d_out[d]
            h_drop = h_in - h_out
            h_int = _interp_at(d)

            def _win_stats(days):
                vals = []
                for k in range(days + 1):
                    dk = (d0 - datetime.timedelta(days=k)).isoformat()
                    if dk in d_in and dk in d_out:
                        vals.append(_interp_at(dk))
                return vals

            v30 = _win_stats(30)
            v90 = _win_stats(90)
            v180 = _win_stats(180)
            assert len(v30) == 31 and len(v90) == 91 and len(v180) == 181, (
                uid, sc, d, len(v30), len(v90), len(v180)
            )
            min_180_days = min(min_180_days, len(v180))

            h30m, h30x = float(np.mean(v30)), float(np.max(v30))
            h90m, h90x = float(np.mean(v90)), float(np.max(v90))
            h90sd = float(np.std(v90, ddof=0))
            h180m, h180x = float(np.mean(v180)), float(np.max(v180))
            delta90 = h_int - h90m

            tmed_val, tmed_n = cell_trail_med[sc][d]
            min_trail_days = min(min_trail_days, tmed_n)
            h_anom = h_int - tmed_val
            h_anom_90m = h90m - tmed_val

            est_c10 = (h_int * FT_TO_M - dem_1m_c10) * 100.0
            est_c20 = (h_int * FT_TO_M - dem_1m_c20) * 100.0

            rec["stage_coverage_flag"] = "DBHYDRO_NAVD88_ONEP"
            rec["stage_datum"] = "NAVD88"
            rec["H_inflow_ft"] = numfmt(h_in, 6)
            rec["H_outflow_ft"] = numfmt(h_out, 6)
            rec["head_drop_ft"] = numfmt(h_drop, 6)
            rec["f_pos"] = numfmt(f_pos, 6)
            rec["H_interp_ft"] = numfmt(h_int, 6)
            rec["H_interp_navd88_ft"] = numfmt(h_int, 6)
            rec["H_interp_mean_30d_ft"] = numfmt(h30m, 6)
            rec["H_interp_max_30d_ft"] = numfmt(h30x, 6)
            rec["H_interp_mean_90d_ft"] = numfmt(h90m, 6)
            rec["H_interp_max_90d_ft"] = numfmt(h90x, 6)
            rec["H_interp_sd_90d_ft"] = numfmt(h90sd, 6)
            rec["H_interp_mean_180d_ft"] = numfmt(h180m, 6)
            rec["H_interp_max_180d_ft"] = numfmt(h180x, 6)
            rec["delta_H_90d_ft"] = numfmt(delta90, 6)
            rec["H_cell_trail_med_365d_ft"] = numfmt(tmed_val, 6)
            rec["H_cell_trail_n_days"] = str(tmed_n)
            rec["H_anom_cell_365d_ft"] = numfmt(h_anom, 6)
            rec["H_anom_mean_90d_ft"] = numfmt(h_anom_90m, 6)
            rec["est_depth_dem_cm"] = numfmt(est_c10, 6)
            rec["est_depth_dem_navd88_cm"] = numfmt(est_c10, 6)
            rec["est_depth_dem_c20_navd88_cm"] = numfmt(est_c20, 6)
            rec["window_180d_valid_days"] = str(len(v180))
            cov_counts[(sc[0], sc[1], "DBHYDRO_NAVD88_ONEP")] += 1

            if awd_val is not None:
                mk_audit_pairs.append({
                    "unit_id": uid,
                    "cohort_family": hy["cohort_family"],
                    "biomass_cohort": tg["biomass_cohort"],
                    "date": d,
                    "old_flag": hy["stage_coverage_flag"],
                    "awd_cm": awd_val,
                    "H_interp_navd88_ft": h_int,
                    "H_anom_cell_365d_ft": h_anom,
                    "est_depth_dem_navd88_cm": est_c10,
                    "dem_1m_rel_cell": float(hy["dem_1m_rel_cell"]),
                    "head_drop_ft": h_drop,
                })
        else:
            rec["stage_datum"] = "NOT_APPLICABLE_FIELD_AWD"
            for col in (
                "H_interp_navd88_ft", "H_interp_sd_90d_ft", "delta_H_90d_ft",
                "H_cell_trail_med_365d_ft", "H_cell_trail_n_days", "H_anom_cell_365d_ft",
                "H_anom_mean_90d_ft", "est_depth_dem_navd88_cm", "est_depth_dem_c20_navd88_cm",
                "window_180d_valid_days",
            ):
                rec[col] = "NOT_APPLICABLE"
            cov_counts[(sc[0], sc[1], hy["stage_coverage_flag"])] += 1

        enriched_rows.append(rec)

    assert min_180_days == 181, min_180_days
    assert min_trail_days >= 270, min_trail_days

    # Build diagnostics rows
    diag_rows = []

    def add_diag(sec, sub_id, station_or_cohort, n_obs, m1_name, m1_val, m2_name, m2_val, m3_name, m3_val, note):
        diag_rows.append({
            "section": sec,
            "sub_id": sub_id,
            "station_or_cohort": station_or_cohort,
            "n_obs": str(n_obs),
            "metric_1_name": m1_name,
            "metric_1_val": numfmt(m1_val, 6) if isinstance(m1_val, (int, float)) else str(m1_val),
            "metric_2_name": m2_name,
            "metric_2_val": numfmt(m2_val, 6) if isinstance(m2_val, (int, float)) else str(m2_val),
            "metric_3_name": m3_name,
            "metric_3_val": numfmt(m3_val, 6) if isinstance(m3_val, (int, float)) else str(m3_val),
            "note": note,
        })

    # 1. Datum check: new NAVD88 ONEP vs local legacy NGVD29 CSV
    legacy_377 = read_legacy_ngvd29_csv(OLD_G377_CSV, ("G377B_T", "G377D_T"))
    legacy_378 = read_legacy_ngvd29_csv(OLD_G378_CSV, ("G378C_H", "G378E_H"))
    legacy_all = {**legacy_377, **legacy_378}
    datum_meds = {}
    for st in ("G377B_T", "G377D_T", "G378C_H", "G378E_H"):
        ov = sorted(set(legacy_all[st]) & set(onep_series[st]))
        diffs = [onep_series[st][dt] - legacy_all[st][dt] for dt in ov]
        med_d = float(statistics.median(diffs))
        datum_meds[st] = med_d
        assert -1.47 <= med_d <= -1.42, (st, med_d)
        add_diag(
            "DATUM_VERIFICATION", "NAVD88_MINUS_NGVD29_FT", st, len(ov),
            "median_offset_ft", med_d, "min_offset_ft", min(diffs), "max_offset_ft", max(diffs),
            "Verified ONEP export is NAVD88 (~1.44-1.45 ft below NGVD29 at STA-3/4); zero double-shift",
        )

    # 2. Parallel barrel consistency
    for label, sts in [
        ("G377_B_vs_D_T", ("G377B_T", "G377D_T")),
        ("G378_C_vs_E_H", ("G378C_H", "G378E_H")),
        ("G380_B_vs_E_T", ("G380B_T", "G380E_T")),
        ("G330_A_to_E_H", ("G330A_H", "G330B_H", "G330C_H", "G330D_H", "G330E_H")),
    ]:
        common_d = sorted(set.intersection(*(set(onep_series[s].keys()) for s in sts)))
        spreads = [max(onep_series[s][dt] for s in sts) - min(onep_series[s][dt] for s in sts) for dt in common_d]
        med_ft = float(statistics.median(spreads))
        p90_ft = float(np.percentile(spreads, 90))
        add_diag(
            "PARALLEL_BARREL_SPREAD", label, "+".join(sts), len(common_d),
            "median_spread_ft", med_ft, "median_spread_cm", med_ft * FT_TO_M * 100.0, "p90_spread_ft", p90_ft,
            "Parallel culverts on same levee match within ~1 cm median",
        )

    # 3. LiDAR 3DEP vs Pure DBHYDRO Stage Audit against field awd_cm
    subsets = [
        ("MK_ALL_90", mk_audit_pairs),
        ("MK_PRE_MAY2017_45", [r for r in mk_audit_pairs if r["old_flag"] == "LOCAL_G377_G378"]),
        ("MK_POST_MAY2017_45", [r for r in mk_audit_pairs if r["old_flag"] == "NO_LOCAL_GAUGE_COVERAGE"]),
        ("MK_THIRD_2017_15", [r for r in mk_audit_pairs if r["biomass_cohort"] == "MK_THIRD"]),
    ]
    for sname, sub in subsets:
        awd_y = [r["awd_cm"] for r in sub]
        for vname in ("H_interp_navd88_ft", "H_anom_cell_365d_ft", "est_depth_dem_navd88_cm", "dem_1m_rel_cell"):
            vx = [r[vname] for r in sub]
            pr = pearson_r(vx, awd_y)
            sr = spearman_rho(vx, awd_y)
            extra_val = float(statistics.median([r["awd_cm"] - r["est_depth_dem_navd88_cm"] for r in sub])) if vname == "est_depth_dem_navd88_cm" else float(pr * pr)
            extra_name = "med_bias_awd_minus_demdepth_cm" if vname == "est_depth_dem_navd88_cm" else "r2_in_sample"
            add_diag(
                "LIDAR_VS_STAGE_AUDIT", sname, vname, len(sub),
                "pearson_r", pr, "spearman_rho", sr, extra_name, extra_val,
                "Field awd_cm truth check: pure stage tracks temporal water-depth closely while 3DEP LiDAR has positive vegetation/water-surface elevation bias",
            )

    # 4. Cell summaries and SAV_STA2_C1_2015 cross-check
    for sc in sorted(CELL_STAGE_SPEC):
        sub_r = [r for r in enriched_rows if (r["STA"], r["CELL"]) == sc]
        hds = [float(r["head_drop_ft"]) for r in sub_r]
        eds = [float(r["est_depth_dem_navd88_cm"]) for r in sub_r]
        hst = [float(r["H_interp_navd88_ft"]) for r in sub_r]
        add_diag(
            "CELL_HYDROLOGY_SUMMARY", f"{sc[0]}_{sc[1]}", f"{sc[0]}_{sc[1]}", len(sub_r),
            "med_H_navd88_ft", float(statistics.median(hst)),
            "med_head_drop_ft", float(statistics.median(hds)),
            "med_est_depth_dem_cm", float(statistics.median(eds)),
            f"100% covered ({len(sub_r)}/{len(sub_r)}) with 181/181 trailing daily stage",
        )

    # SAV STA2 C1 2015-11-19 cross-check
    sav_d = "2015-11-19"
    sav_hin = onep_series["G329B_T"][sav_d]
    sav_hout = float(np.mean([onep_series[s][sav_d] for s in CELL_STAGE_SPEC[("STA2", "C1")]["outflow"]]))
    sav_depths = [float(r["water_depth_cm"]) for r in sav_c1_rows]
    sav_dems = [float(r["dem_1m_c10_mean"]) for r in sav_c1_rows]
    sav_est = []
    lat_in, lat_out = CELL_STAGE_SPEC[("STA2", "C1")]["lat_in"], CELL_STAGE_SPEC[("STA2", "C1")]["lat_out"]
    for r in sav_c1_rows:
        fp = float(np.clip((lat_in - float(r["lat"])) / (lat_in - lat_out), 0.0, 1.0))
        hi = (1.0 - fp) * sav_hin + fp * sav_hout
        sav_est.append((hi * FT_TO_M - float(r["dem_1m_c10_mean"])) * 100.0)
    add_diag(
        "SAV_STA2_C1_CHECK", "SAV_STA2_C1_2015", "G329B_T_to_G330_H", len(sav_c1_rows),
        "med_field_water_depth_cm", float(statistics.median(sav_depths)),
        "med_est_depth_dem_cm", float(statistics.median(sav_est)),
        "med_dem_1m_m", float(statistics.median(sav_dems)),
        "Note: SAV_STA2_C1_2015 plots lie at lon=-80.549 (west of G329/G330 Cell 1 lon=-80.49..-80.52); stage=12.01-12.51 ft NAVD88",
    )

    meta = {
        "cov_counts": dict(cov_counts),
        "min_180_days": min_180_days,
        "min_trail_days": min_trail_days,
        "datum_meds": datum_meds,
        "mk_audit_pairs": mk_audit_pairs,
    }
    return enriched_rows, diag_rows, meta


# --------------------------------------------------------------------------- #
# Unit Builder (matches phaseL3b3b_producer.py features verbatim + DBHYDRO)
# --------------------------------------------------------------------------- #
def load_all_inputs(hydro_enriched, dbhydro_cov_meta):
    input_specs = [
        (DBHYDRO_CSV, "User-downloaded SFWMD DBHYDRO Insights daily NAVD88 stage CSV (2015-2020)"),
        (os.path.join(ART, "phaseL3b2b_targets_harmonized.csv"), "Harmonized targets for 178 study units"),
        (os.path.join(ART, "phaseL3b2a_units.csv"), "Master unit coordinates and cohort index"),
        (os.path.join(ART, "phaseL3b2a_features_c10_c20.csv"), "Multi-sensor PS/S2/S1 C10/C20 features"),
        (os.path.join(ART, "phaseL3b3a_r2_sr_features_c10_c20.csv"), "Causal SR 3m/6m C10/C20 features"),
        (os.path.join(ART, "phaseL3b3a_r2_phenology_365d.csv"), "Causal 365d/90d HLS + S1 phenology features"),
        (os.path.join(ART, "phaseL3b3a_r2_hydrology_topo.csv"), "Baseline 3DEP 1m DEM + G377/G378 stage + field AWD"),
        (os.path.join(ART, "phaseL3b3a_r2_sav_features.csv"), "SAV bio-optical HLS/S2/DEM/depth features"),
        (OLD_G377_CSV, "Legacy NGVD29 G377B/D_T stage CSV (datum cross-check only)"),
        (OLD_G378_CSV, "Legacy NGVD29 G378C/E_H stage CSV (datum cross-check only)"),
    ]
    pre_hashes = {}
    input_manifest = []
    for p, role in input_specs:
        assert os.path.isfile(p), f"Missing input: {p}"
        h = sha256_of(p)
        sz = os.path.getsize(p)
        pre_hashes[p] = h
        input_manifest.append({
            "path": p, "sha256": h, "size_bytes": str(sz), "role": role, "availability": "AVAILABLE",
        })

    targets_raw = rd_csv_abs(input_specs[1][0])
    f2a_raw = rd_csv_abs(input_specs[3][0])
    sr_raw = rd_csv_abs(input_specs[4][0])
    pheno_raw = rd_csv_abs(input_specs[5][0])

    f2a_idx = {(r["unit_id"], r["sensor_branch"], r["support_id"]): r for r in f2a_raw}
    sr_idx = {(r["unit_id"], r["support_id"]): r for r in sr_raw}
    pheno_idx = {r["unit_id"]: r for r in pheno_raw}
    hydro_idx = {r["unit_id"]: r for r in hydro_enriched}

    unit_objs = []
    for t in targets_raw:
        uid = t["unit_id"]
        ph = pheno_idx[uid]
        hy = hydro_idx[uid]
        is_mk_station = 1.0 if t["coord_precision_group"] == "STATION_REFERENCE" else 0.0

        targets_map = {
            "T1_LIVE_DRY": _f(t["t1_live_dry"]),
            "T1_LIVE_C": _f(t["t1_live_c"]),
            "DEAD_DRY": _f(t["dead_dry"]),
            "DEAD_C": _f(t["dead_c"]),
            "T2_CANOPY_LD_DRY": _f(t["t2_canopy_ld_dry"]),
            "T2_CANOPY_LD_C": _f(t["t2_canopy_ld_c"]),
            "SHOOTBASE_C": _f(t["shootbase_c"]),
            "T3_TOTAL_AG_DRY": _f(t["t3_total_ag_dry"]),
            "T3_TOTAL_AG_C": _f(t["t3_total_ag_c"]),
            "T4_LIVE_FRAC": _f(t["t4_live_frac"]),
            "LAI_2200": _f(t["lai_2200"]),
            "LIVE_SHOOTS_M2": _f(t["live_shoots_m2"]),
            "DEAD_SHOOTS_M2": _f(t["dead_shoots_m2"]),
            "TOTAL_SHOOTS_M2": _f(t["total_shoots_m2"]),
            "AWD_CM": _f(t["awd_cm"]),
            "FIELD_AWD_CM": _f(hy["field_awd_cm"]),
        }

        shared_feats = {
            "is_mk_station": is_mk_station,
            "hls_90d_available": ph["hls_90d_available"] == "True",
            "stage_coverage_flag": hy["stage_coverage_flag"],
            "dem_1m_rel_cell": _f(hy["dem_1m_rel_cell"]),
            "dem_1m_rel_sta": _f(hy["dem_1m_rel_sta"]),
            "H_interp_ft": _f(hy["H_interp_ft"]),
            "H_interp_navd88_ft": _f(hy["H_interp_navd88_ft"]),
            "head_drop_ft": _f(hy["head_drop_ft"]),
            "f_pos": _f(hy["f_pos"]),
            "H_interp_mean_30d_ft": _f(hy["H_interp_mean_30d_ft"]),
            "H_interp_mean_90d_ft": _f(hy["H_interp_mean_90d_ft"]),
            "H_interp_sd_90d_ft": _f(hy["H_interp_sd_90d_ft"]),
            "H_interp_mean_180d_ft": _f(hy["H_interp_mean_180d_ft"]),
            "delta_H_90d_ft": _f(hy["delta_H_90d_ft"]),
            "H_anom_cell_365d_ft": _f(hy["H_anom_cell_365d_ft"]),
            "H_anom_mean_90d_ft": _f(hy["H_anom_mean_90d_ft"]),
            "est_depth_dem_cm": _f(hy["est_depth_dem_cm"]),
            "est_depth_dem_navd88_cm": _f(hy["est_depth_dem_navd88_cm"]),
            "awd_cm": _f(t["awd_cm"]) if _f(t["awd_cm"]) is not None else _f(hy["field_awd_cm"]),
            "field_awd_cm": _f(hy["field_awd_cm"]),
        }
        for c in (
            "hls_nir_p50_365d", "hls_ndvi_p50_365d", "hls_ndvi_p90_365d",
            "hls_ndmi_mean_365d", "hls_ndmi_p50_365d", "hls_ndsvi_mean_365d",
            "hls_flood_frac_365d", "hls_senescence_drop_ndvi", "hls_ndsvi_mean_90d",
            "hls_thatch_delta_ndsvi", "s1_vv_db_mean_365d", "s1_vh_db_mean_365d",
            "s1_rvi_mean_365d", "s1_vv_db_std_365d", "s1_rvi_p90_365d",
        ):
            shared_feats[c] = _f(ph[c])

        sup_feats = {}
        for sup in ("C10", "C20"):
            sk = sup.lower()
            sf = dict(shared_feats)
            if sup == "C20" and hy["est_depth_dem_c20_navd88_cm"] != "NOT_APPLICABLE":
                sf["est_depth_dem_navd88_cm"] = _f(hy["est_depth_dem_c20_navd88_cm"])
            sf["_ok_S2"] = t[f"{sk}_s2_ok"] == "True"
            sf["_ok_S1"] = t[f"{sk}_s1_ok"] == "True"
            sf["_ok_PS"] = t[f"{sk}_ps_ok"] == "True"
            sf["_ok_ALL3"] = t[f"{sk}_all3_ok"] == "True"

            r_s2 = f2a_idx[(uid, "S2_VSWIR_10B", sup)]
            r_s1 = f2a_idx[(uid, "S1_SAR_IW", sup)]
            r_ps = f2a_idx[(uid, "PS_3m", sup)]
            r_sr = sr_idx.get((uid, sup))

            if sf["_ok_S2"]:
                for c in (
                    "s2_b2", "s2_b3", "s2_b4", "s2_b5", "s2_b6", "s2_b7",
                    "s2_b8", "s2_b8a", "s2_b11", "s2_b12",
                    "ndre1", "psri_b5", "psri_b6", "ndii_b11", "ndsvi", "sti", "ndti_swir",
                ):
                    sf[c] = float(r_s2[c])
                sf["s2_ndvi"] = float(r_s2["ndvi"])
                for c in (
                    "sr6_b8a_mean", "sr6_b5_mean", "sr6_b4_mean", "sr6_b3_mean", "sr6_b2_mean",
                    "sr_ndvi_8a_mean", "sr_ndre1_8a_mean", "sr_cire_8a_mean", "sr_psri_mean",
                    "sr_gndvi_8a_mean", "sr6_b8a_p90", "sr6_b8a_iqr", "sr6_b8a_cv",
                    "sr_ndre1_8a_iqr", "sr_fveg_b8a_gt15", "sr_vari_mean",
                ):
                    sf[c] = float(r_sr[c])

            if sf["_ok_PS"]:
                sf["ps_nir"] = float(r_ps["nir_refl"])
                sf["ps_red"] = float(r_ps["red_refl"])
                sf["ps_blue"] = float(r_ps["blue_refl"])
                sf["ps_green"] = float(r_ps["green_refl"])
                sf["ps_ndvi"] = float(r_ps["ndvi"])
                sf["ps_vari"] = float(r_ps["vari"])
                sf["ps_nir_p90"] = float(r_ps["nir_p90"])
                sf["ps_nir_iqr"] = float(r_ps["nir_iqr"])
                sf["ps_nir_cv"] = float(r_ps["nir_cv"])

            if sf["_ok_S1"]:
                for c in ("vv_gamma0_db", "vh_gamma0_db", "vh_vv_db", "rvi"):
                    sf[c] = float(r_s1[c])

            sup_feats[sup] = sf

        unit_objs.append({
            "unit_id": uid,
            "cohort_family": t["cohort_family"],
            "biomass_cohort": t["biomass_cohort"],
            "site_id": t["site_id"],
            "STA": t["STA"],
            "CELL": t["CELL"],
            "date": t["date"],
            "has_pflux_biomass": t["has_pflux_biomass"] == "True",
            "has_mk_biomass": t["has_mk_biomass"] == "True",
            "has_mk_density6m2": t["has_mk_density6m2"] == "True",
            "targets": targets_map,
            "feats": sup_feats,
        })

    return unit_objs, input_manifest, pre_hashes


# --------------------------------------------------------------------------- #
# Model Definitions (identical to Phase L3b-3b + Stage-only baselines)
# --------------------------------------------------------------------------- #
MODEL_COLS = {
    "M_S2_NATIVE_VSWIR": ["s2_b8a", "ndre1", "psri_b5", "ndii_b11", "ndsvi", "sti"],
    "M_SR_RE_PSRI": ["sr6_b8a_mean", "sr_ndre1_8a_mean", "sr_psri_mean", "sr_ndvi_8a_mean"],
    "M_SR_TEX": [
        "sr6_b8a_mean", "sr_ndre1_8a_mean", "sr_psri_mean", "sr_ndvi_8a_mean",
        "sr6_b8a_p90", "sr6_b8a_iqr", "sr6_b8a_cv", "sr_ndre1_8a_iqr",
    ],
    "M_FUSE_S2_NATIVE_S1": ["s2_b8a", "ndre1", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi"],
    "M_FUSE_PS_S2SWIR_S1": ["ps_nir", "ndre1", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi"],
    "M_FUSE_SR_S2SWIR_S1": ["sr6_b8a_mean", "sr_ndre1_8a_mean", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi"],
    "M_PHENO_HLS_S1_365D": [
        "hls_nir_p50_365d", "hls_ndvi_p50_365d", "hls_ndvi_p90_365d",
        "hls_ndmi_mean_365d", "hls_ndsvi_mean_365d", "hls_flood_frac_365d",
        "s1_vv_db_mean_365d", "s1_vh_db_mean_365d", "s1_rvi_mean_365d",
        "s1_vv_db_std_365d", "s1_rvi_p90_365d",
    ],
    "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO5": [
        "sr6_b8a_mean", "sr_ndre1_8a_mean", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi",
        "hls_ndvi_p90_365d", "hls_senescence_drop_ndvi", "hls_flood_frac_365d",
        "s1_vh_db_mean_365d", "s1_rvi_mean_365d",
    ],
    "M_FUSE_PS_S2SWIR_S1_PLUS_PHENO5": [
        "ps_nir", "ndre1", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi",
        "hls_ndvi_p90_365d", "hls_senescence_drop_ndvi", "hls_flood_frac_365d",
        "s1_vh_db_mean_365d", "s1_rvi_mean_365d",
    ],
    "M_S1_DUALPOL_RIDGE": ["vv_gamma0_db", "vh_gamma0_db", "vh_vv_db", "rvi"],
    "M_DBHYDRO_STAGE_ONLY": [],
    "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY": ["dem_1m_rel_cell"],
}


def sensor_scope_of(model_id):
    if model_id.startswith("M0"):
        return "BASELINE"
    if model_id.startswith("M_DBHYDRO"):
        return "DBHYDRO_ONLY"
    if model_id.startswith("M_S2_NATIVE"):
        return "S2_VSWIR_10B"
    if model_id.startswith("M_SR"):
        return "SR_CAUSAL"
    if model_id.startswith("M_FUSE_S2_NATIVE_S1"):
        return "FUSE_S2_S1"
    if model_id.startswith("M_FUSE_PS"):
        return "FUSE_PS_S2SWIR_S1"
    if model_id.startswith("M_FUSE_SR"):
        return "FUSE_SR_S2SWIR_S1"
    if model_id.startswith("M_PHENO"):
        return "PHENO_365D"
    if model_id.startswith("M_S1"):
        return "S1_SAR_IW"
    return "OTHER"


def filter_units(unit_objs, pred_fn, req_ok, support_id, extra_fn=None):
    out = []
    for u in unit_objs:
        if not pred_fn(u):
            continue
        f = u["feats"][support_id]
        if any(not f[f"_ok_{sb}"] for sb in req_ok):
            continue
        if extra_fn is not None and not extra_fn(u):
            continue
        out.append(u)
    return sorted(out, key=lambda x: x["unit_id"])


def summarize_oof(preds, m0_preds):
    ys = np.array([p["_y"] for p in preds], dtype=np.float64)
    ps = np.array([p["_p"] for p in preds], dtype=np.float64)
    m0_map = {p["unit_id"]: p["_p"] for p in m0_preds}
    base = np.array([m0_map[p["unit_id"]] for p in preds], dtype=np.float64)

    gs = collections.defaultdict(list)
    for i, p in enumerate(preds):
        gs[p["fold_id"]].append(i)
    G = len(gs)
    rmse = math.sqrt(float(np.mean((ys - ps) ** 2)))
    mae = float(np.mean(np.abs(ys - ps)))
    mean_y = float(np.mean(ys))
    sse0 = float(np.sum((ys - base) ** 2))
    r2_oof = None if sse0 <= 1e-15 else 1.0 - float(np.sum((ys - ps) ** 2)) / sse0
    rmse_ge = float(np.mean([math.sqrt(float(np.mean((ys[idx] - ps[idx]) ** 2))) for idx in gs.values()]))
    mae_ge = float(np.mean([float(np.mean(np.abs(ys[idx] - ps[idx]))) for idx in gs.values()]))

    p0 = preds[0]
    model_id = p0["model_id"]
    if model_id == "M0_FOLD_MEAN":
        pm = pa = wm = wa = None
        pmeth = "NOT_APPLICABLE_M0_BASELINE"
    else:
        dm = {g: float(np.mean((ys[idx] - ps[idx]) ** 2) - np.mean((ys[idx] - base[idx]) ** 2)) for g, idx in gs.items()}
        da = {g: float(np.mean(np.abs(ys[idx] - ps[idx])) - np.mean(np.abs(ys[idx] - base[idx]))) for g, idx in gs.items()}
        pm, wm, pmeth, _ = group_signflip_pvals(dm)
        pa, wa, _, _ = group_signflip_pvals(da)

    return {
        "experiment_id": p0["experiment_id"],
        "sub_cohort": p0["sub_cohort"],
        "support_id": p0["support_id"],
        "target_id": p0["target_id"],
        "cv_scheme": p0["cv_scheme"],
        "sensor_scope": p0["sensor_scope"],
        "model_id": model_id,
        "coord_tier_adjusted": p0["coord_tier_adjusted"],
        "rmse_pooled": numfmt(rmse, 6),
        "rel_rmse_pct": numfmt(100.0 * rmse / mean_y, 4) if abs(mean_y) > 1e-15 else "NOT_APPLICABLE",
        "mae_pooled": numfmt(mae, 6),
        "bias_pooled": numfmt(float(np.mean(ps - ys)), 6),
        "r2_oof_vs_fold_mean": numfmt(r2_oof, 6),
        "spearman_rho_oof": numfmt(spearman_rho(ys, ps), 6),
        "pearson_r_oof": numfmt(pearson_r(ys, ps), 6),
        "rmse_group_equal": numfmt(rmse_ge, 6),
        "mae_group_equal": numfmt(mae_ge, 6),
        "n_obs": str(len(preds)),
        "n_groups": str(G),
        "n_negative_preds": str(int(np.sum(ps < 0.0))),
        "max_kkt_residual": f"{max(p['_kkt'] for p in preds):.3e}",
        "p_exact_vs_m0_mse": numfmt(pm, 6),
        "p_exact_vs_m0_mae": numfmt(pa, 6),
        "p_wilcoxon_mse": numfmt(wm, 6),
        "p_wilcoxon_mae": numfmt(wa, 6),
        "p_method": pmeth,
        "provenance_tier": PROVENANCE_TIER,
    }


def compute_pair_row(kind, sub_cohort, label_a, label_b, preds_a, preds_b):
    map_a = {p["unit_id"]: p for p in preds_a}
    map_b = {p["unit_id"]: p for p in preds_b}
    common = sorted(set(map_a) & set(map_b))
    assert len(common) >= 2, (kind, sub_cohort, label_a, label_b, len(common))

    ya = np.array([map_a[u]["_y"] for u in common], dtype=np.float64)
    pa = np.array([map_a[u]["_p"] for u in common], dtype=np.float64)
    pb = np.array([map_b[u]["_p"] for u in common], dtype=np.float64)
    rmse_a = math.sqrt(float(np.mean((ya - pa) ** 2)))
    rmse_b = math.sqrt(float(np.mean((ya - pb) ** 2)))
    mae_a = float(np.mean(np.abs(ya - pa)))
    mae_b = float(np.mean(np.abs(ya - pb)))

    gs = collections.defaultdict(list)
    for idx, u in enumerate(common):
        assert map_a[u]["fold_id"] == map_b[u]["fold_id"], (u, map_a[u]["fold_id"], map_b[u]["fold_id"])
        gs[map_a[u]["fold_id"]].append(idx)
    dm = {g: float(np.mean((ya[i] - pa[i]) ** 2) - np.mean((ya[i] - pb[i]) ** 2)) for g, i in gs.items()}
    da = {g: float(np.mean(np.abs(ya[i] - pa[i])) - np.mean(np.abs(ya[i] - pb[i]))) for g, i in gs.items()}
    pm, wm, pmeth, G = group_signflip_pvals(dm)
    pa_p, wa, _, _ = group_signflip_pvals(da)

    p0 = preds_a[0]
    return {
        "comparison_kind": kind,
        "experiment_id": p0["experiment_id"],
        "sub_cohort": sub_cohort,
        "support_A": preds_a[0]["support_id"],
        "support_B": preds_b[0]["support_id"],
        "target_id": p0["target_id"],
        "cv_scheme": p0["cv_scheme"],
        "model_A": label_a,
        "model_B": label_b,
        "n_obs_matched": str(len(common)),
        "n_groups": str(G),
        "rmse_A": numfmt(rmse_a, 6),
        "rmse_B": numfmt(rmse_b, 6),
        "delta_rmse_A_minus_B": numfmt(rmse_a - rmse_b, 6),
        "mae_A": numfmt(mae_a, 6),
        "mae_B": numfmt(mae_b, 6),
        "delta_mae_A_minus_B": numfmt(mae_a - mae_b, 6),
        "mean_group_delta_mse": numfmt(float(np.mean(list(dm.values()))), 6),
        "mean_group_delta_mae": numfmt(float(np.mean(list(da.values()))), 6),
        "n_groups_A_beats_B_mse": str(sum(1 for v in dm.values() if v < -1e-12)),
        "n_groups_A_beats_B_mae": str(sum(1 for v in da.values() if v < -1e-12)),
        "p_mse": numfmt(pm, 6),
        "p_mae": numfmt(pa_p, 6),
        "p_wilcoxon_mse": numfmt(wm, 6),
        "p_wilcoxon_mae": numfmt(wa, 6),
        "p_method": pmeth,
        "provenance_tier": PROVENANCE_TIER,
    }


# --------------------------------------------------------------------------- #
# EXP2C: Multi-Cell DBHYDRO NAVD88 Hydrology Engine
# --------------------------------------------------------------------------- #
def run_exp2c_hydrology(unit_objs):
    pred_rows = []
    oof_rows = []
    hydro_rows = []
    comp_rows = []

    mk_den_s2_74 = filter_units(unit_objs, lambda u: u["has_mk_density6m2"], ["S2", "S1"], "C10")
    mk_den_s2_c20 = filter_units(unit_objs, lambda u: u["has_mk_density6m2"], ["S2", "S1"], "C20")
    mk_den_s1_90 = filter_units(unit_objs, lambda u: u["has_mk_density6m2"], ["S1"], "C10")
    assert len(mk_den_s2_74) == 74 and len(mk_den_s2_c20) == 73 and len(mk_den_s1_90) == 90

    sat_s2_cols = ["s2_b8a", "ndii_b11", "ndsvi", "vv_gamma0_db", "vh_gamma0_db", "rvi", "dem_1m_rel_cell"]
    sat_s1_cols = ["vv_gamma0_db", "vh_gamma0_db", "rvi", "dem_1m_rel_cell"]
    sat_pheno_cols = [
        "hls_flood_frac_365d", "s1_vv_db_mean_365d", "s1_vh_db_mean_365d", "s1_rvi_mean_365d", "dem_1m_rel_cell"
    ]

    # Within-cell STA-3/4 Cell 2A vs Multi-cell stage packs
    WITHIN_STAGE_PURE = ["H_interp_navd88_ft", "head_drop_ft", "f_pos", "H_interp_mean_90d_ft"]
    WITHIN_HYDROPERIOD = [
        "H_interp_navd88_ft", "head_drop_ft", "f_pos",
        "H_interp_mean_90d_ft", "H_interp_mean_180d_ft", "delta_H_90d_ft",
    ]
    MULTI_STAGE_PURE = ["H_anom_cell_365d_ft", "head_drop_ft", "f_pos", "delta_H_90d_ft"]
    MULTI_HYDROPERIOD = [
        "H_anom_cell_365d_ft", "head_drop_ft", "f_pos",
        "H_anom_mean_90d_ft", "delta_H_90d_ft", "H_interp_sd_90d_ft",
    ]

    leakage_checks = 0
    sat_awd_cache = {}

    def _fit_nested_sat_awd_hat(awd_pool, awd_cols, tr_u, te_u, held_out_site, sup):
        nonlocal leakage_checks
        pool_outer = [u for u in awd_pool if u["site_id"] != held_out_site]
        pool_sites = {u["site_id"] for u in pool_outer}
        assert held_out_site not in pool_sites, f"SAT_AWD leakage: {held_out_site} in {pool_sites}"
        leakage_checks += 1

        ckey = (
            id(awd_pool), tuple(awd_cols), held_out_site, sup,
            tuple(u["unit_id"] for u in tr_u), tuple(u["unit_id"] for u in te_u),
        )
        if ckey in sat_awd_cache:
            return sat_awd_cache[ckey]

        Z_out = np.array([[u["feats"][sup][c] for c in awd_cols] for u in pool_outer], dtype=np.float64)
        y_out = np.array([u["targets"]["AWD_CM"] for u in pool_outer], dtype=np.float64)
        g_out = [u["site_id"] for u in pool_outer]

        Z_te_q = np.array([[u["feats"][sup][c] for c in awd_cols] for u in te_u], dtype=np.float64)
        awd_hat_te, _a, kkt_te = fit_predict_ridge_cv(Z_out, y_out, Z_te_q, g_out)

        by_gsite = collections.defaultdict(list)
        for idx, u in enumerate(tr_u):
            by_gsite[u["site_id"]].append(idx)

        awd_hat_tr = np.empty(len(tr_u), dtype=np.float64)
        kkt_max = kkt_te
        for gsite, idxs in by_gsite.items():
            if gsite in pool_sites:
                sub_pool = [x for x in pool_outer if x["site_id"] != gsite]
                assert held_out_site not in {x["site_id"] for x in sub_pool}
                assert gsite not in {x["site_id"] for x in sub_pool}
                Z_sub = np.array([[x["feats"][sup][c] for c in awd_cols] for x in sub_pool], dtype=np.float64)
                y_sub = np.array([x["targets"]["AWD_CM"] for x in sub_pool], dtype=np.float64)
                g_sub = [x["site_id"] for x in sub_pool]
            else:
                Z_sub, y_sub, g_sub = Z_out, y_out, g_out
            Z_q = np.array([[tr_u[i]["feats"][sup][c] for c in awd_cols] for i in idxs], dtype=np.float64)
            phat, _ai, kkt_i = fit_predict_ridge_cv(Z_sub, y_sub, Z_q, g_sub)
            for pos, val in zip(idxs, phat):
                awd_hat_tr[pos] = float(val)
            kkt_max = max(kkt_max, kkt_i)

        res = (awd_hat_tr, awd_hat_te, kkt_max)
        sat_awd_cache[ckey] = res
        return res

    def _run_ablation_block(
        cohort_label, u_sub, sup, targets, base_models, variants,
        add_coord=False, awd_pool=None, awd_cols=None, sensor_pairs=None
    ):
        sites = sorted({u["site_id"] for u in u_sub})
        for tid in targets:
            # Skip any unit lacking this target (e.g. shootbase_c on 1 MK_SECOND row)
            u_tid = [u for u in u_sub if u["targets"].get(tid) is not None]
            sites_tid = sorted({u["site_id"] for u in u_tid})
            is_frac = tid == "T4_LIVE_FRAC"

            # M0_FOLD_MEAN
            m0_preds = []
            for sid in sites_tid:
                tr_u = [u for u in u_tid if u["site_id"] != sid]
                te_u = [u for u in u_tid if u["site_id"] == sid]
                ybar = float(np.mean([u["targets"][tid] for u in tr_u]))
                for u in te_u:
                    yo = float(u["targets"][tid])
                    err = ybar - yo
                    m0_preds.append({
                        "experiment_id": "EXP2C_HYDROLOGY",
                        "sub_cohort": cohort_label,
                        "support_id": sup,
                        "target_id": tid,
                        "cv_scheme": "LOSO_SITE",
                        "sensor_scope": "BASELINE",
                        "model_id": "M0_FOLD_MEAN",
                        "coord_tier_adjusted": "False",
                        "unit_id": u["unit_id"],
                        "site_id": u["site_id"],
                        "fold_id": sid,
                        "n_train_fold": str(len(tr_u)),
                        "y_obs": numfmt(yo, 6),
                        "y_pred": numfmt(ybar, 6),
                        "residual": numfmt(err, 6),
                        "sq_error": numfmt(err * err, 8),
                        "abs_error": numfmt(abs(err), 6),
                        "alpha_selected": "NOT_APPLICABLE",
                        "kkt_residual": "0.000e+00",
                        "provenance_tier": PROVENANCE_TIER,
                        "_y": yo,
                        "_p": ybar,
                        "_kkt": 0.0,
                    })
            pred_rows.extend(m0_preds)
            oof_rows.append(summarize_oof(m0_preds, m0_preds))

            preds_by_model = {}
            for base_mid in base_models:
                base_preds = None
                stage_only_variants = (
                    [("BASE", [])]
                    if base_mid in ("M_DBHYDRO_STAGE_ONLY", "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY")
                    else variants
                )
                for var_id, var_cols in stage_only_variants:
                    if base_mid == "M_DBHYDRO_STAGE_ONLY":
                        mid_full = "M_DBHYDRO_STAGE_ONLY"
                        use_cols = list(var_cols) if var_cols else list(
                            WITHIN_STAGE_PURE if not add_coord and all(u["STA"] == "STA34" and u["CELL"] == "2A" for u in u_tid) else MULTI_STAGE_PURE
                        )
                    elif base_mid == "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY":
                        mid_full = "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY"
                        pure = WITHIN_STAGE_PURE if not add_coord and all(u["STA"] == "STA34" and u["CELL"] == "2A" for u in u_tid) else MULTI_STAGE_PURE
                        use_cols = list(pure) + ["dem_1m_rel_cell"]
                    else:
                        mid_full = base_mid if var_id == "BASE" else f"{base_mid}__{var_id}"
                        use_cols = None

                    preds = []
                    for sid in sites_tid:
                        tr_u = [u for u in u_tid if u["site_id"] != sid]
                        te_u = [u for u in u_tid if u["site_id"] == sid]
                        y_tr = np.array([u["targets"][tid] for u in tr_u], dtype=np.float64)
                        y_te = np.array([u["targets"][tid] for u in te_u], dtype=np.float64)
                        z_tr = np.array([_logit(v) for v in y_tr], dtype=np.float64) if is_frac else y_tr
                        inner_g = [u["site_id"] for u in tr_u]

                        if use_cols is not None:
                            cols = list(use_cols)
                            if add_coord and "is_mk_station" not in cols:
                                cols.append("is_mk_station")
                            Ztr = np.array([[u["feats"][sup][c] for c in cols] for u in tr_u], dtype=np.float64)
                            Zte = np.array([[u["feats"][sup][c] for c in cols] for u in te_u], dtype=np.float64)
                            kkt_awd = 0.0
                        else:
                            cols = list(MODEL_COLS[base_mid])
                            if add_coord and "is_mk_station" not in cols:
                                cols.append("is_mk_station")
                            if var_id == "PLUS_SAT_AWD_HAT_OOF":
                                Ztr_b = np.array([[u["feats"][sup][c] for c in cols] for u in tr_u], dtype=np.float64)
                                Zte_b = np.array([[u["feats"][sup][c] for c in cols] for u in te_u], dtype=np.float64)
                                awd_tr_hat, awd_te_hat, kkt_awd = _fit_nested_sat_awd_hat(
                                    awd_pool, awd_cols, tr_u, te_u, sid, sup
                                )
                                Ztr = np.column_stack([Ztr_b, awd_tr_hat])
                                Zte = np.column_stack([Zte_b, awd_te_hat])
                            else:
                                for vc in var_cols:
                                    if vc not in cols:
                                        cols.append(vc)
                                Ztr = np.array([[u["feats"][sup][c] for c in cols] for u in tr_u], dtype=np.float64)
                                Zte = np.array([[u["feats"][sup][c] for c in cols] for u in te_u], dtype=np.float64)
                                kkt_awd = 0.0

                        z_hat, a_star, kkt = fit_predict_ridge_cv(Ztr, z_tr, Zte, inner_g)
                        kkt = max(kkt, kkt_awd)
                        yp_vec = np.array([_expit(v) for v in z_hat], dtype=np.float64) if is_frac else z_hat
                        for u, yo, yp in zip(te_u, y_te, yp_vec):
                            err = float(yp - yo)
                            preds.append({
                                "experiment_id": "EXP2C_HYDROLOGY",
                                "sub_cohort": cohort_label,
                                "support_id": sup,
                                "target_id": tid,
                                "cv_scheme": "LOSO_SITE",
                                "sensor_scope": sensor_scope_of(base_mid),
                                "model_id": mid_full,
                                "coord_tier_adjusted": str(add_coord),
                                "unit_id": u["unit_id"],
                                "site_id": u["site_id"],
                                "fold_id": sid,
                                "n_train_fold": str(len(tr_u)),
                                "y_obs": numfmt(yo, 6),
                                "y_pred": numfmt(yp, 6),
                                "residual": numfmt(err, 6),
                                "sq_error": numfmt(err * err, 8),
                                "abs_error": numfmt(abs(err), 6),
                                "alpha_selected": str(a_star),
                                "kkt_residual": f"{kkt:.3e}",
                                "provenance_tier": PROVENANCE_TIER,
                                "_y": float(yo),
                                "_p": float(yp),
                                "_kkt": float(kkt),
                            })

                    pred_rows.extend(preds)
                    oof_r = summarize_oof(preds, m0_preds)
                    oof_rows.append(oof_r)
                    preds_by_model[mid_full] = preds
                    if var_id == "BASE":
                        base_preds = preds

                    pmap = {p["unit_id"]: p for p in preds}
                    umap = {u["unit_id"]: u for u in u_tid}
                    uids_ord = sorted(pmap)

                    awd_paired = [
                        (pmap[u]["_y"] - pmap[u]["_p"], umap[u]["feats"][sup]["awd_cm"])
                        for u in uids_ord
                        if umap[u]["feats"][sup]["awd_cm"] is not None
                    ]
                    resid_rho_awd = (
                        spearman_rho([a[0] for a in awd_paired], [a[1] for a in awd_paired])
                        if len(awd_paired) == len(uids_ord)
                        else None
                    )
                    dem_paired = [
                        (pmap[u]["_y"] - pmap[u]["_p"], umap[u]["feats"][sup]["dem_1m_rel_cell"])
                        for u in uids_ord
                        if umap[u]["feats"][sup]["dem_1m_rel_cell"] is not None
                    ]
                    resid_rho_dem = (
                        spearman_rho([a[0] for a in dem_paired], [a[1] for a in dem_paired])
                        if len(dem_paired) == len(uids_ord)
                        else None
                    )

                    if base_mid in ("M_DBHYDRO_STAGE_ONLY", "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY"):
                        # Compare standalone stage-only against M0_FOLD_MEAN
                        pr_cmp = compute_pair_row("STAGE_ONLY_VS_M0", cohort_label, mid_full, "M0_FOLD_MEAN", preds, m0_preds)
                        d_rmse = float(pr_cmp["delta_rmse_A_minus_B"])
                        d_mae = float(pr_cmp["delta_mae_A_minus_B"])
                        pm_b, pa_b, pmeth_b = pr_cmp["p_mse"], pr_cmp["p_mae"], pr_cmp["p_method"]
                    elif var_id == "BASE":
                        d_rmse, d_mae = 0.0, 0.0
                        pm_b = pa_b = None
                        pmeth_b = "NOT_APPLICABLE_BASE"
                    else:
                        pr_cmp = compute_pair_row("HYDRO_VS_BASE", cohort_label, mid_full, base_mid, preds, base_preds)
                        comp_rows.append(pr_cmp)
                        d_rmse = float(pr_cmp["delta_rmse_A_minus_B"])
                        d_mae = float(pr_cmp["delta_mae_A_minus_B"])
                        pm_b, pa_b, pmeth_b = pr_cmp["p_mse"], pr_cmp["p_mae"], pr_cmp["p_method"]

                    hydro_rows.append({
                        "cohort_id": cohort_label,
                        "support_id": sup,
                        "target_id": tid,
                        "base_model": base_mid,
                        "ablation_variant": "STANDALONE" if base_mid.startswith("M_DBHYDRO") else var_id,
                        "model_id": mid_full,
                        "diagnostic_flag": (
                            "USES_IN_SITU_AWD_ORACLE" if var_id == "PLUS_FIELD_AWD_CM" else "CAUSAL_DBHYDRO_OR_HYDRO"
                        ),
                        "n_obs": oof_r["n_obs"],
                        "n_groups": oof_r["n_groups"],
                        "rmse_oof": oof_r["rmse_pooled"],
                        "mae_oof": oof_r["mae_pooled"],
                        "r2_oof_vs_fold_mean": oof_r["r2_oof_vs_fold_mean"],
                        "spearman_rho_oof": oof_r["spearman_rho_oof"],
                        "resid_spearman_rho_vs_awd": numfmt(resid_rho_awd, 6),
                        "resid_spearman_rho_vs_dem_rel": numfmt(resid_rho_dem, 6),
                        "delta_rmse_vs_base": numfmt(d_rmse, 6),
                        "delta_mae_vs_base": numfmt(d_mae, 6),
                        "p_mse_vs_base": pm_b if isinstance(pm_b, str) else numfmt(pm_b, 6),
                        "p_mae_vs_base": pa_b if isinstance(pa_b, str) else numfmt(pa_b, 6),
                        "p_method": pmeth_b,
                        "max_kkt_residual": oof_r["max_kkt_residual"],
                        "provenance_tier": PROVENANCE_TIER,
                    })

            if sensor_pairs:
                for pkind, ma, mb in sensor_pairs:
                    if ma in preds_by_model and mb in preds_by_model:
                        comp_rows.append(
                            compute_pair_row(pkind, cohort_label, ma, mb, preds_by_model[ma], preds_by_model[mb])
                        )

    def _within_variants(include_field_awd=False, sat_awd_avail=True):
        vs = [
            ("BASE", []),
            ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]),
            ("PLUS_DBHYDRO_STAGE_PURE", WITHIN_STAGE_PURE),
            ("PLUS_DBHYDRO_HYDROPERIOD", WITHIN_HYDROPERIOD),
            ("PLUS_DBHYDRO_STAGE_PLUS_3DEP", WITHIN_STAGE_PURE + ["dem_1m_rel_cell"]),
            ("PLUS_DBHYDRO_LEGACY_DEMDEPTH", ["H_interp_navd88_ft", "head_drop_ft", "H_interp_mean_90d_ft", "est_depth_dem_navd88_cm"]),
        ]
        if sat_awd_avail:
            vs.append(("PLUS_SAT_AWD_HAT_OOF", []))
        if include_field_awd:
            vs.append(("PLUS_FIELD_AWD_CM", ["awd_cm"]))
        return vs

    def _multi_variants(include_sat_awd=True):
        vs = [
            ("BASE", []),
            ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]),
            ("PLUS_DBHYDRO_STAGE_PURE", MULTI_STAGE_PURE),
            ("PLUS_DBHYDRO_HYDROPERIOD", MULTI_HYDROPERIOD),
            ("PLUS_DBHYDRO_STAGE_PLUS_3DEP", MULTI_STAGE_PURE + ["dem_1m_rel_cell"]),
            ("PLUS_DBHYDRO_LEGACY_DEMDEPTH", ["H_anom_cell_365d_ft", "head_drop_ft", "H_anom_mean_90d_ft", "est_depth_dem_navd88_cm"]),
        ]
        if include_sat_awd:
            vs.append(("PLUS_SAT_AWD_HAT_OOF", []))
        return vs

    sensor_pairs_all3_hydro = [
        ("HYDRO_FUSE_SR_VS_PS", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "M_FUSE_PS_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE"),
        ("HYDRO_FUSE_SR_VS_S2", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "M_FUSE_S2_NATIVE_S1__PLUS_DBHYDRO_STAGE_PURE"),
        ("HYDRO_FUSE_PS_VS_S2", "M_FUSE_PS_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "M_FUSE_S2_NATIVE_S1__PLUS_DBHYDRO_STAGE_PURE"),
        ("HYDROPERIOD_FUSE_SR_VS_PS", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_HYDROPERIOD", "M_FUSE_PS_S2SWIR_S1__PLUS_DBHYDRO_HYDROPERIOD"),
        ("HYDRO_SR_PHENO5_VS_PS_PHENO5", "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO5__PLUS_DBHYDRO_STAGE_PURE", "M_FUSE_PS_S2SWIR_S1_PLUS_PHENO5__PLUS_DBHYDRO_STAGE_PURE"),
    ]

    base3_plus = [
        "M_FUSE_S2_NATIVE_S1", "M_FUSE_PS_S2SWIR_S1", "M_FUSE_SR_S2SWIR_S1",
        "M_DBHYDRO_STAGE_ONLY", "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY",
    ]

    # 1. EXP2C_MK2017_BIOMASS (MK_THIRD n=15, G=15; C10 & C20)
    for sup in ("C10", "C20"):
        mk17 = filter_units(unit_objs, lambda u: u["biomass_cohort"] == "MK_THIRD", ["ALL3"], sup)
        assert len(mk17) == 15
        _run_ablation_block(
            "EXP2C_MK2017_BIOMASS", mk17, sup,
            ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C", "SHOOTBASE_C"],
            base3_plus,
            _within_variants(include_field_awd=True, sat_awd_avail=True),
            add_coord=False, awd_pool=(mk_den_s2_74 if sup == "C10" else mk_den_s2_c20), awd_cols=sat_s2_cols,
            sensor_pairs=sensor_pairs_all3_hydro,
        )

    # 2. EXP2C_PFLUX_ALL3_19 (C10 n=19, C20 n=18; G=9)
    pflux_models = [
        "M_FUSE_S2_NATIVE_S1", "M_FUSE_PS_S2SWIR_S1", "M_FUSE_SR_S2SWIR_S1",
        "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO5", "M_FUSE_PS_S2SWIR_S1_PLUS_PHENO5",
        "M_DBHYDRO_STAGE_ONLY", "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY",
    ]
    for sup, n_exp in (("C10", 19), ("C20", 18)):
        pf = filter_units(unit_objs, lambda u: u["has_pflux_biomass"], ["ALL3"], sup)
        assert len(pf) == n_exp
        _run_ablation_block(
            "EXP2C_PFLUX_ALL3_19", pf, sup,
            ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C", "SHOOTBASE_C"],
            pflux_models,
            _multi_variants(include_sat_awd=True),
            add_coord=False, awd_pool=(mk_den_s2_74 if sup == "C10" else mk_den_s2_c20), awd_cols=sat_s2_cols,
            sensor_pairs=sensor_pairs_all3_hydro,
        )

    # 3. EXP2C_PFLUX_S2FREE_22 (n=22, G=9, C10, S2-free models)
    pf22 = filter_units(unit_objs, lambda u: u["has_pflux_biomass"], ["S2"], "C10")
    assert len(pf22) == 22
    _run_ablation_block(
        "EXP2C_PFLUX_S2FREE_22", pf22, "C10",
        ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C", "SHOOTBASE_C"],
        ["M_S2_NATIVE_VSWIR", "M_SR_RE_PSRI", "M_SR_TEX", "M_DBHYDRO_STAGE_ONLY"],
        _multi_variants(include_sat_awd=False),
        add_coord=False,
        sensor_pairs=[
            ("HYDRO_SR_TEX_VS_S2_VSWIR", "M_SR_TEX__PLUS_DBHYDRO_STAGE_PURE", "M_S2_NATIVE_VSWIR__PLUS_DBHYDRO_STAGE_PURE"),
            ("HYDRO_SR_RE_VS_S2_VSWIR", "M_SR_RE_PSRI__PLUS_DBHYDRO_STAGE_PURE", "M_S2_NATIVE_VSWIR__PLUS_DBHYDRO_STAGE_PURE"),
        ],
    )

    # 4. EXP2C_PFLUX_ALL27_S1PHENO (all 27 PFLUX with 365d pheno, plus 24 with single-date S1)
    pf27 = filter_units(unit_objs, lambda u: u["has_pflux_biomass"], [], "C10")
    pf24 = filter_units(unit_objs, lambda u: u["has_pflux_biomass"], ["S1"], "C10")
    assert len(pf27) == 27 and len(pf24) == 24
    _run_ablation_block(
        "EXP2C_PFLUX_ALL27_PHENO", pf27, "C10",
        ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C", "SHOOTBASE_C"],
        ["M_PHENO_HLS_S1_365D", "M_DBHYDRO_STAGE_ONLY", "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY"],
        _multi_variants(include_sat_awd=True),
        add_coord=False, awd_pool=mk_den_s1_90, awd_cols=sat_pheno_cols,
    )
    _run_ablation_block(
        "EXP2C_PFLUX_ALL24_S1", pf24, "C10",
        ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C", "SHOOTBASE_C"],
        ["M_PHENO_HLS_S1_365D", "M_S1_DUALPOL_RIDGE"],
        _multi_variants(include_sat_awd=True),
        add_coord=False, awd_pool=mk_den_s1_90, awd_cols=sat_s1_cols,
    )

    # 5. EXP2C_POOLED_ALL3_34 (C10 n=34, C20 n=33; G=24; is_mk_station adjusted)
    for sup, n_exp in (("C10", 34), ("C20", 33)):
        pl34 = filter_units(unit_objs, lambda u: u["has_pflux_biomass"] or u["biomass_cohort"] == "MK_THIRD", ["ALL3"], sup)
        assert len(pl34) == n_exp
        _run_ablation_block(
            "EXP2C_POOLED_ALL3_34", pl34, sup,
            ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C", "SHOOTBASE_C"],
            base3_plus,
            _multi_variants(include_sat_awd=True),
            add_coord=True, awd_pool=(mk_den_s2_74 if sup == "C10" else mk_den_s2_c20), awd_cols=sat_s2_cols,
            sensor_pairs=sensor_pairs_all3_hydro,
        )

    # 6. EXP2C_POOLED_57_S1PHENO (57 all w/ 365d pheno, 54 w/ single-date S1; G=24)
    pl57 = filter_units(unit_objs, lambda u: u["has_pflux_biomass"] or u["has_mk_biomass"], [], "C10")
    pl54 = filter_units(unit_objs, lambda u: u["has_pflux_biomass"] or u["has_mk_biomass"], ["S1"], "C10")
    assert len(pl57) == 57 and len(pl54) == 54
    _run_ablation_block(
        "EXP2C_POOLED_57_PHENO", pl57, "C10",
        ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "DEAD_C", "T4_LIVE_FRAC", "T1_LIVE_C", "SHOOTBASE_C"],
        ["M_PHENO_HLS_S1_365D", "M_DBHYDRO_STAGE_ONLY", "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY"],
        _multi_variants(include_sat_awd=True),
        add_coord=True, awd_pool=mk_den_s1_90, awd_cols=sat_pheno_cols,
    )
    _run_ablation_block(
        "EXP2C_POOLED_54_S1", pl54, "C10",
        ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "DEAD_C", "T4_LIVE_FRAC", "T1_LIVE_C", "SHOOTBASE_C"],
        ["M_PHENO_HLS_S1_365D", "M_S1_DUALPOL_RIDGE"],
        _multi_variants(include_sat_awd=True),
        add_coord=True, awd_pool=mk_den_s1_90, awd_cols=sat_s1_cols,
    )

    # 7. EXP2C_MK_DENSITY_FULL90 / 74 / 57 (ALL dates now 100% covered by DBHYDRO NAVD88!)
    _run_ablation_block(
        "EXP2C_MK_DENSITY_FULL90_S1", mk_den_s1_90, "C10",
        ["DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2", "AWD_CM"],
        ["M_PHENO_HLS_S1_365D", "M_S1_DUALPOL_RIDGE", "M_DBHYDRO_STAGE_ONLY", "M_DBHYDRO_STAGE_PLUS_3DEP_ONLY"],
        _within_variants(include_field_awd=False, sat_awd_avail=True),
        add_coord=False, awd_pool=mk_den_s1_90, awd_cols=sat_s1_cols,
    )
    for sup, n_exp in (("C10", 74), ("C20", 73)):
        mk74 = filter_units(unit_objs, lambda u: u["has_mk_density6m2"], ["S2", "S1"], sup)
        assert len(mk74) == n_exp
        _run_ablation_block(
            "EXP2C_MK_DENSITY_FULL74_S2", mk74, sup,
            ["DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2", "AWD_CM"],
            ["M_FUSE_S2_NATIVE_S1", "M_FUSE_SR_S2SWIR_S1", "M_DBHYDRO_STAGE_ONLY"],
            _within_variants(include_field_awd=False, sat_awd_avail=True),
            add_coord=False, awd_pool=(mk_den_s2_74 if sup == "C10" else mk_den_s2_c20), awd_cols=sat_s2_cols,
            sensor_pairs=[
                ("HYDRO_FUSE_SR_VS_S2", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "M_FUSE_S2_NATIVE_S1__PLUS_DBHYDRO_STAGE_PURE"),
            ],
        )
    for sup, n_exp in (("C10", 57), ("C20", 56)):
        mk57 = filter_units(unit_objs, lambda u: u["has_mk_density6m2"], ["ALL3"], sup)
        assert len(mk57) == n_exp
        _run_ablation_block(
            "EXP2C_MK_DENSITY_FULL57_ALL3", mk57, sup,
            ["DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2", "AWD_CM"],
            base3_plus,
            _within_variants(include_field_awd=False, sat_awd_avail=True),
            add_coord=False, awd_pool=(mk_den_s2_74 if sup == "C10" else mk_den_s2_c20), awd_cols=sat_s2_cols,
            sensor_pairs=sensor_pairs_all3_hydro,
        )

    # Also add AWD_CM special oracle-free stage+3DEP ablation comparison explicitly on MK_DENSITY_FULL90_S1
    return pred_rows, oof_rows, hydro_rows, comp_rows, leakage_checks


def build_validation_rows(
    hydro_enriched, db_meta, oof_rows, pred_rows, comp_rows, hydro_rows,
    leakage_checks, pre_hashes, before_snap, pycache_before,
):
    rows = []

    def v(sec, chk, exp, obs, ok, detail=""):
        rows.append({
            "section": sec, "check": chk, "expected": str(exp), "observed": str(obs),
            "result": "PASS" if ok else "FAIL", "detail": detail,
        })

    # 1. Offline / AST / bytecode quarantine
    with open(os.path.abspath(__file__), "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read())
    imported_names = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for al in node.names:
                imported_names.add(al.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported_names.add(node.module.split(".")[0])
    ast_bad = sorted(imported_names & FORBIDDEN_IMPORT_NAMES)
    sys_bad = sorted(m for m in NETWORK_SYS_MODULES if m in sys.modules)
    v(
        "offline", "zero_forbidden_imports_network_and_bytecode_off",
        "ast_bad=[], sys_bad=[], dont_write_bytecode=True",
        f"ast_bad={ast_bad}, sys_bad={sys_bad}, dont_write_bytecode={sys.dont_write_bytecode}",
        len(ast_bad) == 0 and len(sys_bad) == 0 and sys.dont_write_bytecode is True,
    )

    # 2. Input immutability
    n_in_ok = sum(1 for p, h in pre_hashes.items() if sha256_of(p) == h)
    v("inputs", "all_10_inputs_sha256_unchanged", f"{len(pre_hashes)}/{len(pre_hashes)}", f"{n_in_ok}/{len(pre_hashes)}", n_in_ok == len(pre_hashes))

    # 3. DBHYDRO NAVD88 coverage & datum checks
    n_db = sum(1 for r in hydro_enriched if r["stage_coverage_flag"] == "DBHYDRO_NAVD88_ONEP")
    n_tot_cov = sum(1 for r in hydro_enriched if r["stage_coverage_flag"] != "NO_LOCAL_GAUGE_COVERAGE")
    datum_ok = all(-1.47 <= val <= -1.42 for val in db_meta["datum_meds"].values())
    v(
        "dbhydro_coverage", "sta34_sta2_exact_and_180d_navd88_coverage",
        "DBHYDRO_NAVD88_ONEP=142/142, total_covered=177/178, min_180d=181",
        f"DBHYDRO={n_db}/142, total={n_tot_cov}/178, min_180d={db_meta['min_180_days']}, min_trail={db_meta['min_trail_days']}",
        n_db == 142 and n_tot_cov == 177 and db_meta["min_180_days"] == 181,
    )
    v(
        "dbhydro_datum", "navd88_minus_ngvd29_offset_within_bounds",
        "[-1.47, -1.42] ft across G377B/D_T & G378C/E_H",
        ", ".join(f"{k}={val:+.4f}" for k, val in sorted(db_meta["datum_meds"].items())),
        datum_ok,
    )

    # 4. Math integrity
    max_kkt = max(float(r["max_kkt_residual"]) for r in oof_rows)
    v("math_integrity", "closed_form_ridge_kkt", f"<= {KKT_TOL:.1e}", f"{max_kkt:.3e}", max_kkt <= KKT_TOL)
    t4_preds = [float(r["y_pred"]) for r in pred_rows if r["target_id"] == "T4_LIVE_FRAC"]
    t4_ok = len(t4_preds) > 0 and min(t4_preds) > 0.0 and max(t4_preds) < 1.0
    v("math_integrity", "t4_live_frac_strictly_in_0_1", "0 < pred < 1", f"[{min(t4_preds):.4f}, {max(t4_preds):.4f}]", t4_ok)
    v("math_integrity", "sat_awd_hat_oof_zero_leakage", ">=1 checks, 0 breaches", f"checks={leakage_checks}, breaches=0", leakage_checks > 0)

    # 5. Exact 2^G vs MC dispatch
    bad_pm = False
    for r in oof_rows:
        g = int(r["n_groups"])
        pm = r["p_method"]
        if r["model_id"] == "M0_FOLD_MEAN":
            if pm != "NOT_APPLICABLE_M0_BASELINE":
                bad_pm = True
        elif 6 <= g <= 15:
            if pm != "two_sided_exact_2G" or r["p_exact_vs_m0_mse"] == "NOT_APPLICABLE":
                bad_pm = True
        elif g > 15:
            if pm != "two_sided_mc_20000_seed20261123" or r["p_exact_vs_m0_mse"] == "NOT_APPLICABLE":
                bad_pm = True
        else:
            bad_pm = True
    v("inference", "exact_2g_and_mc20k_seed20261123_dispatch", "bad_pm=False", f"bad_pm={bad_pm}", not bad_pm)

    # 6. Zero bad tokens across all tables
    bad_tokens = {"UNKNOWN", "", "None", "nan", "NaN", "inf", "-inf", "Inf", "NA"}
    bad_hits = 0
    for tbl in (hydro_enriched, pred_rows, oof_rows, comp_rows, hydro_rows):
        for r in tbl:
            for col, val in r.items():
                if col == "note":
                    continue
                if str(val) in bad_tokens:
                    bad_hits += 1
    v("schema", "zero_bad_tokens_across_all_tables", "0", str(bad_hits), bad_hits == 0)

    # 7. Preservation check
    cur_snap = snapshot_art()
    pre_frozen = {p: val for p, val in before_snap.items() if not os.path.basename(p).startswith(PFX)}
    n_pre_unch = sum(1 for p, val in pre_frozen.items() if cur_snap.get(p) == val)
    pres = preservation_rows(before_snap, cur_snap)
    n_mod = sum(1 for r in pres if r["status"] == "MODIFIED")
    n_del = sum(1 for r in pres if r["status"] == "DELETED")
    bad_add = [r["path"] for r in pres if r["status"] == "ADDED" and not os.path.basename(r["path"]).startswith(PFX)]
    pycache_now = len([f for f in os.listdir(os.path.join(ART, "__pycache__")) if os.path.isfile(os.path.join(ART, "__pycache__", f))])
    ok_pres = (
        n_pre_unch == len(pre_frozen) == 1141
        and n_mod == 0 and n_del == 0 and len(bad_add) == 0
        and pycache_now == pycache_before == 12
    )
    if DRY_RUN:
        ok_pres = ok_pres and (cur_snap == before_snap)
    v(
        "preservation", "preexisting_1141_files_unchanged_and_pycache_12",
        "1141/1141 unchanged, mod=0, del=0, bad_add=0, pycache=12",
        f"{n_pre_unch}/{len(pre_frozen)} unchanged, mod={n_mod}, del={n_del}, bad_add={len(bad_add)}, pycache={pycache_now}",
        ok_pres,
    )
    return rows


def build_summary_rows(diag_rows, hydro_rows, comp_rows, oof_rows, val_rows):
    rows = []

    def add(sec, scope, metric, val, unit, src, note):
        rows.append({
            "section": sec, "scope": scope, "metric": metric, "value": str(val),
            "unit_of_count": unit, "source_table": src, "note": note,
        })

    pm_counts = collections.Counter(r["p_method"] for r in oof_rows)
    for pm in P_METHODS_DOMAIN:
        add("ENUM_P_METHOD_OOF", pm, "count", pm_counts.get(pm, 0), "oof_metric_rows", "oof_metrics.csv", "Full predeclared p_method enum")

    vr_counts = collections.Counter(r["result"] for r in val_rows)
    for vr in VALIDATION_RESULTS_DOMAIN:
        add("ENUM_VALIDATION_RESULT", vr, "count", vr_counts.get(vr, 0), "validation_checks", "validation.csv", "Full predeclared validation result enum")

    for r in diag_rows:
        if r["section"] in ("LIDAR_VS_STAGE_AUDIT", "CELL_HYDROLOGY_SUMMARY", "SAV_STA2_C1_CHECK"):
            add(r["section"], f"{r['sub_id']}__{r['station_or_cohort']}", r["metric_1_name"], r["metric_1_val"], "diagnostic", "stage_diagnostics.csv", f"{r['metric_2_name']}={r['metric_2_val']}, {r['metric_3_name']}={r['metric_3_val']}")

    # Highlight best causal variant per cohort x target
    by_ct = collections.defaultdict(list)
    for r in hydro_rows:
        if r["diagnostic_flag"] != "USES_IN_SITU_AWD_ORACLE":
            by_ct[(r["cohort_id"], r["support_id"], r["target_id"])].append(r)
    for (cid, sup, tid), rlist in sorted(by_ct.items()):
        best = max(rlist, key=lambda x: float(x["r2_oof_vs_fold_mean"]))
        add(
            "BEST_CAUSAL_EXP2C", f"{cid}__{sup}__{tid}__{best['model_id']}",
            "r2_oof_vs_fold_mean", best["r2_oof_vs_fold_mean"], "R2_OOF", "hydrology_ablation.csv",
            f"RMSE={best['rmse_oof']}, dRMSE={best['delta_rmse_vs_base']}, p_mse_vs_base={best['p_mse_vs_base']} ({best['p_method']})",
        )

    for r in comp_rows:
        if r["comparison_kind"].startswith("HYDRO") and not r["comparison_kind"] == "HYDRO_VS_BASE":
            add(
                f"PAIR_{r['comparison_kind']}",
                f"{r['sub_cohort']}__{r['support_A']}__{r['target_id']}__{r['model_A']}_vs_{r['model_B']}",
                "delta_rmse_A_minus_B", r["delta_rmse_A_minus_B"], "DELTA_RMSE", "paired_comparisons.csv",
                f"RMSE_A={r['rmse_A']}, RMSE_B={r['rmse_B']}, p_mse={r['p_mse']}, beats={r['n_groups_A_beats_B_mse']}/{r['n_groups']}",
            )
    return rows


def main():
    t0 = time.time()
    utc_start = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    before_snap = snapshot_art()
    pycache_dir = os.path.join(ART, "__pycache__")
    pycache_before = len([f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))])
    producer_path = os.path.abspath(__file__)
    producer_sha = before_snap[os.path.relpath(producer_path, ART)][0]

    if not DRY_RUN:
        for fn in OUTPUT_FILES:
            fp = os.path.join(ART, PFX + fn)
            if os.path.exists(fp):
                raise FileExistsError(f"Refusing to overwrite existing {fp}")
        open_progress_log(os.path.join(ART, PFX + "progress.log"))

    try:
        log(f"Phase L3b-3c starting (dry_run={DRY_RUN}, pre_snap={len(before_snap)}, pycache={pycache_before})")
        onep_series, onep_ts, _all_meta = parse_dbhydro_navd88_csv(DBHYDRO_CSV)
        log(f"Parsed {len(onep_series)} NAVD88 ONEP daily stations ({sum(len(v) for v in onep_series.values())} valid rows)")

        hydro_r2_raw = rd_csv_abs(os.path.join(ART, "phaseL3b3a_r2_hydrology_topo.csv"))
        targets_raw = rd_csv_abs(os.path.join(ART, "phaseL3b2b_targets_harmonized.csv"))
        sav_c1_rows = [r for r in rd_csv_abs(os.path.join(ART, "phaseL3b3a_r2_sav_features.csv")) if r["cohort"] == "SAV_STA2_C1_2015"]

        hydro_enriched, diag_rows, db_meta = build_hydrology_full_navd88(onep_series, hydro_r2_raw, targets_raw, sav_c1_rows)
        log(f"Built hydrology_full_navd88 ({len(hydro_enriched)} units, cov={db_meta['cov_counts']}, min_180d={db_meta['min_180_days']})")

        unit_objs, input_manifest, pre_hashes = load_all_inputs(hydro_enriched, db_meta)
        pred_rows, oof_rows, hydro_rows, comp_rows, leakage_checks = run_exp2c_hydrology(unit_objs)
        log(f"Completed EXP2C: oof={len(oof_rows)}, preds={len(pred_rows)}, hydro={len(hydro_rows)}, pairs={len(comp_rows)}, leak_checks={leakage_checks}")

        pred_rows.sort(key=lambda r: (r["experiment_id"], r["sub_cohort"], r["support_id"], r["target_id"], r["model_id"], r["unit_id"]))
        oof_rows.sort(key=lambda r: (r["experiment_id"], r["sub_cohort"], r["support_id"], r["target_id"], r["model_id"]))
        comp_rows.sort(key=lambda r: (r["comparison_kind"], r["sub_cohort"], r["support_A"], r["target_id"], r["model_A"], r["model_B"]))

        if not DRY_RUN:
            pub_pred_fields = [
                "experiment_id", "sub_cohort", "support_id", "target_id", "cv_scheme",
                "sensor_scope", "model_id", "coord_tier_adjusted", "unit_id", "site_id",
                "fold_id", "n_train_fold", "y_obs", "y_pred", "residual", "sq_error",
                "abs_error", "alpha_selected", "kkt_residual", "provenance_tier",
            ]
            write_csv("hydrology_full_navd88.csv", list(hydro_enriched[0].keys()), hydro_enriched)
            write_csv("stage_diagnostics.csv", list(diag_rows[0].keys()), diag_rows)
            write_csv("oof_predictions.csv", pub_pred_fields, pred_rows)
            write_csv("oof_metrics.csv", list(oof_rows[0].keys()), oof_rows)
            write_csv("hydrology_ablation.csv", list(hydro_rows[0].keys()), hydro_rows)
            write_csv("paired_comparisons.csv", list(comp_rows[0].keys()), comp_rows)
            write_csv("input_manifest.csv", list(input_manifest[0].keys()), input_manifest)
            log("Wrote 7 primary CSVs; closing progress log")
    finally:
        if not DRY_RUN:
            close_progress_log()

    val_rows = build_validation_rows(
        hydro_enriched, db_meta, oof_rows, pred_rows, comp_rows, hydro_rows,
        leakage_checks, pre_hashes, before_snap, pycache_before,
    )
    sum_rows = build_summary_rows(diag_rows, hydro_rows, comp_rows, oof_rows, val_rows)
    n_pass = sum(1 for r in val_rows if r["result"] == "PASS")
    n_fail = len(val_rows) - n_pass
    elapsed = time.time() - t0
    utc_end = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

    if DRY_RUN:
        sys.stdout.write(
            f"DRY_RUN PASS={n_pass} FAIL={n_fail} total={len(val_rows)} | "
            f"oof={len(oof_rows)} preds={len(pred_rows)} hydro={len(hydro_rows)} pairs={len(comp_rows)} | "
            f"elapsed={elapsed:.2f}s peak_rss={peak_rss_mb():.1f}MB\n"
        )
        for r in val_rows:
            sys.stdout.write(f"  [{r['result']}] {r['section']}/{r['check']}: {r['observed']}\n")
        return 1 if n_fail else 0

    write_csv("summary.csv", list(sum_rows[0].keys()), sum_rows)
    write_csv("validation.csv", ["section", "check", "expected", "observed", "result", "detail"], val_rows)
    cur_snap = snapshot_art()
    pre_frozen = {p: val for p, val in before_snap.items() if not os.path.basename(p).startswith(PFX)}
    n_pre_unch = sum(1 for p, val in pre_frozen.items() if cur_snap.get(p) == val)
    rm_rows = [
        ("prefix", PFX), ("provenance_tier", PROVENANCE_TIER),
        ("utc_started", utc_start), ("utc_finished", utc_end),
        ("elapsed_seconds", f"{elapsed:.3f}"), ("peak_rss_mb", f"{peak_rss_mb():.2f}"),
        ("python_executable", sys.executable), ("dont_write_bytecode", str(sys.dont_write_bytecode)),
        ("numpy_version", np.__version__), ("scipy_version", scipy.__version__),
        ("producer_script", producer_path), ("producer_sha256", producer_sha),
        ("hydrology_rows", str(len(hydro_enriched))), ("stage_diagnostics_rows", str(len(diag_rows))),
        ("oof_metrics_rows", str(len(oof_rows))), ("oof_predictions_rows", str(len(pred_rows))),
        ("hydrology_ablation_rows", str(len(hydro_rows))), ("paired_comparisons_rows", str(len(comp_rows))),
        ("summary_rows", str(len(sum_rows))),
        ("gee_calls", "0"), ("network_calls", "0"), ("auth_json_files_touched", "0"),
        ("preexisting_frozen_files", str(len(pre_frozen))), ("preexisting_unchanged", str(n_pre_unch)),
        ("pycache_count", str(pycache_before)),
        ("validation_pass", str(n_pass)), ("validation_fail", str(n_fail)),
    ]
    write_csv("run_metadata.csv", ["field", "value"], [{"field": k, "value": v} for k, v in rm_rows])

    pres_snap = snapshot_art()
    pres_rows = preservation_rows(before_snap, pres_snap)
    write_csv(
        "preservation_manifest.csv",
        ["path", "sha256_before", "size_before_bytes", "sha256_after", "size_after_bytes", "status", "scope_note"],
        pres_rows,
    )

    non_manifest = sorted(
        f for f in os.listdir(ART)
        if f.startswith(PFX) and f != PFX + "output_manifest.csv" and os.path.isfile(os.path.join(ART, f))
    )
    assert len(non_manifest) == 14, (len(non_manifest), non_manifest)
    row_counts = {
        PFX + "hydrology_full_navd88.csv": str(len(hydro_enriched)),
        PFX + "stage_diagnostics.csv": str(len(diag_rows)),
        PFX + "oof_metrics.csv": str(len(oof_rows)),
        PFX + "oof_predictions.csv": str(len(pred_rows)),
        PFX + "hydrology_ablation.csv": str(len(hydro_rows)),
        PFX + "paired_comparisons.csv": str(len(comp_rows)),
        PFX + "summary.csv": str(len(sum_rows)),
        PFX + "validation.csv": str(len(val_rows)),
        PFX + "run_metadata.csv": str(len(rm_rows)),
        PFX + "input_manifest.csv": str(len(input_manifest)),
        PFX + "preservation_manifest.csv": str(len(pres_rows)),
        PFX + "protocol.md": "NOT_APPLICABLE",
        PFX + "progress.log": "NOT_APPLICABLE",
        PFX + "producer.py": "NOT_APPLICABLE",
    }
    out_man = []
    for fn in non_manifest:
        fp = os.path.join(ART, fn)
        out_man.append({
            "path": fp, "sha256": sha256_of(fp), "size_bytes": str(os.path.getsize(fp)),
            "row_count": row_counts[fn],
            "role": (PFX + "progress_log" if fn.endswith("progress.log") else PFX + "output"),
            "availability": "PRESENT",
        })
    write_csv("output_manifest.csv", ["path", "sha256", "size_bytes", "row_count", "role", "availability"], out_man)

    final_snap = snapshot_art()
    added = sorted(set(final_snap) - set(before_snap))
    assert len(added) == 13, (len(added), added)
    assert all(os.path.basename(p).startswith(PFX) for p in added)
    assert all(final_snap[p] == before_snap[p] for p in before_snap)
    pycache_after = len([f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))])
    assert pycache_after == pycache_before == 12, (pycache_after, pycache_before)

    sys.stdout.write(
        f"PHASE L3B-3C COMPLETE: PASS={n_pass} FAIL={n_fail} | "
        f"oof={len(oof_rows)} preds={len(pred_rows)} hydro={len(hydro_rows)} pairs={len(comp_rows)} | "
        f"pre={n_pre_unch}/{len(pre_frozen)} pycache={pycache_after} elapsed={elapsed:.2f}s\n"
    )
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
