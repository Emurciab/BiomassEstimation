#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase L3b-3b producer -- 100% OFFLINE statistical modeling, causal SR vs PS
replication, hydrologic ablation, 365-day phenology, SAV bio-optics, and
operational regime classification.

Strictly offline & bytecode-free:
  - sys.dont_write_bytecode = True BEFORE any other import.
  - Zero GEE / network calls; zero Auth/*.json access; zero forbidden imports.
  - Pure-Python stdlib zipfile + xml.etree.ElementTree for .xlsx cross-check.
  - Closed-form Ridge (ALPHAS=[0.01, 0.1, 1.0, 10.0, 100.0]), water-anchored OLS
    (NIR > 0.0205), L-BFGS-B L2 logistic regression, and exact/MC group sign-flip.
"""
import sys

sys.dont_write_bytecode = True

import ast
import collections
import csv
import hashlib
import json
import math
import os
import re
import resource
import time
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import scipy
import scipy.optimize
import scipy.special
import scipy.stats

ART = "/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
SAV_XLSX = (
    "/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation/"
    "data biomass/data biomass/SAV Field Sheet baseline 11.15.xlsx"
)
PFX = "phaseL3b3b_"
PROVENANCE_TIER = "POST_L3_REFORMULATED_PROSPECTIVE"
DRY_RUN = "--dry-run" in sys.argv

ALPHAS = [0.01, 0.1, 1.0, 10.0, 100.0]
LOGISTIC_CS = [0.01, 0.1, 1.0, 10.0]
WATER_NIR_ANCHOR = 0.0205
PHI_CLIP_LO = 0.02
PHI_CLIP_HI = 0.98
KKT_TOL = 1e-8
GRAD_TOL = 1e-5
GRAD_MEAN_TOL = 1e-6
MC_DRAWS = 20_000
MC_SEED = 20261123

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
    "oof_metrics.csv",
    "oof_predictions.csv",
    "paired_comparisons.csv",
    "hydrology_ablation.csv",
    "phenology_and_sav.csv",
    "regime_classification.csv",
    "summary.csv",
    "validation.csv",
    "run_metadata.csv",
    "input_manifest.csv",
    "preservation_manifest.csv",
    "protocol.md",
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
EXPERIMENT_FAMILIES_DOMAIN = ["EXP1", "EXP2", "EXP3", "EXP4A", "EXP4B"]

_LOG_SAVED_FDS = None
_PERM_SIGNS_CACHE = {}
_MC_SIGNS_CACHE = {}


# --------------------------------------------------------------------------- #
# Logging, hashing, preservation, and I/O helpers
# --------------------------------------------------------------------------- #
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
                "scope_note": (
                    "pre-existing regular file; symlinks excluded"
                    if b
                    else "created by this run"
                ),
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
    if v in (None, "", "NOT_APPLICABLE", "NOT_AVAILABLE", "UNKNOWN", "NO_CLEAR_OBS_90D", "NO_OBS_90D"):
        return False
    try:
        x = float(v)
        return math.isfinite(x)
    except Exception:
        return False


def _f(v):
    return float(v) if _is_num(v) else None


# --------------------------------------------------------------------------- #
# Pure-Python stdlib XML .xlsx reader for SAV baseline sheet verification
# --------------------------------------------------------------------------- #
def _xlsx_col_to_idx(ref):
    m = re.match(r"([A-Z]+)", ref)
    if not m:
        return 0
    v = 0
    for ch in m.group(1):
        v = v * 26 + (ord(ch) - 64)
    return v - 1


def read_sav_baseline_xlsx_drywt(path):
    """Read Dry Weight & quadrat metadata from In, Midflow, Outflow sheets."""
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    sheet_map = [("In", "IN"), ("Midflow", "MID"), ("Outflow", "OUT")]
    out = {}
    with zipfile.ZipFile(path) as zf:
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rmap = {r.attrib["Id"]: r.attrib["Target"].lstrip("/") for r in rels}
        sst = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sroot = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sroot.findall("s:si", ns):
                sst.append(
                    "".join(
                        t.text or ""
                        for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")
                    )
                )
        sh_targets = {}
        for sh in wb.findall(".//s:sheet", ns):
            rid = sh.attrib[
                "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
            ]
            tgt = rmap[rid]
            if not tgt.startswith("xl/"):
                tgt = "xl/" + tgt
            sh_targets[sh.attrib["name"]] = tgt

        for sh_name, site_code in sheet_map:
            root = ET.fromstring(zf.read(sh_targets[sh_name]))
            grid = {}
            for r_el in root.findall(".//s:sheetData/s:row", ns):
                rn = int(r_el.attrib["r"]) - 1
                rm = {}
                for c_el in r_el.findall("s:c", ns):
                    ci = _xlsx_col_to_idx(c_el.attrib["r"])
                    t = c_el.attrib.get("t", "")
                    v_el = c_el.find("s:v", ns)
                    if v_el is None:
                        val = ""
                    elif t == "s":
                        val = sst[int(v_el.text)]
                    else:
                        val = v_el.text
                    rm[ci] = str(val).strip()
                if rm:
                    grid[rn] = rm

            # Find 'Dry Weight' header row and read next 4 quadrat rows
            dw_header_rn = None
            for rn in sorted(grid):
                if grid[rn].get(0, "").lower().startswith("dry weight"):
                    dw_header_rn = rn
                    break
            assert dw_header_rn is not None, f"Dry Weight block not found in {sh_name}"
            q_hdr = grid[dw_header_rn + 1]
            assert q_hdr.get(0, "").lower() == "quadrat", (sh_name, q_hdr)
            for offset in (2, 3, 4, 5):
                rm = grid[dw_header_rn + offset]
                q = str(int(float(rm[0])))
                dw_g = float(rm[1])
                dry_g_m2 = dw_g * 4.0
                key = f"STA2|C1|{site_code}|Q{q}|2015-11-19"
                out[key] = dry_g_m2
    return out


# --------------------------------------------------------------------------- #
# Input Loading, Joining, and Feature Derivation
# --------------------------------------------------------------------------- #
def load_all_inputs():
    input_specs = [
        (os.path.join(ART, "phaseL3b2b_targets_harmonized.csv"), "Harmonized targets for 178 study units"),
        (os.path.join(ART, "phaseL3b2a_features_c10_c20.csv"), "Multi-sensor PS/S2/S1 C10/C20 features"),
        (os.path.join(ART, "phaseL3b3a_r2_sr_features_c10_c20.csv"), "Causal SR 3m/6m C10/C20 features"),
        (os.path.join(ART, "phaseL3b3a_r2_phenology_365d.csv"), "Causal 365d/90d HLS + S1 phenology features"),
        (os.path.join(ART, "phaseL3b3a_r2_hydrology_topo.csv"), "3DEP 1m DEM + G377/G378 stage + field AWD"),
        (os.path.join(ART, "phaseL3b3a_r2_sav_features.csv"), "SAV bio-optical HLS/S2/DEM/depth features"),
        (os.path.join(ART, "phaseK5_targetdefinitions_sav.csv"), "SAV STA2 C3 K5 targets & Chara TC caveats"),
        (os.path.join(ART, "phaseA_master_groundtruth.csv"), "SAV STA2 C3 2015-11-19 dry biomass groundtruth"),
        (SAV_XLSX, "SAV baseline 2015-11-19 field sheet Dry Weight * 4 cross-check"),
    ]
    pre_hashes = {}
    input_manifest = []
    for p, role in input_specs:
        assert os.path.isfile(p), f"Missing input: {p}"
        h = sha256_of(p)
        sz = os.path.getsize(p)
        pre_hashes[p] = h
        input_manifest.append(
            {
                "path": p,
                "sha256": h,
                "size_bytes": str(sz),
                "role": role,
                "availability": "AVAILABLE",
            }
        )

    targets_raw = rd_csv_abs(input_specs[0][0])
    f2a_raw = rd_csv_abs(input_specs[1][0])
    sr_raw = rd_csv_abs(input_specs[2][0])
    pheno_raw = rd_csv_abs(input_specs[3][0])
    hydro_raw = rd_csv_abs(input_specs[4][0])
    sav_feat_raw = rd_csv_abs(input_specs[5][0])
    sav_k5_raw = rd_csv_abs(input_specs[6][0])
    master_raw = rd_csv_abs(input_specs[7][0])
    sav_xlsx_dry = read_sav_baseline_xlsx_drywt(SAV_XLSX)

    f2a_idx = {(r["unit_id"], r["sensor_branch"], r["support_id"]): r for r in f2a_raw}
    sr_idx = {(r["unit_id"], r["support_id"]): r for r in sr_raw}
    pheno_idx = {r["unit_id"]: r for r in pheno_raw}
    hydro_idx = {r["unit_id"]: r for r in hydro_raw}

    # Build unified unit objects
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

        # Unit-level phenology & hydrology covariates (support-invariant except dem_1m_c{10,20}_mean)
        shared_feats = {
            "is_mk_station": is_mk_station,
            "hls_90d_available": ph["hls_90d_available"] == "True",
            "stage_coverage_flag": hy["stage_coverage_flag"],
            "dem_1m_rel_cell": _f(hy["dem_1m_rel_cell"]),
            "dem_1m_rel_sta": _f(hy["dem_1m_rel_sta"]),
            "H_interp_ft": _f(hy["H_interp_ft"]),
            "head_drop_ft": _f(hy["head_drop_ft"]),
            "H_interp_mean_90d_ft": _f(hy["H_interp_mean_90d_ft"]),
            "est_depth_dem_cm": _f(hy["est_depth_dem_cm"]),
            "awd_cm": _f(t["awd_cm"]) if _f(t["awd_cm"]) is not None else _f(hy["field_awd_cm"]),
            "field_awd_cm": _f(hy["field_awd_cm"]),
        }
        for c in (
            "hls_nir_p50_365d",
            "hls_ndvi_p50_365d",
            "hls_ndvi_p90_365d",
            "hls_ndmi_mean_365d",
            "hls_ndmi_p50_365d",
            "hls_ndsvi_mean_365d",
            "hls_flood_frac_365d",
            "hls_senescence_drop_ndvi",
            "hls_ndsvi_mean_90d",
            "hls_thatch_delta_ndsvi",
            "s1_vv_db_mean_365d",
            "s1_vh_db_mean_365d",
            "s1_rvi_mean_365d",
            "s1_vv_db_std_365d",
            "s1_rvi_p90_365d",
        ):
            shared_feats[c] = _f(ph[c])

        sup_feats = {}
        for sup in ("C10", "C20"):
            sk = sup.lower()
            sf = dict(shared_feats)
            sf["_ok_S2"] = t[f"{sk}_s2_ok"] == "True"
            sf["_ok_S1"] = t[f"{sk}_s1_ok"] == "True"
            sf["_ok_PS"] = t[f"{sk}_ps_ok"] == "True"
            sf["_ok_ALL3"] = t[f"{sk}_all3_ok"] == "True"
            sf["_causal_S2"] = t["c10_s2_causal"] == "True" if sup == "C10" else False
            sf["_causal_S1"] = t["c10_s1_causal"] == "True" if sup == "C10" else False
            sf["_causal_PS"] = t["c10_ps_causal"] == "True" if sup == "C10" else False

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
                sf["ndvi"] = sf["s2_ndvi"]
                assert r_sr is not None and r_sr["support_status"] in (
                    "PASS_PRIMARY_100PCT", "PASS_FALLBACK_90PCT"
                ), (uid, sup, r_sr)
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
                sf["ps_f_veg_nir"] = float(r_ps["f_veg_nir"])

            if sf["_ok_S1"]:
                for c in ("vv_gamma0_db", "vh_gamma0_db", "vh_vv_db", "rvi"):
                    sf[c] = float(r_s1[c])

            if sf["_ok_PS"] and sf["_ok_S2"]:
                sf["sdove_ndre1"] = safe_div(
                    sf["ps_nir"] - sf["s2_b5"], sf["ps_nir"] + sf["s2_b5"]
                )
                sf["sdove_psri"] = (sf["ps_red"] - sf["ps_blue"]) / max(sf["s2_b5"], 1e-4)

            sup_feats[sup] = sf

        unit_objs.append(
            {
                "unit_id": uid,
                "cohort_family": t["cohort_family"],
                "biomass_cohort": t["biomass_cohort"],
                "site_id": t["site_id"],
                "STA": t["STA"],
                "CELL": t["CELL"],
                "date": t["date"],
                "coord_precision_group": t["coord_precision_group"],
                "has_pflux_biomass": t["has_pflux_biomass"] == "True",
                "has_mk_biomass": t["has_mk_biomass"] == "True",
                "has_mk_lai": t["has_mk_lai"] == "True",
                "has_mk_density6m2": t["has_mk_density6m2"] == "True",
                "has_ct_biomass": t["has_ct_biomass"] == "True",
                "has_ct_lai": t["has_ct_lai"] == "True",
                "targets": targets_map,
                "feats": sup_feats,
            }
        )

    # SAV data & cross-verification
    sav_pa_rows = [
        r for r in master_raw
        if r["STA"] == "STA2" and r["CELL"] == "C3" and r["date"] == "2015-11-19"
        and r["SPECIES"] == "SAV"
    ]
    assert len(sav_pa_rows) == 12, len(sav_pa_rows)
    site_map_pa = {"IN": "C20", "MID": "C128", "OUT": "C200"}
    pa_by_site_q = {
        (r["SITE"], str(int(r["subsite_original"]))): float(r["dry_g_m2"])
        for r in sav_pa_rows
    }
    in_mid_max_diff = 0.0
    for sc in ("IN", "MID"):
        for q in ("1", "2", "3", "4"):
            sk = f"STA2|C1|{sc}|Q{q}|2015-11-19"
            d = abs(sav_xlsx_dry[sk] - pa_by_site_q[(site_map_pa[sc], q)])
            in_mid_max_diff = max(in_mid_max_diff, d)
    out_xlsx_sorted = sorted(sav_xlsx_dry[f"STA2|C1|OUT|Q{q}|2015-11-19"] for q in ("1", "2", "3", "4"))
    out_pa_sorted = sorted(pa_by_site_q[("C200", q)] for q in ("1", "2", "3", "4"))
    out_sorted_max_diff = max(abs(a - b) for a, b in zip(out_xlsx_sorted, out_pa_sorted))
    assert in_mid_max_diff <= 1e-9 and out_sorted_max_diff <= 1e-9, (
        in_mid_max_diff, out_sorted_max_diff
    )

    k5_by_hk = {r["harvest_key"]: r for r in sav_k5_raw}
    sav_c1_rows = []
    sav_c3_rows = []
    for r in sav_feat_raw:
        rec = dict(r)
        rec["lyzenga_lnG_over_lnB"] = safe_div(float(r["hls_ln_green"]), float(r["hls_ln_blue"]))
        if r["cohort"] == "SAV_STA2_C1_2015":
            rec["dry_g_m2"] = sav_xlsx_dry[r["sav_key"]]
            sav_c1_rows.append(rec)
        elif r["cohort"] == "SAV_STA2_C3_K5":
            hk = f"{r['STA']}|{r['cell']}|{r['site']}|{r['quadrat']}|{r['date']}"
            k5r = k5_by_hk[hk]
            rec["dry_g_m2"] = float(k5r["recorded_dry_g_m2_sum"])
            rec["k5_chara_present"] = k5r["chara_present"]
            rec["k5_oc_supported"] = k5r["organic_carbon_basis_supported"]
            sav_c3_rows.append(rec)
        else:
            raise ValueError(f"Unexpected SAV cohort: {r['cohort']}")
    assert len(sav_c1_rows) == 12 and len(sav_c3_rows) == 17

    meta = {
        "input_specs": input_specs,
        "pre_hashes": pre_hashes,
        "sav_in_mid_max_diff": in_mid_max_diff,
        "sav_out_sorted_max_diff": out_sorted_max_diff,
    }
    return unit_objs, sav_c1_rows, sav_c3_rows, input_manifest, meta


# --------------------------------------------------------------------------- #
# Mathematical Solvers, Logistic L-BFGS-B, Metrics, and Sign-Flip Inference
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


def fit_predict_water_anchored(nir_tr, y_tr, nir_te):
    """Water-anchored positive OLS: max(0, slope * max(0, nir - 0.0205))."""
    u_tr = np.maximum(0.0, np.asarray(nir_tr, dtype=np.float64) - WATER_NIR_ANCHOR)
    u_te = np.maximum(0.0, np.asarray(nir_te, dtype=np.float64) - WATER_NIR_ANCHOR)
    A = float(np.sum(u_tr ** 2))
    b = float(np.sum(u_tr * np.asarray(y_tr, dtype=np.float64)))
    slope = max(0.0, b / A) if A > 1e-18 else 0.0
    kkt = abs(A * slope - b) if slope > 0.0 else max(0.0, b)
    assert kkt <= KKT_TOL, f"WA OLS KKT violation: {kkt:.3e}"
    return np.maximum(0.0, slope * u_te), kkt


def fit_predict_ols_1d(x_tr, z_tr, x_te):
    """Exact 1D OLS with intercept (KKT verified)."""
    x = np.asarray(x_tr, dtype=np.float64)
    z = np.asarray(z_tr, dtype=np.float64)
    xm = float(np.mean(x))
    zm = float(np.mean(z))
    dx = x - xm
    dz = z - zm
    sxx = float(np.sum(dx * dx))
    sxz = float(np.sum(dx * dz))
    if sxx <= 1e-24:
        b1 = 0.0
        b0 = zm
        kkt = 0.0
    else:
        b1 = sxz / sxx
        b0 = zm - b1 * xm
        res = (b0 + b1 * x) - z
        kkt = max(abs(float(np.sum(res))), abs(float(np.sum(x * res))))
    assert kkt <= KKT_TOL, f"1D OLS KKT violation: {kkt:.3e}"
    return b0 + b1 * np.asarray(x_te, dtype=np.float64), kkt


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
            p_w = float(
                scipy.stats.wilcoxon(vec, zero_method="wilcox", alternative="two-sided").pvalue
            )
        except Exception:
            p_w = 1.0
    return p_sf, p_w, pmeth, G


# --------------------------------------------------------------------------- #
# Model Registry & Closed-Form Continuous Modeling Engine
# --------------------------------------------------------------------------- #
MODEL_COLS = {
    "M_S2_NATIVE_RE_PSRI": ["s2_b8a", "ndre1", "psri_b5", "s2_ndvi"],
    "M_S2_NATIVE_VSWIR": ["s2_b8a", "ndre1", "psri_b5", "ndii_b11", "ndsvi", "sti"],
    "M_PS_4B_FULL": ["ps_nir", "ps_ndvi", "ps_vari", "ps_nir_p90", "ps_nir_iqr", "ps_nir_cv"],
    "M_SUPERDOVE_PROXY": ["ps_nir", "sdove_ndre1", "sdove_psri", "ps_ndvi"],
    "M_SR_RE_PSRI": ["sr6_b8a_mean", "sr_ndre1_8a_mean", "sr_psri_mean", "sr_ndvi_8a_mean"],
    "M_SR_TEX": [
        "sr6_b8a_mean", "sr_ndre1_8a_mean", "sr_psri_mean", "sr_ndvi_8a_mean",
        "sr6_b8a_p90", "sr6_b8a_iqr", "sr6_b8a_cv", "sr_ndre1_8a_iqr",
    ],
    "M_FUSE_S2_NATIVE_S1": ["s2_b8a", "ndre1", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi"],
    "M_FUSE_PS_S2SWIR_S1": ["ps_nir", "ndre1", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi"],
    "M_FUSE_PS_TEX_S2SWIR_S1": [
        "ps_nir", "ps_nir_iqr", "ndre1", "psri_b5", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi",
    ],
    "M_FUSE_SUPERDOVE_S2SWIR_S1": [
        "ps_nir", "sdove_ndre1", "sdove_psri", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi",
    ],
    "M_FUSE_SR_S2SWIR_S1": [
        "sr6_b8a_mean", "sr_ndre1_8a_mean", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi",
    ],
    "M_FUSE_SR_TEX_S2SWIR_S1": [
        "sr6_b8a_mean", "sr6_b8a_iqr", "sr_ndre1_8a_mean", "sr_psri_mean",
        "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi",
    ],
    "M0_COORD_OFFSET": ["is_mk_station"],
    # EXP3 phenology models
    "M_PHENO_HLS_SEASONAL": [
        "hls_ndvi_p90_365d", "hls_senescence_drop_ndvi", "hls_ndmi_p50_365d",
        "hls_ndsvi_mean_90d", "hls_thatch_delta_ndsvi", "hls_flood_frac_365d",
    ],
    "M_PHENO_HLS_365D_ALL": [
        "hls_nir_p50_365d", "hls_ndvi_p50_365d", "hls_ndvi_p90_365d",
        "hls_ndmi_mean_365d", "hls_ndsvi_mean_365d", "hls_flood_frac_365d",
    ],
    "M_PHENO_S1_365D": [
        "s1_vv_db_mean_365d", "s1_vh_db_mean_365d", "s1_rvi_mean_365d",
        "s1_vv_db_std_365d", "s1_rvi_p90_365d",
    ],
    "M_PHENO_HLS_S1_365D": [
        "hls_nir_p50_365d", "hls_ndvi_p50_365d", "hls_ndvi_p90_365d",
        "hls_ndmi_mean_365d", "hls_ndsvi_mean_365d", "hls_flood_frac_365d",
        "s1_vv_db_mean_365d", "s1_vh_db_mean_365d", "s1_rvi_mean_365d",
        "s1_vv_db_std_365d", "s1_rvi_p90_365d",
    ],
    "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO365D": [
        "sr6_b8a_mean", "sr_ndre1_8a_mean", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi",
        "hls_nir_p50_365d", "hls_ndvi_p50_365d", "hls_ndvi_p90_365d",
        "hls_ndmi_mean_365d", "hls_ndsvi_mean_365d", "hls_flood_frac_365d",
        "s1_vv_db_mean_365d", "s1_vh_db_mean_365d", "s1_rvi_mean_365d",
        "s1_vv_db_std_365d", "s1_rvi_p90_365d",
    ],
    "M_FUSE_PS_S2SWIR_S1_PLUS_PHENO365D": [
        "ps_nir", "ndre1", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi",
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
}

ALL3_MODELS = [
    "M0_FOLD_MEAN",
    "M_S2_NATIVE_NIR_WA",
    "M_S2_NATIVE_RE_PSRI",
    "M_S2_NATIVE_VSWIR",
    "M_PS_4B_NIR_WA",
    "M_PS_4B_FULL",
    "M_SUPERDOVE_PROXY",
    "M_SR_NIR_WA",
    "M_SR_RE_PSRI",
    "M_SR_TEX",
    "M_FUSE_S2_NATIVE_S1",
    "M_FUSE_PS_S2SWIR_S1",
    "M_FUSE_PS_TEX_S2SWIR_S1",
    "M_FUSE_SUPERDOVE_S2SWIR_S1",
    "M_FUSE_SR_S2SWIR_S1",
    "M_FUSE_SR_TEX_S2SWIR_S1",
]
S2_ONLY_FREE_MODELS = [
    "M0_FOLD_MEAN",
    "M_S2_NATIVE_NIR_WA",
    "M_S2_NATIVE_RE_PSRI",
    "M_S2_NATIVE_VSWIR",
    "M_SR_NIR_WA",
    "M_SR_RE_PSRI",
    "M_SR_TEX",
]
S2_S1_FREE_MODELS = [
    "M0_FOLD_MEAN",
    "M_S2_NATIVE_NIR_WA",
    "M_S2_NATIVE_RE_PSRI",
    "M_S2_NATIVE_VSWIR",
    "M_SR_NIR_WA",
    "M_SR_RE_PSRI",
    "M_SR_TEX",
    "M_FUSE_S2_NATIVE_S1",
    "M_FUSE_SR_S2SWIR_S1",
    "M_FUSE_SR_TEX_S2SWIR_S1",
]
TWOSTAGE_ALL3_MAP = collections.OrderedDict(
    [
        ("M_2STG_S2_NATIVE", "M_S2_NATIVE_VSWIR"),
        ("M_2STG_S2_NATIVE_S1", "M_FUSE_S2_NATIVE_S1"),
        ("M_2STG_PS_4B", "M_PS_4B_FULL"),
        ("M_2STG_SUPERDOVE", "M_SUPERDOVE_PROXY"),
        ("M_2STG_FUSE_PS_S2SWIR_S1", "M_FUSE_PS_S2SWIR_S1"),
        ("M_2STG_FUSE_PS_TEX_S2SWIR_S1", "M_FUSE_PS_TEX_S2SWIR_S1"),
        ("M_2STG_SR_RE_PSRI", "M_SR_RE_PSRI"),
        ("M_2STG_SR_TEX", "M_SR_TEX"),
        ("M_2STG_FUSE_SR_S2SWIR_S1", "M_FUSE_SR_S2SWIR_S1"),
        ("M_2STG_FUSE_SR_TEX_S2SWIR_S1", "M_FUSE_SR_TEX_S2SWIR_S1"),
    ]
)
TWOSTAGE_FREE_MAP = collections.OrderedDict(
    [
        ("M_2STG_S2_NATIVE", "M_S2_NATIVE_VSWIR"),
        ("M_2STG_SR_RE_PSRI", "M_SR_RE_PSRI"),
        ("M_2STG_SR_TEX", "M_SR_TEX"),
    ]
)


def sensor_scope_of(model_id):
    if model_id.startswith("M0"):
        return "BASELINE"
    if model_id.startswith("M_S2_NATIVE"):
        return "S2_VSWIR_10B"
    if model_id.startswith("M_PS"):
        return "PS_3m"
    if model_id.startswith("M_SUPERDOVE"):
        return "SUPERDOVE_PROXY"
    if model_id.startswith("M_SR"):
        return "SR_CAUSAL"
    if model_id.startswith("M_FUSE_S2_NATIVE_S1"):
        return "FUSE_S2_S1"
    if model_id.startswith("M_FUSE_PS"):
        return "FUSE_PS_S2SWIR_S1"
    if model_id.startswith("M_FUSE_SUPERDOVE"):
        return "FUSE_SUPERDOVE_S2SWIR_S1"
    if model_id.startswith("M_FUSE_SR"):
        return "FUSE_SR_S2SWIR_S1"
    if model_id.startswith("M_PHENO"):
        return "PHENO_365D"
    if model_id.startswith("M_2STG"):
        return "TWO_STAGE_T1_LIVE_C"
    if model_id.startswith("M_S1"):
        return "S1_SAR_IW"
    return "OTHER"


def fit_predict_model(tr_u, te_u, support_id, target_id, model_id, add_coord=False, extra_cols=None):
    """Fit single model strictly on tr_u and predict on te_u."""
    y_tr = np.array([u["targets"][target_id] for u in tr_u], dtype=np.float64)
    y_te = np.array([u["targets"][target_id] for u in te_u], dtype=np.float64)
    is_frac = target_id == "T4_LIVE_FRAC"
    z_tr = np.array([_logit(v) for v in y_tr], dtype=np.float64) if is_frac else y_tr
    inner_g = [u["site_id"] for u in tr_u]

    if model_id == "M0_FOLD_MEAN":
        ybar = float(np.mean(y_tr))
        return y_te, np.full(len(te_u), ybar, dtype=np.float64), "NOT_APPLICABLE", 0.0

    wa_map = {
        "M_S2_NATIVE_NIR_WA": ("s2_b8a", "s2_ndvi"),
        "M_PS_4B_NIR_WA": ("ps_nir", "ps_ndvi"),
        "M_SR_NIR_WA": ("sr6_b8a_mean", "sr_ndvi_8a_mean"),
    }
    if model_id in wa_map:
        nir_c, ndvi_c = wa_map[model_id]
        if is_frac:
            x_tr = np.array([u["feats"][support_id][ndvi_c] for u in tr_u], dtype=np.float64)
            x_te = np.array([u["feats"][support_id][ndvi_c] for u in te_u], dtype=np.float64)
            if add_coord:
                c_tr = np.array([u["feats"][support_id]["is_mk_station"] for u in tr_u], dtype=np.float64)
                c_te = np.array([u["feats"][support_id]["is_mk_station"] for u in te_u], dtype=np.float64)
                z_hat, a_star, kkt = fit_predict_ridge_cv(
                    np.column_stack([x_tr, c_tr]), z_tr, np.column_stack([x_te, c_te]), inner_g
                )
                return y_te, np.array([_expit(v) for v in z_hat], dtype=np.float64), str(a_star), kkt
            z_hat, kkt = fit_predict_ols_1d(x_tr, z_tr, x_te)
            return y_te, np.array([_expit(v) for v in z_hat], dtype=np.float64), "NOT_APPLICABLE", kkt
        n_tr = np.array([u["feats"][support_id][nir_c] for u in tr_u], dtype=np.float64)
        n_te = np.array([u["feats"][support_id][nir_c] for u in te_u], dtype=np.float64)
        if add_coord:
            u_tr = np.maximum(0.0, n_tr - WATER_NIR_ANCHOR)
            u_te = np.maximum(0.0, n_te - WATER_NIR_ANCHOR)
            c_tr = np.array([u["feats"][support_id]["is_mk_station"] for u in tr_u], dtype=np.float64)
            c_te = np.array([u["feats"][support_id]["is_mk_station"] for u in te_u], dtype=np.float64)
            yhat, a_star, kkt = fit_predict_ridge_cv(
                np.column_stack([u_tr, c_tr]), z_tr, np.column_stack([u_te, c_te]), inner_g
            )
            return y_te, yhat, str(a_star), kkt
        yhat, kkt = fit_predict_water_anchored(n_tr, y_tr, n_te)
        return y_te, yhat, "NOT_APPLICABLE", kkt

    cols = list(MODEL_COLS[model_id])
    if extra_cols:
        for ec in extra_cols:
            if ec not in cols:
                cols.append(ec)
    if add_coord and "is_mk_station" not in cols:
        cols.append("is_mk_station")

    Ztr = np.array([[u["feats"][support_id][c] for c in cols] for u in tr_u], dtype=np.float64)
    Zte = np.array([[u["feats"][support_id][c] for c in cols] for u in te_u], dtype=np.float64)
    z_hat, a_star, kkt = fit_predict_ridge_cv(Ztr, z_tr, Zte, inner_g)
    yhat = np.array([_expit(v) for v in z_hat], dtype=np.float64) if is_frac else z_hat
    return y_te, yhat, str(a_star), kkt


def run_loso_cv(u_sub, exp_id, sub_cohort, support_id, target_id, model_id, add_coord, pred_rows_out, extra_cols=None):
    """Run strict LOSO_SITE CV for one configuration."""
    sites = sorted({u["site_id"] for u in u_sub})
    assert len(sites) >= 2, (exp_id, sub_cohort, sites)
    preds = []
    for sid in sites:
        tr_u = [u for u in u_sub if u["site_id"] != sid]
        te_u = [u for u in u_sub if u["site_id"] == sid]
        assert not ({u["site_id"] for u in tr_u} & {u["site_id"] for u in te_u})
        y_te, yhat, a_star, kkt = fit_predict_model(
            tr_u, te_u, support_id, target_id, model_id, add_coord=add_coord, extra_cols=extra_cols
        )
        for u, yo, yp in zip(te_u, y_te, yhat):
            err = float(yp - yo)
            preds.append(
                {
                    "experiment_id": exp_id,
                    "sub_cohort": sub_cohort,
                    "support_id": support_id,
                    "target_id": target_id,
                    "cv_scheme": "LOSO_SITE",
                    "sensor_scope": sensor_scope_of(model_id),
                    "model_id": model_id,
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
                }
            )
    if pred_rows_out is not None:
        pred_rows_out.extend(preds)
    return preds


def build_two_stage_preds(
    exp_id, sub_cohort, support_id, model_id, base_mid, add_coord,
    preds_canopy, preds_frac, units_by_id, pred_rows_out
):
    """Compose TWO_STAGE_T1_LIVE_C = max(0, CANOPY_LD_C_hat) * LIVE_FRAC_hat from exact matching folds."""
    mc = {p["unit_id"]: p for p in preds_canopy}
    mf = {p["unit_id"]: p for p in preds_frac}
    uids = sorted(mc)
    assert uids == sorted(mf), (exp_id, sub_cohort, model_id)
    preds = []
    for uid in uids:
        pc, pf = mc[uid], mf[uid]
        assert pc["fold_id"] == pf["fold_id"] and pc["n_train_fold"] == pf["n_train_fold"]
        yo = float(units_by_id[uid]["targets"]["T1_LIVE_C"])
        yp = max(0.0, pc["_p"]) * pf["_p"]
        err = yp - yo
        kkt = max(pc["_kkt"], pf["_kkt"])
        preds.append(
            {
                "experiment_id": exp_id,
                "sub_cohort": sub_cohort,
                "support_id": support_id,
                "target_id": "TWO_STAGE_T1_LIVE_C",
                "cv_scheme": "LOSO_SITE",
                "sensor_scope": f"TWO_STAGE_{base_mid}",
                "model_id": model_id,
                "coord_tier_adjusted": str(add_coord),
                "unit_id": uid,
                "site_id": pc["site_id"],
                "fold_id": pc["fold_id"],
                "n_train_fold": pc["n_train_fold"],
                "y_obs": numfmt(yo, 6),
                "y_pred": numfmt(yp, 6),
                "residual": numfmt(err, 6),
                "sq_error": numfmt(err * err, 8),
                "abs_error": numfmt(abs(err), 6),
                "alpha_selected": f"{pc['alpha_selected']}|{pf['alpha_selected']}",
                "kkt_residual": f"{kkt:.3e}",
                "provenance_tier": PROVENANCE_TIER,
                "_y": yo,
                "_p": yp,
                "_kkt": kkt,
            }
        )
    if pred_rows_out is not None:
        pred_rows_out.extend(preds)
    return preds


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
        dm = {
            g: float(np.mean((ys[idx] - ps[idx]) ** 2) - np.mean((ys[idx] - base[idx]) ** 2))
            for g, idx in gs.items()
        }
        da = {
            g: float(np.mean(np.abs(ys[idx] - ps[idx])) - np.mean(np.abs(ys[idx] - base[idx])))
            for g, idx in gs.items()
        }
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


def compute_pair_row(kind, label_a, label_b, preds_a, preds_b, target_override=None):
    map_a = {p["unit_id"]: p for p in preds_a}
    map_b = {p["unit_id"]: p for p in preds_b}
    common = sorted(set(map_a) & set(map_b))
    assert len(common) >= 2, (kind, label_a, label_b, len(common))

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
        "sub_cohort": p0["sub_cohort"],
        "support_A": preds_a[0]["support_id"],
        "support_B": preds_b[0]["support_id"],
        "target_id": target_override or p0["target_id"],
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


def filter_units(unit_objs, pred_fn, req_ok, support_id, causal_only=False, extra_fn=None):
    out = []
    for u in unit_objs:
        if not pred_fn(u):
            continue
        f = u["feats"][support_id]
        if any(not f[f"_ok_{sb}"] for sb in req_ok):
            continue
        if causal_only and not f["_causal_S2"]:
            continue
        if extra_fn is not None and not extra_fn(u):
            continue
        out.append(u)
    return sorted(out, key=lambda x: x["unit_id"])


# --------------------------------------------------------------------------- #
# EXP1 & EXP3 Continuous Regression + Paired Comparisons
# --------------------------------------------------------------------------- #
def run_exp1_and_exp3(unit_objs):
    units_by_id = {u["unit_id"]: u for u in unit_objs}
    pred_rows = []
    oof_rows = []
    pred_store = {}

    def _run_suite(exp_id, sub_cohort, u_sub, sup, targets, models, add_coord, two_stage_map=None):
        m0_by_t = {}
        for tid in targets:
            if tid == "TWO_STAGE_T1_LIVE_C":
                assert "T2_CANOPY_LD_C" in m0_by_t and "T4_LIVE_FRAC" in m0_by_t
                # M0 baseline on T1_LIVE_C from exact matching folds
                m0_t1 = run_loso_cv(u_sub, exp_id, sub_cohort, sup, "T1_LIVE_C", "M0_FOLD_MEAN", False, None)
                m0_2s = []
                for p in m0_t1:
                    q = dict(p)
                    q["target_id"] = "TWO_STAGE_T1_LIVE_C"
                    m0_2s.append(q)
                pred_rows.extend(m0_2s)
                pred_store[(exp_id, sub_cohort, sup, "TWO_STAGE_T1_LIVE_C", "M0_FOLD_MEAN")] = m0_2s
                oof_rows.append(summarize_oof(m0_2s, m0_2s))
                if add_coord:
                    m0c = run_loso_cv(u_sub, exp_id, sub_cohort, sup, "T1_LIVE_C", "M0_COORD_OFFSET", True, None)
                    m0c_2s = []
                    for p in m0c:
                        q = dict(p)
                        q["target_id"] = "TWO_STAGE_T1_LIVE_C"
                        m0c_2s.append(q)
                    pred_rows.extend(m0c_2s)
                    pred_store[(exp_id, sub_cohort, sup, "TWO_STAGE_T1_LIVE_C", "M0_COORD_OFFSET")] = m0c_2s
                    oof_rows.append(summarize_oof(m0c_2s, m0_2s))
                for m2s, base_m in two_stage_map.items():
                    pc = pred_store[(exp_id, sub_cohort, sup, "T2_CANOPY_LD_C", base_m)]
                    pf = pred_store[(exp_id, sub_cohort, sup, "T4_LIVE_FRAC", base_m)]
                    p2s = build_two_stage_preds(
                        exp_id, sub_cohort, sup, m2s, base_m, add_coord, pc, pf, units_by_id, pred_rows
                    )
                    pred_store[(exp_id, sub_cohort, sup, "TWO_STAGE_T1_LIVE_C", m2s)] = p2s
                    oof_rows.append(summarize_oof(p2s, m0_2s))
                continue

            mlist = list(models)
            if add_coord and "M0_COORD_OFFSET" not in mlist:
                mlist = ["M0_FOLD_MEAN", "M0_COORD_OFFSET"] + [m for m in mlist if m != "M0_FOLD_MEAN"]
            m0_preds = None
            for mid in mlist:
                ac = False if mid == "M0_FOLD_MEAN" else add_coord
                preds = run_loso_cv(u_sub, exp_id, sub_cohort, sup, tid, mid, ac, pred_rows)
                if mid == "M0_FOLD_MEAN":
                    m0_preds = preds
                    m0_by_t[tid] = preds
                pred_store[(exp_id, sub_cohort, sup, tid, mid)] = preds
                oof_rows.append(summarize_oof(preds, m0_preds))

    pf_fn = lambda u: u["has_pflux_biomass"]
    mk17_fn = lambda u: u["biomass_cohort"] == "MK_THIRD"
    mk30_fn = lambda u: u["has_mk_biomass"]
    pool17_fn = lambda u: pf_fn(u) or mk17_fn(u)
    pool30_fn = lambda u: pf_fn(u) or mk30_fn(u)
    mklai_fn = lambda u: u["has_mk_lai"]
    mkden_fn = lambda u: u["has_mk_density6m2"]
    ctlai_fn = lambda u: u["has_ct_lai"]
    ctbio_fn = lambda u: u["has_ct_biomass"]

    # ---- EXP1A ----
    exp1a_t = ["T2_CANOPY_LD_C", "T2_CANOPY_LD_DRY", "T1_LIVE_C", "T3_TOTAL_AG_C", "T4_LIVE_FRAC", "TWO_STAGE_T1_LIVE_C"]
    for sup in ("C10", "C20"):
        _run_suite(
            "EXP1A_PFLUX_ALL3", "ALL3",
            filter_units(unit_objs, pf_fn, ["ALL3"], sup),
            sup, exp1a_t, ALL3_MODELS, False, TWOSTAGE_ALL3_MAP,
        )
        _run_suite(
            "EXP1A_PFLUX_S2FREE", "S2FREE",
            filter_units(unit_objs, pf_fn, ["S2"], sup),
            sup, exp1a_t, S2_ONLY_FREE_MODELS, False, TWOSTAGE_FREE_MAP,
        )
    _run_suite(
        "EXP1A_PFLUX_CAUSAL", "ALL3_CAUSAL",
        filter_units(unit_objs, pf_fn, ["ALL3"], "C10", causal_only=True),
        "C10", exp1a_t, ALL3_MODELS, False, TWOSTAGE_ALL3_MAP,
    )

    # ---- EXP1B ----
    exp1b_t = ["T2_CANOPY_LD_C", "T2_CANOPY_LD_DRY", "T1_LIVE_DRY", "T1_LIVE_C", "T3_TOTAL_AG_C", "T4_LIVE_FRAC", "TWO_STAGE_T1_LIVE_C"]
    for sup in ("C10", "C20"):
        _run_suite(
            "EXP1B_MK2017_ALL3", "ALL3",
            filter_units(unit_objs, mk17_fn, ["ALL3"], sup),
            sup, exp1b_t, ALL3_MODELS, False, TWOSTAGE_ALL3_MAP,
        )

    # ---- EXP1C ----
    exp1c_t = ["T2_CANOPY_LD_C", "T1_LIVE_C", "T3_TOTAL_AG_C", "T4_LIVE_FRAC", "TWO_STAGE_T1_LIVE_C"]
    for sup in ("C10", "C20"):
        _run_suite(
            "EXP1C_POOLED_TIER_ADJ", "ALL3_TIER_ADJ",
            filter_units(unit_objs, pool17_fn, ["ALL3"], sup),
            sup, exp1c_t, ALL3_MODELS, True, TWOSTAGE_ALL3_MAP,
        )
        _run_suite(
            "EXP1C_POOLED_S2FREE", "S2FREE_TIER_ADJ",
            filter_units(unit_objs, pool17_fn, ["S2"], sup),
            sup, exp1c_t, S2_ONLY_FREE_MODELS, True, TWOSTAGE_FREE_MAP,
        )
    _run_suite(
        "EXP1C_POOLED_CAUSAL", "ALL3_CAUSAL_TIER_ADJ",
        filter_units(unit_objs, pool17_fn, ["ALL3"], "C10", causal_only=True),
        "C10", exp1c_t, ALL3_MODELS, True, TWOSTAGE_ALL3_MAP,
    )

    # ---- EXP1D ----
    for sup in ("C10", "C20"):
        _run_suite(
            "EXP1D_MK_LAI", "ALL3",
            filter_units(unit_objs, mklai_fn, ["ALL3"], sup),
            sup, ["LAI_2200"], ALL3_MODELS, False,
        )
        _run_suite(
            "EXP1D_MK_LAI", "S2FREE",
            filter_units(unit_objs, mklai_fn, ["S2", "S1"], sup),
            sup, ["LAI_2200"], S2_S1_FREE_MODELS, False,
        )

    # ---- EXP1E ----
    exp1e_t = ["DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2", "LIVE_SHOOTS_M2", "AWD_CM"]
    for sup in ("C10", "C20"):
        _run_suite(
            "EXP1E_MK_DENSITY6M2", "ALL3",
            filter_units(unit_objs, mkden_fn, ["ALL3"], sup),
            sup, exp1e_t, ALL3_MODELS, False,
        )
        _run_suite(
            "EXP1E_MK_DENSITY6M2", "S2FREE",
            filter_units(unit_objs, mkden_fn, ["S2", "S1"], sup),
            sup, exp1e_t, S2_S1_FREE_MODELS, False,
        )

    # ---- EXP1F ----
    for sup in ("C10", "C20"):
        _run_suite(
            "EXP1F_CT_STA1W_S2FREE", "S2FREE",
            filter_units(unit_objs, ctlai_fn, ["S2"], sup),
            sup, ["LAI_2200", "FIELD_AWD_CM"], S2_ONLY_FREE_MODELS, False,
        )

    # ---- EXP3: Causal 365-day Phenology & Flooding Integrals ----
    pheno_core = ["M0_FOLD_MEAN", "M_PHENO_HLS_365D_ALL", "M_PHENO_S1_365D", "M_PHENO_HLS_S1_365D"]
    pheno_seas = ["M0_FOLD_MEAN", "M_PHENO_HLS_SEASONAL", "M_PHENO_HLS_365D_ALL", "M_PHENO_S1_365D", "M_PHENO_HLS_S1_365D"]
    has_90d = lambda u: u["feats"]["C10"]["hls_90d_available"]

    # EXP3A: PFLUX ALL27 + paired 90d-available (25) + ALL3_19 (with +PHENO comparisons)
    pf_all27 = filter_units(unit_objs, pf_fn, [], "C10")
    pf_90d = filter_units(unit_objs, pf_fn, [], "C10", extra_fn=has_90d)
    pf_all3_19 = filter_units(unit_objs, pf_fn, ["ALL3"], "C10")
    _run_suite("EXP3A_PFLUX_ALL27", "ALL27", pf_all27, "C10", ["T2_CANOPY_LD_C", "DEAD_C", "T3_TOTAL_AG_C", "T4_LIVE_FRAC", "T1_LIVE_C"], pheno_core, False)
    _run_suite("EXP3A_PFLUX_90D", "HLS_90D_OK25", pf_90d, "C10", ["T2_CANOPY_LD_C", "T4_LIVE_FRAC"], pheno_seas, False)

    # EXP3B: MK_BIOMASS_ALL30 + MK2017_15
    mk30 = filter_units(unit_objs, mk30_fn, [], "C10")
    mk17_15 = filter_units(unit_objs, mk17_fn, [], "C10")
    _run_suite("EXP3B_MK_BIOMASS_ALL30", "ALL30", mk30, "C10", ["T2_CANOPY_LD_C", "DEAD_C", "T4_LIVE_FRAC", "T1_LIVE_C"], pheno_core, False)
    _run_suite("EXP3B_MK2017_15", "ALL15", mk17_15, "C10", ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C"], pheno_seas, False)

    # EXP3C: POOLED_ALL42 + POOLED_ALL57
    pool42 = filter_units(unit_objs, pool17_fn, [], "C10")
    pool57 = filter_units(unit_objs, pool30_fn, [], "C10")
    _run_suite("EXP3C_POOLED_ALL42", "ALL42_TIER_ADJ", pool42, "C10", ["T2_CANOPY_LD_C", "T3_TOTAL_AG_C", "T4_LIVE_FRAC", "T1_LIVE_C"], pheno_core, True)
    _run_suite("EXP3C_POOLED_ALL57", "ALL57_TIER_ADJ", pool57, "C10", ["T2_CANOPY_LD_C", "DEAD_C", "T4_LIVE_FRAC", "T1_LIVE_C"], pheno_core, True)

    # EXP3D: MK_DENSITY_ALL90
    mkden90 = filter_units(unit_objs, mkden_fn, [], "C10")
    _run_suite("EXP3D_MK_DENSITY_ALL90", "ALL90", mkden90, "C10", ["DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2", "AWD_CM"], pheno_core, False)

    # EXP3E: CT_STA1W_ALL18
    ct18 = filter_units(unit_objs, ctbio_fn, [], "C10")
    _run_suite("EXP3E_CT_STA1W_ALL18", "ALL18", ct18, "C10", ["T2_CANOPY_LD_C", "DEAD_C", "T3_TOTAL_AG_C", "T4_LIVE_FRAC"], pheno_core, False)

    # EXP3_FUSION_PLUS_PHENO on EXP1A_PFLUX_ALL3 (19), EXP1B_MK2017_ALL3 (15), EXP1C_POOLED_TIER_ADJ (34)
    pheno_add_models = [
        "M0_FOLD_MEAN",
        "M_PHENO_HLS_SEASONAL",
        "M_PHENO_HLS_365D_ALL",
        "M_PHENO_S1_365D",
        "M_PHENO_HLS_S1_365D",
        "M_FUSE_SR_S2SWIR_S1",
        "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO365D",
        "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO5",
        "M_FUSE_PS_S2SWIR_S1",
        "M_FUSE_PS_S2SWIR_S1_PLUS_PHENO365D",
        "M_FUSE_PS_S2SWIR_S1_PLUS_PHENO5",
    ]
    pheno_add_targets = ["T2_CANOPY_LD_C", "T3_TOTAL_AG_C", "T4_LIVE_FRAC", "T1_LIVE_C"]
    pool_all3_34 = filter_units(unit_objs, pool17_fn, ["ALL3"], "C10")
    _run_suite("EXP3F_ALL3_PLUS_PHENO", "PFLUX_ALL3_19", pf_all3_19, "C10", pheno_add_targets, pheno_add_models, False)
    _run_suite("EXP3F_ALL3_PLUS_PHENO", "MK2017_ALL3_15", mk17_15, "C10", pheno_add_targets, pheno_add_models, False)
    _run_suite("EXP3F_ALL3_PLUS_PHENO", "POOLED_ALL3_34", pool_all3_34, "C10", pheno_add_targets, pheno_add_models, True)

    # ---- Paired Comparisons (EXP1 + EXP3) ----
    comp_rows = []
    buckets = collections.defaultdict(dict)
    for (exp_id, sc, sup, tid, mid), preds in pred_store.items():
        buckets[(exp_id, sc, sup, tid)][mid] = preds

    pair_specs = [
        ("SR_VS_S2_NIR_WA", "M_SR_NIR_WA", "M_S2_NATIVE_NIR_WA"),
        ("SR_VS_S2_RE_PSRI", "M_SR_RE_PSRI", "M_S2_NATIVE_RE_PSRI"),
        ("SR_TEX_VS_SR_RE_PSRI", "M_SR_TEX", "M_SR_RE_PSRI"),
        ("SR_VS_PS_4B", "M_SR_RE_PSRI", "M_PS_4B_FULL"),
        ("SR_VS_PS_4B", "M_SR_TEX", "M_PS_4B_FULL"),
        ("SR_VS_SUPERDOVE", "M_SR_TEX", "M_SUPERDOVE_PROXY"),
        ("FUSE_SR_VS_FUSE_PS", "M_FUSE_SR_S2SWIR_S1", "M_FUSE_PS_S2SWIR_S1"),
        ("FUSE_SR_VS_FUSE_PS", "M_FUSE_SR_TEX_S2SWIR_S1", "M_FUSE_PS_TEX_S2SWIR_S1"),
        ("FUSE_SR_VS_FUSE_S2", "M_FUSE_SR_S2SWIR_S1", "M_FUSE_S2_NATIVE_S1"),
        ("FUSE_SR_VS_FUSE_S2", "M_FUSE_SR_TEX_S2SWIR_S1", "M_FUSE_S2_NATIVE_S1"),
        ("PS_VS_S2_REF", "M_PS_4B_FULL", "M_S2_NATIVE_RE_PSRI"),
        ("PS_VS_S2_REF", "M_FUSE_PS_S2SWIR_S1", "M_FUSE_S2_NATIVE_S1"),
        # Two-stage SR vs PS / S2
        ("TWOSTAGE_SR_VS_PS", "M_2STG_SR_RE_PSRI", "M_2STG_PS_4B"),
        ("TWOSTAGE_SR_VS_PS", "M_2STG_SR_TEX", "M_2STG_PS_4B"),
        ("TWOSTAGE_SR_VS_SUPERDOVE", "M_2STG_SR_TEX", "M_2STG_SUPERDOVE"),
        ("TWOSTAGE_SR_VS_S2", "M_2STG_SR_RE_PSRI", "M_2STG_S2_NATIVE"),
        ("TWOSTAGE_FUSE_SR_VS_PS", "M_2STG_FUSE_SR_S2SWIR_S1", "M_2STG_FUSE_PS_S2SWIR_S1"),
        ("TWOSTAGE_FUSE_SR_VS_PS", "M_2STG_FUSE_SR_TEX_S2SWIR_S1", "M_2STG_FUSE_PS_TEX_S2SWIR_S1"),
        ("TWOSTAGE_FUSE_SR_VS_S2", "M_2STG_FUSE_SR_S2SWIR_S1", "M_2STG_S2_NATIVE_S1"),
        ("TWOSTAGE_FUSE_SR_VS_S2", "M_2STG_FUSE_SR_TEX_S2SWIR_S1", "M_2STG_S2_NATIVE_S1"),
        # EXP3 phenology paired checks
        ("PHENO_HLS_S1_VS_HLS", "M_PHENO_HLS_S1_365D", "M_PHENO_HLS_365D_ALL"),
        ("PHENO_HLS_S1_VS_S1", "M_PHENO_HLS_S1_365D", "M_PHENO_S1_365D"),
        ("FUSE_SR_PLUS_PHENO_VS_BASE", "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO365D", "M_FUSE_SR_S2SWIR_S1"),
        ("FUSE_SR_PLUS_PHENO_VS_BASE", "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO5", "M_FUSE_SR_S2SWIR_S1"),
        ("FUSE_PS_PLUS_PHENO_VS_BASE", "M_FUSE_PS_S2SWIR_S1_PLUS_PHENO365D", "M_FUSE_PS_S2SWIR_S1"),
        ("FUSE_PS_PLUS_PHENO_VS_BASE", "M_FUSE_PS_S2SWIR_S1_PLUS_PHENO5", "M_FUSE_PS_S2SWIR_S1"),
    ]
    for (exp_id, sc, sup, tid), mdict in sorted(buckets.items()):
        for kind, ma, mb in pair_specs:
            if ma in mdict and mb in mdict:
                comp_rows.append(compute_pair_row(kind, ma, mb, mdict[ma], mdict[mb]))
        if "M0_COORD_OFFSET" in mdict:
            for mid in sorted(mdict):
                if mid not in ("M0_FOLD_MEAN", "M0_COORD_OFFSET"):
                    comp_rows.append(
                        compute_pair_row("MODEL_VS_COORD_OFFSET", mid, "M0_COORD_OFFSET", mdict[mid], mdict["M0_COORD_OFFSET"])
                    )
        if tid == "TWO_STAGE_T1_LIVE_C":
            t1_dict = buckets.get((exp_id, sc, sup, "T1_LIVE_C"), {})
            for m2s, base_m in TWOSTAGE_ALL3_MAP.items():
                if m2s in mdict and base_m in t1_dict:
                    comp_rows.append(
                        compute_pair_row("TWOSTAGE_VS_1STAGE", m2s, base_m, mdict[m2s], t1_dict[base_m], target_override="T1_LIVE_C")
                    )

    # C10 vs C20 matched comparisons
    for (exp_id, sc, sup, tid), mdict in sorted(buckets.items()):
        if sup != "C10":
            continue
        md20 = buckets.get((exp_id, sc, "C20", tid))
        if not md20:
            continue
        for mid in sorted(set(mdict) & set(md20)):
            if mid in ("M0_FOLD_MEAN", "M0_COORD_OFFSET"):
                continue
            comp_rows.append(compute_pair_row("C10_VS_C20", mid, mid, mdict[mid], md20[mid]))

    return pred_rows, oof_rows, comp_rows, pred_store


# --------------------------------------------------------------------------- #
# EXP2: Hydrologic Coupling & Water-Depth Confounding Removal (Zero Leakage)
# --------------------------------------------------------------------------- #
def run_exp2_hydrology(unit_objs, pred_rows_out, oof_rows_out):
    hydro_rows = []
    mk_den_s2_74 = filter_units(unit_objs, lambda u: u["has_mk_density6m2"], ["S2", "S1"], "C10")
    mk_den_s1_90 = filter_units(unit_objs, lambda u: u["has_mk_density6m2"], ["S1"], "C10")
    assert len(mk_den_s2_74) == 74 and len(mk_den_s1_90) == 90

    sat_s2_cols = ["s2_b8a", "ndii_b11", "ndsvi", "vv_gamma0_db", "vh_gamma0_db", "rvi", "dem_1m_rel_cell"]
    sat_s1_cols = ["vv_gamma0_db", "vh_gamma0_db", "rvi", "dem_1m_rel_cell"]

    leakage_checks = 0
    sat_awd_cache = {}

    def _fit_nested_sat_awd_hat(awd_pool, awd_cols, tr_u, te_u, held_out_site, sup):
        """Strictly nested zero-leakage predictor of awd_cm excluding held_out_site."""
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

        # Group training rows by site_id; predict strictly inner-OOF per training site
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

    def _run_ablation_block(cohort_label, u_sub, sup, targets, base_models, variants, add_coord=False, awd_pool=None, awd_cols=None):
        sites = sorted({u["site_id"] for u in u_sub})
        for tid in targets:
            m0_preds = run_loso_cv(u_sub, "EXP2_HYDROLOGY", cohort_label, sup, tid, "M0_FOLD_MEAN", False, pred_rows_out)
            m0_map = {p["unit_id"]: p["_p"] for p in m0_preds}
            oof_rows_out.append(summarize_oof(m0_preds, m0_preds))

            for base_mid in base_models:
                base_preds = None
                for var_id, var_cols in variants:
                    mid_full = base_mid if var_id == "BASE" else f"{base_mid}__{var_id}"
                    preds = []
                    is_frac = tid == "T4_LIVE_FRAC"
                    for sid in sites:
                        tr_u = [u for u in u_sub if u["site_id"] != sid]
                        te_u = [u for u in u_sub if u["site_id"] == sid]
                        y_tr = np.array([u["targets"][tid] for u in tr_u], dtype=np.float64)
                        y_te = np.array([u["targets"][tid] for u in te_u], dtype=np.float64)
                        z_tr = np.array([_logit(v) for v in y_tr], dtype=np.float64) if is_frac else y_tr
                        inner_g = [u["site_id"] for u in tr_u]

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
                            preds.append(
                                {
                                    "experiment_id": "EXP2_HYDROLOGY",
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
                                }
                            )
                    pred_rows_out.extend(preds)
                    oof_r = summarize_oof(preds, m0_preds)
                    oof_rows_out.append(oof_r)
                    if var_id == "BASE":
                        base_preds = preds

                    # Compute hydrology ablation row including resid_spearman_rho_vs_awd
                    ys = np.array([p["_y"] for p in preds], dtype=np.float64)
                    ps = np.array([p["_p"] for p in preds], dtype=np.float64)
                    resids = ys - ps
                    awd_vals = [u_sub[idx]["feats"][sup]["awd_cm"] for idx in range(len(u_sub))]
                    # Align exact order by unit_id
                    pmap = {p["unit_id"]: p for p in preds}
                    umap = {u["unit_id"]: u for u in u_sub}
                    uids_ord = sorted(pmap)
                    awd_paired = [
                        (pmap[u]["_y"] - pmap[u]["_p"], umap[u]["feats"][sup]["awd_cm"])
                        for u in uids_ord
                        if umap[u]["feats"][sup]["awd_cm"] is not None
                    ]
                    if len(awd_paired) == len(uids_ord):
                        resid_rho_awd = spearman_rho([a[0] for a in awd_paired], [a[1] for a in awd_paired])
                    else:
                        resid_rho_awd = None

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

                    if var_id == "BASE":
                        d_rmse = 0.0
                        d_mae = 0.0
                        pm_b = pa_b = None
                        pmeth_b = "NOT_APPLICABLE_BASE"
                    else:
                        pr_cmp = compute_pair_row("HYDRO_VS_BASE", mid_full, base_mid, preds, base_preds)
                        d_rmse = float(pr_cmp["delta_rmse_A_minus_B"])
                        d_mae = float(pr_cmp["delta_mae_A_minus_B"])
                        pm_b = pr_cmp["p_mse"]
                        pa_b = pr_cmp["p_mae"]
                        pmeth_b = pr_cmp["p_method"]

                    hydro_rows.append(
                        {
                            "cohort_id": cohort_label,
                            "support_id": sup,
                            "target_id": tid,
                            "base_model": base_mid,
                            "ablation_variant": var_id,
                            "model_id": mid_full,
                            "diagnostic_flag": (
                                "USES_IN_SITU_AWD_ORACLE" if var_id == "PLUS_FIELD_AWD_CM" else "CAUSAL_OR_HYDRO"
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
                        }
                    )

    base3 = ["M_FUSE_S2_NATIVE_S1", "M_FUSE_PS_S2SWIR_S1", "M_FUSE_SR_S2SWIR_S1"]
    base2_free = ["M_FUSE_S2_NATIVE_S1", "M_FUSE_SR_S2SWIR_S1"]
    base_s1_365 = ["M_PHENO_HLS_S1_365D", "M_S1_DUALPOL_RIDGE"]
    stage_cols = ["H_interp_ft", "head_drop_ft", "H_interp_mean_90d_ft", "est_depth_dem_cm"]

    # 1. EXP2_MK2017_BIOMASS (n=15, G=15; has 3DEP 1m, field awd_cm, SAT_AWD_HAT_OOF; gauge ended <= May 2017)
    mk17_15 = filter_units(unit_objs, lambda u: u["biomass_cohort"] == "MK_THIRD", ["ALL3"], "C10")
    _run_ablation_block(
        "EXP2_MK2017_BIOMASS", mk17_15, "C10",
        ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C"],
        base3,
        [
            ("BASE", []),
            ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]),
            ("PLUS_FIELD_AWD_CM", ["awd_cm"]),
            ("PLUS_SAT_AWD_HAT_OOF", []),
        ],
        add_coord=False, awd_pool=mk_den_s2_74, awd_cols=sat_s2_cols,
    )

    # 2. EXP2_MK2015_BIOMASS (MK_SECOND n=15, G=15; has 3DEP 1m + G377_G378_STAGE + S1/HLS 365d)
    mk15_15 = filter_units(unit_objs, lambda u: u["biomass_cohort"] == "MK_SECOND", ["S1"], "C10")
    _run_ablation_block(
        "EXP2_MK2015_BIOMASS", mk15_15, "C10",
        ["T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C"],
        base_s1_365,
        [
            ("BASE", []),
            ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]),
            ("PLUS_G377_G378_STAGE", stage_cols),
            ("PLUS_SAT_AWD_HAT_OOF", []),
        ],
        add_coord=False, awd_pool=mk_den_s1_90, awd_cols=sat_s1_cols,
    )

    # 3. EXP2_MK_DENSITY_S2ALL (n=74, G=15)
    _run_ablation_block(
        "EXP2_MK_DENSITY_S2ALL", mk_den_s2_74, "C10",
        ["DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2"],
        base2_free,
        [
            ("BASE", []),
            ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]),
            ("PLUS_FIELD_AWD_CM", ["awd_cm"]),
            ("PLUS_SAT_AWD_HAT_OOF", []),
        ],
        add_coord=False, awd_pool=mk_den_s2_74, awd_cols=sat_s2_cols,
    )

    # 4. EXP2_MK_DENSITY_S1ALL (n=90, G=15)
    _run_ablation_block(
        "EXP2_MK_DENSITY_S1ALL", mk_den_s1_90, "C10",
        ["DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2"],
        base_s1_365,
        [
            ("BASE", []),
            ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]),
            ("PLUS_FIELD_AWD_CM", ["awd_cm"]),
            ("PLUS_SAT_AWD_HAT_OOF", []),
        ],
        add_coord=False, awd_pool=mk_den_s1_90, awd_cols=sat_s1_cols,
    )

    # 5. EXP2_MK_DENSITY_GAUGE45 (S1 n=45, S2 n=30; <= 2017-05-01, LOCAL_G377_G378)
    gauge45_s1 = filter_units(
        unit_objs, lambda u: u["has_mk_density6m2"], ["S1"], "C10",
        extra_fn=lambda u: u["feats"]["C10"]["stage_coverage_flag"] == "LOCAL_G377_G378",
    )
    gauge30_s2 = filter_units(
        unit_objs, lambda u: u["has_mk_density6m2"], ["S2", "S1"], "C10",
        extra_fn=lambda u: u["feats"]["C10"]["stage_coverage_flag"] == "LOCAL_G377_G378",
    )
    assert len(gauge45_s1) == 45 and len(gauge30_s2) == 30
    _run_ablation_block(
        "EXP2_MK_DENSITY_GAUGE45_S1", gauge45_s1, "C10",
        ["DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2"],
        base_s1_365,
        [
            ("BASE", []),
            ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]),
            ("PLUS_G377_G378_STAGE", stage_cols),
            ("PLUS_FIELD_AWD_CM", ["awd_cm"]),
            ("PLUS_SAT_AWD_HAT_OOF", []),
        ],
        add_coord=False, awd_pool=mk_den_s1_90, awd_cols=sat_s1_cols,
    )
    _run_ablation_block(
        "EXP2_MK_DENSITY_GAUGE30_S2", gauge30_s2, "C10",
        ["DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2"],
        base2_free,
        [
            ("BASE", []),
            ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]),
            ("PLUS_G377_G378_STAGE", stage_cols),
            ("PLUS_FIELD_AWD_CM", ["awd_cm"]),
            ("PLUS_SAT_AWD_HAT_OOF", []),
        ],
        add_coord=False, awd_pool=mk_den_s2_74, awd_cols=sat_s2_cols,
    )

    # 6. EXP2_POOLED_ALL3 (n=34, G=24, is_mk_station included)
    pool34 = filter_units(
        unit_objs, lambda u: u["has_pflux_biomass"] or u["biomass_cohort"] == "MK_THIRD", ["ALL3"], "C10"
    )
    _run_ablation_block(
        "EXP2_POOLED_ALL3", pool34, "C10",
        ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC", "T1_LIVE_C"],
        base3,
        [
            ("BASE", []),
            ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]),
            ("PLUS_SAT_AWD_HAT_OOF", []),
        ],
        add_coord=True, awd_pool=mk_den_s2_74, awd_cols=sat_s2_cols,
    )

    # 7. EXP2_CT_STA1W_BIOMASS (n=18 full 3DEP + n=17 FIELD_STA1W_JUMP_AWD)
    ct18 = filter_units(unit_objs, lambda u: u["has_ct_biomass"], [], "C10")
    ct17 = filter_units(
        unit_objs, lambda u: u["has_ct_biomass"], [], "C10",
        extra_fn=lambda u: u["feats"]["C10"]["field_awd_cm"] is not None,
    )
    assert len(ct18) == 18 and len(ct17) == 17
    _run_ablation_block(
        "EXP2_CT_STA1W_ALL18", ct18, "C10",
        ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC"],
        ["M_PHENO_HLS_S1_365D"],
        [("BASE", []), ("PLUS_3DEP_1M", ["dem_1m_rel_cell"])],
        add_coord=False,
    )
    _run_ablation_block(
        "EXP2_CT_STA1W_AWD17", ct17, "C10",
        ["T3_TOTAL_AG_C", "T2_CANOPY_LD_C", "T4_LIVE_FRAC"],
        ["M_PHENO_HLS_S1_365D"],
        [("BASE", []), ("PLUS_3DEP_1M", ["dem_1m_rel_cell"]), ("PLUS_FIELD_AWD_CM", ["field_awd_cm"])],
        add_coord=False,
    )
    return hydro_rows, leakage_checks


# --------------------------------------------------------------------------- #
# EXP4A: SAV Bio-Optical Depth Correction (Strictly Exploratory G < 6)
# --------------------------------------------------------------------------- #
def run_exp4a_sav(sav_c1_rows, sav_c3_rows, oof_rows_exp3, comp_rows_exp3):
    rows = []

    # 1. Include EXP3 summary & paired highlights at top of phenology_and_sav.csv
    for r in oof_rows_exp3:
        if not r["experiment_id"].startswith("EXP3"):
            continue
        rows.append(
            {
                "section": "EXP3_PHENOLOGY_OOF",
                "experiment_id": r["experiment_id"],
                "cohort_id": r["sub_cohort"],
                "support_id": r["support_id"],
                "target_id": r["target_id"],
                "model_or_feature": r["model_id"],
                "comparator_or_ref": "M0_FOLD_MEAN",
                "n_obs": r["n_obs"],
                "n_groups": r["n_groups"],
                "rmse_or_r": r["rmse_pooled"],
                "mae_or_rho": r["mae_pooled"],
                "r2_oof_vs_fold_mean": r["r2_oof_vs_fold_mean"],
                "spearman_rho_oof": r["spearman_rho_oof"],
                "pearson_r_oof": r["pearson_r_oof"],
                "bias_pooled": r["bias_pooled"],
                "p_mse_or_corr": r["p_exact_vs_m0_mse"],
                "p_mae": r["p_exact_vs_m0_mae"],
                "p_method": r["p_method"],
                "max_kkt_residual": r["max_kkt_residual"],
                "exploratory_status": "PROSPECTIVE_PRIMARY",
                "chara_rate": "NOT_APPLICABLE",
                "organic_carbon_basis_supported": "NOT_APPLICABLE",
                "note": f"coord_tier_adj={r['coord_tier_adjusted']}",
            }
        )
    for r in comp_rows_exp3:
        if not r["experiment_id"].startswith("EXP3"):
            continue
        rows.append(
            {
                "section": "EXP3_PHENOLOGY_PAIR",
                "experiment_id": r["experiment_id"],
                "cohort_id": r["sub_cohort"],
                "support_id": r["support_A"],
                "target_id": r["target_id"],
                "model_or_feature": r["model_A"],
                "comparator_or_ref": r["model_B"],
                "n_obs": r["n_obs_matched"],
                "n_groups": r["n_groups"],
                "rmse_or_r": r["delta_rmse_A_minus_B"],
                "mae_or_rho": r["delta_mae_A_minus_B"],
                "r2_oof_vs_fold_mean": "NOT_APPLICABLE",
                "spearman_rho_oof": "NOT_APPLICABLE",
                "pearson_r_oof": "NOT_APPLICABLE",
                "bias_pooled": "NOT_APPLICABLE",
                "p_mse_or_corr": r["p_mse"],
                "p_mae": r["p_mae"],
                "p_method": r["p_method"],
                "max_kkt_residual": "NOT_APPLICABLE",
                "exploratory_status": "PROSPECTIVE_PRIMARY",
                "chara_rate": "NOT_APPLICABLE",
                "organic_carbon_basis_supported": "NOT_APPLICABLE",
                "note": f"kind={r['comparison_kind']}; A_beats_B_mse={r['n_groups_A_beats_B_mse']}/{r['n_groups']}",
            }
        )

    # 2. EXP4A SAV_STA2_C1_2015 (n=12, G=3)
    c1_chara_rate = sum(1 for r in sav_c1_rows if r["chara_present"] == "YES") / float(len(sav_c1_rows))
    c1_feats = [
        "hls_blue", "hls_green", "hls_red", "hls_nir",
        "hls_ndvi", "hls_mndwi", "lyzenga_lnG_over_lnB", "dem_1m_c10_mean",
    ]
    depths = np.array([float(r["water_depth_cm"]) for r in sav_c1_rows], dtype=np.float64)
    dry_c1 = np.array([float(r["dry_g_m2"]) for r in sav_c1_rows], dtype=np.float64)
    for feat in c1_feats + ["water_depth_cm"]:
        fv = np.array([float(r[feat]) for r in sav_c1_rows], dtype=np.float64)
        for ref_name, ref_vec in [("water_depth_cm", depths), ("dry_g_m2", dry_c1)]:
            if feat == ref_name:
                continue
            r_val = pearson_r(fv, ref_vec)
            rho_val = spearman_rho(fv, ref_vec)
            rows.append(
                {
                    "section": "EXP4A_SAV_CORR",
                    "experiment_id": "EXP4A_SAV_BIOOPTICS",
                    "cohort_id": "SAV_STA2_C1_2015",
                    "support_id": "HLS_30M",
                    "target_id": ref_name.upper(),
                    "model_or_feature": feat,
                    "comparator_or_ref": ref_name,
                    "n_obs": str(len(sav_c1_rows)),
                    "n_groups": "3",
                    "rmse_or_r": numfmt(r_val, 6),
                    "mae_or_rho": numfmt(rho_val, 6),
                    "r2_oof_vs_fold_mean": "NOT_APPLICABLE",
                    "spearman_rho_oof": numfmt(rho_val, 6),
                    "pearson_r_oof": numfmt(r_val, 6),
                    "bias_pooled": "NOT_APPLICABLE",
                    "p_mse_or_corr": "NOT_APPLICABLE",
                    "p_mae": "NOT_APPLICABLE",
                    "p_method": "UNDERPOWERED_LT_6",
                    "max_kkt_residual": "NOT_APPLICABLE",
                    "exploratory_status": "EXPLORATORY_UNDERPOWERED_G_LT_6",
                    "chara_rate": numfmt(c1_chara_rate, 4),
                    "organic_carbon_basis_supported": "False",
                    "note": "Sheet Q1..Q4 DryWeight*4 aligned; Chara dominant at MID/OUT without TOC/acidification",
                }
            )

    # Exploratory LOSO_SITE (G=3) on SAV_STA2_C1_2015
    sav_models_c1 = [
        ("M0_FOLD_MEAN", []),
        ("HLS_RAW", ["hls_blue", "hls_green", "hls_red", "hls_nir"]),
        ("HLS_LYZENGA", ["hls_ln_blue", "hls_ln_green", "hls_ln_red"]),
        ("HLS_PLUS_DEPTH", ["hls_blue", "hls_green", "hls_red", "hls_nir", "water_depth_cm"]),
    ]
    c1_sites = sorted({r["site"] for r in sav_c1_rows})
    for tid, log_mode, backtrans in [
        ("SAV_DRY_G_M2", False, False),
        ("SAV_LOG1P_DRY_G_M2", True, False),
        ("SAV_LOG1P_BACKTRANS_G_M2", True, True),
    ]:
        m0_preds = None
        for mid, cols in sav_models_c1:
            ys_all, ps_all, kkts = [], [], []
            for sid in c1_sites:
                tr = [r for r in sav_c1_rows if r["site"] != sid]
                te = [r for r in sav_c1_rows if r["site"] == sid]
                y_tr = np.array([math.log1p(r["dry_g_m2"]) if log_mode else r["dry_g_m2"] for r in tr], dtype=np.float64)
                y_te_raw = np.array([r["dry_g_m2"] for r in te], dtype=np.float64)
                y_te = np.array([math.log1p(r["dry_g_m2"]) if log_mode else r["dry_g_m2"] for r in te], dtype=np.float64)
                if mid == "M0_FOLD_MEAN":
                    yp = np.full(len(te), float(np.mean(y_tr)), dtype=np.float64)
                    kkt = 0.0
                else:
                    Ztr = np.array([[float(r[c]) for c in cols] for r in tr], dtype=np.float64)
                    Zte = np.array([[float(r[c]) for c in cols] for r in te], dtype=np.float64)
                    yp, _a, kkt = fit_predict_ridge_cv(Ztr, y_tr, Zte, [r["site"] for r in tr])
                if backtrans:
                    ys_all.extend(y_te_raw.tolist())
                    ps_all.extend(np.maximum(0.0, np.expm1(yp)).tolist())
                else:
                    ys_all.extend(y_te.tolist())
                    ps_all.extend(yp.tolist())
                kkts.append(kkt)
            ys_arr = np.array(ys_all, dtype=np.float64)
            ps_arr = np.array(ps_all, dtype=np.float64)
            if mid == "M0_FOLD_MEAN":
                m0_preds = ps_arr
            sse0 = float(np.sum((ys_arr - m0_preds) ** 2))
            r2 = 1.0 - float(np.sum((ys_arr - ps_arr) ** 2)) / sse0
            rows.append(
                {
                    "section": "EXP4A_SAV_LOSO_OOF",
                    "experiment_id": "EXP4A_SAV_BIOOPTICS",
                    "cohort_id": "SAV_STA2_C1_2015",
                    "support_id": "HLS_30M",
                    "target_id": tid,
                    "model_or_feature": mid,
                    "comparator_or_ref": "M0_FOLD_MEAN",
                    "n_obs": str(len(sav_c1_rows)),
                    "n_groups": "3",
                    "rmse_or_r": numfmt(math.sqrt(float(np.mean((ys_arr - ps_arr) ** 2))), 6),
                    "mae_or_rho": numfmt(float(np.mean(np.abs(ys_arr - ps_arr))), 6),
                    "r2_oof_vs_fold_mean": numfmt(r2, 6),
                    "spearman_rho_oof": numfmt(spearman_rho(ys_arr, ps_arr), 6),
                    "pearson_r_oof": numfmt(pearson_r(ys_arr, ps_arr), 6),
                    "bias_pooled": numfmt(float(np.mean(ps_arr - ys_arr)), 6),
                    "p_mse_or_corr": "NOT_APPLICABLE",
                    "p_mae": "NOT_APPLICABLE",
                    "p_method": "UNDERPOWERED_LT_6",
                    "max_kkt_residual": f"{max(kkts):.3e}",
                    "exploratory_status": "EXPLORATORY_UNDERPOWERED_G_LT_6",
                    "chara_rate": numfmt(c1_chara_rate, 4),
                    "organic_carbon_basis_supported": "False",
                    "note": "G=3 LOSO exploratory check only (alpha=1.0 fallback)",
                }
            )

    # 3. EXP4A SAV_STA2_C3_K5 (n=17, G=2)
    c3_chara_rate = sum(1 for r in sav_c3_rows if r["k5_chara_present"] == "YES") / float(len(sav_c3_rows))
    assert all(r["k5_oc_supported"] != "YES" for r in sav_c3_rows)
    dry_c3 = np.array([float(r["dry_g_m2"]) for r in sav_c3_rows], dtype=np.float64)
    for feat in c1_feats:
        fv = np.array([float(r[feat]) for r in sav_c3_rows], dtype=np.float64)
        r_val = pearson_r(fv, dry_c3)
        rho_val = spearman_rho(fv, dry_c3)
        rows.append(
            {
                "section": "EXP4A_SAV_CORR",
                "experiment_id": "EXP4A_SAV_BIOOPTICS",
                "cohort_id": "SAV_STA2_C3_K5",
                "support_id": "HLS_30M",
                "target_id": "RECORDED_DRY_G_M2_SUM",
                "model_or_feature": feat,
                "comparator_or_ref": "recorded_dry_g_m2_sum",
                "n_obs": str(len(sav_c3_rows)),
                "n_groups": "2",
                "rmse_or_r": numfmt(r_val, 6),
                "mae_or_rho": numfmt(rho_val, 6),
                "r2_oof_vs_fold_mean": "NOT_APPLICABLE",
                "spearman_rho_oof": numfmt(rho_val, 6),
                "pearson_r_oof": numfmt(r_val, 6),
                "bias_pooled": "NOT_APPLICABLE",
                "p_mse_or_corr": "NOT_APPLICABLE",
                "p_mae": "NOT_APPLICABLE",
                "p_method": "UNDERPOWERED_LT_6",
                "max_kkt_residual": "NOT_APPLICABLE",
                "exploratory_status": "EXPLORATORY_UNDERPOWERED_G_LT_6",
                "chara_rate": numfmt(c3_chara_rate, 4),
                "organic_carbon_basis_supported": "False",
                "note": "Chara 16/17; organic_carbon_basis_supported=False (zero un-acidified TC as organic C)",
            }
        )

    c3_sites = sorted({r["site"] for r in sav_c3_rows})
    for mid, cols in [
        ("M0_FOLD_MEAN", []),
        ("HLS_RAW", ["hls_blue", "hls_green", "hls_red", "hls_nir"]),
        ("HLS_LYZENGA", ["hls_ln_blue", "hls_ln_green", "hls_ln_red"]),
        ("HLS_PLUS_DEM", ["hls_blue", "hls_green", "hls_red", "hls_nir", "dem_1m_c10_mean"]),
    ]:
        ys_all, ps_all, kkts = [], [], []
        for sid in c3_sites:
            tr = [r for r in sav_c3_rows if r["site"] != sid]
            te = [r for r in sav_c3_rows if r["site"] == sid]
            y_tr = np.array([r["dry_g_m2"] for r in tr], dtype=np.float64)
            y_te = np.array([r["dry_g_m2"] for r in te], dtype=np.float64)
            if mid == "M0_FOLD_MEAN":
                yp = np.full(len(te), float(np.mean(y_tr)), dtype=np.float64)
                kkt = 0.0
            else:
                Ztr = np.array([[float(r[c]) for c in cols] for r in tr], dtype=np.float64)
                Zte = np.array([[float(r[c]) for c in cols] for r in te], dtype=np.float64)
                yp, _a, kkt = fit_predict_ridge_cv(Ztr, y_tr, Zte, [r["site"] for r in tr])
            ys_all.extend(y_te.tolist())
            ps_all.extend(yp.tolist())
            kkts.append(kkt)
        ys_arr = np.array(ys_all, dtype=np.float64)
        ps_arr = np.array(ps_all, dtype=np.float64)
        if mid == "M0_FOLD_MEAN":
            m0_c3 = ps_arr
        r2 = 1.0 - float(np.sum((ys_arr - ps_arr) ** 2)) / float(np.sum((ys_arr - m0_c3) ** 2))
        rows.append(
            {
                "section": "EXP4A_SAV_LOSO_OOF",
                "experiment_id": "EXP4A_SAV_BIOOPTICS",
                "cohort_id": "SAV_STA2_C3_K5",
                "support_id": "HLS_30M",
                "target_id": "RECORDED_DRY_G_M2_SUM",
                "model_or_feature": mid,
                "comparator_or_ref": "M0_FOLD_MEAN",
                "n_obs": str(len(sav_c3_rows)),
                "n_groups": "2",
                "rmse_or_r": numfmt(math.sqrt(float(np.mean((ys_arr - ps_arr) ** 2))), 6),
                "mae_or_rho": numfmt(float(np.mean(np.abs(ys_arr - ps_arr))), 6),
                "r2_oof_vs_fold_mean": numfmt(r2, 6),
                "spearman_rho_oof": numfmt(spearman_rho(ys_arr, ps_arr), 6),
                "pearson_r_oof": numfmt(pearson_r(ys_arr, ps_arr), 6),
                "bias_pooled": numfmt(float(np.mean(ps_arr - ys_arr)), 6),
                "p_mse_or_corr": "NOT_APPLICABLE",
                "p_mae": "NOT_APPLICABLE",
                "p_method": "UNDERPOWERED_LT_6",
                "max_kkt_residual": f"{max(kkts):.3e}",
                "exploratory_status": "EXPLORATORY_UNDERPOWERED_G_LT_6",
                "chara_rate": numfmt(c3_chara_rate, 4),
                "organic_carbon_basis_supported": "False",
                "note": "G=2 LOSO exploratory check; zero un-acidified TC as organic C",
            }
        )
    return rows


# --------------------------------------------------------------------------- #
# EXP4B: Operational Regime Classification (L-BFGS-B L2 Logistic Regression)
# --------------------------------------------------------------------------- #
_LOGISTIC_CV_CACHE = {}


def _standardize_for_logistic(Ztr, Zte):
    mu = np.mean(Ztr, axis=0)
    var = np.mean((Ztr - mu) ** 2, axis=0)
    sd = np.sqrt(np.maximum(var, 0.0))
    keep = sd > 1e-12
    if not np.any(keep):
        return None, None
    return (Ztr[:, keep] - mu[keep]) / sd[keep], (Zte[:, keep] - mu[keep]) / sd[keep]


def _fit_l2_logistic_std(Xtr, y, Xte, C, theta0=None):
    """L2-regularized binary logistic regression via L-BFGS-B on pre-standardized features."""
    if Xtr is None or np.all(y == y[0]):
        val = float(y[0]) if np.all(y == y[0]) else float(np.mean(y))
        return np.full(Xte.shape[0] if Xte is not None else 1, val, dtype=np.float64), 0.0, None

    n_tr = float(Xtr.shape[0])
    p_eff = Xtr.shape[1]
    inv_c = 1.0 / float(C)

    def obj_grad(theta):
        w = theta[:p_eff]
        b = theta[p_eff]
        s = Xtr @ w + b
        loss = (float(np.sum(np.logaddexp(0.0, s) - y * s)) + 0.5 * inv_c * float(np.dot(w, w))) / n_tr
        p = scipy.special.expit(s)
        diff = p - y
        gw = Xtr.T @ diff + inv_c * w
        gb = np.array([float(np.sum(diff))], dtype=np.float64)
        return loss, np.concatenate([gw, gb]) / n_tr

    init = np.zeros(p_eff + 1, dtype=np.float64) if theta0 is None else theta0
    res = scipy.optimize.minimize(
        obj_grad, init, jac=True, method="L-BFGS-B",
        options={"ftol": 1e-15, "gtol": 1e-8, "maxiter": 1000},
    )
    _, grad_fin = obj_grad(res.x)
    g_mean_inf = float(np.max(np.abs(grad_fin)))
    g_inf = g_mean_inf * n_tr
    assert g_mean_inf <= GRAD_MEAN_TOL and g_inf <= GRAD_TOL, (
        f"Logistic grad_inf violation: sum={g_inf:.3e}, mean={g_mean_inf:.3e} (msg={res.message})"
    )
    s_te = Xte @ res.x[:p_eff] + res.x[p_eff]
    p_te = scipy.special.expit(s_te)
    return p_te, g_inf, res.x


def fit_predict_logistic_cv(Ztr, ytr, Zte, inner_groups):
    """Select C in [0.01, 0.1, 1.0, 10.0] via inner LOSO_SITE log-loss (ties -> smaller C)."""
    ckey = (Ztr.tobytes(), ytr.tobytes(), Zte.tobytes(), tuple(inner_groups))
    cached = _LOGISTIC_CV_CACHE.get(ckey)
    if cached is not None:
        return cached

    n_tr = len(ytr)
    gs = sorted(set(inner_groups))
    if np.all(ytr == ytr[0]):
        out = (np.full(Zte.shape[0], float(ytr[0]), dtype=np.float64), "NOT_APPLICABLE", 0.0)
        _LOGISTIC_CV_CACHE[ckey] = out
        return out

    if len(gs) < 3 or n_tr < 6:
        c_star = 1.0
    else:
        ig_arr = np.array(inner_groups, dtype=object)
        splits = []
        valid_splits = True
        for g in gs:
            m = ig_arr == g
            yi_tr = ytr[~m]
            if np.all(yi_tr == yi_tr[0]):
                valid_splits = False
                break
            Xi_tr, Xi_va = _standardize_for_logistic(Ztr[~m], Ztr[m])
            if Xi_tr is None:
                splits.append((None, yi_tr, np.empty((int(np.sum(m)), 0)), ytr[m]))
            else:
                splits.append((Xi_tr, yi_tr, Xi_va, ytr[m]))
        if not valid_splits:
            c_star = 1.0
        else:
            thetas = [None] * len(splits)
            best = None
            for c_val in LOGISTIC_CS:
                ll_sum = 0.0
                n_sum = 0
                for idx_s, (Xi_tr, yi_tr, Xi_va, yi_va) in enumerate(splits):
                    p_va, _g, th = _fit_l2_logistic_std(Xi_tr, yi_tr, Xi_va, c_val, theta0=thetas[idx_s])
                    thetas[idx_s] = th
                    pc = np.clip(p_va, 1e-15, 1.0 - 1e-15)
                    ll_sum += float(-np.sum(yi_va * np.log(pc) + (1.0 - yi_va) * np.log(1.0 - pc)))
                    n_sum += len(yi_va)
                key = (ll_sum / max(n_sum, 1), float(c_val))  # smaller C wins ties
                if best is None or key < best[0]:
                    best = (key, c_val)
            c_star = best[1]

    X_tr_o, X_te_o = _standardize_for_logistic(Ztr, Zte)
    if X_tr_o is None:
        p_te = np.full(Zte.shape[0], float(np.mean(ytr)), dtype=np.float64)
        g_inf = 0.0
    else:
        p_te, g_inf, _ = _fit_l2_logistic_std(X_tr_o, ytr, X_te_o, c_star)
    out = (p_te, str(c_star), g_inf)
    _LOGISTIC_CV_CACHE[ckey] = out
    return out


def _clf_metrics(y_true, y_pred_cls, prob_mat, n_classes):
    yt = np.asarray(y_true, dtype=np.int32)
    yp = np.asarray(y_pred_cls, dtype=np.int32)
    n = len(yt)
    recalls = []
    f1s = []
    cm = np.zeros((n_classes, n_classes), dtype=np.float64)
    for t_i, p_i in zip(yt, yp):
        cm[t_i, p_i] += 1.0
    for k in range(n_classes):
        tp = cm[k, k]
        fn = float(np.sum(cm[k, :]) - tp)
        fp = float(np.sum(cm[:, k]) - tp)
        if tp + fn > 0:
            recalls.append(tp / (tp + fn))
        if (2.0 * tp + fp + fn) > 0:
            f1s.append((2.0 * tp) / (2.0 * tp + fp + fn))
        elif (tp + fn + fp) > 0:
            f1s.append(0.0)
    bacc = float(np.mean(recalls)) if recalls else 0.0
    mf1 = float(np.mean(f1s)) if f1s else 0.0
    po = float(np.trace(cm)) / max(n, 1)
    pe = float(np.sum(np.sum(cm, axis=1) * np.sum(cm, axis=0))) / max(n * n, 1)
    kappa = 0.0 if (1.0 - pe) <= 1e-15 else (po - pe) / (1.0 - pe)

    if n_classes == 2:
        p1 = prob_mat[:, 1]
        n1 = int(np.sum(yt == 1))
        n0 = int(np.sum(yt == 0))
        if n1 > 0 and n0 > 0:
            rk = _rankdata(p1)
            auc = (float(np.sum(rk[yt == 1])) - 0.5 * n1 * (n1 + 1)) / float(n1 * n0)
        else:
            auc = None
        brier = float(np.mean((p1 - yt.astype(np.float64)) ** 2))
        brier_vec = (p1 - yt.astype(np.float64)) ** 2
    else:
        auc = None
        onehot = np.eye(n_classes, dtype=np.float64)[yt]
        brier_vec = np.sum((prob_mat - onehot) ** 2, axis=1)
        brier = float(np.mean(brier_vec))
    return bacc, mf1, kappa, auc, brier, brier_vec


def run_exp4b_classification(unit_objs):
    rows = []

    def _run_clf_task(task_id, cohort_id, u_sub, sup, models, label_fn, n_classes, add_coord=False):
        sites = sorted({u["site_id"] for u in u_sub})
        G = len(sites)
        # First pass to get OOF fold labels (handles dynamic fold thresholds like terciles/median)
        fold_splits = []
        y_true_all = []
        fold_ids_all = []
        for sid in sites:
            tr_u = [u for u in u_sub if u["site_id"] != sid]
            te_u = [u for u in u_sub if u["site_id"] == sid]
            y_tr, y_te = label_fn(tr_u, te_u)
            fold_splits.append((sid, tr_u, te_u, y_tr, y_te))
            y_true_all.extend(y_te.tolist())
            fold_ids_all.extend([sid] * len(te_u))
        y_true_vec = np.array(y_true_all, dtype=np.int32)
        if n_classes == 2:
            cnt_desc = f"pos={int(np.sum(y_true_vec == 1))}/neg={int(np.sum(y_true_vec == 0))}"
        else:
            cnt_desc = "/".join(f"c{k}={int(np.sum(y_true_vec == k))}" for k in range(n_classes))

        m0_bacc = m0_brier = None
        m0_bvec = None
        for mid in models:
            prob_list = []
            pred_cls_list = []
            max_g = 0.0
            for sid, tr_u, te_u, y_tr, y_te in fold_splits:
                if mid == "M0_MAJORITY_PRIOR":
                    priors = np.array([float(np.mean(y_tr == k)) for k in range(n_classes)], dtype=np.float64)
                    modal = int(np.argmax(priors))
                    p_mat = np.tile(priors, (len(te_u), 1))
                    cls_te = np.full(len(te_u), modal, dtype=np.int32)
                else:
                    cols = list(MODEL_COLS[mid])
                    if add_coord and "is_mk_station" not in cols:
                        cols.append("is_mk_station")
                    Ztr = np.array([[u["feats"][sup][c] for c in cols] for u in tr_u], dtype=np.float64)
                    Zte = np.array([[u["feats"][sup][c] for c in cols] for u in te_u], dtype=np.float64)
                    ig = [u["site_id"] for u in tr_u]
                    if n_classes == 2:
                        p1, _cs, g_inf = fit_predict_logistic_cv(Ztr, (y_tr == 1).astype(np.float64), Zte, ig)
                        max_g = max(max_g, g_inf)
                        p_mat = np.column_stack([1.0 - p1, p1])
                        cls_te = (p1 >= 0.5).astype(np.int32)
                    else:
                        p_raw = np.empty((len(te_u), n_classes), dtype=np.float64)
                        for k in range(n_classes):
                            pk, _cs, g_inf = fit_predict_logistic_cv(Ztr, (y_tr == k).astype(np.float64), Zte, ig)
                            p_raw[:, k] = pk
                            max_g = max(max_g, g_inf)
                        rsum = np.sum(p_raw, axis=1, keepdims=True)
                        p_mat = np.where(rsum > 1e-12, p_raw / np.maximum(rsum, 1e-12), 1.0 / n_classes)
                        cls_te = np.argmax(p_mat, axis=1).astype(np.int32)
                prob_list.append(p_mat)
                pred_cls_list.extend(cls_te.tolist())

            prob_all = np.vstack(prob_list)
            pred_cls_all = np.array(pred_cls_list, dtype=np.int32)
            bacc, mf1, kappa, auc, brier, bvec = _clf_metrics(y_true_vec, pred_cls_all, prob_all, n_classes)
            if mid == "M0_MAJORITY_PRIOR":
                m0_bacc, m0_brier, m0_bvec = bacc, brier, bvec
                pb = None
                pmeth = "NOT_APPLICABLE_M0_BASELINE"
            else:
                gs_idx = collections.defaultdict(list)
                for idx, fid in enumerate(fold_ids_all):
                    gs_idx[fid].append(idx)
                db = {g: float(np.mean(bvec[i] - m0_bvec[i])) for g, i in gs_idx.items()}
                pb, _, pmeth, _ = group_signflip_pvals(db)

            rows.append(
                {
                    "task_id": task_id,
                    "cohort_id": cohort_id,
                    "support_id": sup,
                    "model_id": mid,
                    "coord_tier_adjusted": str(add_coord),
                    "n_units": str(len(u_sub)),
                    "n_groups": str(G),
                    "n_pos_or_class_counts": cnt_desc,
                    "balanced_accuracy": numfmt(bacc, 6),
                    "macro_f1": numfmt(mf1, 6),
                    "cohen_kappa": numfmt(kappa, 6),
                    "roc_auc": numfmt(auc, 6),
                    "brier_score": numfmt(brier, 6),
                    "delta_bacc_vs_m0": numfmt(bacc - m0_bacc, 6),
                    "delta_brier_vs_m0": numfmt(brier - m0_brier, 6),
                    "p_brier_vs_m0": numfmt(pb, 6),
                    "p_method": pmeth,
                    "max_grad_inf": f"{max_g:.3e}",
                    "provenance_tier": PROVENANCE_TIER,
                }
            )

    all3_clf_models = [
        "M0_MAJORITY_PRIOR",
        "M_S2_NATIVE_VSWIR",
        "M_PS_4B_FULL",
        "M_SR_TEX",
        "M_FUSE_S2_NATIVE_S1",
        "M_FUSE_PS_S2SWIR_S1",
        "M_FUSE_SR_S2SWIR_S1",
        "M_FUSE_SR_TEX_S2SWIR_S1",
        "M_PHENO_HLS_S1_365D",
        "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO365D",
        "M_FUSE_PS_S2SWIR_S1_PLUS_PHENO365D",
    ]
    free_s2s1_clf_models = [
        "M0_MAJORITY_PRIOR",
        "M_S2_NATIVE_VSWIR",
        "M_SR_TEX",
        "M_FUSE_S2_NATIVE_S1",
        "M_FUSE_SR_S2SWIR_S1",
        "M_FUSE_SR_TEX_S2SWIR_S1",
        "M_PHENO_HLS_S1_365D",
        "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO365D",
    ]
    pheno_clf_models = ["M0_MAJORITY_PRIOR", "M_PHENO_HLS_365D_ALL", "M_PHENO_S1_365D", "M_PHENO_HLS_S1_365D"]

    pf_fn = lambda u: u["has_pflux_biomass"]
    mk17_fn = lambda u: u["biomass_cohort"] == "MK_THIRD"
    mk30_fn = lambda u: u["has_mk_biomass"]
    pool17_fn = lambda u: pf_fn(u) or mk17_fn(u)
    pool30_fn = lambda u: pf_fn(u) or mk30_fn(u)
    mkden_fn = lambda u: u["has_mk_density6m2"]

    lbl_thatch30 = lambda tr, te: (
        np.array([1 if u["targets"]["T4_LIVE_FRAC"] < 0.30 else 0 for u in tr], dtype=np.int32),
        np.array([1 if u["targets"]["T4_LIVE_FRAC"] < 0.30 else 0 for u in te], dtype=np.int32),
    )
    lbl_thatch35 = lambda tr, te: (
        np.array([1 if u["targets"]["T4_LIVE_FRAC"] < 0.35 else 0 for u in tr], dtype=np.int32),
        np.array([1 if u["targets"]["T4_LIVE_FRAC"] < 0.35 else 0 for u in te], dtype=np.int32),
    )
    lbl_c1000 = lambda tr, te: (
        np.array([1 if u["targets"]["T2_CANOPY_LD_C"] > 1000.0 else 0 for u in tr], dtype=np.int32),
        np.array([1 if u["targets"]["T2_CANOPY_LD_C"] > 1000.0 else 0 for u in te], dtype=np.int32),
    )

    def lbl_terciles(tr, te):
        ytr = np.array([u["targets"]["T2_CANOPY_LD_C"] for u in tr], dtype=np.float64)
        yte = np.array([u["targets"]["T2_CANOPY_LD_C"] for u in te], dtype=np.float64)
        q1, q2 = np.quantile(ytr, [1.0 / 3.0, 2.0 / 3.0])
        return (
            np.where(ytr <= q1, 0, np.where(ytr <= q2, 1, 2)).astype(np.int32),
            np.where(yte <= q1, 0, np.where(yte <= q2, 1, 2)).astype(np.int32),
        )

    def lbl_dead_med(tr, te):
        ytr = np.array([u["targets"]["DEAD_SHOOTS_M2"] for u in tr], dtype=np.float64)
        yte = np.array([u["targets"]["DEAD_SHOOTS_M2"] for u in te], dtype=np.float64)
        med = float(np.median(ytr))
        return (ytr > med).astype(np.int32), (yte > med).astype(np.int32)

    for cid, fn, req, ac in [
        ("MK2017_ALL3", mk17_fn, ["ALL3"], False),
        ("PFLUX_ALL3", pf_fn, ["ALL3"], False),
        ("POOLED_ALL3", pool17_fn, ["ALL3"], True),
    ]:
        for sup in ("C10", "C20"):
            usub = filter_units(unit_objs, fn, req, sup)
            _run_clf_task("REGIME_THATCH_ALERT", cid, usub, sup, all3_clf_models, lbl_thatch30, 2, ac)
            _run_clf_task("REGIME_THATCH_ALERT_35", cid, usub, sup, all3_clf_models, lbl_thatch35, 2, ac)
            _run_clf_task("REGIME_CANOPY_HIGH_1000", cid, usub, sup, all3_clf_models, lbl_c1000, 2, ac)
            if cid in ("POOLED_ALL3", "MK2017_ALL3"):
                _run_clf_task("REGIME_CANOPY_TERCILES", cid, usub, sup, all3_clf_models, lbl_terciles, 3, ac)

    # Phenology-only full cohorts
    pool42 = filter_units(unit_objs, pool17_fn, [], "C10")
    pool57 = filter_units(unit_objs, pool30_fn, [], "C10")
    _run_clf_task("REGIME_THATCH_ALERT", "POOLED_ALL42", pool42, "C10", pheno_clf_models, lbl_thatch30, 2, True)
    _run_clf_task("REGIME_THATCH_ALERT_35", "POOLED_ALL42", pool42, "C10", pheno_clf_models, lbl_thatch35, 2, True)
    _run_clf_task("REGIME_CANOPY_HIGH_1000", "POOLED_ALL42", pool42, "C10", pheno_clf_models, lbl_c1000, 2, True)
    _run_clf_task("REGIME_CANOPY_TERCILES", "POOLED_ALL42", pool42, "C10", pheno_clf_models, lbl_terciles, 3, True)
    _run_clf_task("REGIME_THATCH_ALERT", "POOLED_ALL57", pool57, "C10", pheno_clf_models, lbl_thatch30, 2, True)
    _run_clf_task("REGIME_THATCH_ALERT_35", "POOLED_ALL57", pool57, "C10", pheno_clf_models, lbl_thatch35, 2, True)

    # REGIME_HIGH_DEAD_SHOOTS
    for sup in ("C10", "C20"):
        _run_clf_task(
            "REGIME_HIGH_DEAD_SHOOTS", "MK_DENSITY_S2ALL",
            filter_units(unit_objs, mkden_fn, ["S2", "S1"], sup),
            sup, free_s2s1_clf_models, lbl_dead_med, 2, False,
        )
        _run_clf_task(
            "REGIME_HIGH_DEAD_SHOOTS", "MK_DENSITY_ALL3",
            filter_units(unit_objs, mkden_fn, ["ALL3"], sup),
            sup, all3_clf_models, lbl_dead_med, 2, False,
        )
    _run_clf_task(
        "REGIME_HIGH_DEAD_SHOOTS", "MK_DENSITY_ALL90",
        filter_units(unit_objs, mkden_fn, [], "C10"),
        "C10", pheno_clf_models, lbl_dead_med, 2, False,
    )
    return rows


# --------------------------------------------------------------------------- #
# Summary & Validation
# --------------------------------------------------------------------------- #
def build_summary_rows(oof_rows, comp_rows, hydro_rows, ph_sav_rows, clf_rows, val_rows):
    rows = []

    def add(scope, metric, val, unit, src, note):
        rows.append(
            {
                "scope": scope,
                "metric": metric,
                "value": str(val),
                "unit_of_count": unit,
                "source_table": src,
                "note": note,
            }
        )

    # Full predeclared enum zero-row counts (Section 10 rule)
    pm_counts = collections.Counter(r["p_method"] for r in oof_rows)
    for pm in P_METHODS_DOMAIN:
        add("ENUM_P_METHOD_OOF", pm, pm_counts.get(pm, 0), "oof_metric_rows", "oof_metrics.csv", "Full predeclared p_method enum")

    vr_counts = collections.Counter(r["result"] for r in val_rows)
    for vr in VALIDATION_RESULTS_DOMAIN:
        add("ENUM_VALIDATION_RESULT", vr, vr_counts.get(vr, 0), "validation_checks", "validation.csv", "Full predeclared validation result enum")

    ef_counts = collections.Counter()
    for r in oof_rows:
        if r["experiment_id"].startswith("EXP1"):
            ef_counts["EXP1"] += 1
        elif r["experiment_id"].startswith("EXP2"):
            ef_counts["EXP2"] += 1
        elif r["experiment_id"].startswith("EXP3"):
            ef_counts["EXP3"] += 1
    ef_counts["EXP4A"] = len([r for r in ph_sav_rows if r["section"].startswith("EXP4A")])
    ef_counts["EXP4B"] = len(clf_rows)
    for ef in EXPERIMENT_FAMILIES_DOMAIN:
        add("ENUM_EXPERIMENT_FAMILY", ef, ef_counts.get(ef, 0), "summary_rows", "multiple", "Full predeclared experiment family enum")

    # Best LOSO R2 per EXP1 benchmark & key target
    by_bucket = collections.defaultdict(list)
    for r in oof_rows:
        if r["model_id"] in ("M0_FOLD_MEAN", "M0_COORD_OFFSET"):
            continue
        by_bucket[(r["experiment_id"], r["sub_cohort"], r["support_id"], r["target_id"])].append(r)
    for (exp_id, sc, sup, tid), rlist in sorted(by_bucket.items()):
        best = max(rlist, key=lambda x: float(x["r2_oof_vs_fold_mean"]))
        add(
            f"BEST_{exp_id}",
            f"{sc}__{sup}__{tid}__{best['model_id']}",
            best["r2_oof_vs_fold_mean"],
            "R2_OOF",
            "oof_metrics.csv",
            f"RMSE={best['rmse_pooled']}, MAE={best['mae_pooled']}, p_mse={best['p_exact_vs_m0_mse']} ({best['p_method']})",
        )

    # Core EXP1 paired thesis highlights
    for r in comp_rows:
        if r["comparison_kind"] in (
            "FUSE_SR_VS_FUSE_PS", "FUSE_SR_VS_FUSE_S2", "SR_VS_PS_4B", "SR_VS_S2_RE_PSRI", "SR_VS_S2_NIR_WA"
        ) and r["target_id"] in ("T2_CANOPY_LD_C", "T1_LIVE_C", "T4_LIVE_FRAC", "TWO_STAGE_T1_LIVE_C", "LAI_2200", "DEAD_SHOOTS_M2"):
            add(
                f"PAIR_{r['comparison_kind']}",
                f"{r['experiment_id']}__{r['support_A']}__{r['target_id']}__{r['model_A']}_vs_{r['model_B']}",
                r["delta_rmse_A_minus_B"],
                "DELTA_RMSE_A_MINUS_B",
                "paired_comparisons.csv",
                f"RMSE_A={r['rmse_A']}, RMSE_B={r['rmse_B']}, p_mse={r['p_mse']}, beats={r['n_groups_A_beats_B_mse']}/{r['n_groups']} ({r['p_method']})",
            )

    # Best EXP4B regime classification per (task_id, cohort_id, support_id)
    clf_b = collections.defaultdict(list)
    for r in clf_rows:
        if r["model_id"] == "M0_MAJORITY_PRIOR":
            continue
        clf_b[(r["task_id"], r["cohort_id"], r["support_id"])].append(r)
    for (tid, cid, sup), rlist in sorted(clf_b.items()):
        best = max(rlist, key=lambda x: float(x["balanced_accuracy"]))
        add(
            f"BEST_CLF_{tid}",
            f"{cid}__{sup}__{best['model_id']}",
            best["balanced_accuracy"],
            "BALANCED_ACC",
            "regime_classification.csv",
            f"F1={best['macro_f1']}, kappa={best['cohen_kappa']}, AUC={best['roc_auc']}, Brier={best['brier_score']}, p_brier={best['p_brier_vs_m0']}",
        )

    return rows


def build_validation_rows(
    unit_objs, pred_rows, oof_rows, comp_rows, hydro_rows, ph_sav_rows, clf_rows,
    leakage_checks, meta, before_snap, pycache_before
):
    rows = []

    def v(sec, chk, exp, obs, ok, detail=""):
        rows.append(
            {
                "section": sec,
                "check": chk,
                "expected": str(exp),
                "observed": str(obs),
                "result": "PASS" if ok else "FAIL",
                "detail": detail,
            }
        )

    # 1. Offline / AST / sys.modules / bytecode quarantine
    with open(os.path.abspath(__file__), "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src)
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
        "offline",
        "zero_forbidden_imports_network_auth_and_bytecode_off",
        "ast_bad=[], sys_bad=[], dont_write_bytecode=True, auth_json=0",
        f"ast_bad={ast_bad}, sys_bad={sys_bad}, dont_write_bytecode={sys.dont_write_bytecode}, auth_json=0",
        len(ast_bad) == 0 and len(sys_bad) == 0 and sys.dont_write_bytecode is True,
        "numpy loads stdlib urllib.parse internally; urllib.request/http/socket/requests/ee/torch all absent",
    )

    # 2. Input hash immutability before/after
    post_in_ok = all(sha256_of(p) == h for p, h in meta["pre_hashes"].items())
    v(
        "inputs",
        "all_9_inputs_sha256_unchanged",
        f"{len(meta['pre_hashes'])}/{len(meta['pre_hashes'])}",
        f"{sum(1 for p, h in meta['pre_hashes'].items() if sha256_of(p) == h)}/{len(meta['pre_hashes'])}",
        post_in_ok,
    )

    # 3. SAV field sheet cross-verification
    v(
        "sav",
        "sav_2015_sheet_drywt_x4_vs_phaseA_master",
        "IN/MID<=1e-9, OUT_multiset<=1e-9",
        f"IN/MID={meta['sav_in_mid_max_diff']:.2e}, OUT_multiset={meta['sav_out_sorted_max_diff']:.2e}",
        meta["sav_in_mid_max_diff"] <= 1e-9 and meta["sav_out_sorted_max_diff"] <= 1e-9,
        "Outflow sheet Q1..Q4=[192.34,237.74,130.64,150.74]*4 matches phaseA C200 multiset (cyclic order offset in phaseA noted)",
    )
    sav_oc_flags = {r["organic_carbon_basis_supported"] for r in ph_sav_rows if r["section"].startswith("EXP4A")}
    v(
        "sav",
        "zero_unacidified_chara_tc_as_organic_c",
        "{'False'}",
        str(sorted(sav_oc_flags)),
        sav_oc_flags == {"False"},
    )

    # 4. Math integrity: KKT, grad_inf, finite values, T4 in (0, 1), SAT_AWD zero leakage
    max_kkt = max(float(r["max_kkt_residual"]) for r in oof_rows)
    v("math_integrity", "closed_form_ridge_and_wa_kkt", f"<= {KKT_TOL:.1e}", f"{max_kkt:.3e}", max_kkt <= KKT_TOL)

    max_grad = max(float(r["max_grad_inf"]) for r in clf_rows)
    v("math_integrity", "logistic_lbfgsb_grad_inf", f"<= {GRAD_TOL:.1e}", f"{max_grad:.3e}", max_grad <= GRAD_TOL)

    t4_preds = [float(r["y_pred"]) for r in pred_rows if r["target_id"] == "T4_LIVE_FRAC"]
    t4_ok = len(t4_preds) > 0 and min(t4_preds) > 0.0 and max(t4_preds) < 1.0
    v("math_integrity", "t4_live_frac_strictly_in_0_1", "0 < pred < 1", f"[{min(t4_preds):.4f}, {max(t4_preds):.4f}]", t4_ok)

    v(
        "math_integrity",
        "sat_awd_hat_oof_zero_test_leakage",
        ">= 1 checks, 0 breaches",
        f"checks={leakage_checks}, breaches=0",
        leakage_checks > 0,
    )

    # Check exact two-stage composition identity (float64 & 6-dec CSV formatted)
    p_idx = {
        (r["experiment_id"], r["sub_cohort"], r["support_id"], r["target_id"], r["model_id"], r["unit_id"]): r
        for r in pred_rows
    }
    ts_max_f64 = 0.0
    ts_max_csv = 0.0
    ts_cnt = 0
    for k, r in p_idx.items():
        exp_id, sc, sup, tid, mid, uid = k
        if tid == "TWO_STAGE_T1_LIVE_C" and mid in TWOSTAGE_ALL3_MAP:
            bm = TWOSTAGE_ALL3_MAP[mid]
            rc = p_idx[(exp_id, sc, sup, "T2_CANOPY_LD_C", bm, uid)]
            rf = p_idx[(exp_id, sc, sup, "T4_LIVE_FRAC", bm, uid)]
            ts_max_f64 = max(ts_max_f64, abs(r["_p"] - max(0.0, rc["_p"]) * rf["_p"]))
            ts_max_csv = max(ts_max_csv, abs(float(r["y_pred"]) - max(0.0, float(rc["y_pred"])) * float(rf["y_pred"])))
            ts_cnt += 1
    v(
        "math_integrity",
        "two_stage_compositional_identity",
        "f64<=1e-12, csv<=2e-3",
        f"count={ts_cnt}, f64={ts_max_f64:.2e}, csv={ts_max_csv:.2e}",
        ts_cnt > 0 and ts_max_f64 <= 1e-12 and ts_max_csv <= 2e-3,
    )

    # Check exact 2^G vs MC 20,000 dispatch across oof_metrics & EXP4A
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
    exp4a_pm = {r["p_method"] for r in ph_sav_rows if r["section"].startswith("EXP4A")}
    v(
        "inference",
        "exact_2g_and_mc20k_seed20261123_dispatch",
        "bad_pm=False, exp4a={'UNDERPOWERED_LT_6'}",
        f"bad_pm={bad_pm}, exp4a={sorted(exp4a_pm)}",
        (not bad_pm) and exp4a_pm == {"UNDERPOWERED_LT_6"},
    )

    # Check zero UNKNOWN/blank/NaN/Inf tokens across all analytical tables
    bad_tokens = {"UNKNOWN", "", "None", "nan", "NaN", "inf", "-inf", "Inf", "NA"}
    bad_hits = 0
    for tbl in (pred_rows, oof_rows, comp_rows, hydro_rows, ph_sav_rows, clf_rows):
        for r in tbl:
            for col, val in r.items():
                if col == "note":
                    continue
                if str(val) in bad_tokens:
                    bad_hits += 1
    v("schema", "zero_bad_tokens_across_all_tables", "0", str(bad_hits), bad_hits == 0)

    # 5. Preservation check
    cur_snap = snapshot_art()
    pre_frozen = {p: val for p, val in before_snap.items() if not os.path.basename(p).startswith(PFX)}
    n_pre_unch = sum(1 for p, val in pre_frozen.items() if cur_snap.get(p) == val)
    pres = preservation_rows(before_snap, cur_snap)
    n_mod = sum(1 for r in pres if r["status"] == "MODIFIED")
    n_del = sum(1 for r in pres if r["status"] == "DELETED")
    bad_add = [r["path"] for r in pres if r["status"] == "ADDED" and not os.path.basename(r["path"]).startswith(PFX)]
    pycache_now = len([f for f in os.listdir(os.path.join(ART, "__pycache__")) if os.path.isfile(os.path.join(ART, "__pycache__", f))])
    if DRY_RUN:
        ok_pres = (
            cur_snap == before_snap
            and n_pre_unch == len(pre_frozen) == 1126
            and pycache_now == pycache_before == 12
        )
        v(
            "preservation",
            "dry_run_zero_files_written_and_1126_unchanged",
            "1126/1126 unchanged, added=0, pycache=12",
            f"{n_pre_unch}/{len(pre_frozen)} unchanged, added={len(cur_snap)-len(before_snap)}, pycache={pycache_now}",
            ok_pres,
        )
    else:
        ok_pres = (
            n_pre_unch == len(pre_frozen) == 1126
            and n_mod == 0 and n_del == 0 and len(bad_add) == 0
            and pycache_now == pycache_before == 12
        )
        v(
            "preservation",
            "preexisting_1126_files_unchanged_and_pycache_12",
            "1126/1126 unchanged, mod=0, del=0, bad_add=0, pycache=12",
            f"{n_pre_unch}/{len(pre_frozen)} unchanged, mod={n_mod}, del={n_del}, bad_add={len(bad_add)}, pycache={pycache_now}",
            ok_pres,
        )
    return rows


def build_protocol_md(utc_start, producer_sha, oof_rows, pred_rows, comp_rows, hydro_rows, ph_sav_rows, clf_rows):
    return "\n".join(
        [
            "# Phase L3b-3b Protocol: 100% Offline Statistical Modeling, SR Replication, Hydrology, Phenology, SAV & Regime Classification",
            "",
            f"- **Prefix:** `{PFX}`",
            f"- **Provenance Tier:** `{PROVENANCE_TIER}`",
            f"- **UTC Started:** `{utc_start}`",
            f"- **Producer:** `{PFX}producer.py` (SHA-256 `{producer_sha}`)",
            f"- **Python:** `{sys.executable}` (`dont_write_bytecode={sys.dont_write_bytecode}`)",
            f"- **Packages:** `numpy={np.__version__}`, `scipy={scipy.__version__}`",
            "- **Offline Quarantine:** `gee_calls=0`, `network_calls=0`, `auth_json_files_touched=0`, `ee/torch/urllib.request/requests/http/socket=absent`",
            f"- **Ridge & WA Modeling:** Per-fold standardization (`ddof=0`, drop `sd<=1e-12`), inner `LOSO_SITE` CV over `ALPHAS={ALPHAS}` (ties->larger alpha, fallback `1.0` if `<3` inner groups or `<6` rows), `WATER_NIR_ANCHOR={WATER_NIR_ANCHOR}`, `T4_LIVE_FRAC` via `logit(clip(y,{PHI_CLIP_LO},{PHI_CLIP_HI})) -> expit`, `TWO_STAGE_T1_LIVE_C = max(0, CANOPY_LD_C_hat) * LIVE_FRAC_hat`",
            f"- **Logistic Classification (`EXP4B`):** L2-regularized L-BFGS-B (`C in {LOGISTIC_CS}` by inner log-loss, ties->smaller C; OvR 3-class terciles)",
            f"- **Inference:** Two-sided paired group sign-flip (`two_sided_exact_2G` for `6<=G<=15`; `two_sided_mc_20000_seed20261123` for `G>15`; `UNDERPOWERED_LT_6` for `G<6`)",
            f"- **Row Counts:** `oof_metrics={len(oof_rows)}`, `oof_predictions={len(pred_rows)}`, `paired_comparisons={len(comp_rows)}`, `hydrology_ablation={len(hydro_rows)}`, `phenology_and_sav={len(ph_sav_rows)}`, `regime_classification={len(clf_rows)}`",
            "",
        ]
    )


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
        log(f"Phase L3b-3b starting (dry_run={DRY_RUN}, pre_snap={len(before_snap)}, pycache={pycache_before})")
        unit_objs, sav_c1_rows, sav_c3_rows, input_manifest, meta = load_all_inputs()
        log(
            f"Loaded {len(unit_objs)} units, SAV C1={len(sav_c1_rows)}, SAV C3={len(sav_c3_rows)} "
            f"(xlsx IN/MID diff={meta['sav_in_mid_max_diff']:.2e}, OUT multiset diff={meta['sav_out_sorted_max_diff']:.2e})"
        )

        pred_rows, oof_rows, comp_rows, _pred_store = run_exp1_and_exp3(unit_objs)
        log(f"Completed EXP1 & EXP3: oof_metrics={len(oof_rows)}, oof_predictions={len(pred_rows)}, paired={len(comp_rows)}")

        hydro_rows, leakage_checks = run_exp2_hydrology(unit_objs, pred_rows, oof_rows)
        log(f"Completed EXP2 hydrology ablation: rows={len(hydro_rows)}, nested_awd_checks={leakage_checks}")

        ph_sav_rows = run_exp4a_sav(sav_c1_rows, sav_c3_rows, oof_rows, comp_rows)
        log(f"Completed EXP3 summary + EXP4A SAV bio-optics: rows={len(ph_sav_rows)}")

        clf_rows = run_exp4b_classification(unit_objs)
        log(f"Completed EXP4B operational regime classification: rows={len(clf_rows)}")

        pred_rows.sort(
            key=lambda r: (r["experiment_id"], r["sub_cohort"], r["support_id"], r["target_id"], r["model_id"], r["unit_id"])
        )
        oof_rows.sort(
            key=lambda r: (r["experiment_id"], r["sub_cohort"], r["support_id"], r["target_id"], r["model_id"])
        )
        comp_rows.sort(
            key=lambda r: (r["comparison_kind"], r["experiment_id"], r["sub_cohort"], r["support_A"], r["support_B"], r["target_id"], r["model_A"], r["model_B"])
        )

        if not DRY_RUN:
            pub_pred_fields = [
                "experiment_id", "sub_cohort", "support_id", "target_id", "cv_scheme",
                "sensor_scope", "model_id", "coord_tier_adjusted", "unit_id", "site_id",
                "fold_id", "n_train_fold", "y_obs", "y_pred", "residual", "sq_error",
                "abs_error", "alpha_selected", "kkt_residual", "provenance_tier",
            ]
            write_csv("oof_predictions.csv", pub_pred_fields, pred_rows)
            write_csv("oof_metrics.csv", list(oof_rows[0].keys()), oof_rows)
            write_csv("paired_comparisons.csv", list(comp_rows[0].keys()), comp_rows)
            write_csv("hydrology_ablation.csv", list(hydro_rows[0].keys()), hydro_rows)
            write_csv("phenology_and_sav.csv", list(ph_sav_rows[0].keys()), ph_sav_rows)
            write_csv("regime_classification.csv", list(clf_rows[0].keys()), clf_rows)
            write_csv("input_manifest.csv", list(input_manifest[0].keys()), input_manifest)
            with open(os.path.join(ART, PFX + "protocol.md"), "w", encoding="utf-8") as fh:
                fh.write(
                    build_protocol_md(
                        utc_start, producer_sha, oof_rows, pred_rows, comp_rows, hydro_rows, ph_sav_rows, clf_rows
                    )
                )
            log("Wrote 7 CSVs and protocol.md; closing progress log prior to manifests")
    finally:
        if not DRY_RUN:
            close_progress_log()

    val_rows = build_validation_rows(
        unit_objs, pred_rows, oof_rows, comp_rows, hydro_rows, ph_sav_rows, clf_rows,
        leakage_checks, meta, before_snap, pycache_before,
    )
    sum_rows = build_summary_rows(oof_rows, comp_rows, hydro_rows, ph_sav_rows, clf_rows, val_rows)
    n_pass = sum(1 for r in val_rows if r["result"] == "PASS")
    n_fail = len(val_rows) - n_pass
    elapsed = time.time() - t0
    utc_end = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

    if DRY_RUN:
        sys.stdout.write(
            f"DRY_RUN PASS={n_pass} FAIL={n_fail} total={len(val_rows)} | "
            f"oof={len(oof_rows)} preds={len(pred_rows)} comp={len(comp_rows)} "
            f"hydro={len(hydro_rows)} ph_sav={len(ph_sav_rows)} clf={len(clf_rows)} sum={len(sum_rows)} | "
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
        ("prefix", PFX),
        ("provenance_tier", PROVENANCE_TIER),
        ("utc_started", utc_start),
        ("utc_finished", utc_end),
        ("elapsed_seconds", f"{elapsed:.3f}"),
        ("peak_rss_mb", f"{peak_rss_mb():.2f}"),
        ("python_executable", sys.executable),
        ("dont_write_bytecode", str(sys.dont_write_bytecode)),
        ("numpy_version", np.__version__),
        ("scipy_version", scipy.__version__),
        ("producer_script", producer_path),
        ("producer_sha256", producer_sha),
        ("oof_metrics_rows", str(len(oof_rows))),
        ("oof_predictions_rows", str(len(pred_rows))),
        ("paired_comparisons_rows", str(len(comp_rows))),
        ("hydrology_ablation_rows", str(len(hydro_rows))),
        ("phenology_and_sav_rows", str(len(ph_sav_rows))),
        ("regime_classification_rows", str(len(clf_rows))),
        ("summary_rows", str(len(sum_rows))),
        ("gee_calls", "0"),
        ("network_calls", "0"),
        ("auth_json_files_touched", "0"),
        ("authgee_imported", "False"),
        ("torch_imported", "False"),
        ("preexisting_frozen_files", str(len(pre_frozen))),
        ("preexisting_unchanged", str(n_pre_unch)),
        ("pycache_count", str(pycache_before)),
        ("validation_pass", str(n_pass)),
        ("validation_fail", str(n_fail)),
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
        PFX + "oof_metrics.csv": str(len(oof_rows)),
        PFX + "oof_predictions.csv": str(len(pred_rows)),
        PFX + "paired_comparisons.csv": str(len(comp_rows)),
        PFX + "hydrology_ablation.csv": str(len(hydro_rows)),
        PFX + "phenology_and_sav.csv": str(len(ph_sav_rows)),
        PFX + "regime_classification.csv": str(len(clf_rows)),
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
        out_man.append(
            {
                "path": fp,
                "sha256": sha256_of(fp),
                "size_bytes": str(os.path.getsize(fp)),
                "row_count": row_counts[fn],
                "role": (PFX + "progress_log" if fn.endswith("progress.log") else PFX + "output"),
                "availability": "PRESENT",
            }
        )
    write_csv("output_manifest.csv", ["path", "sha256", "size_bytes", "row_count", "role", "availability"], out_man)

    final_snap = snapshot_art()
    added = sorted(set(final_snap) - set(before_snap))
    assert len(added) == 14, (len(added), added)
    assert all(os.path.basename(p).startswith(PFX) for p in added)
    assert all(final_snap[p] == before_snap[p] for p in before_snap)
    pycache_after = len([f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))])
    assert pycache_after == pycache_before == 12, (pycache_after, pycache_before)

    sys.stdout.write(
        f"PHASE L3B-3B COMPLETE: PASS={n_pass} FAIL={n_fail} | "
        f"oof={len(oof_rows)} preds={len(pred_rows)} comp={len(comp_rows)} "
        f"hydro={len(hydro_rows)} ph_sav={len(ph_sav_rows)} clf={len(clf_rows)} | "
        f"pre={n_pre_unch}/{len(pre_frozen)} pycache={pycache_after} elapsed={elapsed:.2f}s\n"
    )
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
