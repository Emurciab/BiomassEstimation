#!/usr/bin/env python
"""Phase L3b-1: offline target, support, and 3 m sub-support reformulation (Step A1).

100% offline, deterministic, single foreground execution under `PFX = "phaseL3b1_r2_"`.
Reuses ONLY frozen local CSVs and `.npz` patch/SR archives; makes ZERO GEE/network
calls, ZERO `Auth/*.json` accesses, ZERO `ee`/`AuthGEE`/`AuthGEESTAs34`/`torch`
imports, and ZERO bytecode `.pyc` writes (`sys.dont_write_bytecode = True`).

All modeling, metric, comparison, and transfer outputs carry explicit
`provenance_tier = "POST_L3_REFORMULATED_PROSPECTIVE"` and `discovery_origin`
distinguishing diagnosis-motivated `T2_CANOPY_LD_* ~ M2_OLS_NIR` from
prospective reformulation tests.
"""
import sys

sys.dont_write_bytecode = True  # must precede all other imports

import collections  # noqa: E402
import csv  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402
import re  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
import pyproj  # noqa: E402
import shapely  # noqa: E402
import shapely.geometry as sg  # noqa: E402

PFX = "phaseL3b1_r2_"
ART = os.path.dirname(os.path.abspath(__file__))
DRY_RUN = "--dry-run" in sys.argv
PROVENANCE_TIER = "POST_L3_REFORMULATED_PROSPECTIVE"

TILE_DEG = 0.007
HALF = TILE_DEG / 2.0
SR10_N, SR20_N = 256, 128
S2_X0, S2_Y0 = 499980.0, 3000000.0
INDEX_DENOM_TOL = 1e-6
WATER_NIR_ANCHOR = 0.0205
PHI_CLIP_LO, PHI_CLIP_HI = 0.02, 0.98
LIT_C_LIVE, LIT_C_DEAD, LIT_C_SHOOT = 0.422, 0.449, 0.430
ALPHAS_RIDGE = [0.1, 1.0, 10.0, 100.0]

FWD = pyproj.Transformer.from_crs(4326, 32617, always_xy=True)
BACK = pyproj.Transformer.from_crs(32617, 4326, always_xy=True)

BRANCHES = [
    "PS_3m",
    "S2_10m",
    "S2_20m_COARSEST",
    "S2_3frame_B8A",
    "SR_3m_RGB",
    "SR_6m_COARSEST",
]
NIR_BRANCHES = [
    "PS_3m",
    "S2_10m",
    "S2_20m_COARSEST",
    "S2_3frame_B8A",
    "SR_6m_COARSEST",
]
RE_BRANCHES = ["S2_20m_COARSEST", "S2_3frame_B8A", "SR_6m_COARSEST"]

TARGETS_EXT = [
    "T1_LIVE_DRY",
    "T1_LIVE_C",
    "T2_CANOPY_LD_DRY",
    "T2_CANOPY_LD_C",
    "T3_TOTAL_AG_DRY",
    "T3_TOTAL_AG_C",
]
TARGETS_ALL = TARGETS_EXT + ["T4_LIVE_FRAC"]

BASE_INPUT_SPECS = [
    ("phaseL3_target_and_fold_table.csv", "105-unit L3 target, eligibility, and fold table"),
    ("phaseA_master_groundtruth.csv", "Authoritative multi-pool PHASE_F harvest mass and carbon"),
    ("phaseL0_component_links.csv", "PHASE_F source_row_id to master pflux_row links"),
    ("phaseK4_targetaudit_source_rows.csv", "K2 multi-pool harvest mass, carbon, and species rows"),
    ("phaseL2_r3_support_features.csv", "Frozen L2 support-aggregated bands and indices"),
    ("phaseL2_r3_unshifted_cell_weights.csv", "Frozen L2 S0 cell intersection weights and QA verdicts"),
    ("phaseL2_r3_asset_grid_manifest.csv", "Frozen L2 raster patch grid manifest for 500 windows"),
    ("phaseL2_r3_patches_ps_pf.npz", "Frozen L2 PlanetScope PHASE_F 3 m patches"),
    ("phaseL2_r3_patches_ps_k2.npz", "Frozen L2 PlanetScope K2 3 m patches"),
    ("phaseL2_r3_patches_s2_utm.npz", "Frozen L2 Sentinel-2 UTM 10 m and 20 m patches"),
    ("phaseH4_sr_inference_sanity_rows.csv", "Frozen H4 SR 10 m pixel-clip sanity values"),
    ("phaseD_s2extract_pixel_samples.csv", "Frozen S2 pixel polygon corner verification table"),
]

OUTPUT_FILES = [
    "multipool_targets_and_composites.csv",
    "subsupport_features.csv",
    "scale_geolocation_diagnostics.csv",
    "oof_predictions.csv",
    "oof_metrics.csv",
    "paired_comparisons.csv",
    "k2_transfer.csv",
    "summary.csv",
    "validation.csv",
    "input_manifest.csv",
    "preservation_manifest.csv",
    "run_metadata.csv",
    "output_manifest.csv",
    "protocol.md",
    "progress.log",
]


def log(msg):
    sys.stdout.write("%s %s\n" % (time.strftime("[%H:%M:%S]"), msg))
    sys.stdout.flush()


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def numfmt(v, nd=6):
    if v is None:
        return "NOT_APPLICABLE"
    if isinstance(v, (float, np.floating)) and (math.isnan(float(v)) or math.isinf(float(v))):
        return "NOT_APPLICABLE"
    return ("%." + str(nd) + "f") % float(v)


def jdump(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def sha256_of(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def snapshot_art():
    out = {}
    for root, _d, files in os.walk(ART):
        for fn in sorted(files):
            p = os.path.join(root, fn)
            if os.path.islink(p) or not os.path.isfile(p):
                continue
            out[p] = (sha256_of(p), os.path.getsize(p))
    return out


def preservation_rows(before, after):
    rows = []
    for p in sorted(set(before) | set(after)):
        b, a = before.get(p), after.get(p)
        st = ("UNCHANGED" if b == a else "MODIFIED") if (b and a) else ("DELETED" if b else "ADDED")
        rows.append({
            "path": p,
            "sha256_before": b[0] if b else "NOT_APPLICABLE",
            "size_before_bytes": str(b[1]) if b else "NOT_APPLICABLE",
            "sha256_after": a[0] if a else "NOT_APPLICABLE",
            "size_after_bytes": str(a[1]) if a else "NOT_APPLICABLE",
            "status": st,
            "scope_note": ("pre-existing regular file; symlinks excluded" if b else "created by this run"),
        })
    return rows


def peak_rss():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


LOG_SAVED_FDS = None


def open_progress_log(log_path):
    global LOG_SAVED_FDS
    if os.path.exists(log_path):
        raise FileExistsError("refusing to overwrite %s" % log_path)
    sys.stdout.flush()
    sys.stderr.flush()
    LOG_SAVED_FDS = (os.dup(1), os.dup(2))
    fd = os.open(log_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o664)
    os.dup2(fd, 1)
    os.dup2(fd, 2)
    os.close(fd)
    sys.stdout = open(1, "w", encoding="utf-8", buffering=1, closefd=False)
    sys.stderr = open(2, "w", encoding="utf-8", buffering=1, closefd=False)


def close_progress_log():
    global LOG_SAVED_FDS
    try:
        sys.stdout.flush()
        sys.stderr.flush()
    except Exception:
        pass
    if LOG_SAVED_FDS is None:
        return
    os.dup2(LOG_SAVED_FDS[0], 1)
    os.dup2(LOG_SAVED_FDS[1], 2)
    LOG_SAVED_FDS = None
    sys.stdout = open(1, "w", encoding="utf-8", buffering=1, closefd=False)
    sys.stderr = open(2, "w", encoding="utf-8", buffering=1, closefd=False)


def write_csv(name, fields, rows):
    path = os.path.join(ART, PFX + name)
    if os.path.exists(path):
        raise FileExistsError("refusing to overwrite %s" % path)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    return path


def rd_csv(name):
    with open(os.path.join(ART, name), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _logit(p):
    pc = min(max(float(p), PHI_CLIP_LO), PHI_CLIP_HI)
    return math.log(pc / (1.0 - pc))


def _expit(z):
    if z >= 0.0:
        e = math.exp(-z)
        return 1.0 / (1.0 + e)
    e = math.exp(z)
    return e / (1.0 + e)


def _rankdata(arr):
    a = np.asarray(arr, dtype=float)
    n = len(a)
    order = np.argsort(a, kind="mergesort")
    sa = a[order]
    ranks = np.empty(n, dtype=float)
    i = 0
    while i < n:
        j = i + 1
        while j < n and sa[j] == sa[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    return ranks


def spearman_rho(a, b):
    if len(a) < 3 or len(a) != len(b):
        return None
    ra = _rankdata(a) - np.mean(_rankdata(a))
    rb = _rankdata(b) - np.mean(_rankdata(b))
    d = math.sqrt(float((ra ** 2).sum()) * float((rb ** 2).sum()))
    return None if d < 1e-15 else float((ra * rb).sum() / d)


def pearson_r(a, b):
    if len(a) < 3 or len(a) != len(b):
        return None
    xa = np.asarray(a, dtype=float) - np.mean(a)
    xb = np.asarray(b, dtype=float) - np.mean(b)
    d = math.sqrt(float((xa ** 2).sum()) * float((xb ** 2).sum()))
    return None if d < 1e-15 else float((xa * xb).sum() / d)


def discovery_origin_of(target_id, model_id):
    if target_id in ("T2_CANOPY_LD_DRY", "T2_CANOPY_LD_C") and model_id == "M2_OLS_NIR":
        return "DIAGNOSIS_MOTIVATED_T2_NIR"
    return "PROSPECTIVE_REFORMULATION_TEST"


# --------------------------------------------------------------------------- #
# 1. Input loading & multi-pool target reconciliation
# --------------------------------------------------------------------------- #
def parse_pixel(p):
    m = re.fullmatch(r"T17RNK_c(\d+)_r(\d+)", p)
    if not m:
        raise ValueError("unparsable pixel %s" % p)
    return int(m.group(1)), int(m.group(2))


def sr_tile(pixel, polys):
    x0, y0 = polys[pixel]
    clon, clat = BACK.transform(x0 + 5.0, y0 + 5.0)
    return (clon - HALF, clat - HALF, clat + HALF, TILE_DEG / SR10_N, TILE_DEG / SR20_N, x0, y0)


def sr_quad(tile, i, j, cs):
    lon0, lat0 = tile[0], tile[1]
    c = [
        (lon0 + i * cs, lat0 + j * cs),
        (lon0 + (i + 1) * cs, lat0 + j * cs),
        (lon0 + (i + 1) * cs, lat0 + (j + 1) * cs),
        (lon0 + i * cs, lat0 + (j + 1) * cs),
    ]
    return [FWD.transform(lon, lat) for lon, lat in c]


def sr_val(arr, i, row_top, c):
    return float(arr[arr.shape[0] - 1 - row_top, i, c])


def load_all_inputs():
    R = {}
    R["tgt"] = rd_csv("phaseL3_target_and_fold_table.csv")
    R["tgt_by_id"] = {r["eval_id"]: r for r in R["tgt"]}
    R["links"] = {
        r["source_row_id"]: r["master_pflux_row"]
        for r in rd_csv("phaseL0_component_links.csv")
        if r["cohort"] == "PHASE_F" and r["master_pflux_row"]
    }
    R["master"] = rd_csv("phaseA_master_groundtruth.csv")
    R["k4s"] = rd_csv("phaseK4_targetaudit_source_rows.csv")
    R["l2_sup"] = {}
    R["l2_sup_all_s0"] = []
    for r in rd_csv("phaseL2_r3_support_features.csv"):
        if r["shift_id"] == "S0":
            R["l2_sup"][(r["eval_id"], r["product_branch"], r["support_id"])] = r
            R["l2_sup_all_s0"].append(r)
    R["cw"] = collections.defaultdict(list)
    for r in rd_csv("phaseL2_r3_unshifted_cell_weights.csv"):
        if r["shift_id"] == "S0":
            R["cw"][(r["eval_id"], r["product_branch"], r["support_id"])].append(r)

    agm = rd_csv("phaseL2_r3_asset_grid_manifest.csv")
    R["ps_patches"] = collections.defaultdict(list)
    R["s2_patches"] = {}
    for r in agm:
        if r["sensor_family"] == "PS_3m":
            m = re.search(r"origin \(([^,]+), ([^)]+)\)", r["note"])
            if not m:
                raise ValueError("missing origin in note: %s" % r["note"])
            ox, oy = float(m.group(1)), float(m.group(2))
            c0, r0 = int(r["patch_col_start"]), int(r["patch_row_start"])
            tr = [float(x) for x in r["native_transform"].split(";")]
            r["_gx0"] = ox - c0 * tr[0]
            r["_gy0"] = oy + r0 * abs(tr[4])
            r["_dx"] = tr[0]
            r["_dy"] = abs(tr[4])
            R["ps_patches"][r["asset_id"]].append(r)
        elif r["sensor_family"] in ("S2_10m", "S2_20m"):
            R["s2_patches"][r["patch_id"]] = r

    R["arcs"] = {
        "phaseL2_r3_patches_ps_pf.npz": np.load(os.path.join(ART, "phaseL2_r3_patches_ps_pf.npz")),
        "phaseL2_r3_patches_ps_k2.npz": np.load(os.path.join(ART, "phaseL2_r3_patches_ps_k2.npz")),
        "phaseL2_r3_patches_s2_utm.npz": np.load(os.path.join(ART, "phaseL2_r3_patches_s2_utm.npz")),
    }

    polys = {}
    for r in rd_csv("phaseD_s2extract_pixel_samples.csv"):
        v = [float(x) for x in r["transform_10m"].replace(";", " ").split()]
        polys[r["s2_location_pixel_id"]] = (
            round(v[2] + int(r["pixel_col_10m"]) * v[0], 4),
            round(v[5] + (int(r["pixel_row_10m"]) + 1) * v[4], 4),
        )
    for r in R["tgt"]:
        p = r["pixel"]
        if p not in polys:
            c10, r10 = parse_pixel(p)
            polys[p] = (round(S2_X0 + c10 * 10.0, 4), round(S2_Y0 - (r10 + 1) * 10.0, 4))
    R["polys"] = polys

    R["h4rows"] = {}
    sr_keys = set()
    for r in rd_csv("phaseH4_sr_inference_sanity_rows.csv"):
        sr_keys.add((r["pixel"], r["target"]))
        if r["model"] == "primary":
            R["h4rows"][(r["pixel"], r["target"], r["band"])] = float(r["sr_pixel"])
    # Also ensure every S2_3frame_B8A READY target pixel-date is included
    for (eid, br, sid), srow in R["l2_sup"].items():
        if br == "SR_3m_RGB" and srow["primary_100pct_pass"] == "True":
            px = R["tgt_by_id"][eid]["pixel"]
            td = R["l2_sup"][(eid, "S2_20m_COARSEST", sid)]["asset_or_seq_id"][:8]
            sr_keys.add((px, td))
    R["sr_keys"] = sorted(sr_keys)
    R["sr_files"] = ["phaseH4_sr_out_%s_%s_primary.npz" % k for k in R["sr_keys"]]
    R["sr_arrays"] = {}
    for k, fn in zip(R["sr_keys"], R["sr_files"]):
        z = np.load(os.path.join(ART, fn))
        R["sr_arrays"][k] = (z["sr10"], z["sr20"])
    return R


def build_multipool_targets(R):
    """Build 76 verified quadrat multi-pool targets (60 PF + 16 K2) + composites."""
    by_master_key = collections.defaultdict(list)
    for m in R["master"]:
        by_master_key[(m["STA"], m["CELL"], m["SITE"], m["subsite_derived"], m["date"])].append(m)
    k4_by_u = collections.defaultdict(list)
    for r in R["k4s"]:
        k4_by_u[r["unit_id"]].append(r)

    q_records = {}
    reconcile_errors = []
    for r in R["tgt"]:
        st = r["target_status"]
        if st not in ("INCLUDED_TYPHA_CANDIDATE", "K2_TYPHA_DESCRIPTIVE_TRANSFER"):
            continue
        eid = r["eval_id"]
        if st == "INCLUDED_TYPHA_CANDIDATE":
            key = (r["STA"], r["cell"], r["site"], r["quadrat"], r["harvest_date"])
            ms = by_master_key[key]
            ty = {m["COMPONENT"]: m for m in ms if m["SPECIES"] == "Typha domingensis"}
            if not all(c in ty for c in ("LIVE LEAVES", "DEAD LEAVES", "SHOOTBASE")):
                reconcile_errors.append((eid, "missing PF components"))
                continue
            for c in ("LIVE LEAVES", "DEAD LEAVES", "SHOOTBASE"):
                m = ty[c]
                if not (m["status_mass"] == "VERIFIED" and m["status_chem"] == "VERIFIED" and m["status_carbon"] == "VERIFIED"):
                    reconcile_errors.append((eid, "unverified PF %s" % c))
            mp = R["links"].get(r["source_row_id"])
            if ty["LIVE LEAVES"]["pflux_row"] != mp:
                reconcile_errors.append((eid, "link mismatch"))
            ld = float(ty["LIVE LEAVES"]["dry_g_m2"])
            lc = float(ty["LIVE LEAVES"]["carbon_gC_m2"])
            dd = float(ty["DEAD LEAVES"]["dry_g_m2"])
            dc = float(ty["DEAD LEAVES"]["carbon_gC_m2"])
            sd = float(ty["SHOOTBASE"]["dry_g_m2"])
            sc = float(ty["SHOOTBASE"]["carbon_gC_m2"])
            nt_ag = sum(
                float(m["dry_g_m2"])
                for m in ms
                if m["SPECIES"] != "Typha domingensis" and m["COMPONENT"] not in ("RHIZOMES", "ROOTS")
            )
            if abs(ld - float(r["dry_g_m2"])) > 1e-6 or abs(lc - float(r["carbon_gC_m2"])) > 1e-6:
                reconcile_errors.append((eid, "PF L3 mismatch"))
        else:
            rows_u = k4_by_u[r["source_unit_id"]]
            ty = {x["component_original"]: x for x in rows_u if x["species_original"] == "Typha domingensis"}
            if not all(c in ty for c in ("LIVE LEAVES", "DEAD LEAVES", "SHOOTBASE")):
                reconcile_errors.append((eid, "missing K2 components"))
                continue
            for c in ("LIVE LEAVES", "DEAD LEAVES", "SHOOTBASE"):
                x = ty[c]
                if not (x["status_mass"] == "VERIFIED" and x["status_chem"] == "VERIFIED" and x["status_carbon"] == "VERIFIED"):
                    reconcile_errors.append((eid, "unverified K2 %s" % c))
            ld = float(ty["LIVE LEAVES"]["dry_g_m2_documented"])
            lc = float(ty["LIVE LEAVES"]["carbon_gC_m2_documented"])
            dd = float(ty["DEAD LEAVES"]["dry_g_m2_documented"])
            dc = float(ty["DEAD LEAVES"]["carbon_gC_m2_documented"])
            sd = float(ty["SHOOTBASE"]["dry_g_m2_documented"])
            sc = float(ty["SHOOTBASE"]["carbon_gC_m2_documented"])
            nt_ag = sum(
                float(x["dry_g_m2_documented"])
                for x in rows_u
                if x["species_original"] != "Typha domingensis" and x["pool"] in ("LIVE_AG", "DEAD_AG")
            )
            if abs(ld - float(r["dry_g_m2"])) > 1e-6 or abs(lc - float(r["carbon_gC_m2"])) > 1e-6:
                reconcile_errors.append((eid, "K2 L3 mismatch"))

        can_d = ld + dd
        can_c = lc + dc
        tot_d = can_d + sd
        tot_c = can_c + sc
        phi = ld / can_d
        phi_c = min(max(phi, PHI_CLIP_LO), PHI_CLIP_HI)
        q_records[eid] = dict(
            row_level="QUADRAT",
            composite_scope="QUADRAT",
            record_id=eid,
            cohort=r["cohort"],
            STA=r["STA"],
            cell=r["cell"],
            site=r["site"],
            harvest_date=r["harvest_date"],
            campaign_id="%s_%s" % (r["STA"], r["harvest_date"][:7]),
            site_id="%s|%s|%s" % (r["STA"], r["cell"], r["site"]),
            site_date_id="%s|%s|%s|%s" % (r["STA"], r["cell"], r["site"], r["harvest_date"]),
            m_quadrats=1,
            member_eval_ids=[eid],
            E0=float(r["E0_utm_m"]),
            N0=float(r["N0_utm_m"]),
            pixel=r["pixel"],
            multiple_species_key=r["multiple_species_key"],
            el_E5=(r["el_E5_pf_1date_c10"] == "True"),
            el_E1=(r["el_E1_pf4way_c10"] == "True"),
            el_E4=(r["el_E4_pf_rgb3way_c10"] == "True"),
            el_PF60=(r["target_status"] == "INCLUDED_TYPHA_CANDIDATE"),
            el_K2_ALL16=(r["target_status"] == "K2_TYPHA_DESCRIPTIVE_TRANSFER"),
            el_K2_MONO12=(r["target_status"] == "K2_TYPHA_DESCRIPTIVE_TRANSFER" and r["multiple_species_key"] == "NO"),
            live_dry=ld,
            dead_dry=dd,
            shootbase_dry=sd,
            live_c=lc,
            dead_c=dc,
            shootbase_c=sc,
            T1_LIVE_DRY=ld,
            T1_LIVE_C=lc,
            T2_CANOPY_LD_DRY=can_d,
            T2_CANOPY_LD_C=can_c,
            T2_CANOPY_LD_C_LIT=LIT_C_LIVE * ld + LIT_C_DEAD * dd,
            T3_TOTAL_AG_DRY=tot_d,
            T3_TOTAL_AG_C=tot_c,
            T4_LIVE_FRAC=phi,
            T4_LIVE_FRAC_CLIPPED=phi_c,
            T4_LIVE_FRAC_LOGIT=_logit(phi_c),
            nontarget_ag_dry=nt_ag,
            fold_E1_loco_c10=r["fold_E1_loco_c10"],
            fold_E1_loso_site=r["fold_E1_loso_site"],
            verification_status="VERIFIED_ALL_POOLS",
        )
    assert not reconcile_errors, reconcile_errors
    assert len(q_records) == 76, len(q_records)

    # Composite scopes
    scopes = [
        ("PF60_ALL", [k for k, v in q_records.items() if v["el_PF60"]], 1),
        ("E5_15SD", [k for k, v in q_records.items() if v["el_E5"]], 1),
        ("E1_ALL12SD", [k for k, v in q_records.items() if v["el_E1"]], 1),
        ("E1_MGE2_10SD", [k for k, v in q_records.items() if v["el_E1"]], 2),
        ("E4_14SD", [k for k, v in q_records.items() if v["el_E4"]], 1),
        ("K2_ALL3SD", [k for k, v in q_records.items() if v["el_K2_ALL16"]], 1),
        ("K2_MONO3SD", [k for k, v in q_records.items() if v["el_K2_MONO12"]], 1),
        ("K2_MIXED1SD", [k for k, v in q_records.items() if v["el_K2_ALL16"] and not v["el_K2_MONO12"]], 1),
    ]
    comp_records = {}
    for sc_name, eids, min_m in scopes:
        by_sd = collections.defaultdict(list)
        for e in sorted(eids):
            by_sd[q_records[e]["site_date_id"]].append(e)
        comp_records[sc_name] = {}
        for sd_id in sorted(by_sd):
            members = sorted(by_sd[sd_id])
            if len(members) < min_m:
                continue
            m0 = q_records[members[0]]
            ld = float(np.mean([q_records[e]["live_dry"] for e in members]))
            dd = float(np.mean([q_records[e]["dead_dry"] for e in members]))
            sd = float(np.mean([q_records[e]["shootbase_dry"] for e in members]))
            lc = float(np.mean([q_records[e]["live_c"] for e in members]))
            dc = float(np.mean([q_records[e]["dead_c"] for e in members]))
            sc = float(np.mean([q_records[e]["shootbase_c"] for e in members]))
            can_d = ld + dd
            can_c = lc + dc
            tot_d = can_d + sd
            tot_c = can_c + sc
            # Mass-consistent composite live fraction so phi * M_canopy == M_live
            phi = ld / can_d
            phi_c = min(max(phi, PHI_CLIP_LO), PHI_CLIP_HI)
            nt_ag = float(np.mean([q_records[e]["nontarget_ag_dry"] for e in members]))
            comp_records[sc_name][sd_id] = dict(
                row_level="COMPOSITE_SITE_DATE",
                composite_scope=sc_name,
                record_id=sd_id,
                cohort=m0["cohort"],
                STA=m0["STA"],
                cell=m0["cell"],
                site=m0["site"],
                harvest_date=m0["harvest_date"],
                campaign_id=m0["campaign_id"],
                site_id=m0["site_id"],
                site_date_id=sd_id,
                m_quadrats=len(members),
                member_eval_ids=members,
                el_E5=all(q_records[e]["el_E5"] for e in members),
                el_E1=all(q_records[e]["el_E1"] for e in members),
                el_E4=all(q_records[e]["el_E4"] for e in members),
                el_PF60=all(q_records[e]["el_PF60"] for e in members),
                el_K2_ALL16=all(q_records[e]["el_K2_ALL16"] for e in members),
                el_K2_MONO12=all(q_records[e]["el_K2_MONO12"] for e in members),
                live_dry=ld,
                dead_dry=dd,
                shootbase_dry=sd,
                live_c=lc,
                dead_c=dc,
                shootbase_c=sc,
                T1_LIVE_DRY=ld,
                T1_LIVE_C=lc,
                T2_CANOPY_LD_DRY=can_d,
                T2_CANOPY_LD_C=can_c,
                T2_CANOPY_LD_C_LIT=LIT_C_LIVE * ld + LIT_C_DEAD * dd,
                T3_TOTAL_AG_DRY=tot_d,
                T3_TOTAL_AG_C=tot_c,
                T4_LIVE_FRAC=phi,
                T4_LIVE_FRAC_CLIPPED=phi_c,
                T4_LIVE_FRAC_LOGIT=_logit(phi_c),
                nontarget_ag_dry=nt_ag,
                verification_status="VERIFIED_COMPOSITE_MEAN",
            )
    return q_records, comp_records


# --------------------------------------------------------------------------- #
# 2. Exact C10 / P0 cell band extraction & sub-support features
# --------------------------------------------------------------------------- #
def _get_s2_cell_vals(R, pixel, scene, col20, row20, is10=False, col10=None, row10=None):
    p_c10, p_r10 = parse_pixel(pixel)
    c20_c, r20_c = p_c10 // 2, p_r10 // 2
    tag = "S2_c20_%d_r20_%d_%s" % (c20_c, r20_c, scene[:8])
    m10 = R["s2_patches"][tag + "_10m"]
    m20 = R["s2_patches"][tag + "_20m"]
    s2_utm = R["arcs"]["phaseL2_r3_patches_s2_utm.npz"]
    p10, p20 = m10["archive_key_prefix"], m20["archive_key_prefix"]
    c0_10, r0_10 = int(m10["patch_col_start"]), int(m10["patch_row_start"])
    c0_20, r0_20 = int(m20["patch_col_start"]), int(m20["patch_row_start"])
    if is10:
        ri, cj = row10 - r0_10, col10 - c0_10
        return {
            "blue": float(s2_utm[p10 + "B2"][ri, cj]) / 1e4,
            "green": float(s2_utm[p10 + "B3"][ri, cj]) / 1e4,
            "red": float(s2_utm[p10 + "B4"][ri, cj]) / 1e4,
            "nir": float(s2_utm[p10 + "B8"][ri, cj]) / 1e4,
            "re": None,
        }
    ii, jj = row20 - r0_20, col20 - c0_20
    bs, gs, rs = [], [], []
    for dc in (0, 1):
        for dr in (0, 1):
            ri, cj = (2 * row20 + dr) - r0_10, (2 * col20 + dc) - c0_10
            bs.append(float(s2_utm[p10 + "B2"][ri, cj]) / 1e4)
            gs.append(float(s2_utm[p10 + "B3"][ri, cj]) / 1e4)
            rs.append(float(s2_utm[p10 + "B4"][ri, cj]) / 1e4)
    return {
        "blue": float(np.mean(bs)),
        "green": float(np.mean(gs)),
        "red": float(np.mean(rs)),
        "re": float(s2_utm[p20 + "B5"][ii, jj]) / 1e4,
        "nir": float(s2_utm[p20 + "B8A"][ii, jj]) / 1e4,
    }


def _weighted_stats(vals, weights, nonneg_cv=True):
    """Weighted mean, std, cv, p10, p50, p90, iqr via midpoint weighted CDF."""
    v = np.asarray(vals, dtype=float)
    w = np.asarray(weights, dtype=float)
    w = w / np.sum(w)
    mu = float(np.sum(w * v))
    var = float(np.sum(w * (v - mu) ** 2))
    sd = math.sqrt(max(0.0, var))
    if nonneg_cv:
        cv = sd / max(mu, 1e-6)
    else:
        cv = sd / max(abs(mu), 1e-6)
    if len(v) == 1:
        p10 = p50 = p90 = float(v[0])
    else:
        order = np.argsort(v, kind="mergesort")
        vs = v[order]
        ws = w[order]
        cdf = np.cumsum(ws) - 0.5 * ws
        p10 = float(np.interp(0.10, cdf, vs))
        p50 = float(np.interp(0.50, cdf, vs))
        p90 = float(np.interp(0.90, cdf, vs))
    return {
        "mean": mu,
        "std": sd,
        "cv": cv,
        "p10": p10,
        "p50": p50,
        "p90": p90,
        "iqr": p90 - p10,
    }


def _find_ps_patch(R, eid, asset):
    trow = R["tgt_by_id"][eid]
    E0, N0 = float(trow["E0_utm_m"]), float(trow["N0_utm_m"])
    cands = []
    for m in R["ps_patches"][asset]:
        cc = math.floor((E0 - m["_gx0"]) / m["_dx"])
        rc = math.floor((m["_gy0"] - N0) / m["_dy"])
        if int(m["patch_col_start"]) == cc - 20 and int(m["patch_row_start"]) == rc - 20:
            cands.append(m)
    assert len(cands) == 1, (eid, asset, len(cands))
    return cands[0]


def extract_cell_vectors(R, eid, br, sid):
    """Return list of (col, row, w, vals_dict) for PASS cells of (eid, br, sid)."""
    srow = R["l2_sup"][(eid, br, sid)]
    if srow["primary_100pct_pass"] != "True":
        return None
    cells = [c for c in R["cw"][(eid, br, sid)] if c["cell_quality_category"] == "PASS"]
    assert cells, (eid, br, sid)
    pixel = R["tgt_by_id"][eid]["pixel"]
    asset = srow["asset_or_seq_id"]
    ps_patch = _find_ps_patch(R, eid, asset) if br == "PS_3m" else None
    tile = sr_tile(pixel, R["polys"]) if br == "SR_6m_COARSEST" else None
    sr_tgt = None
    if br in ("SR_3m_RGB", "SR_6m_COARSEST"):
        sr_tgt = R["l2_sup"][(eid, "S2_20m_COARSEST", sid)]["asset_or_seq_id"][:8]
        sr10, sr20 = R["sr_arrays"][(pixel, sr_tgt)]
    out = []
    for c in cells:
        w = float(c["intended_weight_frac"])
        col, row = int(c["cell_col"]), int(c["cell_row"])
        if br == "PS_3m":
            arc = R["arcs"][ps_patch["archive_npz_file"]]
            pfx = ps_patch["archive_key_prefix"]
            ri = row - int(ps_patch["patch_row_start"])
            cj = col - int(ps_patch["patch_col_start"])
            vals = {
                "blue": float(arc[pfx + "B1"][ri, cj]) / 1e4,
                "green": float(arc[pfx + "B2"][ri, cj]) / 1e4,
                "red": float(arc[pfx + "B3"][ri, cj]) / 1e4,
                "nir": float(arc[pfx + "B4"][ri, cj]) / 1e4,
                "re": None,
            }
        elif br == "S2_10m":
            vals = _get_s2_cell_vals(R, pixel, asset, None, None, is10=True, col10=col, row10=row)
        elif br == "S2_20m_COARSEST":
            vals = _get_s2_cell_vals(R, pixel, asset, col, row, is10=False)
        elif br == "S2_3frame_B8A":
            vs = [_get_s2_cell_vals(R, pixel, sc, col, row, is10=False) for sc in asset.split(";")]
            vals = {k: float(np.mean([v[k] for v in vs])) for k in ("blue", "green", "red", "re", "nir")}
        elif br == "SR_3m_RGB":
            vals = {
                "blue": sr_val(sr10, col, row, 0),
                "green": sr_val(sr10, col, row, 1),
                "red": sr_val(sr10, col, row, 2),
                "re": None,
                "nir": None,
            }
        elif br == "SR_6m_COARSEST":
            poly = sg.Polygon(sr_quad(tile, col, SR20_N - 1 - row, tile[4]))
            fines = []
            for dc in (0, 1):
                for dr in (0, 1):
                    fi, frt = 2 * col + dc, 2 * row + dr
                    fpoly = sg.Polygon(sr_quad(tile, fi, SR10_N - 1 - frt, tile[3]))
                    if fpoly.intersects(poly):
                        fa = fpoly.intersection(poly).area
                        if fa > 1e-12:
                            fines.append((fa, fi, frt))
            fwsum = sum(f[0] for f in fines)
            vals = {
                "blue": sum(f[0] * sr_val(sr10, f[1], f[2], 0) for f in fines) / fwsum,
                "green": sum(f[0] * sr_val(sr10, f[1], f[2], 1) for f in fines) / fwsum,
                "red": sum(f[0] * sr_val(sr10, f[1], f[2], 2) for f in fines) / fwsum,
                "re": sr_val(sr20, col, row, 0),
                "nir": sr_val(sr20, col, row, 1),
            }
        else:
            raise ValueError("unknown branch %s" % br)
        out.append((col, row, w, vals))
    return out


def compute_subsupport_dict(cells, br, srow_l2):
    """Compute weighted bands, sub-support quantiles/CV, f_veg_nir, and indices."""
    ws = np.array([c[2] for c in cells], dtype=float)
    wsum = float(np.sum(ws))
    wn = ws / wsum

    # Mean bands
    bands = {}
    for b in ("blue", "green", "red", "re", "nir"):
        vs = [c[3][b] for c in cells]
        if vs[0] is None:
            bands[b] = None
        else:
            bands[b] = float(np.sum(wn * np.asarray(vs, dtype=float)))

    # Hard check against frozen L2 support features
    max_diff = 0.0
    for b in ("blue", "green", "red", "re", "nir"):
        if bands[b] is not None:
            max_diff = max(max_diff, abs(bands[b] - float(srow_l2[b + "_refl"])))

    # Sub-support red stats (all 6 branches have red)
    red_st = _weighted_stats([c[3]["red"] for c in cells], wn, nonneg_cv=True)

    # Sub-support vari stats (cell-level vari)
    vari_cells = []
    vari_w = []
    for _col, _row, w, v in cells:
        d = v["green"] + v["red"] - v["blue"]
        if abs(d) >= INDEX_DENOM_TOL:
            vari_cells.append((v["green"] - v["red"]) / d)
            vari_w.append(w)
    if len(vari_cells) == len(cells):
        vari_st = _weighted_stats(vari_cells, np.asarray(vari_w, dtype=float), nonneg_cv=False)
    else:
        vari_st = None

    # Sub-support nir stats + vegetated fraction
    if bands["nir"] is not None:
        nir_st = _weighted_stats([c[3]["nir"] for c in cells], wn, nonneg_cv=True)
        veg_mask = []
        for _col, _row, _w, v in cells:
            d_ndwi = v["green"] + v["nir"]
            if abs(d_ndwi) >= INDEX_DENOM_TOL:
                ndwi_c = (v["green"] - v["nir"]) / d_ndwi
                is_veg = (v["nir"] > 0.08) and (ndwi_c < 0.15)
            else:
                is_veg = False
            veg_mask.append(is_veg)
        veg_ws = [c[2] for c, ok in zip(cells, veg_mask) if ok]
        veg_nirs = [c[3]["nir"] for c, ok in zip(cells, veg_mask) if ok]
        f_veg_nir = float(sum(veg_ws) / wsum)
        nir_veg_only_mean = (
            float(np.sum(np.asarray(veg_ws) * np.asarray(veg_nirs)) / sum(veg_ws))
            if veg_ws
            else bands["nir"]
        )
    else:
        nir_st = None
        f_veg_nir = None
        nir_veg_only_mean = None

    # Ratio indices AFTER band aggregation
    g, r, b_v, nir_v, re_v = (
        bands["green"],
        bands["red"],
        bands["blue"],
        bands["nir"],
        bands["re"],
    )
    vd_vari = g + r - b_v
    vari_agg = ((g - r) / vd_vari) if abs(vd_vari) >= INDEX_DENOM_TOL else None
    exg_agg = 2.0 * g - r - b_v

    if nir_v is not None:
        d1 = nir_v + r
        d2 = g + nir_v
        ndvi = ((nir_v - r) / d1) if abs(d1) >= INDEX_DENOM_TOL else None
        ndwi = ((g - nir_v) / d2) if abs(d2) >= INDEX_DENOM_TOL else None
        dvi = nir_v - r
        d_evi = nir_v + 2.4 * r + 1.0
        evi2 = (2.5 * (nir_v - r) / d_evi) if abs(d_evi) >= INDEX_DENOM_TOL else None
        if ndvi is not None and srow_l2["ndvi"] != "NOT_APPLICABLE":
            max_diff = max(max_diff, abs(ndvi - float(srow_l2["ndvi"])))
        if ndwi is not None and srow_l2["ndwi_mcfeeters"] != "NOT_APPLICABLE":
            max_diff = max(max_diff, abs(ndwi - float(srow_l2["ndwi_mcfeeters"])))
    else:
        ndvi = ndwi = dvi = evi2 = None

    if re_v is not None and nir_v is not None:
        d_re = nir_v + re_v
        ndre = ((nir_v - re_v) / d_re) if abs(d_re) >= INDEX_DENOM_TOL else None
        ci_re = nir_v / max(re_v, 1e-6) - 1.0
        psri = (r - b_v) / max(re_v, 1e-6)
    else:
        ndre = ci_re = psri = None

    feat = {
        "n_pass_cells": len(cells),
        "w_pass": float(srow_l2["w_pass"]),
        "max_abs_band_diff_vs_l2": max_diff,
        "blue_refl": bands["blue"],
        "green_refl": bands["green"],
        "red_refl": bands["red"],
        "re_refl": bands["re"],
        "nir_refl": bands["nir"],
        "nir_std": nir_st["std"] if nir_st else None,
        "nir_cv": nir_st["cv"] if nir_st else None,
        "nir_p10": nir_st["p10"] if nir_st else None,
        "nir_p50": nir_st["p50"] if nir_st else None,
        "nir_p90": nir_st["p90"] if nir_st else None,
        "nir_iqr": nir_st["iqr"] if nir_st else None,
        "red_std": red_st["std"],
        "red_cv": red_st["cv"],
        "red_p10": red_st["p10"],
        "red_p50": red_st["p50"],
        "red_p90": red_st["p90"],
        "red_iqr": red_st["iqr"],
        "vari_mean": vari_st["mean"] if vari_st else None,
        "vari_std": vari_st["std"] if vari_st else None,
        "vari_p10": vari_st["p10"] if vari_st else None,
        "vari_p50": vari_st["p50"] if vari_st else None,
        "vari_p90": vari_st["p90"] if vari_st else None,
        "vari_iqr": vari_st["iqr"] if vari_st else None,
        "f_veg_nir": f_veg_nir,
        "nir_veg_only_mean": nir_veg_only_mean,
        "ndvi": ndvi,
        "ndwi_mcfeeters": ndwi,
        "dvi": dvi,
        "evi2": evi2,
        "vari": vari_agg,
        "exg": exg_agg,
        "ndre": ndre,
        "ci_re": ci_re,
        "psri": psri,
    }
    return feat


NUMERIC_FEAT_KEYS = [
    "blue_refl", "green_refl", "red_refl", "re_refl", "nir_refl",
    "nir_std", "nir_cv", "nir_p10", "nir_p50", "nir_p90", "nir_iqr",
    "red_std", "red_cv", "red_p10", "red_p50", "red_p90", "red_iqr",
    "vari_mean", "vari_std", "vari_p10", "vari_p50", "vari_p90", "vari_iqr",
    "f_veg_nir", "nir_veg_only_mean",
    "ndvi", "ndwi_mcfeeters", "dvi", "evi2", "vari", "exg",
    "ndre", "ci_re", "psri",
]


def extract_all_subsupport(R, q_records, comp_records):
    """Verify 100% of passing L2 S0 rows and build quadrat + composite features."""
    gate_max_diff = {br: 0.0 for br in BRANCHES}
    gate_checked = {br: 0 for br in BRANCHES}
    c10_gate_max_diff = {br: 0.0 for br in BRANCHES}
    c10_gate_checked = {br: 0 for br in BRANCHES}
    q_feats = {}
    q_cells_raw = {}

    for srow in R["l2_sup_all_s0"]:
        eid = srow["eval_id"]
        br = srow["product_branch"]
        sid = srow["support_id"]
        if sid not in ("C10", "P0") or srow["primary_100pct_pass"] != "True":
            continue
        cells = extract_cell_vectors(R, eid, br, sid)
        feat = compute_subsupport_dict(cells, br, srow)
        d = feat["max_abs_band_diff_vs_l2"]
        gate_max_diff[br] = max(gate_max_diff[br], d)
        gate_checked[br] += 1
        if sid == "C10":
            c10_gate_max_diff[br] = max(c10_gate_max_diff[br], d)
            c10_gate_checked[br] += 1
        if eid in q_records:
            q_feats[(eid, br, sid)] = feat
            q_cells_raw[(eid, br, sid)] = cells

    # Hard Validation Gate (<= 1e-6 across 100% of evaluated C10@S0 and P0@S0 rows)
    for br in BRANCHES:
        assert gate_checked[br] > 0, br
        assert c10_gate_checked[br] > 0, br
        assert gate_max_diff[br] <= 1e-6, (br, gate_max_diff[br])

    # Composite subsupport features (unweighted mean of member quadrats)
    c_feats = {}
    for sc_name, sd_map in comp_records.items():
        for sd_id, crec in sd_map.items():
            members = crec["member_eval_ids"]
            for sid in ("C10", "P0"):
                for br in BRANCHES:
                    if not all((e, br, sid) in q_feats for e in members):
                        continue
                    cf = {"n_pass_cells": sum(q_feats[(e, br, sid)]["n_pass_cells"] for e in members)}
                    cf["w_pass"] = float(np.mean([q_feats[(e, br, sid)]["w_pass"] for e in members]))
                    cf["max_abs_band_diff_vs_l2"] = None
                    # Unique spatial cells union count across member quadrats
                    uniq_cells = set()
                    for e in members:
                        for col, row, _w, _v in q_cells_raw[(e, br, sid)]:
                            uniq_cells.add((col, row))
                    cf["n_unique_c10_cells_composite"] = len(uniq_cells)
                    for k in NUMERIC_FEAT_KEYS:
                        vals = [q_feats[(e, br, sid)][k] for e in members]
                        if vals[0] is None:
                            cf[k] = None
                        else:
                            assert all(v is not None for v in vals), (sc_name, sd_id, br, k)
                            cf[k] = float(np.mean(vals))
                    c_feats[(sc_name, sd_id, br, sid)] = cf

    return q_feats, c_feats, q_cells_raw, {
        "gate_max_diff": gate_max_diff,
        "gate_checked": gate_checked,
        "c10_gate_max_diff": c10_gate_max_diff,
        "c10_gate_checked": c10_gate_checked,
    }


# --------------------------------------------------------------------------- #
# 3. Scale & geolocation diagnostics (B5 collision, variogram, ANOVA, overlap)
# --------------------------------------------------------------------------- #
def build_scale_diagnostics(R, q_records, comp_records, q_feats, c_feats, q_cells_raw):
    rows = []
    pf60_ids = sorted(e for e, r in q_records.items() if r["el_PF60"])
    k2_ids = sorted(e for e, r in q_records.items() if r["el_K2_ALL16"])
    diag_targets = ["T1_LIVE_DRY", "T2_CANOPY_LD_DRY", "T2_CANOPY_LD_C", "T3_TOTAL_AG_DRY"]

    # 1. P0 Pixel Collisions across 400/100/36/9/9 m2 on PF60
    p0_cell = {}
    for (eid, br, sid), cells in R["cw"].items():
        if sid == "P0" and cells:
            p0_cell[(eid, br)] = (cells[0]["asset_or_seq_id"], int(cells[0]["cell_col"]), int(cells[0]["cell_row"]))
    grid_areas = {
        "S2_20m_COARSEST": 400.0,
        "S2_10m": 100.0,
        "SR_6m_COARSEST": 36.0,
        "SR_3m_RGB": 9.0,
        "PS_3m": 9.0,
    }
    for br in ("S2_20m_COARSEST", "S2_10m", "SR_6m_COARSEST", "SR_3m_RGB", "PS_3m"):
        for tid in diag_targets:
            grps = collections.defaultdict(list)
            for eid in pf60_ids:
                asset, col, row = p0_cell[(eid, br)]
                if br.startswith("SR_"):
                    s2_d = R["l2_sup"][(eid, "S2_20m_COARSEST", "P0")]["asset_or_seq_id"][:8]
                    key = (q_records[eid]["pixel"], s2_d, col, row)
                else:
                    key = (asset, col, row)
                grps[key].append(q_records[eid][tid])
            ys = np.array([q_records[e][tid] for e in pf60_ids], dtype=float)
            tot_ss = float(np.sum((ys - np.mean(ys)) ** 2))
            w_ss = sum(float(np.sum((np.array(v) - np.mean(v)) ** 2)) for v in grps.values())
            tot_sd = float(np.std(ys, ddof=1))
            rmse_floor = math.sqrt(w_ss / len(pf60_ids))
            rows.append({
                "diag_kind": "P0_PIXEL_COLLISION",
                "scope": "PF60",
                "target_id": tid,
                "product_branch": br,
                "grouping_or_bin": "P0_CELL_AREA_%.0FM2" % grid_areas[br],
                "n_units": len(pf60_ids),
                "n_groups_or_pairs": len(grps),
                "metric_1_name": "collision_frac",
                "metric_1_val": numfmt(1.0 - len(grps) / len(pf60_ids), 6),
                "metric_2_name": "ss_within_over_ss_tot",
                "metric_2_val": numfmt(w_ss / tot_ss, 6),
                "metric_3_name": "rmse_floor_g",
                "metric_3_val": numfmt(rmse_floor, 4),
                "metric_4_name": "tot_sd_g",
                "metric_4_val": numfmt(tot_sd, 4),
                "note": "pixel_area_m2=%.0f; unique_p0=%d/60" % (grid_areas[br], len(grps)),
                "provenance_tier": PROVENANCE_TIER,
            })

    # 2. Empirical Variogram (<3m, 3-6m, 6-15m, 15-200m) within site-date
    bins = [("<3m", 0.0, 3.0), ("3-6m", 3.0, 6.0), ("6-15m", 6.0, 15.0), ("15-200m", 15.0, 200.0)]
    for sc_name, ids in (("PF60", pf60_ids), ("K2_16", k2_ids)):
        by_sd = collections.defaultdict(list)
        for e in ids:
            by_sd[q_records[e]["site_date_id"]].append(e)
        for tid in diag_targets:
            for bname, lo, hi in bins:
                dists, adiffs, sqdiffs = [], [], []
                for _sd, eids in sorted(by_sd.items()):
                    for i in range(len(eids)):
                        for j in range(i + 1, len(eids)):
                            a, b = q_records[eids[i]], q_records[eids[j]]
                            d = math.hypot(a["E0"] - b["E0"], a["N0"] - b["N0"])
                            if lo <= d < hi:
                                dv = a[tid] - b[tid]
                                dists.append(d)
                                adiffs.append(abs(dv))
                                sqdiffs.append(dv * dv)
                if dists:
                    semivar = 0.5 * float(np.mean(sqdiffs))
                    loc_sd = math.sqrt(semivar)
                    rows.append({
                        "diag_kind": "EMPIRICAL_VARIOGRAM",
                        "scope": sc_name,
                        "target_id": tid,
                        "product_branch": "FIELD_QUADRAT_025M2",
                        "grouping_or_bin": bname,
                        "n_units": len(ids),
                        "n_groups_or_pairs": len(dists),
                        "metric_1_name": "abs_diff_median",
                        "metric_1_val": numfmt(float(np.median(adiffs)), 4),
                        "metric_2_name": "abs_diff_mean",
                        "metric_2_val": numfmt(float(np.mean(adiffs)), 4),
                        "metric_3_name": "local_sd",
                        "metric_3_val": numfmt(loc_sd, 4),
                        "metric_4_name": "dist_median_m",
                        "metric_4_val": numfmt(float(np.median(dists)), 4),
                        "note": "semivariance=%.2f; dist_range=[%.2f,%.2f]" % (semivar, min(dists), max(dists)),
                        "provenance_tier": PROVENANCE_TIER,
                    })

    # 3. ANOVA Variance Decomposition by site and site_date
    anova_scopes = [
        ("PF60", pf60_ids),
        ("E5", sorted(e for e, r in q_records.items() if r["el_E5"])),
        ("E1", sorted(e for e, r in q_records.items() if r["el_E1"])),
        ("E4", sorted(e for e, r in q_records.items() if r["el_E4"])),
        ("K2_16", k2_ids),
    ]
    for sc_name, ids in anova_scopes:
        for grp_key in ("site_id", "site_date_id"):
            grps = collections.defaultdict(list)
            for e in ids:
                grps[q_records[e][grp_key]].append(e)
            for tid in TARGETS_ALL:
                ys = np.array([q_records[e][tid] for e in ids], dtype=float)
                tot_ss = float(np.sum((ys - np.mean(ys)) ** 2))
                ss_w = sum(
                    float(np.sum((np.array([q_records[e][tid] for e in es]) - np.mean([q_records[e][tid] for e in es])) ** 2))
                    for es in grps.values()
                )
                N, K = len(ids), len(grps)
                ms_w = ss_w / max(N - K, 1)
                ms_b = (tot_ss - ss_w) / max(K - 1, 1)
                n0 = (N - sum(len(es) ** 2 for es in grps.values()) / N) / max(K - 1, 1)
                s2_w = max(0.0, ms_w)
                s2_b = max(0.0, (ms_b - s2_w) / max(n0, 1e-12))
                r2_anova = s2_b / max(s2_b + s2_w, 1e-18)
                rows.append({
                    "diag_kind": "ANOVA_VARIANCE_DECOMPOSITION",
                    "scope": sc_name,
                    "target_id": tid,
                    "product_branch": "FIELD_QUADRAT_025M2",
                    "grouping_or_bin": grp_key,
                    "n_units": N,
                    "n_groups_or_pairs": K,
                    "metric_1_name": "ss_within_over_ss_tot",
                    "metric_1_val": numfmt(ss_w / tot_ss, 6),
                    "metric_2_name": "r2_max_between_ss",
                    "metric_2_val": numfmt(1.0 - ss_w / tot_ss, 6),
                    "metric_3_name": "sigma2_within",
                    "metric_3_val": numfmt(s2_w, 4),
                    "metric_4_name": "r2_oracle_anova",
                    "metric_4_val": numfmt(r2_anova, 6),
                    "note": "sigma2_between=%.4f; rmse_floor=%.4f" % (s2_b, math.sqrt(ss_w / N)),
                    "provenance_tier": PROVENANCE_TIER,
                })

    # 4. C10 spatial overlap within site-dates & unweighted mean vs cell-union comparison
    for sc_name, ids in (("PF60", pf60_ids), ("E5", sorted(e for e, r in q_records.items() if r["el_E5"])),
                         ("E1", sorted(e for e, r in q_records.items() if r["el_E1"])),
                         ("K2_16", k2_ids)):
        by_sd = collections.defaultdict(list)
        for e in ids:
            by_sd[q_records[e]["site_date_id"]].append(e)
        ov_pairs, tot_pairs = 0, 0
        for _sd, es in sorted(by_sd.items()):
            for i in range(len(es)):
                for j in range(i + 1, len(es)):
                    tot_pairs += 1
                    if math.hypot(q_records[es[i]]["E0"] - q_records[es[j]]["E0"],
                                  q_records[es[i]]["N0"] - q_records[es[j]]["N0"]) <= 20.0 + 1e-6:
                        ov_pairs += 1
        for br in ("PS_3m", "S2_10m", "S2_20m_COARSEST"):
            if sc_name == "E1" and br == "S2_10m":
                continue
            if sc_name == "K2_16" and br != "PS_3m":
                continue
            nir_diffs, sum_cells, uniq_cells_tot = [], 0, 0
            for sd, es in sorted(by_sd.items()):
                if not all((e, br, "C10") in q_cells_raw for e in es):
                    continue
                cell_nir = {}
                for e in es:
                    for col, row, _w, v in q_cells_raw[(e, br, "C10")]:
                        cell_nir[(col, row)] = v["nir"]
                sum_cells += sum(q_feats[(e, br, "C10")]["n_pass_cells"] for e in es)
                uniq_cells_tot += len(cell_nir)
                mean_q_nir = float(np.mean([q_feats[(e, br, "C10")]["nir_refl"] for e in es]))
                union_nir = float(np.mean(list(cell_nir.values())))
                nir_diffs.append(abs(mean_q_nir - union_nir))
            if nir_diffs:
                rows.append({
                    "diag_kind": "COMPOSITE_C10_PIXEL_OVERLAP",
                    "scope": sc_name,
                    "target_id": "SPECTRAL_NIR",
                    "product_branch": br,
                    "grouping_or_bin": "SITE_DATE_COMPOSITE",
                    "n_units": len(ids),
                    "n_groups_or_pairs": len(by_sd),
                    "metric_1_name": "c10_overlap_pair_frac",
                    "metric_1_val": numfmt(ov_pairs / max(tot_pairs, 1), 6),
                    "metric_2_name": "uniq_over_sum_cells_ratio",
                    "metric_2_val": numfmt(uniq_cells_tot / max(sum_cells, 1), 6),
                    "metric_3_name": "mean_vs_union_nir_med_abs_diff",
                    "metric_3_val": numfmt(float(np.median(nir_diffs)), 6),
                    "metric_4_name": "mean_vs_union_nir_max_abs_diff",
                    "metric_4_val": numfmt(float(max(nir_diffs)), 6),
                    "note": "overlapping_pairs=%d/%d; uniq_cells=%d sum_cells=%d" % (
                        ov_pairs, tot_pairs, uniq_cells_tot, sum_cells),
                    "provenance_tier": PROVENANCE_TIER,
                })

    rows.sort(key=lambda r: (
        r["diag_kind"], r["scope"], r["target_id"], r["product_branch"], r["grouping_or_bin"]
    ))
    return rows


# --------------------------------------------------------------------------- #
# 4. Closed-form solvers (M0, OLS, M3 Water-Anchored, weighted Ridge + inner CV)
# --------------------------------------------------------------------------- #
def weighted_ridge_solve(Z, z, alpha, w=None):
    """Weighted closed-form Ridge with weighted standardization & KKT residual."""
    n = Z.shape[0]
    wn = np.ones(n, dtype=float) if w is None else (np.asarray(w, dtype=float) * (n / float(np.sum(w))))
    wsum = float(np.sum(wn))
    mu = np.sum(wn[:, None] * Z, axis=0) / wsum
    var = np.sum(wn[:, None] * (Z - mu) ** 2, axis=0) / wsum
    sd = np.maximum(np.sqrt(np.maximum(var, 0.0)), 1e-12)
    Zs = (Z - mu) / sd
    zc = float(np.sum(wn * z) / wsum)
    A = Zs.T @ (wn[:, None] * Zs) + float(alpha) * np.eye(Z.shape[1])
    b = Zs.T @ (wn * (z - zc))
    beta = np.linalg.solve(A, b)
    kkt = float(np.max(np.abs(A @ beta - b)))
    return beta, zc, mu, sd, kkt


def predict_linear(Zte, beta, zc, mu, sd):
    return ((Zte - mu) / sd) @ beta + zc


def fit_predict_linear_family(Ztr, ztr, Zte, inner_groups, model_id, wtr=None, inner_alphas=ALPHAS_RIDGE):
    """Fit M0, OLS (alpha=0), or inner-CV Ridge strictly inside training fold."""
    n_tr = Ztr.shape[0]
    wn = np.ones(n_tr, dtype=float) if wtr is None else (np.asarray(wtr, dtype=float) * (n_tr / float(np.sum(wtr))))
    if model_id.startswith("M0_FOLD_MEAN"):
        zc = float(np.sum(wn * ztr) / np.sum(wn))
        return (
            np.full(n_tr, zc, dtype=float),
            np.full(Zte.shape[0], zc, dtype=float),
            {"alpha": None, "kkt": 0.0, "intercept": zc, "coefs": None},
        )
    if model_id in ("M1_OLS_NDVI", "M1_OLS_VARI", "M2_OLS_NIR"):
        beta, zc, mu, sd, kkt = weighted_ridge_solve(Ztr, ztr, 0.0, w=wn)
        return (
            predict_linear(Ztr, beta, zc, mu, sd),
            predict_linear(Zte, beta, zc, mu, sd),
            {"alpha": 0.0, "kkt": kkt, "intercept": zc, "coefs": beta, "mu": mu, "sd": sd},
        )
    # Ridge family with leak-free inner-group CV
    gs = sorted(set(inner_groups))
    assert len(gs) >= 2, gs
    splits = []
    for g in gs:
        m = np.array([q == g for q in inner_groups], dtype=bool)
        splits.append((Ztr[~m], ztr[~m], wn[~m], Ztr[m], ztr[m], wn[m]))
    best = None
    for a in inner_alphas:
        w_err, w_tot = 0.0, 0.0
        for Zi_tr, zi_tr, wi_tr, Zi_va, zi_va, wi_va in splits:
            beta_i, zc_i, mu_i, sd_i, _k = weighted_ridge_solve(Zi_tr, zi_tr, a, w=wi_tr)
            pred_va = predict_linear(Zi_va, beta_i, zc_i, mu_i, sd_i)
            w_err += float(np.sum(wi_va * (zi_va - pred_va) ** 2))
            w_tot += float(np.sum(wi_va))
        key = (w_err / max(w_tot, 1e-18), -float(a))
        if best is None or key < best[0]:
            best = (key, a)
    alpha_star = best[1]
    beta, zc, mu, sd, kkt = weighted_ridge_solve(Ztr, ztr, alpha_star, w=wn)
    return (
        predict_linear(Ztr, beta, zc, mu, sd),
        predict_linear(Zte, beta, zc, mu, sd),
        {"alpha": alpha_star, "kkt": kkt, "intercept": zc, "coefs": beta, "mu": mu, "sd": sd},
    )


def fit_predict_m3_water_anchored(nir_tr, y_tr, nir_te, wtr=None):
    """M3_WATER_ANCHORED_NIR: y_hat = max(0, beta * max(0, nir - 0.0205)), beta >= 0."""
    n_tr = len(nir_tr)
    wn = np.ones(n_tr, dtype=float) if wtr is None else (np.asarray(wtr, dtype=float) * (n_tr / float(np.sum(wtr))))
    u_tr = np.maximum(0.0, np.asarray(nir_tr, dtype=float) - WATER_NIR_ANCHOR)
    u_te = np.maximum(0.0, np.asarray(nir_te, dtype=float) - WATER_NIR_ANCHOR)
    A = float(np.sum(wn * (u_tr ** 2)))
    b = float(np.sum(wn * u_tr * np.asarray(y_tr, dtype=float)))
    beta = max(0.0, b / A) if A > 1e-18 else 0.0
    kkt = abs(A * beta - b) if beta > 0.0 else max(0.0, b - A * beta)
    return (
        np.maximum(0.0, beta * u_tr),
        np.maximum(0.0, beta * u_te),
        {"alpha": None, "kkt": kkt, "intercept": 0.0, "coefs": np.array([beta])},
    )


# --------------------------------------------------------------------------- #
# 5. Exact 2^G sign-flip randomization & ANOVA weights
# --------------------------------------------------------------------------- #
_PERM_SIGNS_CACHE = {}


def _signs_for_g(G):
    if G not in _PERM_SIGNS_CACHE:
        masks = np.arange(1 << G, dtype=np.int32)[:, None]
        bits = (masks >> np.arange(G, dtype=np.int32)[None, :]) & 1
        _PERM_SIGNS_CACHE[G] = np.where(bits == 1, -1.0, 1.0)
    return _PERM_SIGNS_CACHE[G]


def perm_p(delta):
    """Exact two-sided 2^G sign-flip p-value on group mean deltas."""
    keys = sorted(delta)
    G = len(keys)
    if G < 1 or G > 20:
        return None, G
    vec = np.array([delta[k] for k in keys], dtype=float)
    signs = _signs_for_g(G)
    means = np.abs((signs @ vec) / float(G))
    obs = float(means[0])  # signs[0] == [+1, ..., +1] ensures identity masks tie cleanly
    tol = max(1e-12, 1e-12 * float(np.mean(np.abs(vec))))
    hit = int(np.sum(means >= obs - tol))
    return hit / float(1 << G), G


def compute_fold_anova_weights(q_records, train_sds):
    """Strictly training-fold ANOVA variance components & precision weights."""
    K = len(train_sds)
    m_list = [len(train_sds[sd]) for sd in train_sds]
    N = sum(m_list)
    all_y = [q_records[e]["val"] for sd in train_sds for e in train_sds[sd]]
    y_grand = float(np.mean(all_y))
    ss_w = 0.0
    ss_b = 0.0
    for sd in sorted(train_sds):
        ys = [q_records[e]["val"] for e in train_sds[sd]]
        ym = float(np.mean(ys))
        ss_w += sum((y - ym) ** 2 for y in ys)
        ss_b += len(ys) * (ym - y_grand) ** 2
    ms_w = ss_w / max(N - K, 1)
    ms_b = ss_b / max(K - 1, 1)
    s2_w = max(0.0, ms_w)
    n0 = (N - sum(m * m for m in m_list) / float(N)) / max(K - 1, 1)
    s2_b = max(0.0, (ms_b - s2_w) / max(n0, 1e-12))
    weights = {}
    for sd in sorted(train_sds):
        m = float(len(train_sds[sd]))
        denom = s2_w + m * s2_b
        weights[sd] = (m / denom) if denom > 1e-18 else 1.0
    return weights, s2_w, s2_b


def fold_assignment(items, cv_scheme):
    """Deterministic fold map for site, site-date, campaign, or C10 cluster."""
    if cv_scheme == "LOSO_SITE":
        keys = sorted({it["site_id"] for it in items})
        lab = {k: "ST%02d" % (i + 1) for i, k in enumerate(keys)}
        return {it["id"]: lab[it["site_id"]] for it in items}
    if cv_scheme == "LOSD_SITE_DATE":
        keys = sorted({it["site_date_id"] for it in items})
        lab = {k: "SD%02d" % (i + 1) for i, k in enumerate(keys)}
        return {it["id"]: lab[it["site_date_id"]] for it in items}
    if cv_scheme == "LODO_CAMPAIGN":
        keys = sorted({it["campaign_id"] for it in items})
        lab = {k: "CP%02d" % (i + 1) for i, k in enumerate(keys)}
        return {it["id"]: lab[it["campaign_id"]] for it in items}
    if cv_scheme == "LOCO_C10_CLUSTER":
        # Use frozen L3 fold_E1_loco_c10 when all items are E1 quadrats
        return {it["id"]: it["fold_loco"] for it in items}
    raise ValueError("unknown cv_scheme %s" % cv_scheme)


# --------------------------------------------------------------------------- #
# 6. Benchmark runners (B1..B5)
# --------------------------------------------------------------------------- #
def predictors_of(model_id, branch, is_rgb_b3=False):
    if model_id.startswith("M0_FOLD_MEAN"):
        return []
    if model_id == "M1_OLS_NDVI":
        return ["ndvi"]
    if model_id == "M1_OLS_VARI":
        return ["vari"]
    if model_id == "M2_OLS_NIR":
        return ["nir_refl"]
    if model_id == "M3_WATER_ANCHORED_NIR":
        return ["nir_refl"]
    if model_id == "M4a_TEXTURE_P90_CV":
        return ["vari_p90", "red_cv"] if is_rgb_b3 else ["nir_p90", "nir_cv"]
    if model_id == "M4b_HURDLE_VEG_COVER":
        return ["nir_veg_only_mean", "f_veg_nir"]
    if model_id == "M5a_RE_NIR_PSRI":
        return ["nir_refl", "psri"]
    if model_id == "M5b_RE_NDRE_PSRI":
        return ["ndre", "psri"]
    if model_id == "M6_STAGE2_NDVI_NIR":
        return ["ndvi", "nir_refl"]
    if model_id == "M6_STAGE2_NDVI_PSRI":
        return ["ndvi", "psri"]
    raise ValueError(model_id)


def models_for_benchmark(bench_id, branch, target_id):
    if bench_id == "B3_COMPOSITE_E4_RGB3WAY":
        if target_id in TARGETS_EXT:
            return ["M0_FOLD_MEAN", "M1_OLS_VARI", "M4a_TEXTURE_P90_CV"]
        return ["M0_FOLD_MEAN", "M1_OLS_VARI"]
    if bench_id == "B5_ABLATION_E1_C10_VS_E2_P0":
        return ["M0_FOLD_MEAN", "M1_OLS_NDVI", "M2_OLS_NIR", "M3_WATER_ANCHORED_NIR"]
    is_b4 = bench_id.startswith("B4_HIERARCHICAL")
    m0s = ["M0_FOLD_MEAN_UNWEIGHTED", "M0_FOLD_MEAN_PRECISION_WEIGHTED"] if is_b4 else ["M0_FOLD_MEAN"]
    if target_id == "T4_LIVE_FRAC":
        out = m0s + ["M1_OLS_NDVI", "M2_OLS_NIR", "M6_STAGE2_NDVI_NIR"]
        if branch in RE_BRANCHES:
            out.extend(["M6_STAGE2_NDVI_PSRI", "M5b_RE_NDRE_PSRI"])
        return out
    out = m0s + [
        "M1_OLS_NDVI",
        "M2_OLS_NIR",
        "M3_WATER_ANCHORED_NIR",
        "M4a_TEXTURE_P90_CV",
        "M4b_HURDLE_VEG_COVER",
    ]
    if branch in RE_BRANCHES:
        out.extend(["M5a_RE_NIR_PSRI", "M5b_RE_NDRE_PSRI"])
    if target_id == "T1_LIVE_DRY":
        out.extend(["M6_COMP_M2_S2NIR", "M6_COMP_M3_S2NIR"])
        if branch in RE_BRANCHES:
            out.extend(["M6_COMP_M2_S2PSRI", "M6_COMP_M3_S2PSRI"])
    elif target_id in ("T1_LIVE_C", "T2_CANOPY_LD_C"):
        out.extend([
            "M6_COMP_M2_S2NIR_LITCF",
            "M6_COMP_M2_S2NIR_FOLDCF",
            "M6_COMP_M3_S2NIR_LITCF",
            "M6_COMP_M3_S2NIR_FOLDCF",
        ])
        if branch in RE_BRANCHES:
            out.extend([
                "M6_COMP_M2_S2PSRI_LITCF",
                "M6_COMP_M2_S2PSRI_FOLDCF",
                "M6_COMP_M3_S2PSRI_LITCF",
                "M6_COMP_M3_S2PSRI_FOLDCF",
            ])
    return out


def _fit_single_fold(tr_items, te_items, target_id, branch, model_id, is_rgb_b3, wtr=None, inner_key="site_id"):
    """Fit one model on training items and predict on test items."""
    y_tr = np.array([it["targets"][target_id] for it in tr_items], dtype=float)
    y_te = np.array([it["targets"][target_id] for it in te_items], dtype=float)
    inner_g = [it[inner_key] for it in tr_items]

    # Two-stage compositional models
    if model_id.startswith("M6_COMP_"):
        parts = model_id.split("_")
        # e.g., M6_COMP_M2_S2NIR or M6_COMP_M2_S2NIR_LITCF
        s1_mode = parts[2]  # M2 or M3
        s2_mode = parts[3]  # S2NIR or S2PSRI
        cf_mode = parts[4] if len(parts) > 4 else "NONE"
        s2_cols = ["ndvi", "nir_refl"] if s2_mode == "S2NIR" else ["ndvi", "psri"]
        y_can_tr = np.array([it["targets"]["T2_CANOPY_LD_DRY"] for it in tr_items], dtype=float)
        z_phi_tr = np.array([it["targets"]["T4_LIVE_FRAC_LOGIT"] for it in tr_items], dtype=float)
        Z2_tr = np.array([[it["feats"][c] for c in s2_cols] for it in tr_items], dtype=float)
        Z2_te = np.array([[it["feats"][c] for c in s2_cols] for it in te_items], dtype=float)
        if s1_mode == "M2":
            Z1_tr = np.array([[it["feats"]["nir_refl"]] for it in tr_items], dtype=float)
            Z1_te = np.array([[it["feats"]["nir_refl"]] for it in te_items], dtype=float)
            _, can_hat, info1 = fit_predict_linear_family(Z1_tr, y_can_tr, Z1_te, inner_g, "M2_OLS_NIR", wtr=wtr)
        else:
            n_tr = np.array([it["feats"]["nir_refl"] for it in tr_items], dtype=float)
            n_te = np.array([it["feats"]["nir_refl"] for it in te_items], dtype=float)
            _, can_hat, info1 = fit_predict_m3_water_anchored(n_tr, y_can_tr, n_te, wtr=wtr)
        _, z_phi_hat, info2 = fit_predict_linear_family(Z2_tr, z_phi_tr, Z2_te, inner_g, "RIDGE_S2", wtr=wtr)
        can_pos = np.maximum(0.0, can_hat)
        phi_hat = np.array([_expit(float(z)) for z in z_phi_hat], dtype=float)
        m_live_hat = phi_hat * can_pos
        m_dead_hat = (1.0 - phi_hat) * can_pos
        if target_id == "T1_LIVE_DRY":
            yhat = m_live_hat
        else:
            if cf_mode == "LITCF":
                c_l, c_d = LIT_C_LIVE, LIT_C_DEAD
            else:
                wn = np.ones(len(tr_items), dtype=float) if wtr is None else np.asarray(wtr, dtype=float)
                c_l = float(np.sum(wn * np.array([it["live_c"] for it in tr_items])) /
                            np.sum(wn * np.array([it["live_dry"] for it in tr_items])))
                c_d = float(np.sum(wn * np.array([it["dead_c"] for it in tr_items])) /
                            np.sum(wn * np.array([it["dead_dry"] for it in tr_items])))
            if target_id == "T1_LIVE_C":
                yhat = c_l * m_live_hat
            elif target_id == "T2_CANOPY_LD_C":
                yhat = c_l * m_live_hat + c_d * m_dead_hat
            else:
                raise ValueError(target_id)
        kkt = max(info1["kkt"], info2["kkt"])
        return y_te, yhat, {"alpha": info2["alpha"], "kkt": kkt}

    # Logit-space modeling for T4_LIVE_FRAC
    if target_id == "T4_LIVE_FRAC":
        if model_id.startswith("M0_FOLD_MEAN"):
            wn = np.ones(len(tr_items), dtype=float) if wtr is None else np.asarray(wtr, dtype=float)
            phi_bar = float(np.sum(wn * y_tr) / np.sum(wn))
            return y_te, np.full(len(te_items), phi_bar, dtype=float), {"alpha": None, "kkt": 0.0}
        z_tr = np.array([it["targets"]["T4_LIVE_FRAC_LOGIT"] for it in tr_items], dtype=float)
        cols = predictors_of(model_id, branch, is_rgb_b3=is_rgb_b3)
        Ztr = np.array([[it["feats"][c] for c in cols] for it in tr_items], dtype=float)
        Zte = np.array([[it["feats"][c] for c in cols] for it in te_items], dtype=float)
        _, z_hat, info = fit_predict_linear_family(Ztr, z_tr, Zte, inner_g, model_id, wtr=wtr)
        yhat = np.array([_expit(float(z)) for z in z_hat], dtype=float)
        return y_te, yhat, info

    # Standard extensive models
    if model_id.startswith("M0_FOLD_MEAN"):
        wn = np.ones(len(tr_items), dtype=float) if wtr is None else np.asarray(wtr, dtype=float)
        ybar = float(np.sum(wn * y_tr) / np.sum(wn))
        return y_te, np.full(len(te_items), ybar, dtype=float), {"alpha": None, "kkt": 0.0}
    if model_id == "M3_WATER_ANCHORED_NIR":
        n_tr = np.array([it["feats"]["nir_refl"] for it in tr_items], dtype=float)
        n_te = np.array([it["feats"]["nir_refl"] for it in te_items], dtype=float)
        _, yhat, info = fit_predict_m3_water_anchored(n_tr, y_tr, n_te, wtr=wtr)
        return y_te, yhat, info
    cols = predictors_of(model_id, branch, is_rgb_b3=is_rgb_b3)
    Ztr = np.array([[it["feats"][c] for c in cols] for it in tr_items], dtype=float)
    Zte = np.array([[it["feats"][c] for c in cols] for it in te_items], dtype=float)
    _, yhat, info = fit_predict_linear_family(Ztr, y_tr, Zte, inner_g, model_id, wtr=wtr)
    return y_te, yhat, info


def _compute_metrics(preds, m0_map, r2_max_oracle=None, r2_anova_oracle=None):
    ys = np.array([p["_y"] for p in preds], dtype=float)
    ps = np.array([p["_p"] for p in preds], dtype=float)
    base = np.array([m0_map[p["record_id"]] for p in preds], dtype=float)
    gs = collections.defaultdict(list)
    for i, p in enumerate(preds):
        gs[p["fold_id"]].append(i)
    n = len(preds)
    rmse = math.sqrt(float(np.mean((ys - ps) ** 2)))
    mae = float(np.mean(np.abs(ys - ps)))
    mean_y = float(np.mean(ys))
    sse0 = float(np.sum((ys - base) ** 2))
    r2_oof = None if sse0 <= 1e-15 else 1.0 - float(np.sum((ys - ps) ** 2)) / sse0
    dm = {g: float(np.mean((ys[idx] - ps[idx]) ** 2) - np.mean((ys[idx] - base[idx]) ** 2)) for g, idx in gs.items()}
    da = {g: float(np.mean(np.abs(ys[idx] - ps[idx])) - np.mean(np.abs(ys[idx] - base[idx]))) for g, idx in gs.items()}
    G = len(gs)
    model_id = preds[0]["model_id"]
    if model_id == "M0_FOLD_MEAN" or model_id == "M0_FOLD_MEAN_UNWEIGHTED":
        inf = "NOT_APPLICABLE_M0_FOLD_MEAN"
        pm = pa = None
    elif G >= 6:
        inf = "EXACT_2POW_G_RANDOMIZATION"
        pm, _ = perm_p(dm)
        pa, _ = perm_p(da)
    else:
        inf = "NOT_APPLICABLE_LT_6_GROUPS"
        pm = pa = None
    r2_vs_or = None
    if r2_max_oracle is not None and r2_oof is not None and r2_max_oracle > 1e-12:
        r2_vs_or = r2_oof / r2_max_oracle
    return {
        "n_units": n,
        "n_groups": G,
        "inferential_status": inf,
        "rmse_pooled": rmse,
        "rel_rmse_pct": (None if abs(mean_y) < 1e-15 else 100.0 * rmse / mean_y),
        "mae_pooled": mae,
        "bias_pooled": float(np.mean(ps - ys)),
        "r2_oof_vs_fold_mean": r2_oof,
        "r2_max_between_oracle": r2_max_oracle,
        "r2_vs_oracle": r2_vs_or,
        "r2_oracle_anova": r2_anova_oracle,
        "rmse_group_equal": float(np.mean([math.sqrt(float(np.mean((ys[idx] - ps[idx]) ** 2))) for idx in gs.values()])),
        "mae_group_equal": float(np.mean([float(np.mean(np.abs(ys[idx] - ps[idx]))) for idx in gs.values()])),
        "spearman_rho_oof": spearman_rho(ys, ps),
        "pearson_r_oof": pearson_r(ys, ps),
        "n_negative_preds": int(np.sum(ps < 0.0)),
        "p_exact_vs_m0_mse": pm,
        "p_exact_vs_m0_mae": pa,
        "max_kkt_residual": max(p["_kkt"] for p in preds),
        "_y_map": {p["record_id"]: p["_y"] for p in preds},
        "_p_map": {p["record_id"]: p["_p"] for p in preds},
        "_f_map": {p["record_id"]: p["fold_id"] for p in preds},
        "_ids": [p["record_id"] for p in preds],
    }


def _make_item(rec, feats):
    return {
        "id": rec["record_id"],
        "site_id": rec["site_id"],
        "site_date_id": rec["site_date_id"],
        "campaign_id": rec["campaign_id"],
        "fold_loco": rec.get("fold_E1_loco_c10", "NOT_APPLICABLE"),
        "live_dry": rec["live_dry"],
        "dead_dry": rec["dead_dry"],
        "live_c": rec["live_c"],
        "dead_c": rec["dead_c"],
        "targets": {
            "T1_LIVE_DRY": rec["T1_LIVE_DRY"],
            "T1_LIVE_C": rec["T1_LIVE_C"],
            "T2_CANOPY_LD_DRY": rec["T2_CANOPY_LD_DRY"],
            "T2_CANOPY_LD_C": rec["T2_CANOPY_LD_C"],
            "T3_TOTAL_AG_DRY": rec["T3_TOTAL_AG_DRY"],
            "T3_TOTAL_AG_C": rec["T3_TOTAL_AG_C"],
            "T4_LIVE_FRAC": rec["T4_LIVE_FRAC"],
            "T4_LIVE_FRAC_LOGIT": rec["T4_LIVE_FRAC_LOGIT"],
        },
        "feats": feats,
        "member_eval_ids": rec["member_eval_ids"],
    }


def run_all_benchmarks(q_records, comp_records, q_feats, c_feats, kkt_list):
    pred_rows, metric_rows = [], []
    score_index = {}

    # B1, B2, B3, and B5 composite-level & quadrat-level standard unweighted benchmarks
    std_configs = [
        ("B1_COMPOSITE_E5_15SD", "COMPOSITE_SITE_DATE", "E5_15SD", "C10",
         ["PS_3m", "S2_10m", "S2_20m_COARSEST"], ["LOSO_SITE", "LOSD_SITE_DATE", "LODO_CAMPAIGN"]),
        ("B1_COMPOSITE_PF60_PS", "COMPOSITE_SITE_DATE", "PF60_ALL", "C10",
         ["PS_3m"], ["LOSO_SITE", "LOSD_SITE_DATE", "LODO_CAMPAIGN"]),
        ("B2_COMPOSITE_E1_ALL12SD", "COMPOSITE_SITE_DATE", "E1_ALL12SD", "C10",
         ["PS_3m", "SR_6m_COARSEST", "S2_20m_COARSEST", "S2_3frame_B8A"],
         ["LOSO_SITE", "LOSD_SITE_DATE", "LODO_CAMPAIGN"]),
        ("B2_COMPOSITE_E1_MGE2_10SD", "COMPOSITE_SITE_DATE", "E1_MGE2_10SD", "C10",
         ["PS_3m", "SR_6m_COARSEST", "S2_20m_COARSEST", "S2_3frame_B8A"],
         ["LOSO_SITE", "LOSD_SITE_DATE", "LODO_CAMPAIGN"]),
        ("B3_COMPOSITE_E4_RGB3WAY", "COMPOSITE_SITE_DATE", "E4_14SD", "C10",
         ["PS_3m", "SR_3m_RGB", "S2_10m"], ["LOSO_SITE", "LOSD_SITE_DATE", "LODO_CAMPAIGN"]),
        ("B5_ABLATION_E1_C10_VS_E2_P0", "QUADRAT_025M2", "E1_Q36", "C10",
         ["PS_3m", "SR_6m_COARSEST", "S2_20m_COARSEST", "S2_3frame_B8A"],
         ["LOCO_C10_CLUSTER", "LOSO_SITE"]),
        ("B5_ABLATION_E1_C10_VS_E2_P0", "QUADRAT_025M2", "E1_Q36", "P0",
         ["PS_3m", "SR_6m_COARSEST", "S2_20m_COARSEST", "S2_3frame_B8A"],
         ["LOCO_C10_CLUSTER", "LOSO_SITE"]),
        ("B5_ABLATION_E1_C10_VS_E2_P0", "COMPOSITE_SITE_DATE", "E1_ALL12SD", "C10",
         ["PS_3m", "SR_6m_COARSEST", "S2_20m_COARSEST", "S2_3frame_B8A"], ["LOSO_SITE"]),
        ("B5_ABLATION_E1_C10_VS_E2_P0", "COMPOSITE_SITE_DATE", "E1_ALL12SD", "P0",
         ["PS_3m", "SR_6m_COARSEST", "S2_20m_COARSEST", "S2_3frame_B8A"], ["LOSO_SITE"]),
    ]

    e1_q36_ids = sorted(e for e, r in q_records.items() if r["el_E1"])
    for bench_id, eval_level, sc_name, sid, branches, cvs in std_configs:
        is_rgb_b3 = (bench_id == "B3_COMPOSITE_E4_RGB3WAY")
        targets = (["T1_LIVE_DRY", "T2_CANOPY_LD_DRY", "T2_CANOPY_LD_C"]
                   if bench_id == "B5_ABLATION_E1_C10_VS_E2_P0" else TARGETS_ALL)
        for br in branches:
            if sc_name == "E1_Q36":
                items = [_make_item(q_records[e], q_feats[(e, br, sid)]) for e in e1_q36_ids]
            else:
                items = [_make_item(comp_records[sc_name][sd], c_feats[(sc_name, sd, br, sid)])
                         for sd in sorted(comp_records[sc_name])]
            for cv in cvs:
                fl = fold_assignment(items, cv)
                inner_key = "site_id" if cv == "LOSO_SITE" else (
                    "site_date_id" if cv == "LOSD_SITE_DATE" else (
                        "campaign_id" if cv == "LODO_CAMPAIGN" else "fold_loco"))
                for tid in targets:
                    m0_map = None
                    for mid in models_for_benchmark(bench_id, br, tid):
                        p_list = []
                        for fld in sorted(set(fl.values())):
                            te_it = [it for it in items if fl[it["id"]] == fld]
                            tr_it = [it for it in items if fl[it["id"]] != fld]
                            yte, yhat, info = _fit_single_fold(
                                tr_it, te_it, tid, br, mid, is_rgb_b3, wtr=None, inner_key=inner_key)
                            kkt_list.append(info["kkt"])
                            for it, yo, yp in zip(te_it, yte, yhat):
                                rec_p = {
                                    "benchmark_id": bench_id,
                                    "eval_level": eval_level,
                                    "support_id": sid,
                                    "target_id": tid,
                                    "cv_scheme": cv,
                                    "product_branch": br,
                                    "model_id": mid,
                                    "record_id": it["id"],
                                    "fold_id": fld,
                                    "n_train_fold": len(tr_it),
                                    "y_obs": numfmt(float(yo), 8),
                                    "y_pred": numfmt(float(yp), 8),
                                    "residual": numfmt(float(yp - yo), 8),
                                    "sq_error": numfmt(float((yp - yo) ** 2), 10),
                                    "abs_error": numfmt(float(abs(yp - yo)), 8),
                                    "alpha_selected": ("NOT_APPLICABLE" if info["alpha"] is None
                                                       else numfmt(info["alpha"], 4)),
                                    "kkt_residual": numfmt(info["kkt"], 12),
                                    "provenance_tier": PROVENANCE_TIER,
                                    "discovery_origin": discovery_origin_of(tid, mid),
                                    "_y": float(yo),
                                    "_p": float(yp),
                                    "_kkt": float(info["kkt"]),
                                }
                                p_list.append(rec_p)
                                pred_rows.append(rec_p)
                        if mid == "M0_FOLD_MEAN":
                            m0_map = {q["record_id"]: q["_p"] for q in p_list}
                        mt = _compute_metrics(p_list, m0_map)
                        score_index[(bench_id, eval_level, sid, tid, cv, br, mid)] = mt
                        metric_rows.append({
                            "benchmark_id": bench_id,
                            "eval_level": eval_level,
                            "support_id": sid,
                            "target_id": tid,
                            "cv_scheme": cv,
                            "product_branch": br,
                            "model_id": mid,
                            "n_units": mt["n_units"],
                            "n_groups": mt["n_groups"],
                            "inferential_status": mt["inferential_status"],
                            "rmse_pooled": numfmt(mt["rmse_pooled"], 6),
                            "rel_rmse_pct": numfmt(mt["rel_rmse_pct"], 4),
                            "mae_pooled": numfmt(mt["mae_pooled"], 6),
                            "bias_pooled": numfmt(mt["bias_pooled"], 6),
                            "r2_oof_vs_fold_mean": numfmt(mt["r2_oof_vs_fold_mean"], 6),
                            "r2_max_between_oracle": "NOT_APPLICABLE",
                            "r2_vs_oracle": "NOT_APPLICABLE",
                            "r2_oracle_anova": "NOT_APPLICABLE",
                            "rmse_group_equal": numfmt(mt["rmse_group_equal"], 6),
                            "mae_group_equal": numfmt(mt["mae_group_equal"], 6),
                            "spearman_rho_oof": numfmt(mt["spearman_rho_oof"], 6),
                            "pearson_r_oof": numfmt(mt["pearson_r_oof"], 6),
                            "n_negative_preds": mt["n_negative_preds"],
                            "p_exact_vs_m0_mse": ("NOT_APPLICABLE" if mt["p_exact_vs_m0_mse"] is None
                                                  else "%.8f" % mt["p_exact_vs_m0_mse"]),
                            "p_exact_vs_m0_mae": ("NOT_APPLICABLE" if mt["p_exact_vs_m0_mae"] is None
                                                  else "%.8f" % mt["p_exact_vs_m0_mae"]),
                            "max_kkt_residual": numfmt(mt["max_kkt_residual"], 12),
                            "provenance_tier": PROVENANCE_TIER,
                            "discovery_origin": discovery_origin_of(tid, mid),
                        })

    # B4: Hierarchical variance-component precision-weighted site-date calibration
    b4_configs = [
        ("B4_HIERARCHICAL_E5", "E5_15SD", [e for e, r in q_records.items() if r["el_E5"]],
         ["PS_3m", "S2_10m", "S2_20m_COARSEST"]),
        ("B4_HIERARCHICAL_E1", "E1_ALL12SD", [e for e, r in q_records.items() if r["el_E1"]],
         ["PS_3m", "SR_6m_COARSEST", "S2_20m_COARSEST", "S2_3frame_B8A"]),
        ("B4_HIERARCHICAL_PF60", "PF60_ALL", [e for e, r in q_records.items() if r["el_PF60"]],
         ["PS_3m"]),
    ]
    for bench_id, sc_name, q_eids, branches in b4_configs:
        q_eids = sorted(q_eids)
        sd_ids = sorted(comp_records[sc_name])
        for br in branches:
            comp_items = [_make_item(comp_records[sc_name][sd], c_feats[(sc_name, sd, br, "C10")])
                          for sd in sd_ids]
            fl_sd = fold_assignment(comp_items, "LOSO_SITE")
            for tid in TARGETS_ALL:
                # Full-dataset ANOVA oracle ratio (descriptive reference)
                all_sds_dict = {sd: comp_records[sc_name][sd]["member_eval_ids"] for sd in sd_ids}
                q_vals_tmp = {e: {"val": q_records[e][tid]} for e in q_eids}
                _, s2_w_all, s2_b_all = compute_fold_anova_weights(q_vals_tmp, all_sds_dict)
                r2_anova_all = s2_b_all / max(s2_b_all + s2_w_all, 1e-18)

                m0_comp_map = None
                m0_q_map = None
                # Also compute exact empirical oracle R2_max,between at quadrat level vs M0_UNWEIGHTED
                oracle_sse_q = 0.0
                for sd in sd_ids:
                    sd_mean = comp_records[sc_name][sd][tid]
                    for e in comp_records[sc_name][sd]["member_eval_ids"]:
                        oracle_sse_q += (q_records[e][tid] - sd_mean) ** 2

                for mid in models_for_benchmark(bench_id, br, tid):
                    p_comp, p_q_sd, p_q_indiv = [], [], []
                    for fld in sorted(set(fl_sd.values())):
                        te_sd_it = [it for it in comp_items if fl_sd[it["id"]] == fld]
                        tr_sd_it = [it for it in comp_items if fl_sd[it["id"]] != fld]
                        tr_sds_map = {it["id"]: it["member_eval_ids"] for it in tr_sd_it}
                        # Strictly training-fold ANOVA variance components (zero outer-test leakage)
                        w_dict, _s2w, _s2b = compute_fold_anova_weights(q_vals_tmp, tr_sds_map)
                        w_tr = np.array([w_dict[it["id"]] for it in tr_sd_it], dtype=float)

                        if mid == "M0_FOLD_MEAN_UNWEIGHTED":
                            # Unweighted composite fold mean vs unweighted quadrat fold mean
                            ybar_comp = float(np.mean([it["targets"][tid] for it in tr_sd_it]))
                            tr_q_vals = [q_records[e][tid] for it in tr_sd_it for e in it["member_eval_ids"]]
                            ybar_q = float(np.mean(tr_q_vals))
                            yhat_comp = np.full(len(te_sd_it), ybar_comp, dtype=float)
                            yhat_q_sd = {it["id"]: ybar_q for it in te_sd_it}
                            yhat_q_ind = {e: ybar_q for it in te_sd_it for e in it["member_eval_ids"]}
                            info = {"alpha": None, "kkt": 0.0}
                        else:
                            yte_c, yhat_comp, info = _fit_single_fold(
                                tr_sd_it, te_sd_it, tid, br, mid, False, wtr=w_tr, inner_key="site_id")
                            yhat_q_sd = {it["id"]: float(yp) for it, yp in zip(te_sd_it, yhat_comp)}
                            # Also score on individual quadrat features using the same fold-fitted model
                            te_q_items = [_make_item(q_records[e], q_feats[(e, br, "C10")])
                                          for it in te_sd_it for e in it["member_eval_ids"]]
                            _, yhat_ind_arr, info_q = _fit_single_fold(
                                tr_sd_it, te_q_items, tid, br, mid, False, wtr=w_tr, inner_key="site_id")
                            yhat_q_ind = {it["id"]: float(yp) for it, yp in zip(te_q_items, yhat_ind_arr)}
                            assert abs(info["kkt"] - info_q["kkt"]) <= 1e-12
                        kkt_list.append(info["kkt"])

                        for it, yp in zip(te_sd_it, yhat_comp):
                            yo = it["targets"][tid]
                            rec_c = {
                                "benchmark_id": bench_id, "eval_level": "COMPOSITE_SITE_DATE",
                                "support_id": "C10", "target_id": tid, "cv_scheme": "LOSO_SITE",
                                "product_branch": br, "model_id": mid, "record_id": it["id"],
                                "fold_id": fld, "n_train_fold": len(tr_sd_it),
                                "y_obs": numfmt(yo, 8), "y_pred": numfmt(float(yp), 8),
                                "residual": numfmt(float(yp - yo), 8),
                                "sq_error": numfmt(float((yp - yo) ** 2), 10),
                                "abs_error": numfmt(float(abs(yp - yo)), 8),
                                "alpha_selected": ("NOT_APPLICABLE" if info["alpha"] is None
                                                   else numfmt(info["alpha"], 4)),
                                "kkt_residual": numfmt(info["kkt"], 12),
                                "provenance_tier": PROVENANCE_TIER,
                                "discovery_origin": discovery_origin_of(tid, mid),
                                "_y": float(yo), "_p": float(yp), "_kkt": float(info["kkt"]),
                            }
                            p_comp.append(rec_c)
                            pred_rows.append(rec_c)

                            for e in it["member_eval_ids"]:
                                yq = q_records[e][tid]
                                p1 = yhat_q_sd[it["id"]]
                                rec_q1 = {
                                    "benchmark_id": bench_id, "eval_level": "QUADRAT_025M2",
                                    "support_id": "C10", "target_id": tid, "cv_scheme": "LOSO_SITE",
                                    "product_branch": br, "model_id": mid, "record_id": e,
                                    "fold_id": fld, "n_train_fold": len(tr_sd_it),
                                    "y_obs": numfmt(yq, 8), "y_pred": numfmt(p1, 8),
                                    "residual": numfmt(p1 - yq, 8),
                                    "sq_error": numfmt((p1 - yq) ** 2, 10),
                                    "abs_error": numfmt(abs(p1 - yq), 8),
                                    "alpha_selected": ("NOT_APPLICABLE" if info["alpha"] is None
                                                       else numfmt(info["alpha"], 4)),
                                    "kkt_residual": numfmt(info["kkt"], 12),
                                    "provenance_tier": PROVENANCE_TIER,
                                    "discovery_origin": discovery_origin_of(tid, mid),
                                    "_y": float(yq), "_p": float(p1), "_kkt": float(info["kkt"]),
                                }
                                p_q_sd.append(rec_q1)
                                pred_rows.append(rec_q1)

                                p2 = yhat_q_ind[e]
                                rec_q2 = dict(
                                    rec_q1,
                                    eval_level="QUADRAT_FROM_INDIV_X",
                                    y_pred=numfmt(p2, 8),
                                    residual=numfmt(p2 - yq, 8),
                                    sq_error=numfmt((p2 - yq) ** 2, 10),
                                    abs_error=numfmt(abs(p2 - yq), 8),
                                    _p=float(p2),
                                )
                                p_q_indiv.append(rec_q2)
                                pred_rows.append(rec_q2)

                    if mid == "M0_FOLD_MEAN_UNWEIGHTED":
                        m0_comp_map = {q["record_id"]: q["_p"] for q in p_comp}
                        m0_q_map = {q["record_id"]: q["_p"] for q in p_q_sd}
                        m0_sse_q = sum((q["_y"] - q["_p"]) ** 2 for q in p_q_sd)
                        r2_max_between_q = 1.0 - (oracle_sse_q / max(m0_sse_q, 1e-18))

                    for lvl, pl, mm, r2or, r2an in (
                        ("COMPOSITE_SITE_DATE", p_comp, m0_comp_map, None, None),
                        ("QUADRAT_025M2", p_q_sd, m0_q_map, r2_max_between_q, r2_anova_all),
                        ("QUADRAT_FROM_INDIV_X", p_q_indiv, m0_q_map, r2_max_between_q, r2_anova_all),
                    ):
                        mt = _compute_metrics(pl, mm, r2_max_oracle=r2or, r2_anova_oracle=r2an)
                        score_index[(bench_id, lvl, "C10", tid, "LOSO_SITE", br, mid)] = mt
                        metric_rows.append({
                            "benchmark_id": bench_id,
                            "eval_level": lvl,
                            "support_id": "C10",
                            "target_id": tid,
                            "cv_scheme": "LOSO_SITE",
                            "product_branch": br,
                            "model_id": mid,
                            "n_units": mt["n_units"],
                            "n_groups": mt["n_groups"],
                            "inferential_status": mt["inferential_status"],
                            "rmse_pooled": numfmt(mt["rmse_pooled"], 6),
                            "rel_rmse_pct": numfmt(mt["rel_rmse_pct"], 4),
                            "mae_pooled": numfmt(mt["mae_pooled"], 6),
                            "bias_pooled": numfmt(mt["bias_pooled"], 6),
                            "r2_oof_vs_fold_mean": numfmt(mt["r2_oof_vs_fold_mean"], 6),
                            "r2_max_between_oracle": numfmt(mt["r2_max_between_oracle"], 6),
                            "r2_vs_oracle": numfmt(mt["r2_vs_oracle"], 6),
                            "r2_oracle_anova": numfmt(mt["r2_oracle_anova"], 6),
                            "rmse_group_equal": numfmt(mt["rmse_group_equal"], 6),
                            "mae_group_equal": numfmt(mt["mae_group_equal"], 6),
                            "spearman_rho_oof": numfmt(mt["spearman_rho_oof"], 6),
                            "pearson_r_oof": numfmt(mt["pearson_r_oof"], 6),
                            "n_negative_preds": mt["n_negative_preds"],
                            "p_exact_vs_m0_mse": ("NOT_APPLICABLE" if mt["p_exact_vs_m0_mse"] is None
                                                  else "%.8f" % mt["p_exact_vs_m0_mse"]),
                            "p_exact_vs_m0_mae": ("NOT_APPLICABLE" if mt["p_exact_vs_m0_mae"] is None
                                                  else "%.8f" % mt["p_exact_vs_m0_mae"]),
                            "max_kkt_residual": numfmt(mt["max_kkt_residual"], 12),
                            "provenance_tier": PROVENANCE_TIER,
                            "discovery_origin": discovery_origin_of(tid, mid),
                        })

    return pred_rows, metric_rows, score_index


# --------------------------------------------------------------------------- #
# 7. Paired comparisons
# --------------------------------------------------------------------------- #
def _pair_compare(kind, bench_id, lvl, sA, sB, tid, cv, brA, brB, mA, mB, score_index):
    A = score_index.get((bench_id, lvl, sA, tid, cv, brA, mA))
    B = score_index.get((bench_id, lvl, sB, tid, cv, brB, mB))
    if A is None or B is None:
        return None
    common = sorted(set(A["_ids"]) & set(B["_ids"]))
    if not common:
        return None
    ya = np.array([A["_y_map"][t] for t in common], dtype=float)
    pa = np.array([A["_p_map"][t] for t in common], dtype=float)
    pb = np.array([B["_p_map"][t] for t in common], dtype=float)
    rA = math.sqrt(float(np.mean((ya - pa) ** 2)))
    rB = math.sqrt(float(np.mean((ya - pb) ** 2)))
    maeA = float(np.mean(np.abs(ya - pa)))
    maeB = float(np.mean(np.abs(ya - pb)))
    dm, da, nbm, nba = {}, {}, 0, 0
    for g in sorted({A["_f_map"][t] for t in common}):
        us = [t for t in common if A["_f_map"][t] == g]
        yy = np.array([A["_y_map"][t] for t in us], dtype=float)
        pA = np.array([A["_p_map"][t] for t in us], dtype=float)
        pB = np.array([B["_p_map"][t] for t in us], dtype=float)
        gA, gB = float(np.mean((yy - pA) ** 2)), float(np.mean((yy - pB) ** 2))
        aA, aB = float(np.mean(np.abs(yy - pA))), float(np.mean(np.abs(yy - pB)))
        dm[g], da[g] = gA - gB, aA - aB
        nbm += int(gA < gB)
        nba += int(aA < aB)
    G = len(dm)
    if G >= 6:
        inf = "EXACT_2POW_G_RANDOMIZATION"
        pm = perm_p(dm)[0]
        pa2 = perm_p(da)[0]
    else:
        inf = "NOT_APPLICABLE_LT_6_GROUPS"
        pm = pa2 = None
    orig = ("DIAGNOSIS_MOTIVATED_T2_NIR"
            if (discovery_origin_of(tid, mA) != "PROSPECTIVE_REFORMULATION_TEST"
                or discovery_origin_of(tid, mB) != "PROSPECTIVE_REFORMULATION_TEST")
            else "PROSPECTIVE_REFORMULATION_TEST")
    return {
        "comparison_kind": kind,
        "benchmark_id": bench_id,
        "eval_level": lvl,
        "support_id_A": sA,
        "support_id_B": sB,
        "target_id": tid,
        "cv_scheme": cv,
        "branch_A": brA,
        "branch_B": brB,
        "model_A": mA,
        "model_B": mB,
        "n_units": len(common),
        "n_groups": G,
        "inferential_status": inf,
        "rmse_A_pooled": numfmt(rA, 6),
        "rmse_B_pooled": numfmt(rB, 6),
        "delta_rmse_pooled": numfmt(rA - rB, 6),
        "mae_A_pooled": numfmt(maeA, 6),
        "mae_B_pooled": numfmt(maeB, 6),
        "delta_mae_pooled": numfmt(maeA - maeB, 6),
        "mean_group_delta_mse": numfmt(float(np.mean(list(dm.values()))), 8),
        "mean_group_delta_mae": numfmt(float(np.mean(list(da.values()))), 8),
        "n_groups_A_beats_B_mse": nbm,
        "n_groups_A_beats_B_mae": nba,
        "p_exact_group_mse": ("NOT_APPLICABLE" if pm is None else "%.8f" % pm),
        "p_exact_group_mae": ("NOT_APPLICABLE" if pa2 is None else "%.8f" % pa2),
        "provenance_tier": PROVENANCE_TIER,
        "discovery_origin": orig,
    }


def build_paired_comparisons(score_index):
    rows = []
    keys = sorted(score_index)

    # 1. Within-benchmark branch pairs
    branch_pairs_of = {
        "B1_COMPOSITE_E5_15SD": [("PS_3m", "S2_10m"), ("PS_3m", "S2_20m_COARSEST"), ("S2_10m", "S2_20m_COARSEST")],
        "B2_COMPOSITE_E1_ALL12SD": [
            ("SR_6m_COARSEST", "S2_3frame_B8A"), ("SR_6m_COARSEST", "S2_20m_COARSEST"),
            ("S2_3frame_B8A", "S2_20m_COARSEST"), ("PS_3m", "SR_6m_COARSEST"), ("PS_3m", "S2_20m_COARSEST")],
        "B2_COMPOSITE_E1_MGE2_10SD": [
            ("SR_6m_COARSEST", "S2_3frame_B8A"), ("SR_6m_COARSEST", "S2_20m_COARSEST"),
            ("S2_3frame_B8A", "S2_20m_COARSEST"), ("PS_3m", "SR_6m_COARSEST"), ("PS_3m", "S2_20m_COARSEST")],
        "B3_COMPOSITE_E4_RGB3WAY": [("SR_3m_RGB", "S2_10m"), ("PS_3m", "SR_3m_RGB"), ("PS_3m", "S2_10m")],
        "B4_HIERARCHICAL_E5": [("PS_3m", "S2_10m"), ("PS_3m", "S2_20m_COARSEST"), ("S2_10m", "S2_20m_COARSEST")],
        "B4_HIERARCHICAL_E1": [
            ("SR_6m_COARSEST", "S2_3frame_B8A"), ("SR_6m_COARSEST", "S2_20m_COARSEST"),
            ("S2_3frame_B8A", "S2_20m_COARSEST"), ("PS_3m", "SR_6m_COARSEST"), ("PS_3m", "S2_20m_COARSEST")],
    }
    seen_bp = set()
    for b_id, lvl, sid, tid, cv, br, mid in keys:
        if b_id not in branch_pairs_of or mid.startswith("M0_"):
            continue
        for brA, brB in branch_pairs_of[b_id]:
            tk = (b_id, lvl, sid, tid, cv, brA, brB, mid)
            if tk in seen_bp:
                continue
            seen_bp.add(tk)
            r = _pair_compare("BRANCH_PAIR", b_id, lvl, sid, sid, tid, cv, brA, brB, mid, mid, score_index)
            if r:
                rows.append(r)

    # 2. C10 vs P0 Support Ablation (B5)
    seen_sp = set()
    for b_id, lvl, sid, tid, cv, br, mid in keys:
        if b_id != "B5_ABLATION_E1_C10_VS_E2_P0" or mid.startswith("M0_"):
            continue
        tk = (b_id, lvl, tid, cv, br, mid)
        if tk in seen_sp:
            continue
        seen_sp.add(tk)
        r = _pair_compare("SUPPORT_C10_VS_P0", b_id, lvl, "C10", "P0", tid, cv, br, br, mid, mid, score_index)
        if r:
            rows.append(r)

    # 3. Key model-reformulation pairs within same benchmark/branch/target
    model_pairs = [
        ("M2_OLS_NIR", "M1_OLS_NDVI"),
        ("M3_WATER_ANCHORED_NIR", "M1_OLS_NDVI"),
        ("M3_WATER_ANCHORED_NIR", "M2_OLS_NIR"),
        ("M4a_TEXTURE_P90_CV", "M2_OLS_NIR"),
        ("M4b_HURDLE_VEG_COVER", "M2_OLS_NIR"),
        ("M5a_RE_NIR_PSRI", "M2_OLS_NIR"),
        ("M5b_RE_NDRE_PSRI", "M1_OLS_NDVI"),
        ("M6_COMP_M2_S2NIR", "M1_OLS_NDVI"),
        ("M6_COMP_M3_S2NIR", "M1_OLS_NDVI"),
        ("M6_COMP_M2_S2NIR_LITCF", "M1_OLS_NDVI"),
        ("M6_COMP_M3_S2NIR_LITCF", "M1_OLS_NDVI"),
        ("M6_COMP_M3_S2PSRI_LITCF", "M1_OLS_NDVI"),
        ("M6_COMP_M3_S2PSRI_FOLDCF", "M6_COMP_M3_S2PSRI_LITCF"),
        ("M6_COMP_M2_S2NIR_FOLDCF", "M6_COMP_M2_S2NIR_LITCF"),
    ]
    seen_mp = set()
    for b_id, lvl, sid, tid, cv, br, mid in keys:
        if b_id == "B3_COMPOSITE_E4_RGB3WAY":
            continue
        for mA, mB in model_pairs:
            tk = (b_id, lvl, sid, tid, cv, br, mA, mB)
            if tk in seen_mp:
                continue
            seen_mp.add(tk)
            r = _pair_compare("MODEL_REFORMULATION_PAIR", b_id, lvl, sid, sid, tid, cv, br, br, mA, mB, score_index)
            if r:
                rows.append(r)

    rows.sort(key=lambda r: (
        r["comparison_kind"], r["benchmark_id"], r["eval_level"], r["support_id_A"],
        r["support_id_B"], r["target_id"], r["cv_scheme"], r["branch_A"], r["branch_B"],
        r["model_A"], r["model_B"]
    ))
    return rows


# --------------------------------------------------------------------------- #
# 8. K2 descriptive & cross-year PS_3m transfer (B5)
# --------------------------------------------------------------------------- #
def run_k2_transfer(q_records, comp_records, q_feats, c_feats, kkt_list):
    rows = []
    k2_all = sorted(e for e, r in q_records.items() if r["el_K2_ALL16"])
    k2_mono = sorted(e for e, r in q_records.items() if r["el_K2_MONO12"])
    k2_mix = sorted(e for e, r in q_records.items() if r["el_K2_ALL16"] and not r["el_K2_MONO12"])

    # A. K2 Descriptive summaries (quadrat and 3-site-date composite levels)
    desc_sets = [
        ("QUADRAT_025M2", "K2_ALL16", [q_records[e] for e in k2_all], "QUADRAT"),
        ("QUADRAT_025M2", "K2_MONO12", [q_records[e] for e in k2_mono], "QUADRAT"),
        ("QUADRAT_025M2", "K2_MIXED4", [q_records[e] for e in k2_mix], "QUADRAT"),
        ("COMPOSITE_SITE_DATE", "K2_ALL3SD", [comp_records["K2_ALL3SD"][sd] for sd in sorted(comp_records["K2_ALL3SD"])], "K2_ALL3SD"),
        ("COMPOSITE_SITE_DATE", "K2_MONO3SD", [comp_records["K2_MONO3SD"][sd] for sd in sorted(comp_records["K2_MONO3SD"])], "K2_MONO3SD"),
    ]
    for lvl, esub, recs, sc_key in desc_sets:
        ns = len({r["site_id"] for r in recs})
        for sid in ("C10", "P0"):
            if lvl == "QUADRAT_025M2":
                fs = [q_feats[(r["record_id"], "PS_3m", sid)] for r in recs]
            else:
                fs = [c_feats[(sc_key, r["record_id"], "PS_3m", sid)] for r in recs]
            ndvis = [f["ndvi"] for f in fs]
            nirs = [f["nir_refl"] for f in fs]
            p90s = [f["nir_p90"] for f in fs]
            for tid in TARGETS_ALL:
                ys = [r[tid] for r in recs]
                iqr_y = (float(np.percentile(ys, 75) - np.percentile(ys, 25)) if len(ys) > 1 else 0.0)
                rows.append({
                    "analysis_kind": "K2_DESCRIPTIVE",
                    "train_scope": "NONE_DESCRIPTIVE",
                    "eval_level": lvl,
                    "eval_subset": esub,
                    "support_id": sid,
                    "product_branch": "PS_3m",
                    "target_id": tid,
                    "model_id": "NOT_APPLICABLE",
                    "n_train_units": 0,
                    "n_eval_units": len(recs),
                    "n_eval_sites": ns,
                    "inferential_status": "DESCRIPTIVE_UNDERPOWERED_LT_6_SITES",
                    "target_median": numfmt(float(np.median(ys)), 6),
                    "target_iqr": numfmt(iqr_y, 6),
                    "spearman_rho_ndvi": numfmt(spearman_rho(ndvis, ys), 6),
                    "spearman_rho_nir": numfmt(spearman_rho(nirs, ys), 6),
                    "spearman_rho_nir_p90": numfmt(spearman_rho(p90s, ys), 6),
                    "eval_rmse_pooled": "NOT_APPLICABLE",
                    "eval_mae_pooled": "NOT_APPLICABLE",
                    "eval_bias_pooled": "NOT_APPLICABLE",
                    "eval_r2_vs_train_mean": "NOT_APPLICABLE",
                    "eval_r2_vs_eval_mean": "NOT_APPLICABLE",
                    "eval_spearman_rho": "NOT_APPLICABLE",
                    "n_negative_preds": "NOT_APPLICABLE",
                    "provenance_tier": PROVENANCE_TIER,
                    "discovery_origin": "PROSPECTIVE_REFORMULATION_TEST",
                })

    # B. Zero-shot Cross-year PS_3m Transfer: PF -> K2 (Quadrat & Composite training)
    pf60_q = [q_records[e] for e in sorted(q_records) if q_records[e]["el_PF60"]]
    pf34_q = [r for r in pf60_q if r["STA"] == "STA34"]
    pf60_sd = [comp_records["PF60_ALL"][sd] for sd in sorted(comp_records["PF60_ALL"])]
    pf34_sd = [r for r in pf60_sd if r["STA"] == "STA34"]
    assert len(pf60_q) == 60 and len(pf34_q) == 47
    assert len(pf60_sd) == 15 and len(pf34_sd) == 13

    train_scopes = [
        ("TRAIN_PF_ALL60_QUADRAT", pf60_q, "QUADRAT"),
        ("TRAIN_PF_STA34_DISJOINT47_QUADRAT", pf34_q, "QUADRAT"),
        ("TRAIN_PF_ALL60_15SD_COMPOSITE", pf60_sd, "PF60_ALL"),
        ("TRAIN_PF_STA34_DISJOINT13SD_COMPOSITE", pf34_sd, "PF60_ALL"),
    ]
    eval_scopes = [
        ("QUADRAT_025M2", "EVAL_K2_ALL16", [q_records[e] for e in k2_all], "QUADRAT"),
        ("QUADRAT_025M2", "EVAL_K2_MONO12", [q_records[e] for e in k2_mono], "QUADRAT"),
        ("QUADRAT_025M2", "EVAL_K2_MIXED4", [q_records[e] for e in k2_mix], "QUADRAT"),
        ("COMPOSITE_SITE_DATE", "EVAL_K2_ALL3SD",
         [comp_records["K2_ALL3SD"][sd] for sd in sorted(comp_records["K2_ALL3SD"])], "K2_ALL3SD"),
        ("COMPOSITE_SITE_DATE", "EVAL_K2_MONO3SD",
         [comp_records["K2_MONO3SD"][sd] for sd in sorted(comp_records["K2_MONO3SD"])], "K2_MONO3SD"),
    ]

    for tname, tr_recs, tr_sc in train_scopes:
        for lvl, ename, ev_recs, ev_sc in eval_scopes:
            ns = len({r["site_id"] for r in ev_recs})
            for sid in ("C10", "P0"):
                tr_items = [
                    _make_item(r, (q_feats[(r["record_id"], "PS_3m", sid)]
                                   if tr_sc == "QUADRAT" else c_feats[(tr_sc, r["record_id"], "PS_3m", sid)]))
                    for r in tr_recs
                ]
                ev_items = [
                    _make_item(r, (q_feats[(r["record_id"], "PS_3m", sid)]
                                   if ev_sc == "QUADRAT" else c_feats[(ev_sc, r["record_id"], "PS_3m", sid)]))
                    for r in ev_recs
                ]
                for tid in TARGETS_ALL:
                    models = (
                        ["M0_FOLD_MEAN", "M1_OLS_NDVI", "M2_OLS_NIR", "M6_STAGE2_NDVI_NIR"]
                        if tid == "T4_LIVE_FRAC"
                        else ["M0_FOLD_MEAN", "M1_OLS_NDVI", "M2_OLS_NIR", "M3_WATER_ANCHORED_NIR"]
                    )
                    if sid == "C10" and tid in TARGETS_EXT:
                        models.append("M4a_TEXTURE_P90_CV")
                    if tid == "T1_LIVE_DRY":
                        models.extend(["M6_COMP_M2_S2NIR", "M6_COMP_M3_S2NIR"])
                    elif tid in ("T1_LIVE_C", "T2_CANOPY_LD_C"):
                        models.extend(["M6_COMP_M2_S2NIR_LITCF", "M6_COMP_M2_S2NIR_FOLDCF",
                                       "M6_COMP_M3_S2NIR_LITCF", "M6_COMP_M3_S2NIR_FOLDCF"])
                    for mid in models:
                        ye, yhat, info = _fit_single_fold(
                            tr_items, ev_items, tid, "PS_3m", mid, False, wtr=None, inner_key="site_id")
                        kkt_list.append(info["kkt"])
                        tr_mean = float(np.mean([it["targets"][tid] for it in tr_items]))
                        ev_mean = float(np.mean(ye))
                        err = ye - yhat
                        sse = float(np.sum(err ** 2))
                        sse0_tr = float(np.sum((ye - tr_mean) ** 2))
                        sse0_ev = float(np.sum((ye - ev_mean) ** 2))
                        rows.append({
                            "analysis_kind": "CROSS_YEAR_PS3M_TRANSFER",
                            "train_scope": tname,
                            "eval_level": lvl,
                            "eval_subset": ename,
                            "support_id": sid,
                            "product_branch": "PS_3m",
                            "target_id": tid,
                            "model_id": mid,
                            "n_train_units": len(tr_items),
                            "n_eval_units": len(ev_items),
                            "n_eval_sites": ns,
                            "inferential_status": "DESCRIPTIVE_TEMPORAL_TRANSFER_3_K2_SITES",
                            "target_median": numfmt(float(np.median(ye)), 6),
                            "target_iqr": numfmt(
                                float(np.percentile(ye, 75) - np.percentile(ye, 25)) if len(ye) > 1 else 0.0, 6),
                            "spearman_rho_ndvi": "NOT_APPLICABLE",
                            "spearman_rho_nir": "NOT_APPLICABLE",
                            "spearman_rho_nir_p90": "NOT_APPLICABLE",
                            "eval_rmse_pooled": numfmt(math.sqrt(float(np.mean(err ** 2))), 6),
                            "eval_mae_pooled": numfmt(float(np.mean(np.abs(err))), 6),
                            "eval_bias_pooled": numfmt(float(np.mean(yhat - ye)), 6),
                            "eval_r2_vs_train_mean": ("NOT_APPLICABLE" if sse0_tr <= 1e-15 else numfmt(1.0 - sse / sse0_tr, 6)),
                            "eval_r2_vs_eval_mean": ("NOT_APPLICABLE" if sse0_ev <= 1e-15 else numfmt(1.0 - sse / sse0_ev, 6)),
                            "eval_spearman_rho": numfmt(spearman_rho(ye, yhat), 6),
                            "n_negative_preds": str(int(np.sum(yhat < 0.0))),
                            "provenance_tier": PROVENANCE_TIER,
                            "discovery_origin": discovery_origin_of(tid, mid),
                        })

    rows.sort(key=lambda r: (
        r["analysis_kind"], r["train_scope"], r["eval_level"], r["eval_subset"],
        r["support_id"], r["target_id"], r["model_id"]
    ))
    return rows


# --------------------------------------------------------------------------- #
# 9. Summary & Exhaustive Independent Validation
# --------------------------------------------------------------------------- #
ENUM_BENCHMARKS = [
    "B1_COMPOSITE_E5_15SD",
    "B1_COMPOSITE_PF60_PS",
    "B2_COMPOSITE_E1_ALL12SD",
    "B2_COMPOSITE_E1_MGE2_10SD",
    "B3_COMPOSITE_E4_RGB3WAY",
    "B4_HIERARCHICAL_E5",
    "B4_HIERARCHICAL_E1",
    "B4_HIERARCHICAL_PF60",
    "B5_ABLATION_E1_C10_VS_E2_P0",
]
ENUM_INF_STATUS = [
    "EXACT_2POW_G_RANDOMIZATION",
    "NOT_APPLICABLE_M0_FOLD_MEAN",
    "NOT_APPLICABLE_LT_6_GROUPS",
    "DESCRIPTIVE_UNDERPOWERED_LT_6_SITES",
    "DESCRIPTIVE_TEMPORAL_TRANSFER_3_K2_SITES",
]
ENUM_DISCOVERY_ORIGIN = [
    "DIAGNOSIS_MOTIVATED_T2_NIR",
    "PROSPECTIVE_REFORMULATION_TEST",
]


def _enum_counts(rows, col, enum_vals, scope, uoc, tbl):
    cnt = collections.Counter(r[col] for r in rows)
    extra = sorted(set(cnt) - set(enum_vals))
    assert not extra, (scope, col, extra)
    return [{
        "scope": scope,
        "metric": v,
        "value": str(cnt.get(v, 0)),
        "unit_of_count": uoc,
        "source_table": tbl,
        "provenance_tier": PROVENANCE_TIER,
        "note": "Full predeclared %s enum count" % col,
    } for v in enum_vals]


def build_summary(tgt_comp_rows, sub_rows, scale_rows, pred_rows, oof_rows, comp_rows, k2_rows, gate_info, kkt_list):
    rows = []
    rows.extend(_enum_counts(oof_rows, "benchmark_id", ENUM_BENCHMARKS, "benchmark_id:oof_metrics", "configs", PFX + "oof_metrics.csv"))
    rows.extend(_enum_counts(oof_rows, "inferential_status", ENUM_INF_STATUS, "inferential_status:oof_metrics", "configs", PFX + "oof_metrics.csv"))
    rows.extend(_enum_counts(comp_rows, "inferential_status", ENUM_INF_STATUS, "inferential_status:paired_comparisons", "comparisons", PFX + "paired_comparisons.csv"))
    rows.extend(_enum_counts(k2_rows, "inferential_status", ENUM_INF_STATUS, "inferential_status:k2_transfer", "rows", PFX + "k2_transfer.csv"))
    rows.extend(_enum_counts(oof_rows, "discovery_origin", ENUM_DISCOVERY_ORIGIN, "discovery_origin:oof_metrics", "configs", PFX + "oof_metrics.csv"))

    for name, lst in (
        ("multipool_targets_and_composites", tgt_comp_rows),
        ("subsupport_features", sub_rows),
        ("scale_geolocation_diagnostics", scale_rows),
        ("oof_predictions", pred_rows),
        ("oof_metrics", oof_rows),
        ("paired_comparisons", comp_rows),
        ("k2_transfer", k2_rows),
    ):
        rows.append({
            "scope": "table_row_counts",
            "metric": PFX + name + ".csv",
            "value": str(len(lst)),
            "unit_of_count": "rows",
            "source_table": PFX + name + ".csv",
            "provenance_tier": PROVENANCE_TIER,
            "note": "Saved CSV row count",
        })

    for br in BRANCHES:
        rows.append({
            "scope": "band_gate_c10_max_abs_diff",
            "metric": br,
            "value": "%.3e" % gate_info["c10_gate_max_diff"][br],
            "unit_of_count": "reflectance_units",
            "source_table": PFX + "subsupport_features.csv",
            "provenance_tier": PROVENANCE_TIER,
            "note": "checked=%d C10@S0 passing units vs phaseL2_r3_support_features.csv" % gate_info["c10_gate_checked"][br],
        })

    rows.append({
        "scope": "numerical_diagnostics",
        "metric": "worst_kkt_max_abs_residual",
        "value": "%.12e" % (max(kkt_list) if kkt_list else 0.0),
        "unit_of_count": "max_abs_residual",
        "source_table": PFX + "oof_metrics.csv",
        "provenance_tier": PROVENANCE_TIER,
        "note": "Across %d closed-form OLS/Ridge/M3 fits" % len(kkt_list),
    })

    # Highlights for B1_COMPOSITE_E5_15SD, B1_COMPOSITE_PF60_PS, B2_COMPOSITE_E1_MGE2_10SD, B4_HIERARCHICAL_E5
    for r in oof_rows:
        if (r["benchmark_id"] in ("B1_COMPOSITE_E5_15SD", "B1_COMPOSITE_PF60_PS",
                                  "B2_COMPOSITE_E1_MGE2_10SD", "B4_HIERARCHICAL_E5")
                and r["cv_scheme"] == "LOSO_SITE"
                and r["target_id"] in ("T1_LIVE_DRY", "T2_CANOPY_LD_DRY", "T2_CANOPY_LD_C", "T3_TOTAL_AG_C", "T4_LIVE_FRAC")
                and r["model_id"] in ("M1_OLS_NDVI", "M2_OLS_NIR", "M3_WATER_ANCHORED_NIR",
                                      "M4a_TEXTURE_P90_CV", "M5a_RE_NIR_PSRI", "M5b_RE_NDRE_PSRI",
                                      "M6_COMP_M2_S2NIR_LITCF", "M6_COMP_M3_S2NIR_LITCF", "M6_COMP_M3_S2PSRI_LITCF")):
            rows.append({
                "scope": "highlight_loso_r2_oof",
                "metric": "%s|%s|%s|%s|%s" % (r["benchmark_id"], r["eval_level"], r["product_branch"], r["target_id"], r["model_id"]),
                "value": r["r2_oof_vs_fold_mean"],
                "unit_of_count": "r2_oof",
                "source_table": PFX + "oof_metrics.csv",
                "provenance_tier": PROVENANCE_TIER,
                "note": "rmse=%s r2_vs_oracle=%s p_mse=%s origin=%s" % (
                    r["rmse_pooled"], r["r2_vs_oracle"], r["p_exact_vs_m0_mse"], r["discovery_origin"]),
            })
    return rows


def _vrow(sec, chk, exp, obs, ok, detail):
    return {
        "section": sec,
        "check": chk,
        "expected": str(exp),
        "observed": str(obs),
        "result": ("PASS" if ok else "FAIL"),
        "detail": str(detail),
    }


def _h4_clip_check(R):
    worst_diff = 0.0
    n_seq = 0
    for pixel, tgt_date in R["sr_keys"]:
        x0, y0 = R["polys"][pixel]
        sr10, sr20 = R["sr_arrays"][(pixel, tgt_date)]
        box = sg.box(x0, y0, x0 + 10.0, y0 + 10.0)
        tile = sr_tile(pixel, R["polys"])
        for arr, n, bands in ((sr10, SR10_N, ("B2", "B3", "B4")), (sr20, SR20_N, ("B5", "B8A"))):
            cs = TILE_DEG / n
            pl = [BACK.transform(*q) for q in [(x0, y0), (x0 + 10.0, y0), (x0 + 10.0, y0 + 10.0), (x0, y0 + 10.0)]]
            i0 = max(0, int(math.floor((min(q[0] for q in pl) - tile[0]) / cs)) - 1)
            i1 = min(n - 1, int(math.ceil((max(q[0] for q in pl) - tile[0]) / cs)) + 1)
            j0 = max(0, int(math.floor((min(q[1] for q in pl) - tile[1]) / cs)) - 1)
            j1 = min(n - 1, int(math.ceil((max(q[1] for q in pl) - tile[1]) / cs)) + 1)
            wsum = 0.0
            sums = [0.0] * len(bands)
            for i in range(i0, i1 + 1):
                for j in range(j0, j1 + 1):
                    qpoly = sg.Polygon(sr_quad(tile, i, j, cs))
                    if qpoly.intersects(box):
                        a = round(qpoly.intersection(box).area, 6)
                        if a > 1e-9:
                            wsum += a
                            for c in range(len(bands)):
                                sums[c] += a * float(arr[n - 1 - j, i, c])
            for b, s in zip(bands, sums):
                ref = R["h4rows"].get((pixel, tgt_date, b))
                if ref is not None:
                    worst_diff = max(worst_diff, abs(s / wsum - ref))
        n_seq += 1
    return n_seq, worst_diff


def build_validation(R, q_records, comp_records, q_feats, c_feats, gate_info,
                     tgt_comp_rows, sub_rows, scale_rows, pred_rows, oof_rows, comp_rows, k2_rows, sum_rows,
                     kkt_list, before_snap, pycache_before, dry_run):
    V = []

    # 1. Exact C10@S0 & P0@S0 reflectance & NDVI gate against phaseL2_r3_support_features.csv
    worst_all = max(gate_info["gate_max_diff"].values())
    worst_c10 = max(gate_info["c10_gate_max_diff"].values())
    tot_all = sum(gate_info["gate_checked"].values())
    tot_c10 = sum(gate_info["c10_gate_checked"].values())
    V.append(_vrow(
        "subsupport_gate",
        "recomputed_band_means_vs_L2_support_features_all6_branches",
        "<= 1.0e-6 across all 6 branches",
        "c10=%d max=%.3e; c10+p0=%d max=%.3e" % (tot_c10, worst_c10, tot_all, worst_all),
        worst_all <= 1e-6 and all(gate_info["c10_gate_checked"][b] > 0 for b in BRANCHES),
        "100% of passing C10@S0 and P0@S0 cells across all 6 branches matched L2",
    ))

    n_h4, worst_h4 = _h4_clip_check(R)
    V.append(_vrow(
        "subsupport_gate",
        "frozen_H4_SR_34_pixel_clip_sanity_check",
        "34 sequences and <= 1.0e-5",
        "%d sequences, max_abs_diff=%.3e" % (n_h4, worst_h4),
        n_h4 == 34 and worst_h4 <= 1e-5,
        "Verified all 34 phaseH4_sr_out_*_primary.npz arrays vs phaseH4_sr_inference_sanity_rows.csv",
    ))

    # 2. Multi-pool target reconciliation
    n_pf = sum(1 for r in q_records.values() if r["el_PF60"])
    n_k2 = sum(1 for r in q_records.values() if r["el_K2_ALL16"])
    mass_cons = max(
        max(abs(r["T2_CANOPY_LD_DRY"] - (r["T1_LIVE_DRY"] + r["dead_dry"])),
            abs(r["T3_TOTAL_AG_DRY"] - (r["T2_CANOPY_LD_DRY"] + r["shootbase_dry"])),
            abs(r["T2_CANOPY_LD_C"] - (r["T1_LIVE_C"] + r["dead_c"])),
            abs(r["T3_TOTAL_AG_C"] - (r["T2_CANOPY_LD_C"] + r["shootbase_c"])))
        for r in q_records.values()
    )
    V.append(_vrow(
        "targets_and_composites",
        "multipool_60PF_16K2_verified_and_mass_conservation",
        "60 PF + 16 K2, mass_err <= 1e-9",
        "%d PF + %d K2, max_err=%.3e" % (n_pf, n_k2, mass_cons),
        n_pf == 60 and n_k2 == 16 and mass_cons <= 1e-9,
        "All 76 Typha quadrats verified across LIVE/DEAD/SHOOTBASE dry and carbon",
    ))
    comp_counts = {k: len(v) for k, v in comp_records.items()}
    comp_ok = (
        comp_counts["PF60_ALL"] == 15
        and comp_counts["E5_15SD"] == 15
        and comp_counts["E1_ALL12SD"] == 12
        and comp_counts["E1_MGE2_10SD"] == 10
        and comp_counts["E4_14SD"] == 14
        and comp_counts["K2_ALL3SD"] == 3
        and comp_counts["K2_MONO3SD"] == 3
    )
    V.append(_vrow(
        "targets_and_composites",
        "composite_site_date_counts",
        "PF60=15 E5=15 E1_all=12 E1_mge2=10 E4=14 K2=3",
        jdump(comp_counts),
        comp_ok,
        "Exact composite site-date counts per benchmark scope",
    ))

    # 3. Leakage-free inner Ridge, M3 closed-form, B4 ANOVA weights & oracle ceiling
    worst_kkt = max(kkt_list) if kkt_list else 0.0
    V.append(_vrow(
        "numerical_and_leakage",
        "kkt_max_abs_residual_all_fits",
        "<= 1.0e-10",
        "%.3e (%d fits)" % (worst_kkt, len(kkt_list)),
        worst_kkt <= 1e-10 and len(kkt_list) > 0,
        "Closed-form OLS, Ridge, and M3 constrained KKT residuals",
    ))

    # Independently recompute B1_COMPOSITE_E5_15SD T2_CANOPY_LD_DRY LOSO PS_3m M4a_TEXTURE_P90_CV + M3
    pred_by_k = {
        (r["benchmark_id"], r["eval_level"], r["support_id"], r["target_id"], r["cv_scheme"],
         r["product_branch"], r["model_id"], r["record_id"]): r
        for r in pred_rows
    }
    sd_ids = sorted(comp_records["E5_15SD"])
    site_map = {sd: comp_records["E5_15SD"][sd]["site_id"] for sd in sd_ids}
    indep_diff = 0.0
    for st in sorted(set(site_map.values())):
        tr_sds = [sd for sd in sd_ids if site_map[sd] != st]
        te_sds = [sd for sd in sd_ids if site_map[sd] == st]
        # Independent M4a inner-CV Ridge
        Ztr = np.array([[c_feats[("E5_15SD", sd, "PS_3m", "C10")]["nir_p90"],
                         c_feats[("E5_15SD", sd, "PS_3m", "C10")]["nir_cv"]] for sd in tr_sds], dtype=float)
        Zte = np.array([[c_feats[("E5_15SD", sd, "PS_3m", "C10")]["nir_p90"],
                         c_feats[("E5_15SD", sd, "PS_3m", "C10")]["nir_cv"]] for sd in te_sds], dtype=float)
        ytr = np.array([comp_records["E5_15SD"][sd]["T2_CANOPY_LD_DRY"] for sd in tr_sds], dtype=float)
        ig = [site_map[sd] for sd in tr_sds]
        best = None
        for a in ALPHAS_RIDGE:
            sse, cnt = 0.0, 0
            for g in sorted(set(ig)):
                m = np.array([q == g for q in ig], dtype=bool)
                X_itr, X_iva = Ztr[~m], Ztr[m]
                mu_i = X_itr.mean(axis=0)
                sd_i = np.maximum(X_itr.std(axis=0), 1e-12)
                Xs_tr = (X_itr - mu_i) / sd_i
                Xs_va = (X_iva - mu_i) / sd_i
                z_itr = ytr[~m]
                zc_i = float(np.mean(z_itr))
                beta_i = np.linalg.solve(Xs_tr.T @ Xs_tr + a * np.eye(2), Xs_tr.T @ (z_itr - zc_i))
                sse += float(np.sum((ytr[m] - (Xs_va @ beta_i + zc_i)) ** 2))
                cnt += int(len(ytr[m]))
            key = (sse / cnt, -a)
            if best is None or key < best[0]:
                best = (key, a)
        mu = Ztr.mean(axis=0)
        sd_v = np.maximum(Ztr.std(axis=0), 1e-12)
        Zs = (Ztr - mu) / sd_v
        Zt = (Zte - mu) / sd_v
        zc = float(np.mean(ytr))
        beta = np.linalg.solve(Zs.T @ Zs + best[1] * np.eye(2), Zs.T @ (ytr - zc))
        yhat_m4a = Zt @ beta + zc
        for sd, yp in zip(te_sds, yhat_m4a):
            pr = pred_by_k[("B1_COMPOSITE_E5_15SD", "COMPOSITE_SITE_DATE", "C10",
                            "T2_CANOPY_LD_DRY", "LOSO_SITE", "PS_3m", "M4a_TEXTURE_P90_CV", sd)]
            indep_diff = max(indep_diff, abs(float(pr["y_pred"]) - float(yp)))

        # Independent M3_WATER_ANCHORED_NIR
        ntr = np.array([c_feats[("E5_15SD", sd, "PS_3m", "C10")]["nir_refl"] for sd in tr_sds], dtype=float)
        nte = np.array([c_feats[("E5_15SD", sd, "PS_3m", "C10")]["nir_refl"] for sd in te_sds], dtype=float)
        utr = np.maximum(0.0, ntr - WATER_NIR_ANCHOR)
        ute = np.maximum(0.0, nte - WATER_NIR_ANCHOR)
        b_m3 = max(0.0, float(np.sum(utr * ytr) / np.sum(utr ** 2)))
        yhat_m3 = np.maximum(0.0, b_m3 * ute)
        for sd, yp in zip(te_sds, yhat_m3):
            pr = pred_by_k[("B1_COMPOSITE_E5_15SD", "COMPOSITE_SITE_DATE", "C10",
                            "T2_CANOPY_LD_DRY", "LOSO_SITE", "PS_3m", "M3_WATER_ANCHORED_NIR", sd)]
            indep_diff = max(indep_diff, abs(float(pr["y_pred"]) - float(yp)))

    V.append(_vrow(
        "numerical_and_leakage",
        "independent_recompute_M4a_inner_CV_and_M3_water_anchored",
        "<= 1.0e-7",
        "max_diff=%.3e" % indep_diff,
        indep_diff <= 1e-7,
        "Independent LOSO recomputation of inner-CV Ridge M4a and water-anchored M3",
    ))

    # B4 quadrat R2_OOF <= R2_max_between_oracle check
    b4_q_rows = [r for r in oof_rows if r["benchmark_id"].startswith("B4_HIERARCHICAL")
                 and r["eval_level"] == "QUADRAT_025M2"]
    b4_bound_ok = all(
        float(r["r2_oof_vs_fold_mean"]) <= float(r["r2_max_between_oracle"]) + 1e-9
        and float(r["r2_vs_oracle"]) <= 1.0 + 1e-7
        for r in b4_q_rows
    )
    V.append(_vrow(
        "numerical_and_leakage",
        "B4_quadrat_r2_strictly_bounded_by_oracle",
        "all B4 QUADRAT_025M2 r2_oof <= r2_max_between_oracle",
        "%d rows checked, all_ok=%s" % (len(b4_q_rows), b4_bound_ok),
        len(b4_q_rows) > 0 and b4_bound_ok,
        "Theorem check: stand-level OOF predictions cannot exceed oracle site-date ceiling",
    ))

    # Synthetic & observed exact 2^G perm_p check from saved predictions
    p7, g7 = perm_p({("g%d" % i): -float(i + 1) for i in range(7)})
    p8, g8 = perm_p({("g%d" % i): -float(i + 1) for i in range(8)})
    ptie, gtie = perm_p({("g%d" % i): -1.0 for i in range(6)})
    psym, gsym = perm_p({"a": 1.0, "b": -1.0, "c": 2.0, "d": -2.0, "e": 3.0, "f": -3.0})
    syn_perm_ok = (
        g7 == 7 and abs(p7 - 2.0 / 128.0) <= 1e-15
        and g8 == 8 and abs(p8 - 2.0 / 256.0) <= 1e-15
        and gtie == 6 and abs(ptie - 2.0 / 64.0) <= 1e-15
        and gsym == 6 and abs(psym - 1.0) <= 1e-15
    )
    V.append(_vrow(
        "numerical_and_leakage",
        "synthetic_exact_2powG_perm_p",
        "2/128, 2/256, 2/64, 1.0",
        "%.6f, %.6f, %.6f, %.6f" % (p7, p8, ptie, psym),
        syn_perm_ok,
        "Synthetic exact 2^G sign-flip test verification",
    ))

    p_obs_diff = 0.0
    oof_map = {
        (r["benchmark_id"], r["eval_level"], r["support_id"], r["target_id"], r["cv_scheme"],
         r["product_branch"], r["model_id"]): r
        for r in oof_rows
    }
    pred_grp = collections.defaultdict(list)
    for r in pred_rows:
        pred_grp[(r["benchmark_id"], r["eval_level"], r["support_id"], r["target_id"],
                  r["cv_scheme"], r["product_branch"], r["model_id"])].append(r)
    for ck in (
        ("B1_COMPOSITE_E5_15SD", "COMPOSITE_SITE_DATE", "C10", "T2_CANOPY_LD_DRY", "LOSO_SITE", "PS_3m", "M2_OLS_NIR"),
        ("B1_COMPOSITE_E5_15SD", "COMPOSITE_SITE_DATE", "C10", "T2_CANOPY_LD_C", "LOSD_SITE_DATE", "S2_20m_COARSEST", "M5a_RE_NIR_PSRI"),
    ):
        pm_rows = pred_grp[ck]
        m0_rows = {r["record_id"]: float(r["y_pred"]) for r in pred_grp[ck[:-1] + ("M0_FOLD_MEAN",)]}
        by_f = collections.defaultdict(list)
        for r in pm_rows:
            by_f[r["fold_id"]].append((float(r["y_obs"]), float(r["y_pred"]), m0_rows[r["record_id"]]))
        dm = {f: float(np.mean([(y - p) ** 2 - (y - b) ** 2 for y, p, b in vs])) for f, vs in by_f.items()}
        da = {f: float(np.mean([abs(y - p) - abs(y - b) for y, p, b in vs])) for f, vs in by_f.items()}
        pm_c, _ = perm_p(dm)
        pa_c, _ = perm_p(da)
        oo = oof_map[ck]
        p_obs_diff = max(p_obs_diff, abs(pm_c - float(oo["p_exact_vs_m0_mse"])),
                         abs(pa_c - float(oo["p_exact_vs_m0_mae"])))
    # Also check one paired comparison (C10 vs P0 in B5)
    comp_map = {
        (r["comparison_kind"], r["benchmark_id"], r["eval_level"], r["support_id_A"], r["support_id_B"],
         r["target_id"], r["cv_scheme"], r["branch_A"], r["branch_B"], r["model_A"], r["model_B"]): r
        for r in comp_rows
    }
    pA_rows = pred_grp[("B5_ABLATION_E1_C10_VS_E2_P0", "QUADRAT_025M2", "C10", "T2_CANOPY_LD_DRY", "LOCO_C10_CLUSTER", "PS_3m", "M2_OLS_NIR")]
    pB_map = {r["record_id"]: float(r["y_pred"]) for r in pred_grp[("B5_ABLATION_E1_C10_VS_E2_P0", "QUADRAT_025M2", "P0", "T2_CANOPY_LD_DRY", "LOCO_C10_CLUSTER", "PS_3m", "M2_OLS_NIR")]}
    by_f2 = collections.defaultdict(list)
    for r in pA_rows:
        by_f2[r["fold_id"]].append((float(r["y_obs"]), float(r["y_pred"]), pB_map[r["record_id"]]))
    dm2 = {f: float(np.mean([(y - a) ** 2 - (y - b) ** 2 for y, a, b in vs])) for f, vs in by_f2.items()}
    da2 = {f: float(np.mean([abs(y - a) - abs(y - b) for y, a, b in vs])) for f, vs in by_f2.items()}
    cm_r = comp_map[("SUPPORT_C10_VS_P0", "B5_ABLATION_E1_C10_VS_E2_P0", "QUADRAT_025M2", "C10", "P0",
                     "T2_CANOPY_LD_DRY", "LOCO_C10_CLUSTER", "PS_3m", "PS_3m", "M2_OLS_NIR", "M2_OLS_NIR")]
    p_obs_diff = max(p_obs_diff, abs(perm_p(dm2)[0] - float(cm_r["p_exact_group_mse"])),
                     abs(perm_p(da2)[0] - float(cm_r["p_exact_group_mae"])))
    V.append(_vrow(
        "numerical_and_leakage",
        "observed_2powG_perm_p_recompute_from_saved_preds",
        "<= 1.0e-7",
        "max_diff=%.3e" % p_obs_diff,
        p_obs_diff <= 1e-7,
        "Independent exact 2^G sign-flip p-value verification on G=8 and G=15",
    ))

    # 4. Provenance tagging & schema hygiene (0 UNKNOWN/blank/NaN/Inf tokens)
    bad_tokens = {"UNKNOWN", "", "None", "nan", "NaN", "inf", "-inf", "Inf"}
    bad_hits = []
    prov_bad = 0
    for tname, trows in (
        ("multipool_targets_and_composites", tgt_comp_rows),
        ("subsupport_features", sub_rows),
        ("scale_geolocation_diagnostics", scale_rows),
        ("oof_predictions", pred_rows),
        ("oof_metrics", oof_rows),
        ("paired_comparisons", comp_rows),
        ("k2_transfer", k2_rows),
        ("summary", sum_rows),
    ):
        for r in trows:
            if "provenance_tier" in r and r["provenance_tier"] != PROVENANCE_TIER:
                prov_bad += 1
            for ck, cv_ in r.items():
                if str(cv_) in bad_tokens:
                    bad_hits.append((tname, ck, cv_))
    V.append(_vrow(
        "schema_and_provenance",
        "zero_unknown_blank_nan_and_provenance_tier_tagged",
        "bad_tokens=0; prov_bad=0",
        "bad_tokens=%d; prov_bad=%d" % (len(bad_hits), prov_bad),
        len(bad_hits) == 0 and prov_bad == 0,
        "All analytical tables & summary checked for clean tokens and provenance_tier",
    ))

    # Discovery origin explicitly distinguishes T2~M2_OLS_NIR
    diag_cnt = sum(1 for r in oof_rows if r["discovery_origin"] == "DIAGNOSIS_MOTIVATED_T2_NIR")
    prosp_cnt = sum(1 for r in oof_rows if r["discovery_origin"] == "PROSPECTIVE_REFORMULATION_TEST")
    V.append(_vrow(
        "schema_and_provenance",
        "discovery_origin_honest_separation",
        "both > 0 and sum == len(oof_metrics)",
        "diagnosis=%d; prospective=%d; total=%d" % (diag_cnt, prosp_cnt, len(oof_rows)),
        diag_cnt > 0 and prosp_cnt > 0 and (diag_cnt + prosp_cnt == len(oof_rows)),
        "T2~M2_OLS_NIR flagged DIAGNOSIS_MOTIVATED_T2_NIR vs all others PROSPECTIVE_REFORMULATION_TEST",
    ))

    # 5. Offline quarantine, bytecode quarantine, and 1,061-file immutability
    forbidden = ("ee", "AuthGEE", "AuthGEESTAs34", "torch", "phaseL1_r3_producer", "phaseL2_r3_producer")
    loaded_forbidden = [m for m in forbidden if m in sys.modules]
    quar_ok = sys.dont_write_bytecode is True and not loaded_forbidden
    V.append(_vrow(
        "quarantine_and_immutability",
        "offline_module_and_bytecode_quarantine",
        "dont_write_bytecode=True; forbidden=[]",
        "dont_write_bytecode=%s; forbidden=%s" % (sys.dont_write_bytecode, loaded_forbidden),
        quar_ok,
        "Zero GEE/Auth/torch/L1/L2 imports; zero .pyc creation",
    ))

    cur_snap = snapshot_art()
    pre_frozen = {p: v for p, v in before_snap.items() if not os.path.basename(p).startswith(PFX)}
    pre_l3b1 = {p: v for p, v in before_snap.items() if not os.path.basename(p).startswith("phaseL3b1")}
    n_pre_unch = sum(1 for p, v in pre_frozen.items() if cur_snap.get(p) == v)
    n_l3b1_unch = sum(1 for p, v in pre_l3b1.items() if cur_snap.get(p) == v)
    pres = preservation_rows(before_snap, cur_snap)
    n_mod = sum(1 for r in pres if r["status"] == "MODIFIED")
    n_del = sum(1 for r in pres if r["status"] == "DELETED")
    bad_add = [r["path"] for r in pres if r["status"] == "ADDED" and not os.path.basename(r["path"]).startswith(PFX)]
    pycache_now = len([
        f for f in os.listdir(os.path.join(ART, "__pycache__"))
        if os.path.isfile(os.path.join(ART, "__pycache__", f))
    ])
    if dry_run:
        snap_ok = (cur_snap == before_snap and n_pre_unch == len(pre_frozen) == 1064
                   and n_l3b1_unch == len(pre_l3b1) == 1061 and pycache_now == pycache_before == 12)
        V.append(_vrow(
            "quarantine_and_immutability",
            "dry_run_zero_disk_writes_and_1064_frozen",
            "pre_r2=1064/1064 pre_L0_L3=1061/1061 added=0 pycache=12",
            "pre_r2=%d/%d pre_L0_L3=%d/%d added=%d pycache=%d" % (
                n_pre_unch, len(pre_frozen), n_l3b1_unch, len(pre_l3b1),
                len(cur_snap) - len(before_snap), pycache_now),
            snap_ok,
            "Dry-run wrote zero files; 1,064 pre-r2 (1,061 L0-L3 + 3 attempt-1) untouched",
        ))
    else:
        snap_ok = (n_pre_unch == len(pre_frozen) == 1064 and n_l3b1_unch == len(pre_l3b1) == 1061
                   and n_mod == 0 and n_del == 0 and len(bad_add) == 0
                   and pycache_now == pycache_before == 12)
        V.append(_vrow(
            "quarantine_and_immutability",
            "preexisting_1064_files_preserved_and_pycache_12",
            "pre_r2=1064/1064 pre_L0_L3=1061/1061 mod=0 del=0 bad_add=0 pycache=12",
            "pre_r2=%d/%d pre_L0_L3=%d/%d mod=%d del=%d bad_add=%d pycache=%d" % (
                n_pre_unch, len(pre_frozen), n_l3b1_unch, len(pre_l3b1),
                n_mod, n_del, len(bad_add), pycache_now),
            snap_ok,
            "All 1,064 pre-r2 (1,061 L0-L3 + 3 attempt-1) files byte-unchanged; zero .pyc added",
        ))
    return V


def build_protocol_md(utc_start, producer_sha):
    return "\n".join([
        "# Phase L3b-1 Protocol: Offline Target, Support, and 3 m Sub-Support Reformulation (Step A1)",
        "",
        "- **Prefix:** `%s`" % PFX,
        "- **Provenance Tier:** `%s`" % PROVENANCE_TIER,
        "- **UTC Started:** `%s`" % utc_start,
        "- **Producer Script:** `%sproducer.py` (SHA-256 `%s`)" % (PFX, producer_sha),
        "- **Python:** `%s` (`dont_write_bytecode=%s`)" % (sys.executable, sys.dont_write_bytecode),
        "- **Packages:** `numpy=%s`, `pyproj=%s`, `shapely=%s`" % (np.__version__, pyproj.__version__, shapely.__version__),
        "- **Offline & Quarantine Guarantees:** `gee_calls=0`, `auth_json_files_touched=0`, "
        "`authgee_imported=False`, `torch_imported=False`, `sr_forward_passes=0`.",
        "- **Verified Targets (`60 PF + 16 K2`):** `T1_LIVE_DRY/C` (`LIVE LEAVES`), "
        "`T2_CANOPY_LD_DRY/C` (`LIVE + DEAD LEAVES`, primary), `T3_TOTAL_AG_DRY/C` (`LIVE + DEAD + SHOOTBASE`), "
        "and `T4_LIVE_FRAC` (clipped logit `[0.02, 0.98]`).",
        "- **C10 @ S0 & P0 @ S0 Sub-Support Gate:** Re-extracted every `PASS` cell from frozen `.npz` caches and "
        "`phaseL2_r3_unshifted_cell_weights.csv`, asserting `max_abs_diff <= 1e-6` against `phaseL2_r3_support_features.csv` "
        "across 100% of passing units and all 6 branches.",
        "- **Benchmarks:** `B1_COMPOSITE_E5_15SD`, `B1_COMPOSITE_PF60_PS`, `B2_COMPOSITE_E1_ALL12SD`, "
        "`B2_COMPOSITE_E1_MGE2_10SD`, `B3_COMPOSITE_E4_RGB3WAY`, `B4_HIERARCHICAL_E5/E1/PF60` "
        "(strictly training-fold ANOVA weights), `B5_ABLATION_E1_C10_VS_E2_P0`, and `K2` cross-year `PS_3m` transfer.",
        "- **Honest Discovery Origin:** `T2_CANOPY_LD_* ~ M2_OLS_NIR` is explicitly flagged `DIAGNOSIS_MOTIVATED_T2_NIR`; "
        "all other target/scale/sub-support/multi-feature models are tagged `PROSPECTIVE_REFORMULATION_TEST`.",
        "",
    ])


# --------------------------------------------------------------------------- #
# 10. Table formatters & main()
# --------------------------------------------------------------------------- #
def format_multipool_rows(q_records, comp_records):
    fields = [
        "row_level", "composite_scope", "record_id", "cohort", "STA", "cell", "site",
        "harvest_date", "campaign_id", "site_id", "site_date_id", "m_quadrats", "member_eval_ids_json",
        "el_E5", "el_E1", "el_E4", "el_PF60", "el_K2_ALL16", "el_K2_MONO12",
        "live_dry_g_m2", "dead_dry_g_m2", "shootbase_dry_g_m2",
        "live_c_gC_m2", "dead_c_gC_m2", "shootbase_c_gC_m2",
        "T1_LIVE_DRY", "T1_LIVE_C", "T2_CANOPY_LD_DRY", "T2_CANOPY_LD_C",
        "T2_CANOPY_LD_C_LIT_0422_0449", "T3_TOTAL_AG_DRY", "T3_TOTAL_AG_C",
        "T4_LIVE_FRAC", "T4_LIVE_FRAC_CLIPPED", "T4_LIVE_FRAC_LOGIT",
        "nontarget_ag_dry_g_m2", "verification_status", "provenance_tier",
    ]
    rows = []
    all_recs = [q_records[k] for k in sorted(q_records)]
    for sc in sorted(comp_records):
        for sd in sorted(comp_records[sc]):
            all_recs.append(comp_records[sc][sd])
    for r in all_recs:
        rows.append({
            "row_level": r["row_level"],
            "composite_scope": r["composite_scope"],
            "record_id": r["record_id"],
            "cohort": r["cohort"],
            "STA": r["STA"],
            "cell": r["cell"],
            "site": r["site"],
            "harvest_date": r["harvest_date"],
            "campaign_id": r["campaign_id"],
            "site_id": r["site_id"],
            "site_date_id": r["site_date_id"],
            "m_quadrats": str(r["m_quadrats"]),
            "member_eval_ids_json": jdump(r["member_eval_ids"]),
            "el_E5": str(r["el_E5"]),
            "el_E1": str(r["el_E1"]),
            "el_E4": str(r["el_E4"]),
            "el_PF60": str(r["el_PF60"]),
            "el_K2_ALL16": str(r["el_K2_ALL16"]),
            "el_K2_MONO12": str(r["el_K2_MONO12"]),
            "live_dry_g_m2": numfmt(r["live_dry"], 6),
            "dead_dry_g_m2": numfmt(r["dead_dry"], 6),
            "shootbase_dry_g_m2": numfmt(r["shootbase_dry"], 6),
            "live_c_gC_m2": numfmt(r["live_c"], 6),
            "dead_c_gC_m2": numfmt(r["dead_c"], 6),
            "shootbase_c_gC_m2": numfmt(r["shootbase_c"], 6),
            "T1_LIVE_DRY": numfmt(r["T1_LIVE_DRY"], 6),
            "T1_LIVE_C": numfmt(r["T1_LIVE_C"], 6),
            "T2_CANOPY_LD_DRY": numfmt(r["T2_CANOPY_LD_DRY"], 6),
            "T2_CANOPY_LD_C": numfmt(r["T2_CANOPY_LD_C"], 6),
            "T2_CANOPY_LD_C_LIT_0422_0449": numfmt(r["T2_CANOPY_LD_C_LIT"], 6),
            "T3_TOTAL_AG_DRY": numfmt(r["T3_TOTAL_AG_DRY"], 6),
            "T3_TOTAL_AG_C": numfmt(r["T3_TOTAL_AG_C"], 6),
            "T4_LIVE_FRAC": numfmt(r["T4_LIVE_FRAC"], 8),
            "T4_LIVE_FRAC_CLIPPED": numfmt(r["T4_LIVE_FRAC_CLIPPED"], 8),
            "T4_LIVE_FRAC_LOGIT": numfmt(r["T4_LIVE_FRAC_LOGIT"], 8),
            "nontarget_ag_dry_g_m2": numfmt(r["nontarget_ag_dry"], 6),
            "verification_status": r["verification_status"],
            "provenance_tier": PROVENANCE_TIER,
        })
    rows.sort(key=lambda r: (r["row_level"], r["composite_scope"], r["record_id"]))
    return fields, rows


def format_subsupport_rows(q_records, comp_records, q_feats, c_feats):
    fields = [
        "row_level", "composite_scope", "record_id", "cohort", "support_id",
        "product_branch", "shift_id", "n_pass_cells", "n_unique_c10_cells_composite",
        "w_pass", "max_abs_band_diff_vs_l2",
    ] + NUMERIC_FEAT_KEYS + ["provenance_tier"]
    rows = []
    for (eid, br, sid), f in sorted(q_feats.items()):
        rec = q_records[eid]
        row = {
            "row_level": "QUADRAT",
            "composite_scope": "QUADRAT",
            "record_id": eid,
            "cohort": rec["cohort"],
            "support_id": sid,
            "product_branch": br,
            "shift_id": "S0",
            "n_pass_cells": str(f["n_pass_cells"]),
            "n_unique_c10_cells_composite": "NOT_APPLICABLE",
            "w_pass": numfmt(f["w_pass"], 9),
            "max_abs_band_diff_vs_l2": "%.3e" % f["max_abs_band_diff_vs_l2"],
            "provenance_tier": PROVENANCE_TIER,
        }
        for k in NUMERIC_FEAT_KEYS:
            row[k] = numfmt(f[k], 8)
        rows.append(row)
    for (sc_name, sd_id, br, sid), f in sorted(c_feats.items()):
        rec = comp_records[sc_name][sd_id]
        row = {
            "row_level": "COMPOSITE_SITE_DATE",
            "composite_scope": sc_name,
            "record_id": sd_id,
            "cohort": rec["cohort"],
            "support_id": sid,
            "product_branch": br,
            "shift_id": "S0",
            "n_pass_cells": str(f["n_pass_cells"]),
            "n_unique_c10_cells_composite": str(f["n_unique_c10_cells_composite"]),
            "w_pass": numfmt(f["w_pass"], 9),
            "max_abs_band_diff_vs_l2": "NOT_APPLICABLE",
            "provenance_tier": PROVENANCE_TIER,
        }
        for k in NUMERIC_FEAT_KEYS:
            row[k] = numfmt(f[k], 8)
        rows.append(row)
    rows.sort(key=lambda r: (
        r["row_level"], r["composite_scope"], r["record_id"], r["support_id"], r["product_branch"]
    ))
    return fields, rows


def main():
    t0 = time.time()
    utc_start = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    before_snap = snapshot_art()
    pycache_dir = os.path.join(ART, "__pycache__")
    pycache_before = len([f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))])
    producer_path = os.path.abspath(__file__)
    producer_sha = before_snap[producer_path][0]

    # Refuse overwrite of any existing phaseL3b1_r2_* output file
    if not DRY_RUN:
        for fn in OUTPUT_FILES:
            fp = os.path.join(ART, PFX + fn)
            if os.path.exists(fp):
                raise FileExistsError("refusing to overwrite %s" % fp)

    R = load_all_inputs()
    input_specs = list(BASE_INPUT_SPECS) + [(fn, "Frozen H4 SR output array") for fn in R["sr_files"]]
    input_manifest = []
    for fn, role in sorted(input_specs):
        p = os.path.join(ART, fn)
        ok = os.path.isfile(p)
        input_manifest.append({
            "path": p,
            "sha256": (sha256_of(p) if ok else "MISSING"),
            "size_bytes": str(os.path.getsize(p) if ok else 0),
            "role": role,
            "availability": ("AVAILABLE" if ok else "MISSING"),
        })
        if not ok:
            raise FileNotFoundError(p)

    log_path = os.path.join(ART, PFX + "progress.log")
    if not DRY_RUN:
        open_progress_log(log_path)

    try:
        log("Phase L3b-1 starting (%s) pre_snap=%d pycache=%d" % (
            "DRY_RUN" if DRY_RUN else "FULL_RUN", len(before_snap), pycache_before))
        q_records, comp_records = build_multipool_targets(R)
        log("Built multi-pool targets: %d quadrats; composite scopes=%s" % (
            len(q_records), {k: len(v) for k, v in comp_records.items()}))
        q_feats, c_feats, q_cells_raw, gate_info = extract_all_subsupport(R, q_records, comp_records)
        log("Sub-support gate PASSED across all 6 branches: worst C10 diff=%.3e, worst all diff=%.3e" % (
            max(gate_info["c10_gate_max_diff"].values()), max(gate_info["gate_max_diff"].values())))
        scale_rows = build_scale_diagnostics(R, q_records, comp_records, q_feats, c_feats, q_cells_raw)
        log("Completed scale_geolocation_diagnostics: rows=%d" % len(scale_rows))
        kkt_list = []
        pred_rows, oof_rows, score_index = run_all_benchmarks(q_records, comp_records, q_feats, c_feats, kkt_list)
        log("Completed B1..B5 benchmarks: preds=%d oof_configs=%d" % (len(pred_rows), len(oof_rows)))
        comp_rows = build_paired_comparisons(score_index)
        log("Completed paired_comparisons: rows=%d" % len(comp_rows))
        k2_rows = run_k2_transfer(q_records, comp_records, q_feats, c_feats, kkt_list)
        log("Completed k2_transfer: rows=%d; worst_kkt=%.3e" % (
            len(k2_rows), max(kkt_list) if kkt_list else 0.0))

        tgt_fields, tgt_comp_rows = format_multipool_rows(q_records, comp_records)
        sub_fields, sub_rows = format_subsupport_rows(q_records, comp_records, q_feats, c_feats)

        pred_rows.sort(key=lambda r: (
            r["benchmark_id"], r["eval_level"], r["support_id"], r["target_id"],
            r["cv_scheme"], r["product_branch"], r["model_id"], r["record_id"]
        ))
        oof_rows.sort(key=lambda r: (
            r["benchmark_id"], r["eval_level"], r["support_id"], r["target_id"],
            r["cv_scheme"], r["product_branch"], r["model_id"]
        ))

        sum_rows = build_summary(
            tgt_comp_rows, sub_rows, scale_rows, pred_rows, oof_rows, comp_rows, k2_rows, gate_info, kkt_list)

        if not DRY_RUN:
            proto_path = os.path.join(ART, PFX + "protocol.md")
            with open(proto_path, "w", encoding="utf-8") as fh:
                fh.write(build_protocol_md(utc_start, producer_sha))
            write_csv("input_manifest.csv", ["path", "sha256", "size_bytes", "role", "availability"], input_manifest)
            write_csv("multipool_targets_and_composites.csv", tgt_fields, tgt_comp_rows)
            write_csv("subsupport_features.csv", sub_fields, sub_rows)
            write_csv("scale_geolocation_diagnostics.csv", list(scale_rows[0].keys()), scale_rows)
            pub_pred_fields = [
                "benchmark_id", "eval_level", "support_id", "target_id", "cv_scheme",
                "product_branch", "model_id", "record_id", "fold_id", "n_train_fold",
                "y_obs", "y_pred", "residual", "sq_error", "abs_error",
                "alpha_selected", "kkt_residual", "provenance_tier", "discovery_origin",
            ]
            write_csv("oof_predictions.csv", pub_pred_fields, pred_rows)
            write_csv("oof_metrics.csv", list(oof_rows[0].keys()), oof_rows)
            write_csv("paired_comparisons.csv", list(comp_rows[0].keys()), comp_rows)
            write_csv("k2_transfer.csv", list(k2_rows[0].keys()), k2_rows)
            write_csv("summary.csv", list(sum_rows[0].keys()), sum_rows)
            log("Wrote protocol, input_manifest, 7 analytical tables, and summary")
    finally:
        if not DRY_RUN:
            close_progress_log()

    val_rows = build_validation(
        R, q_records, comp_records, q_feats, c_feats, gate_info,
        tgt_comp_rows, sub_rows, scale_rows, pred_rows, oof_rows, comp_rows, k2_rows, sum_rows,
        kkt_list, before_snap, pycache_before, DRY_RUN,
    )
    n_pass = sum(1 for r in val_rows if r["result"] == "PASS")
    n_fail = len(val_rows) - n_pass
    utc_end = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    elapsed = time.time() - t0

    # Construct protocol_md and meta_rows cleanly in both dry-run and full run
    proto_md_text = build_protocol_md(utc_start, producer_sha)
    pres_snap = snapshot_art()
    pre_frozen_items = {p: v for p, v in before_snap.items() if not os.path.basename(p).startswith(PFX)}
    pre_l3b1_items = {p: v for p, v in before_snap.items() if not os.path.basename(p).startswith("phaseL3b1")}
    pre_frozen_cnt = len(pre_frozen_items)
    pre_unch_cnt = sum(1 for p, v in pre_frozen_items.items() if pres_snap.get(p) == v)
    pre_l3b1_cnt = len(pre_l3b1_items)
    pre_l3b1_unch_cnt = sum(1 for p, v in pre_l3b1_items.items() if pres_snap.get(p) == v)
    meta_rows = [
        ("prefix", PFX),
        ("provenance_tier", PROVENANCE_TIER),
        ("utc_started", utc_start),
        ("utc_finished", utc_end),
        ("elapsed_seconds", "%.3f" % elapsed),
        ("peak_rss_mb", "%.2f" % peak_rss()),
        ("python_executable", sys.executable),
        ("python_version", sys.version.split()[0]),
        ("dont_write_bytecode", str(sys.dont_write_bytecode)),
        ("numpy_version", np.__version__),
        ("pyproj_version", pyproj.__version__),
        ("shapely_version", shapely.__version__),
        ("producer_script", producer_path),
        ("producer_sha256", producer_sha),
        ("gee_calls", "0"),
        ("auth_json_files_touched", "0"),
        ("authgee_imported", "False"),
        ("torch_imported", "False"),
        ("sr_forward_passes", "0"),
        ("n_inputs", str(len(input_manifest))),
        ("n_preexisting_frozen_files", str(pre_frozen_cnt)),
        ("n_preexisting_unchanged", str(pre_unch_cnt)),
        ("n_preexisting_l0_to_l3_files", str(pre_l3b1_cnt)),
        ("n_preexisting_l0_to_l3_unchanged", str(pre_l3b1_unch_cnt)),
        ("pycache_count_before", str(pycache_before)),
        ("pycache_count_after", str(len([
            f for f in os.listdir(pycache_dir)
            if os.path.isfile(os.path.join(pycache_dir, f))]))),
        ("validation_pass", str(n_pass)),
        ("validation_fail", str(n_fail)),
        ("validation_total", str(len(val_rows))),
    ]
    assert len(proto_md_text) > 100 and len(meta_rows) > 20

    if DRY_RUN:
        sys.stdout.write(
            "DRY_RUN PASS=%d FAIL=%d total=%d | worst_C10_diff=%.3e | oof_rows=%d comp_rows=%d k2_rows=%d | shapely=%s | elapsed=%.2fs peak_rss=%.1fMB\n"
            % (n_pass, n_fail, len(val_rows), max(gate_info["c10_gate_max_diff"].values()),
               len(oof_rows), len(comp_rows), len(k2_rows), shapely.__version__, elapsed, peak_rss())
        )
        for r in val_rows:
            sys.stdout.write("  [%s] %s/%s: %s\n" % (r["result"], r["section"], r["check"], r["observed"]))
        sys.exit(1 if n_fail else 0)

    write_csv("validation.csv", ["section", "check", "expected", "observed", "result", "detail"], val_rows)
    write_csv("run_metadata.csv", ["parameter", "value"], [{"parameter": k, "value": v} for k, v in meta_rows])

    pres_snap2 = snapshot_art()
    pres_rows = preservation_rows(before_snap, pres_snap2)
    write_csv(
        "preservation_manifest.csv",
        ["path", "sha256_before", "size_before_bytes", "sha256_after", "size_after_bytes", "status", "scope_note"],
        pres_rows,
    )

    out_specs = [
        ("multipool_targets_and_composites.csv", len(tgt_comp_rows), "60 PF + 16 K2 quadrats and site-date composites"),
        ("subsupport_features.csv", len(sub_rows), "C10/P0 sub-support distributions, f_veg_nir, and RE/RGB indices"),
        ("scale_geolocation_diagnostics.csv", len(scale_rows), "P0 collisions, variogram, ANOVA decomposition, C10 overlap"),
        ("oof_predictions.csv", len(pred_rows), "Out-of-fold predictions across B1..B5"),
        ("oof_metrics.csv", len(oof_rows), "OOF metrics, oracle-normalized R2, and exact 2^G p-values"),
        ("paired_comparisons.csv", len(comp_rows), "Branch, C10-vs-P0 support, and model reformulation comparisons"),
        ("k2_transfer.csv", len(k2_rows), "K2 descriptive summaries and zero-shot cross-year PS_3m transfer"),
        ("summary.csv", len(sum_rows), "Full-enum counts, band-gate checks, and key metric highlights"),
        ("validation.csv", len(val_rows), "Automated extraction gate, KKT, perm_p, and immutability checks"),
        ("input_manifest.csv", len(input_manifest), "SHA-256 and byte sizes of 46 frozen local input files"),
        ("preservation_manifest.csv", len(pres_rows), "Before/after SHA-256 preservation manifest"),
        ("run_metadata.csv", len(meta_rows), "Execution provenance, offline flags, and validation counts"),
        ("protocol.md", "NOT_APPLICABLE", "Phase L3b-1 closed specification summary"),
        ("progress.log", "NOT_APPLICABLE", "Closed stdout/stderr progress log"),
    ]
    out_man = []
    for fn, rc, role in sorted(out_specs):
        fp = os.path.join(ART, PFX + fn)
        out_man.append({
            "path": fp,
            "sha256": sha256_of(fp),
            "size_bytes": str(os.path.getsize(fp)),
            "row_count": str(rc),
            "role": role,
        })
    assert len(out_man) == 14, len(out_man)
    write_csv("output_manifest.csv", ["path", "sha256", "size_bytes", "row_count", "role"], out_man)

    final_snap = snapshot_art()
    added = sorted(set(final_snap) - set(before_snap))
    assert len(added) == 15, len(added)
    assert all(os.path.basename(p).startswith(PFX) for p in added)
    assert all(final_snap[p] == before_snap[p] for p in before_snap)
    pycache_after = len([f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))])
    assert pycache_after == pycache_before == 12, (pycache_after, pycache_before)

    sys.stdout.write(
        "PHASE L3B-1 COMPLETE: PASS=%d FAIL=%d total=%d | pre_frozen_unchanged=%d/%d (L0-L3=%d/1061) | "
        "added=%d | pycache=%d | elapsed=%.2fs\n" % (
            n_pass, n_fail, len(val_rows), pre_unch_cnt, pre_frozen_cnt, pre_l3b1_unch_cnt, len(added), pycache_after, elapsed))
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
