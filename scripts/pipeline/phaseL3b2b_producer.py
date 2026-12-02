#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase L3b-2b producer -- 100% OFFLINE multi-sensor VSWIR + SAR + PlanetScope
fusion, target harmonization, and optical LAI-2200 / 6 m2 validation bridge.

Strictly offline:
  - sys.dont_write_bytecode = True BEFORE any other import.
  - Zero GEE / network calls; zero Auth/*.json access; zero imports of
    ee, AuthGEE, AuthGEESTAs34, torch, phaseL1_r3_producer, phaseL2_r3_producer.
  - Reads .xlsx purely with stdlib zipfile + xml.etree.ElementTree.
  - Executes EXP1..EXP6 under provenance_tier = POST_L3_REFORMULATED_PROSPECTIVE.
"""
import sys

sys.dont_write_bytecode = True

import collections
import csv
import datetime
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
import scipy.stats

ART = "/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
DOCS_ROOT = "/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation"
PFX = "phaseL3b2b_"
PROVENANCE_TIER = "POST_L3_REFORMULATED_PROSPECTIVE"
DRY_RUN = "--dry-run" in sys.argv

ALPHAS = [0.1, 1.0, 10.0, 100.0]
WATER_NIR_ANCHOR = 0.0205
PHI_CLIP_LO = 0.02
PHI_CLIP_HI = 0.98
LIT_C_LIVE = 0.422
LIT_C_DEAD = 0.449
MC_DRAWS = 100_000
MC_SEED = 20261122
KKT_TOL = 1e-10

E_WATER = np.array([0.025, 0.025, 0.020, 0.015, 0.008, 0.005], dtype=np.float64)
S2_VSWIR6_COLS = ["s2_b2", "s2_b3", "s2_b4", "s2_b8a", "s2_b11", "s2_b12"]

OUTPUT_FILES = [
    "targets_harmonized.csv",
    "oof_predictions.csv",
    "oof_metrics.csv",
    "paired_comparisons.csv",
    "transfer_and_hydrology.csv",
    "summary.csv",
    "validation.csv",
    "input_manifest.csv",
    "preservation_manifest.csv",
    "run_metadata.csv",
    "protocol.md",
    "progress.log",
    "output_manifest.csv",
]

COORD_PREC_GROUPS = [
    "SITE_DATE_CENTROID",
    "STATION_REFERENCE",
    "PLOT_GARMIN_GDB",
]
P_METHODS = [
    "EXACT_2G",
    "MC_100000_SEED_20261122",
    "UNDERPOWERED_LT_6",
    "NOT_APPLICABLE_M0_BASELINE",
]
EXPERIMENTS = [
    "EXP1_PFLUX_EXPANDED",
    "EXP2_MK2017_15SITES",
    "EXP3_POOLED_24SITES_AND_TRANSFER",
    "EXP4_OPTICAL_LAI2200_BRIDGE",
    "EXP5_6M2_STEM_DENSITY_AND_WATER_DEPTH",
    "EXP6_TWO_STAGE_SWIR_LIVE_FRAC_AND_C20",
]
WEIGHTING_MODES = [
    "UNWEIGHTED",
    "PREC_WEIGHTED",
    "COORD_TIER_ADJUSTED",
]
DIAG_FLAGS = [
    "RS_ONLY",
    "USES_IN_SITU_AWD_DIAG",
]

_LOG_SAVED_FDS = None
_PERM_SIGNS_CACHE = {}
_MC_SIGNS_CACHE = {}


# --------------------------------------------------------------------------- #
# Logging, I/O, hashing, and preservation utilities
# --------------------------------------------------------------------------- #
def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def jdump(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def numfmt(v, nd=6):
    if v is None:
        return "NOT_APPLICABLE"
    f = float(v)
    if math.isnan(f) or math.isinf(f):
        raise ValueError(f"Non-finite numeric value encountered: {v!r}")
    return f"{f:.{nd}f}"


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


# --------------------------------------------------------------------------- #
# Pure-Python stdlib XML .xlsx reader (zero openpyxl)
# --------------------------------------------------------------------------- #
def _xlsx_col_to_idx(ref):
    m = re.match(r"([A-Z]+)", ref)
    if not m:
        return -1
    n = 0
    for ch in m.group(1):
        n = n * 26 + (ord(ch) - ord("A") + 1)
    return n - 1


def _parse_excel_date(v):
    v = str(v).strip()
    if not v or v == ".":
        return ""
    if re.fullmatch(r"\d{4}-\d{2}-\d{2}.*", v):
        return v[:10]
    try:
        fv = float(v)
        d = datetime.date(1899, 12, 30) + datetime.timedelta(days=int(fv))
        return d.isoformat()
    except Exception:
        return v


def read_xlsx_sheet(path, sheet_name):
    """Read all rows from an .xlsx worksheet using stdlib zipfile + ElementTree."""
    ns = {
        "s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
        "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
    }
    with zipfile.ZipFile(path, "r") as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        relmap = {e.attrib["Id"]: e.attrib["Target"] for e in rels}
        target = None
        for sh in wb.findall(".//s:sheet", ns):
            if sh.attrib.get("name") == sheet_name:
                rid = sh.attrib[
                    "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
                ]
                target = relmap[rid]
                break
        if target is None:
            raise KeyError(f"Sheet {sheet_name!r} missing in {path}")
        if not target.startswith("xl/"):
            target = "xl/" + target.lstrip("/")

        sst = []
        if "xl/sharedStrings.xml" in z.namelist():
            root_sst = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root_sst.findall(".//s:si", ns):
                sst.append("".join(t.text or "" for t in si.findall(".//s:t", ns)))

        def _cell_val(c):
            t = c.attrib.get("t", "")
            if t == "s":
                v = c.find("s:v", ns)
                return sst[int(v.text)] if (v is not None and v.text is not None) else ""
            if t == "inlineStr":
                is_el = c.find("s:is", ns)
                return (
                    "".join(x.text or "" for x in is_el.findall(".//s:t", ns))
                    if is_el is not None
                    else ""
                )
            v = c.find("s:v", ns)
            return v.text if (v is not None and v.text is not None) else ""

        root = ET.fromstring(z.read(target))
        all_rows = root.findall(".//s:sheetData/s:row", ns)
        hdr_pos = None
        hdr_map = None
        for k, r_el in enumerate(all_rows):
            rm = {}
            for idx_seq, c_el in enumerate(r_el.findall("s:c", ns)):
                ref = c_el.attrib.get("r", "")
                idx = _xlsx_col_to_idx(ref) if ref else idx_seq
                rm[idx] = str(_cell_val(c_el)).strip()
            lows = {v.lower(): idx for idx, v in rm.items() if v}
            if "plot" in lows and "date" in lows:
                hdr_pos = k
                hdr_map = {idx: name for idx, name in rm.items() if name}
                break
        if hdr_pos is None:
            raise ValueError(f"Header row with Plot & Date not found in {path}::{sheet_name}")

        out = []
        for r_el in all_rows[hdr_pos + 1 :]:
            rm = {}
            for idx_seq, c_el in enumerate(r_el.findall("s:c", ns)):
                ref = c_el.attrib.get("r", "")
                idx = _xlsx_col_to_idx(ref) if ref else idx_seq
                rm[idx] = str(_cell_val(c_el)).strip()
            rec = {h: rm.get(idx, "") for idx, h in hdr_map.items()}
            if rec.get("Plot", "").lower() == "plot" and rec.get("Date", "").lower() == "date":
                continue
            if any(v != "" for v in rec.values()):
                rec["_xml_row"] = str(r_el.attrib.get("r", ""))
                out.append(rec)
        return out


# --------------------------------------------------------------------------- #
# Target & Feature Harmonization
# --------------------------------------------------------------------------- #
def _is_valid_num(s):
    if s is None:
        return False
    st = str(s).strip()
    if st in ("", "NA", "NaN", "nan", "UNKNOWN", "NOT_APPLICABLE", "."):
        return False
    try:
        v = float(st)
        return not (math.isnan(v) or math.isinf(v))
    except Exception:
        return False


def _season_id_for_mk(date_str):
    ym = date_str[:7]
    if ym in ("2016-06", "2016-07"):
        return "MK_S1_2016_06"
    if ym == "2016-11":
        return "MK_S2_2016_11"
    if ym in ("2017-01", "2017-02"):
        return "MK_S3_2017_01"
    if ym == "2017-07":
        return "MK_S4_2017_07"
    if ym == "2017-11":
        return "MK_S5_2017_11"
    if ym == "2018-01":
        return "MK_S6_2018_01"
    return "NOT_APPLICABLE"


def _coord_prec_group(coord_tier):
    if coord_tier in ("SITE_DATE_CENTROID_PRIMARY", "SITE_DATE_CENTROID_FALLBACK"):
        return "SITE_DATE_CENTROID"
    if coord_tier in ("STATION_REFERENCE", "PLOT_GARMIN_GDB"):
        return coord_tier
    raise ValueError(f"Unknown coord_tier: {coord_tier!r}")


def load_inputs_and_harmonize():
    p_units = os.path.join(ART, "phaseL3b2a_units.csv")
    p_scenes = os.path.join(ART, "phaseL3b2a_scene_manifest.csv")
    p_feats = os.path.join(ART, "phaseL3b2a_features_c10_c20.csv")
    p_gt = os.path.join(ART, "phaseA_master_groundtruth.csv")
    p_cand = os.path.join(ART, "phaseD_additional_biomass_target_candidates.csv")
    p_mk_lai = os.path.join(
        DOCS_ROOT,
        "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_LeafGrowth_LAI_Photo_2016_2017.xlsx",
    )
    p_mk_d16 = os.path.join(
        DOCS_ROOT,
        "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_Cattail Density_2016_2017.xlsx",
    )
    p_mk_d17 = os.path.join(
        DOCS_ROOT,
        "Data/Data/STA34 Cell2A_2015_2018/2017 Wet Season/STA34_Cattail Density_2017_2018.xlsx",
    )
    p_ct_lai = os.path.join(
        DOCS_ROOT,
        "Data/Data/STA1W Cell2A_Monitoring Data/Cattail Density/STA 1W_LeafGroth_LAI_photo_2015.xlsx",
    )

    input_specs = [
        (p_units, "Frozen Phase L3b-2a 178-unit deduplicated roster"),
        (p_scenes, "Frozen Phase L3b-2a scene manifest"),
        (p_feats, "Frozen Phase L3b-2a C10 & C20 multi-sensor feature table"),
        (p_gt, "PFLUX quadrat biomass & carbon groundtruth"),
        (p_cand, "MK_SECOND, MK_THIRD, CT_FINAL biomass & carbon groundtruth"),
        (p_mk_lai, "MK 2016-2017 LAI-2200 optical measurements"),
        (p_mk_d16, "MK 2016-2017 6 m2 cattail density & AWD cm"),
        (p_mk_d17, "MK 2017-2018 6 m2 cattail density & AWD cm (duplicate block check)"),
        (p_ct_lai, "CT STA-1W 2015 LAI-2200 optical measurements"),
    ]
    input_manifest = []
    for p, role in sorted(input_specs):
        ok = os.path.isfile(p)
        if not ok:
            raise FileNotFoundError(f"Missing required input: {p}")
        input_manifest.append(
            {
                "path": p,
                "sha256": sha256_of(p),
                "size_bytes": str(os.path.getsize(p)),
                "role": role,
                "availability": "AVAILABLE",
            }
        )

    units_raw = sorted(rd_csv_abs(p_units), key=lambda r: r["unit_id"])
    assert len(units_raw) == 178, f"Expected 178 units, got {len(units_raw)}"
    assert len({r["unit_id"] for r in units_raw}) == 178

    scene_rows = rd_csv_abs(p_scenes)
    feat_rows = rd_csv_abs(p_feats)
    assert len(feat_rows) == 1068, f"Expected 1068 feature rows, got {len(feat_rows)}"

    # Index features by (unit_id, support_id) -> dict of numeric sensor features + ok flags
    feats_by_us = collections.defaultdict(dict)
    feat_meta_by_us = {}
    for r in feat_rows:
        uid = r["unit_id"]
        sid = r["support_id"]
        sb = r["sensor_branch"]
        ok = r["index_status"] == "COMPUTED"
        causal = r["lag_regime"] == "CAUSAL_PRE_OR_SAMEDAY"
        feats_by_us[(uid, sid)][f"_ok_{sb}"] = ok
        feats_by_us[(uid, sid)][f"_causal_{sb}"] = causal
        feats_by_us[(uid, sid)][f"_status_{sb}"] = r["support_status"]
        if not ok:
            continue
        if sb == "S2_VSWIR_10B":
            for c in [
                "s2_b2", "s2_b3", "s2_b4", "s2_b5", "s2_b6", "s2_b7",
                "s2_b8", "s2_b8a", "s2_b11", "s2_b12",
                "ndre1", "ndre2", "ci_re", "psri_b6", "psri_b5",
                "ndii_b11", "ndwi_b12", "ndsvi", "sti", "ndti_swir",
                "swir_ratio", "gv_npv_contrast",
            ]:
                feats_by_us[(uid, sid)][c] = float(r[c])
            feats_by_us[(uid, sid)]["s2_ndvi"] = float(r["ndvi"])
            feats_by_us[(uid, sid)]["s2_evi2"] = float(r["evi2"])
        elif sb == "S1_SAR_IW":
            for c in [
                "vv_lin_mean", "vh_lin_mean", "vv_lin_std", "vh_lin_std",
                "angle_deg_mean", "vv_db", "vh_db",
                "vv_gamma0_db", "vh_gamma0_db", "vh_vv_ratio_lin", "vh_vv_db", "rvi",
            ]:
                feats_by_us[(uid, sid)][c] = float(r[c])
        elif sb == "PS_3m":
            feats_by_us[(uid, sid)]["ps_blue"] = float(r["blue_refl"])
            feats_by_us[(uid, sid)]["ps_green"] = float(r["green_refl"])
            feats_by_us[(uid, sid)]["ps_red"] = float(r["red_refl"])
            feats_by_us[(uid, sid)]["ps_nir"] = float(r["nir_refl"])
            feats_by_us[(uid, sid)]["ps_ndvi"] = float(r["ndvi"])
            feats_by_us[(uid, sid)]["ps_evi2"] = float(r["evi2"])
            feats_by_us[(uid, sid)]["ps_nir_p10"] = float(r["nir_p10"])
            feats_by_us[(uid, sid)]["ps_nir_p50"] = float(r["nir_p50"])
            feats_by_us[(uid, sid)]["ps_nir_p90"] = float(r["nir_p90"])
            feats_by_us[(uid, sid)]["ps_nir_std"] = float(r["nir_std"])
            feats_by_us[(uid, sid)]["ps_nir_cv"] = float(r["nir_cv"])
            feats_by_us[(uid, sid)]["ps_nir_iqr"] = float(r["nir_iqr"])
            feats_by_us[(uid, sid)]["ps_f_veg_nir"] = float(r["f_veg_nir"])
            feats_by_us[(uid, sid)]["ps_nir_veg_only_mean"] = float(r["nir_veg_only_mean"])

    # 1. PFLUX_TYPHA_SD (27 site-dates, 126 complete foliar quadrats)
    gt_rows = rd_csv_abs(p_gt)
    pf_quads = collections.defaultdict(dict)
    for r in gt_rows:
        if "typha" not in r["SPECIES"].lower():
            continue
        qk = (r["date"], r["STA"], r["CELL"], r["SITE"], r["subsite_derived"])
        comp = r["COMPONENT"]
        assert comp not in pf_quads[qk], f"Duplicate component {qk} {comp}"
        pf_quads[qk][comp] = r

    pf_foliar_quads = {
        k: v
        for k, v in pf_quads.items()
        if "LIVE LEAVES" in v
        and "DEAD LEAVES" in v
        and _is_valid_num(v["LIVE LEAVES"]["dry_g_m2"])
        and _is_valid_num(v["DEAD LEAVES"]["dry_g_m2"])
    }
    assert len(pf_foliar_quads) == 126, f"Expected 126 PFLUX foliar quadrats, got {len(pf_foliar_quads)}"
    assert all(
        "SHOOTBASE" in v and _is_valid_num(v["SHOOTBASE"]["dry_g_m2"])
        for v in pf_foliar_quads.values()
    ), "Expected all 126 PFLUX foliar quadrats to have SHOOTBASE dry"

    pf_by_sd = collections.defaultdict(list)
    for k, v in sorted(pf_foliar_quads.items()):
        date, sta, cell, site, subsite = k
        uid = f"PF_{sta}_{cell}_{site}_{date}"
        q_live_d = float(v["LIVE LEAVES"]["dry_g_m2"])
        q_dead_d = float(v["DEAD LEAVES"]["dry_g_m2"])
        q_sb_d = float(v["SHOOTBASE"]["dry_g_m2"])
        q_can_d = q_live_d + q_dead_d
        q_ag_d = q_can_d + q_sb_d
        q_phi = q_live_d / q_can_d

        has_c_fol = _is_valid_num(v["LIVE LEAVES"]["carbon_gC_m2"]) and _is_valid_num(
            v["DEAD LEAVES"]["carbon_gC_m2"]
        )
        has_c_ag = has_c_fol and _is_valid_num(v["SHOOTBASE"]["carbon_gC_m2"])
        q_live_c = float(v["LIVE LEAVES"]["carbon_gC_m2"]) if has_c_fol else None
        q_dead_c = float(v["DEAD LEAVES"]["carbon_gC_m2"]) if has_c_fol else None
        q_can_c = (q_live_c + q_dead_c) if has_c_fol else None
        q_sb_c = float(v["SHOOTBASE"]["carbon_gC_m2"]) if has_c_ag else None
        q_ag_c = (q_can_c + q_sb_c) if has_c_ag else None
        pf_by_sd[uid].append(
            {
                "subsite": subsite,
                "live_dry": q_live_d,
                "dead_dry": q_dead_d,
                "canopy_dry": q_can_d,
                "shootbase_dry": q_sb_d,
                "ag_dry": q_ag_d,
                "live_frac": q_phi,
                "live_c": q_live_c,
                "dead_c": q_dead_c,
                "canopy_c": q_can_c,
                "shootbase_c": q_sb_c,
                "ag_c": q_ag_c,
            }
        )
    assert len(pf_by_sd) == 27, f"Expected 27 PFLUX site-dates, got {len(pf_by_sd)}"

    # 2. MK_SECOND (15), MK_THIRD (15), CT_FINAL (18 in roster; 20 total in file)
    cand_rows = rd_csv_abs(p_cand)
    cand_by_ds_pd = collections.defaultdict(dict)
    for r in cand_rows:
        ds = r["dataset_id"]
        if ds not in ("MK_SECOND", "MK_THIRD", "CT_FINAL"):
            continue
        if r["component"] not in ("LIVE_LEAVES", "DEAD", "SHOOTBASE"):
            continue
        cand_by_ds_pd[(ds, r["site_plot"].strip(), r["mass_collection_date"].strip())][
            r["component"]
        ] = r

    # 3. MK_LAI (45), MK_DENSITY_6M2 (90), CT_LAI (32)
    mk_lai_raw = [
        r for r in read_xlsx_sheet(p_mk_lai, "Leaf Area Index")
        if re.fullmatch(r"MK\d+", r.get("Plot", "")) and _parse_excel_date(r.get("Date", ""))
    ]
    assert len(mk_lai_raw) == 45, f"Expected 45 MK_LAI rows, got {len(mk_lai_raw)}"
    mk_lai_map = {}
    for r in mk_lai_raw:
        k = (r["Plot"], _parse_excel_date(r["Date"]))
        assert k not in mk_lai_map, f"Duplicate MK_LAI {k}"
        mk_lai_map[k] = float(r["Leaf Area Index"])

    mk_d16_raw = [
        r for r in read_xlsx_sheet(p_mk_d16, "Jump Data")
        if re.fullmatch(r"MK\d+", r.get("Plot", "")) and _parse_excel_date(r.get("Date", ""))
    ]
    assert len(mk_d16_raw) == 45, f"Expected 45 MK_D16 rows, got {len(mk_d16_raw)}"

    mk_d17_raw = [
        r for r in read_xlsx_sheet(p_mk_d17, "JMP data")
        if re.fullmatch(r"MK\d+", r.get("Plot", "")) and _parse_excel_date(r.get("Date", ""))
    ]
    assert len(mk_d17_raw) == 90, f"Expected 90 MK_D17 raw rows, got {len(mk_d17_raw)}"
    mk_d17_grouped = collections.defaultdict(list)
    for r in mk_d17_raw:
        mk_d17_grouped[(r["Plot"], _parse_excel_date(r["Date"]))].append(r)
    assert len(mk_d17_grouped) == 45, f"Expected 45 unique MK_D17 rows, got {len(mk_d17_grouped)}"

    # Assert exact equality of duplicated block rows before deduplicating!
    mk_d17_dup_mismatches = 0
    cmp_cols = ["STA-3/4", "Event", "Date", "Plot", "Zone", "AWD, cm", "AWD, ft",
                "Total Cattail m2", "Adults m2", "Juv m2", "Dead m2", "A/J Ratio"]
    for pd, items in mk_d17_grouped.items():
        assert len(items) == 2, f"Expected duplicate pair for {pd}, got {len(items)}"
        r0, r1 = items[0], items[1]
        for col in cmp_cols:
            if r0.get(col, "") != r1.get(col, ""):
                mk_d17_dup_mismatches += 1
    assert mk_d17_dup_mismatches == 0, f"MK_D17 duplicate mismatches={mk_d17_dup_mismatches}"

    mk_den_map = {}
    for r in mk_d16_raw + [items[0] for _pd, items in sorted(mk_d17_grouped.items())]:
        k = (r["Plot"], _parse_excel_date(r["Date"]))
        assert k not in mk_den_map, f"Overlap between 2016 and 2017 density {k}"
        live_m2 = float(r["Total Cattail m2"])
        ad_m2 = float(r["Adults m2"])
        juv_m2 = float(r["Juv m2"])
        dead_m2 = float(r["Dead m2"])
        awd_cm = float(r["AWD, cm"])
        tot_m2 = live_m2 + dead_m2
        assert tot_m2 > 0.0, f"Non-positive total shoots for {k}"
        mk_den_map[k] = {
            "live_shoots_m2": live_m2,
            "adults_m2": ad_m2,
            "juv_m2": juv_m2,
            "dead_shoots_m2": dead_m2,
            "total_shoots_m2": tot_m2,
            "live_shoot_frac": live_m2 / tot_m2,
            "awd_cm": awd_cm,
        }
    assert len(mk_den_map) == 90

    ct_lai_raw = [
        r for r in read_xlsx_sheet(p_ct_lai, "Leaf Area Index")
        if re.fullmatch(r"CT\d+", r.get("Plot", "")) and _parse_excel_date(r.get("Date", ""))
    ]
    ct_lai_map = {}
    for r in ct_lai_raw:
        k = (r["Plot"], _parse_excel_date(r["Date"]))
        if _is_valid_num(r.get("Leaf Area Index", "")):
            ct_lai_map[k] = float(r["Leaf Area Index"])

    # Build harmonized unit objects + formatted table rows
    unit_objs = []
    target_rows = []
    for u in units_raw:
        uid = u["unit_id"]
        cf = u["cohort_family"]
        sta = u["STA"]
        cell = u["CELL"]
        plot = u["site_or_plot"]
        dt = u["date"]
        cpg = _coord_prec_group(u["coord_tier"])

        has_pf = u["has_pflux_biomass"] == "True"
        has_mk_b = u["has_mk_biomass"] == "True"
        has_mk_l = u["has_mk_lai"] == "True"
        has_mk_d = u["has_mk_density6m2"] == "True"
        has_ct_b = u["has_ct_biomass"] == "True"
        has_ct_l = u["has_ct_lai"] == "True"

        if has_pf:
            bio_coh = "PFLUX_TYPHA_SD"
        elif has_mk_b and dt.startswith("2015"):
            bio_coh = "MK_SECOND"
        elif has_mk_b and dt.startswith("2017"):
            bio_coh = "MK_THIRD"
        elif has_ct_b:
            bio_coh = "CT_FINAL"
        else:
            bio_coh = "NOT_APPLICABLE"

        season_id = _season_id_for_mk(dt) if (has_mk_l or has_mk_d) else "NOT_APPLICABLE"
        campaign_month = dt[:7]

        n_qd = n_qc = n_qagc = "NOT_APPLICABLE"
        tc_flag = "NOT_APPLICABLE"
        t1_d = t1_c = dd_d = dd_c = t2_d = t2_c = sb_d = sb_c = t3_d = t3_c = t4 = None
        wsd_d = wsd_c = None
        q_recs = None

        if has_pf:
            qs = pf_by_sd[uid]
            q_recs = qs
            n_qd = len(qs)
            qs_c = [q for q in qs if q["canopy_c"] is not None]
            qs_agc = [q for q in qs if q["ag_c"] is not None]
            n_qc = len(qs_c)
            n_qagc = len(qs_agc)
            assert n_qc >= 2 and n_qc == n_qagc
            tc_flag = (
                "VERIFIED_TC_COMPLETE"
                if n_qc == n_qd
                else f"PARTIAL_LIVE_C_{n_qc}_OF_{n_qd}_QUADRATS"
            )
            t1_d = float(np.mean([q["live_dry"] for q in qs]))
            dd_d = float(np.mean([q["dead_dry"] for q in qs]))
            t2_d = float(np.mean([q["canopy_dry"] for q in qs]))
            sb_d = float(np.mean([q["shootbase_dry"] for q in qs]))
            t3_d = float(np.mean([q["ag_dry"] for q in qs]))
            t4 = t1_d / t2_d
            wsd_d = float(np.std([q["canopy_dry"] for q in qs], ddof=1))

            t1_c = float(np.mean([q["live_c"] for q in qs_c]))
            dd_c = float(np.mean([q["dead_c"] for q in qs_c]))
            t2_c = float(np.mean([q["canopy_c"] for q in qs_c]))
            sb_c = float(np.mean([q["shootbase_c"] for q in qs_agc]))
            t3_c = float(np.mean([q["ag_c"] for q in qs_agc]))
            wsd_c = float(np.std([q["canopy_c"] for q in qs_c], ddof=1))

        elif bio_coh in ("MK_SECOND", "MK_THIRD", "CT_FINAL"):
            comps = cand_by_ds_pd[(bio_coh, plot, dt)]
            assert set(comps.keys()) == {"LIVE_LEAVES", "DEAD", "SHOOTBASE"}, (bio_coh, plot, dt, comps.keys())
            n_qd = 1
            t1_d = float(comps["LIVE_LEAVES"]["dry_g_m2"])
            dd_d = float(comps["DEAD"]["dry_g_m2"])
            sb_d = float(comps["SHOOTBASE"]["dry_g_m2"])
            t2_d = t1_d + dd_d
            t3_d = t2_d + sb_d
            t4 = t1_d / t2_d

            has_lc = _is_valid_num(comps["LIVE_LEAVES"]["carbon_gC_m2"])
            has_dc = _is_valid_num(comps["DEAD"]["carbon_gC_m2"])
            has_sc = _is_valid_num(comps["SHOOTBASE"]["carbon_gC_m2"])
            assert has_lc and has_dc, (bio_coh, plot, dt)
            n_qc = 1
            t1_c = float(comps["LIVE_LEAVES"]["carbon_gC_m2"])
            dd_c = float(comps["DEAD"]["carbon_gC_m2"])
            t2_c = t1_c + dd_c
            if has_sc:
                n_qagc = 1
                sb_c = float(comps["SHOOTBASE"]["carbon_gC_m2"])
                t3_c = t2_c + sb_c
            else:
                n_qagc = 0
                sb_c = None
                t3_c = None

            if bio_coh == "CT_FINAL":
                tc_flag = "TC_FLAG_Q"
            elif not has_sc:
                tc_flag = "MISSING_SHOOTBASE_TC"
            else:
                tc_flag = "VERIFIED_TC_COMPLETE"

            q_recs = [
                {
                    "live_dry": t1_d,
                    "dead_dry": dd_d,
                    "canopy_dry": t2_d,
                    "shootbase_dry": sb_d,
                    "ag_dry": t3_d,
                    "live_frac": t4,
                    "live_c": t1_c,
                    "dead_c": dd_c,
                    "canopy_c": t2_c,
                    "shootbase_c": sb_c,
                    "ag_c": t3_c,
                }
            ]

        lai_val = None
        if has_mk_l:
            lai_val = mk_lai_map[(plot, dt)]
        elif has_ct_l:
            lai_val = ct_lai_map[(plot, dt)]

        den_rec = mk_den_map[(plot, dt)] if has_mk_d else None

        f10 = feats_by_us[(uid, "C10")]
        f20 = feats_by_us[(uid, "C20")]

        targets_dict = {}
        if t1_d is not None:
            targets_dict["T1_LIVE_DRY"] = t1_d
            targets_dict["T1_LIVE_C"] = t1_c
            targets_dict["T2_CANOPY_LD_DRY"] = t2_d
            targets_dict["T2_CANOPY_LD_C"] = t2_c
            targets_dict["T3_TOTAL_AG_DRY"] = t3_d
            if t3_c is not None:
                targets_dict["T3_TOTAL_AG_C"] = t3_c
            targets_dict["T4_LIVE_FRAC"] = t4
            targets_dict["SHOOTBASE_DRY"] = sb_d
        if lai_val is not None:
            targets_dict["LAI_2200"] = lai_val
        if den_rec is not None:
            targets_dict["LIVE_SHOOTS_M2"] = den_rec["live_shoots_m2"]
            targets_dict["DEAD_SHOOTS_M2"] = den_rec["dead_shoots_m2"]
            targets_dict["TOTAL_SHOOTS_M2"] = den_rec["total_shoots_m2"]
            targets_dict["LIVE_SHOOT_FRAC"] = den_rec["live_shoot_frac"]
            targets_dict["AWD_CM"] = den_rec["awd_cm"]

        # Inject in-situ awd_cm into feature dicts for M_S1_PLUS_AWD diagnostic on MK cohorts
        if den_rec is not None:
            f10["awd_cm"] = den_rec["awd_cm"]
            f20["awd_cm"] = den_rec["awd_cm"]
        f10["is_mk_station"] = 1.0 if cpg == "STATION_REFERENCE" else 0.0
        f20["is_mk_station"] = 1.0 if cpg == "STATION_REFERENCE" else 0.0

        unit_objs.append(
            {
                "unit_id": uid,
                "cohort_family": cf,
                "biomass_cohort": bio_coh,
                "season_id": season_id,
                "campaign_month": campaign_month,
                "site_id": u["site_id"],
                "cell_id": f"{sta}_{cell}",
                "STA": sta,
                "CELL": cell,
                "site_or_plot": plot,
                "date": dt,
                "E0_utm": float(u["E0_utm"]),
                "N0_utm": float(u["N0_utm"]),
                "coord_tier": u["coord_tier"],
                "coord_precision_group": cpg,
                "has_pflux_biomass": has_pf,
                "has_mk_biomass": has_mk_b,
                "has_mk_lai": has_mk_l,
                "has_mk_density6m2": has_mk_d,
                "has_ct_biomass": has_ct_b,
                "has_ct_lai": has_ct_l,
                "n_quadrats_dry": n_qd if isinstance(n_qd, int) else 0,
                "n_quadrats_c": n_qc if isinstance(n_qc, int) else 0,
                "n_quadrats_ag_c": n_qagc if isinstance(n_qagc, int) else 0,
                "tc_flag": tc_flag,
                "q_recs": q_recs,
                "targets": targets_dict,
                "feats": {"C10": f10, "C20": f20},
            }
        )

        target_rows.append(
            {
                "unit_id": uid,
                "cohort_family": cf,
                "biomass_cohort": bio_coh,
                "season_id": season_id,
                "campaign_month": campaign_month,
                "site_id": u["site_id"],
                "STA": sta,
                "CELL": cell,
                "site_or_plot": plot,
                "date": dt,
                "lat": u["lat"],
                "lon": u["lon"],
                "E0_utm": u["E0_utm"],
                "N0_utm": u["N0_utm"],
                "coord_tier": u["coord_tier"],
                "coord_precision_group": cpg,
                "n_subsites_valid": u["n_subsites_valid"],
                "n_subsites_total": u["n_subsites_total"],
                "has_pflux_biomass": u["has_pflux_biomass"],
                "has_mk_biomass": u["has_mk_biomass"],
                "has_mk_lai": u["has_mk_lai"],
                "has_mk_density6m2": u["has_mk_density6m2"],
                "has_ct_biomass": u["has_ct_biomass"],
                "has_ct_lai": u["has_ct_lai"],
                "n_quadrats_dry": str(n_qd),
                "n_quadrats_c": str(n_qc),
                "n_quadrats_ag_c": str(n_qagc),
                "tc_flag": tc_flag,
                "t1_live_dry": numfmt(t1_d, 6),
                "t1_live_c": numfmt(t1_c, 6),
                "dead_dry": numfmt(dd_d, 6),
                "dead_c": numfmt(dd_c, 6),
                "t2_canopy_ld_dry": numfmt(t2_d, 6),
                "t2_canopy_ld_c": numfmt(t2_c, 6),
                "shootbase_dry": numfmt(sb_d, 6),
                "shootbase_c": numfmt(sb_c, 6),
                "t3_total_ag_dry": numfmt(t3_d, 6),
                "t3_total_ag_c": numfmt(t3_c, 6),
                "t4_live_frac": numfmt(t4, 8),
                "within_sd_canopy_ld_dry": numfmt(wsd_d, 6),
                "within_sd_canopy_ld_c": numfmt(wsd_c, 6),
                "lai_2200": numfmt(lai_val, 6),
                "live_shoots_m2": numfmt(den_rec["live_shoots_m2"], 6) if den_rec else "NOT_APPLICABLE",
                "adults_m2": numfmt(den_rec["adults_m2"], 6) if den_rec else "NOT_APPLICABLE",
                "juv_m2": numfmt(den_rec["juv_m2"], 6) if den_rec else "NOT_APPLICABLE",
                "dead_shoots_m2": numfmt(den_rec["dead_shoots_m2"], 6) if den_rec else "NOT_APPLICABLE",
                "total_shoots_m2": numfmt(den_rec["total_shoots_m2"], 6) if den_rec else "NOT_APPLICABLE",
                "live_shoot_frac": numfmt(den_rec["live_shoot_frac"], 8) if den_rec else "NOT_APPLICABLE",
                "awd_cm": numfmt(den_rec["awd_cm"], 6) if den_rec else "NOT_APPLICABLE",
                "c10_s2_ok": str(f10["_ok_S2_VSWIR_10B"]),
                "c10_s1_ok": str(f10["_ok_S1_SAR_IW"]),
                "c10_ps_ok": str(f10["_ok_PS_3m"]),
                "c10_all3_ok": str(f10["_ok_S2_VSWIR_10B"] and f10["_ok_S1_SAR_IW"] and f10["_ok_PS_3m"]),
                "c10_s2_causal": str(f10["_ok_S2_VSWIR_10B"] and f10["_causal_S2_VSWIR_10B"]),
                "c10_s1_causal": str(f10["_ok_S1_SAR_IW"] and f10["_causal_S1_SAR_IW"]),
                "c10_ps_causal": str(f10["_ok_PS_3m"] and f10["_causal_PS_3m"]),
                "c20_s2_ok": str(f20["_ok_S2_VSWIR_10B"]),
                "c20_s1_ok": str(f20["_ok_S1_SAR_IW"]),
                "c20_ps_ok": str(f20["_ok_PS_3m"]),
                "c20_all3_ok": str(f20["_ok_S2_VSWIR_10B"] and f20["_ok_S1_SAR_IW"] and f20["_ok_PS_3m"]),
            }
        )

    meta = {
        "mk_d17_dup_mismatches": mk_d17_dup_mismatches,
        "pf_foliar_quadrats": len(pf_foliar_quads),
        "n_ct_lai": len(ct_lai_map),
        "n_scenes": len(scene_rows),
    }
    return unit_objs, target_rows, input_manifest, meta


# --------------------------------------------------------------------------- #
# Closed-form / NNLS Models, Standardization, Inner CV, ANOVA Precision Weights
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
    ra = _rankdata(a) - np.mean(_rankdata(a))
    rb = _rankdata(b) - np.mean(_rankdata(b))
    d = math.sqrt(float((ra ** 2).sum()) * float((rb ** 2).sum()))
    return None if d < 1e-15 else float((ra * rb).sum() / d)


def pearson_r(a, b):
    if len(a) < 3 or len(a) != len(b):
        return None
    xa = np.asarray(a, dtype=np.float64) - np.mean(a)
    xb = np.asarray(b, dtype=np.float64) - np.mean(b)
    d = math.sqrt(float((xa ** 2).sum()) * float((xb ** 2).sum()))
    return None if d < 1e-15 else float((xa * xb).sum() / d)


def _weighted_ridge_fit_predict(Ztr, ztr, Zte, alpha, w=None):
    """Weighted closed-form Ridge with strict training-fold standardization & zero-var drop."""
    n_tr = Ztr.shape[0]
    wn = np.ones(n_tr, dtype=np.float64) if w is None else (
        np.asarray(w, dtype=np.float64) * (n_tr / float(np.sum(w)))
    )
    wsum = float(np.sum(wn))
    zc = float(np.sum(wn * ztr) / wsum)
    mu = np.sum(wn[:, None] * Ztr, axis=0) / wsum
    var = np.sum(wn[:, None] * (Ztr - mu) ** 2, axis=0) / wsum
    sd = np.sqrt(np.maximum(var, 0.0))
    keep = sd > 1e-12
    if not np.any(keep):
        return np.full(Zte.shape[0], zc, dtype=np.float64), 0.0
    Zk_tr = (Ztr[:, keep] - mu[keep]) / sd[keep]
    Zk_te = (Zte[:, keep] - mu[keep]) / sd[keep]
    p_eff = int(np.sum(keep))
    A = Zk_tr.T @ (wn[:, None] * Zk_tr) + float(alpha) * np.eye(p_eff, dtype=np.float64)
    b = Zk_tr.T @ (wn * (ztr - zc))
    beta = np.linalg.solve(A, b)
    kkt = float(np.max(np.abs(A @ beta - b)))
    assert kkt <= KKT_TOL, f"KKT violation: {kkt:.3e}"
    return Zk_te @ beta + zc, kkt


_UNMIX_CACHE = {}
_STAGE_CACHE = {}


def _unmix_3em_features(Vtr, Vte):
    """Strictly training-fold-only 3-endmember NNLS unmixing on 6-band VSWIR."""
    ckey = (Vtr.tobytes(), Vte.tobytes())
    cached = _UNMIX_CACHE.get(ckey)
    if cached is not None:
        return cached
    b2, b3, b4, b8a, b11, b12 = [Vtr[:, j] for j in range(6)]
    gv_score = (b8a - b4) / (b8a + b4 + 1e-12) - 0.5 * (b11 / (b8a + 1e-6))
    i_gv = int(np.argmax(gv_score))
    e_gv = Vtr[i_gv]

    ndsvi = (b11 - b4) / (b11 + b4 + 1e-12)
    max_ndsvi = float(np.max(ndsvi))
    tie_idx = np.where(ndsvi >= max_ndsvi - 1e-12)[0]
    if len(tie_idx) > 1:
        i_npv = int(tie_idx[int(np.argmax(b11[tie_idx]))])
    else:
        i_npv = int(tie_idx[0])
    e_npv = Vtr[i_npv]

    E_mat = np.column_stack([e_gv, e_npv, E_WATER])  # shape (6, 3)

    def _solve_rows(V):
        out = np.empty((V.shape[0], 3), dtype=np.float64)
        for i in range(V.shape[0]):
            w_raw, _ = scipy.optimize.nnls(E_mat, V[i])
            denom = max(float(np.sum(w_raw)), 1e-12)
            out[i, 0] = w_raw[0] / denom  # f_gv
            out[i, 1] = w_raw[1] / denom  # f_npv
            out[i, 2] = V[i, 3]           # s2_b8a
        return out

    res = (_solve_rows(Vtr), _solve_rows(Vte))
    _UNMIX_CACHE[ckey] = res
    return res


def _fit_predict_ridge_with_inner_cv(Ztr, ztr, Zte, inner_groups, wtr=None, unmix_V=None):
    """Inner-group CV over ALPHAS = [0.1, 1.0, 10.0, 100.0] (fallback 1.0 when G_train < 3 or n < 6)."""
    n_tr = len(ztr)
    wn = np.ones(n_tr, dtype=np.float64) if wtr is None else (
        np.asarray(wtr, dtype=np.float64) * (n_tr / float(np.sum(wtr)))
    )
    gs = sorted(set(inner_groups))
    if len(gs) < 3 or n_tr < 6:
        alpha_star = 1.0
    else:
        splits = []
        for g in gs:
            m = np.array([ig == g for ig in inner_groups], dtype=bool)
            if unmix_V is not None:
                V_i_tr, V_i_va = _unmix_3em_features(unmix_V[0][~m], unmix_V[0][m])
                if Ztr.shape[1] > 0:
                    Zi_tr = np.hstack([V_i_tr, Ztr[~m]])
                    Zi_va = np.hstack([V_i_va, Ztr[m]])
                else:
                    Zi_tr, Zi_va = V_i_tr, V_i_va
            else:
                Zi_tr, Zi_va = Ztr[~m], Ztr[m]
            splits.append((Zi_tr, ztr[~m], wn[~m], Zi_va, ztr[m], wn[m]))

        best = None
        for a in ALPHAS:
            w_err = 0.0
            w_tot = 0.0
            for Zi_tr, zi_tr, wi_tr, Zi_va, zi_va, wi_va in splits:
                pred_va, _k = _weighted_ridge_fit_predict(Zi_tr, zi_tr, Zi_va, a, w=wi_tr)
                w_err += float(np.sum(wi_va * (zi_va - pred_va) ** 2))
                w_tot += float(np.sum(wi_va))
            key = (w_err / max(w_tot, 1e-18), -float(a))
            if best is None or key < best[0]:
                best = (key, a)
        alpha_star = best[1]

    if unmix_V is not None:
        V_o_tr, V_o_te = _unmix_3em_features(unmix_V[0], unmix_V[1])
        Z_full_tr = np.hstack([V_o_tr, Ztr]) if Ztr.shape[1] > 0 else V_o_tr
        Z_full_te = np.hstack([V_o_te, Zte]) if Zte.shape[1] > 0 else V_o_te
    else:
        Z_full_tr, Z_full_te = Ztr, Zte

    pred_te, kkt = _weighted_ridge_fit_predict(Z_full_tr, ztr, Z_full_te, alpha_star, w=wn)
    return pred_te, alpha_star, kkt


def _fit_predict_water_anchored(nir_tr, y_tr, nir_te, wtr=None):
    """Water-anchored positive OLS slope above NIR=0.0205: max(0, slope * max(0, nir - 0.0205))."""
    n_tr = len(nir_tr)
    wn = np.ones(n_tr, dtype=np.float64) if wtr is None else (
        np.asarray(wtr, dtype=np.float64) * (n_tr / float(np.sum(wtr)))
    )
    u_tr = np.maximum(0.0, np.asarray(nir_tr, dtype=np.float64) - WATER_NIR_ANCHOR)
    u_te = np.maximum(0.0, np.asarray(nir_te, dtype=np.float64) - WATER_NIR_ANCHOR)
    A = float(np.sum(wn * (u_tr ** 2)))
    b = float(np.sum(wn * u_tr * np.asarray(y_tr, dtype=np.float64)))
    slope = max(0.0, b / A) if A > 1e-18 else 0.0
    kkt = abs(A * slope - b) if slope > 0.0 else max(0.0, b)
    assert kkt <= KKT_TOL, f"WA KKT violation: {kkt:.3e}"
    return np.maximum(0.0, slope * u_te), kkt


def compute_fold_anova_weights(tr_units, target_id):
    """Strictly training-fold unbalanced ANOVA precision weights w_i = m_i / (s2_w + m_i * s2_b)."""
    q_groups = []
    q_all = []
    is_frac = target_id == "T4_LIVE_FRAC"
    key_map = {
        "T1_LIVE_DRY": "live_dry",
        "T1_LIVE_C": "live_c",
        "T2_CANOPY_LD_DRY": "canopy_dry",
        "T2_CANOPY_LD_C": "canopy_c",
        "T3_TOTAL_AG_DRY": "ag_dry",
        "T3_TOTAL_AG_C": "ag_c",
        "T4_LIVE_FRAC": "live_frac",
    }
    qkey = key_map[target_id]
    for u in tr_units:
        qlist = u["q_recs"]
        vals = [q[qkey] for q in qlist if q[qkey] is not None]
        if is_frac:
            vals = [_logit(v) for v in vals]
        q_groups.append(vals)
        q_all.extend(vals)

    K = len(q_groups)
    N = len(q_all)
    if K < 2 or N <= K:
        return np.ones(len(tr_units), dtype=np.float64)

    y_grand = float(np.mean(q_all))
    ss_w = 0.0
    ss_b = 0.0
    m_list = []
    for vals in q_groups:
        m = len(vals)
        m_list.append(m)
        ym = float(np.mean(vals))
        ss_w += sum((v - ym) ** 2 for v in vals)
        ss_b += m * (ym - y_grand) ** 2

    ms_w = ss_w / max(N - K, 1)
    ms_b = ss_b / max(K - 1, 1)
    s2_w = max(0.0, ms_w)
    n0 = (N - sum(m * m for m in m_list) / float(N)) / max(K - 1, 1)
    s2_b = max(0.0, (ms_b - s2_w) / max(n0, 1e-12))
    out = []
    for m in m_list:
        denom = s2_w + float(m) * s2_b
        out.append((float(m) / denom) if denom > 1e-18 else 1.0)
    return np.asarray(out, dtype=np.float64)


# --------------------------------------------------------------------------- #
# Model Specifications
# --------------------------------------------------------------------------- #
S2_MODELS_EXT = [
    "M_S2_NIR_WA",
    "M_S2_RE_PSRI",
    "M_S2_SWIR_NDII_STI",
    "M_S2_SWIR_NDSVI_NDTI",
    "M_S2_UNMIX_3EM",
    "M_S2_VSWIR_RIDGE",
]
S2_MODELS_FRAC = [
    "M_S2_NDVI",
    "M_S2_RE_PSRI",
    "M_S2_SWIR_NDII_STI",
    "M_S2_SWIR_NDSVI_NDTI",
    "M_S2_UNMIX_3EM",
    "M_S2_VSWIR_RIDGE",
]
S1_MODELS = ["M_S1_VH_DB", "M_S1_RVI_VH", "M_S1_DUALPOL_RIDGE"]
PS_MODELS_EXT = ["M_PS_NIR_WA", "M_PS_TEX_HURDLE"]
PS_MODELS_FRAC = ["M_PS_NDVI", "M_PS_TEX_HURDLE"]
FUSE_S2_S1_MODELS = ["M_FUSE_S2_S1"]
FUSE_PS_S2_MODELS = ["M_FUSE_PS_S2SWIR"]
FUSE_ALL3_MODELS = ["M_FUSE_S2_S1", "M_FUSE_PS_S2SWIR", "M_FUSE_ALL3"]

RIDGE_COLS = {
    "M_S2_NDVI": ["s2_ndvi"],
    "M_S2_RE_PSRI": ["ndre1", "psri_b6"],
    "M_S2_SWIR_NDII_STI": ["ndii_b11", "sti"],
    "M_S2_SWIR_NDSVI_NDTI": ["ndsvi", "ndti_swir"],
    "M_S2_VSWIR_RIDGE": ["s2_b8a", "ndre1", "psri_b6", "ndii_b11", "ndti_swir", "ndsvi"],
    "M_S1_VH_DB": ["vh_db"],
    "M_S1_RVI_VH": ["rvi", "vh_gamma0_db"],
    "M_S1_DUALPOL_RIDGE": ["vv_gamma0_db", "vh_gamma0_db", "vh_vv_db", "rvi"],
    "M_S1_PLUS_AWD": ["vv_gamma0_db", "vh_gamma0_db", "rvi", "awd_cm"],
    "M_PS_NDVI": ["ps_ndvi"],
    "M_PS_TEX_HURDLE": ["ps_nir_p90", "ps_nir_cv", "ps_f_veg_nir"],
    "M_FUSE_S2_S1": ["s2_b8a", "ndre1", "ndii_b11", "ndsvi", "vh_gamma0_db", "rvi"],
    "M_FUSE_PS_S2SWIR": ["ps_nir", "ps_nir_p90", "ps_nir_cv", "ndre1", "ndii_b11", "ndsvi"],
    "M_FUSE_ALL3": ["ps_nir", "ndii_b11", "ndsvi", "ndre1", "vh_gamma0_db", "rvi"],
    "M0_COORD_OFFSET": ["is_mk_station"],
}

TWOSTAGE_SPECS = {
    "M_2STG_S2NIRWA_X_NDSVI": ("M_S2_NIR_WA", "M_S2_SWIR_NDSVI_NDTI", False),
    "M_2STG_S2VSWIR_X_NDSVI": ("M_S2_VSWIR_RIDGE", "M_S2_SWIR_NDSVI_NDTI", False),
    "M_2STG_S2VSWIR_X_UNMIX": ("M_S2_VSWIR_RIDGE", "M_S2_UNMIX_3EM", False),
    "M_2STG_FUSEALL3_X_NDSVI": ("M_FUSE_ALL3", "M_S2_SWIR_NDSVI_NDTI", True),
    "M_2STG_FUSEALL3_X_UNMIX": ("M_FUSE_ALL3", "M_S2_UNMIX_3EM", True),
    "M_2STG_FUSEALL3_X_FUSEALL3": ("M_FUSE_ALL3", "M_FUSE_ALL3", True),
    "M_2STG_FUSEPSS2_X_NDSVI": ("M_FUSE_PS_S2SWIR", "M_S2_SWIR_NDSVI_NDTI", True),
    "M_2STG_FUSES2S1_X_NDSVI": ("M_FUSE_S2_S1", "M_S2_SWIR_NDSVI_NDTI", True),
}


def sensor_scope_of(model_id):
    if model_id.startswith("M0"):
        return "BASELINE"
    if model_id.startswith("M_S2"):
        return "S2_VSWIR_10B"
    if model_id.startswith("M_S1"):
        return "S1_SAR_IW"
    if model_id.startswith("M_PS"):
        return "PS_3m"
    if model_id.startswith("M_FUSE_S2_S1"):
        return "FUSE_S2_S1"
    if model_id.startswith("M_FUSE_PS_S2SWIR"):
        return "FUSE_PS_S2SWIR"
    if model_id.startswith("M_FUSE_ALL3"):
        return "FUSE_ALL3"
    if model_id.startswith("M_2STG_"):
        return "TWO_STAGE_ALL3" if TWOSTAGE_SPECS[model_id][2] else "TWO_STAGE_S2"
    raise ValueError(model_id)


def diag_flag_of(model_id):
    return "USES_IN_SITU_AWD_DIAG" if model_id == "M_S1_PLUS_AWD" else "RS_ONLY"


def fit_predict_single_model(
    tr_units, te_units, support_id, target_id, model_id, inner_key, weighting_mode="UNWEIGHTED"
):
    """Fit one model strictly on tr_units and predict on te_units."""
    y_tr = np.array([u["targets"][target_id] for u in tr_units], dtype=np.float64)
    y_te = np.array([u["targets"][target_id] for u in te_units], dtype=np.float64)
    w_tr = (
        compute_fold_anova_weights(tr_units, target_id)
        if weighting_mode == "PREC_WEIGHTED"
        else None
    )
    add_coord = weighting_mode == "COORD_TIER_ADJUSTED"
    inner_g = [u[inner_key] for u in tr_units]

    if model_id in TWOSTAGE_SPECS:
        s1_m, s2_m, _ = TWOSTAGE_SPECS[model_id]
        tr_ids = tuple(u["unit_id"] for u in tr_units)
        te_ids = tuple(u["unit_id"] for u in te_units)
        k_s1 = (tr_ids, te_ids, support_id, "T2_CANOPY_LD_DRY", s1_m, inner_key, weighting_mode)
        if k_s1 not in _STAGE_CACHE:
            _STAGE_CACHE[k_s1] = fit_predict_single_model(
                tr_units, te_units, support_id, "T2_CANOPY_LD_DRY", s1_m, inner_key, weighting_mode
            )
        _, yhat_can, a1, k1 = _STAGE_CACHE[k_s1]
        k_s2 = (tr_ids, te_ids, support_id, "T4_LIVE_FRAC", s2_m, inner_key, weighting_mode)
        if k_s2 not in _STAGE_CACHE:
            _STAGE_CACHE[k_s2] = fit_predict_single_model(
                tr_units, te_units, support_id, "T4_LIVE_FRAC", s2_m, inner_key, weighting_mode
            )
        _, yhat_phi, a2, k2 = _STAGE_CACHE[k_s2]
        can_pos = np.maximum(0.0, yhat_can)
        m_live = can_pos * yhat_phi
        m_dead = can_pos - m_live
        if target_id == "T1_LIVE_DRY":
            yhat = m_live
        elif target_id == "T1_LIVE_C":
            yhat = LIT_C_LIVE * m_live
        elif target_id == "T2_CANOPY_LD_C":
            yhat = LIT_C_LIVE * m_live + LIT_C_DEAD * m_dead
        else:
            raise ValueError(f"Unsupported two-stage target {target_id}")
        return y_te, yhat, a2, max(k1, k2)

    is_frac = target_id == "T4_LIVE_FRAC"
    z_tr = np.array([_logit(v) for v in y_tr], dtype=np.float64) if is_frac else y_tr

    if model_id in ("M0_FOLD_MEAN", "M0_PREC_WEIGHTED"):
        if model_id == "M0_PREC_WEIGHTED" and w_tr is not None:
            ybar = float(np.sum(w_tr * y_tr) / np.sum(w_tr))
        else:
            ybar = float(np.mean(y_tr))
        return y_te, np.full(len(te_units), ybar, dtype=np.float64), "NOT_APPLICABLE", 0.0

    if model_id in ("M_S2_NIR_WA", "M_PS_NIR_WA"):
        assert not is_frac, f"Water-anchored positive model disallowed on {target_id}"
        col = "s2_b8a" if model_id == "M_S2_NIR_WA" else "ps_nir"
        n_tr = np.array([u["feats"][support_id][col] for u in tr_units], dtype=np.float64)
        n_te = np.array([u["feats"][support_id][col] for u in te_units], dtype=np.float64)
        if add_coord:
            u_tr = np.maximum(0.0, n_tr - WATER_NIR_ANCHOR)
            u_te = np.maximum(0.0, n_te - WATER_NIR_ANCHOR)
            c_tr = np.array([u["feats"][support_id]["is_mk_station"] for u in tr_units], dtype=np.float64)
            c_te = np.array([u["feats"][support_id]["is_mk_station"] for u in te_units], dtype=np.float64)
            Ztr = np.column_stack([u_tr, c_tr])
            Zte = np.column_stack([u_te, c_te])
            yhat, a_star, kkt = _fit_predict_ridge_with_inner_cv(Ztr, z_tr, Zte, inner_g, wtr=w_tr)
            return y_te, yhat, str(a_star), kkt
        yhat, kkt = _fit_predict_water_anchored(n_tr, y_tr, n_te, wtr=w_tr)
        return y_te, yhat, "NOT_APPLICABLE", kkt

    if model_id == "M_S2_UNMIX_3EM":
        Vtr = np.array(
            [[u["feats"][support_id][c] for c in S2_VSWIR6_COLS] for u in tr_units],
            dtype=np.float64,
        )
        Vte = np.array(
            [[u["feats"][support_id][c] for c in S2_VSWIR6_COLS] for u in te_units],
            dtype=np.float64,
        )
        if add_coord:
            Ztr = np.array([[u["feats"][support_id]["is_mk_station"]] for u in tr_units], dtype=np.float64)
            Zte = np.array([[u["feats"][support_id]["is_mk_station"]] for u in te_units], dtype=np.float64)
        else:
            Ztr = np.empty((len(tr_units), 0), dtype=np.float64)
            Zte = np.empty((len(te_units), 0), dtype=np.float64)
        z_hat, a_star, kkt = _fit_predict_ridge_with_inner_cv(
            Ztr, z_tr, Zte, inner_g, wtr=w_tr, unmix_V=(Vtr, Vte)
        )
        yhat = np.array([_expit(v) for v in z_hat], dtype=np.float64) if is_frac else z_hat
        return y_te, yhat, str(a_star), kkt

    cols = list(RIDGE_COLS[model_id])
    if add_coord and "is_mk_station" not in cols:
        cols.append("is_mk_station")
    Ztr = np.array([[u["feats"][support_id][c] for c in cols] for u in tr_units], dtype=np.float64)
    Zte = np.array([[u["feats"][support_id][c] for c in cols] for u in te_units], dtype=np.float64)
    z_hat, a_star, kkt = _fit_predict_ridge_with_inner_cv(Ztr, z_tr, Zte, inner_g, wtr=w_tr)
    yhat = np.array([_expit(v) for v in z_hat], dtype=np.float64) if is_frac else z_hat
    return y_te, yhat, str(a_star), kkt


# --------------------------------------------------------------------------- #
# Exact 2^G, MC 100,000 (seed=20261122), and Wilcoxon inference
# --------------------------------------------------------------------------- #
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
    """Return (p_signflip, p_wilcoxon, p_method, G) for group-mean differences."""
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
        p_w = None
        if np.all(np.abs(vec) <= 1e-15):
            p_w = 1.0
        else:
            try:
                p_w = float(scipy.stats.wilcoxon(vec, zero_method="wilcox", alternative="two-sided").pvalue)
            except Exception:
                p_w = 1.0
        return p_sf, p_w, "EXACT_2G", G

    signs = _mc_signs_for_g(G)
    means = np.abs((signs @ vec) / float(G))
    hit = int(np.sum(means >= obs - tol))
    p_sf = (1 + hit) / float(MC_DRAWS + 1)
    if np.all(np.abs(vec) <= 1e-15):
        p_w = 1.0
    else:
        try:
            p_w = float(scipy.stats.wilcoxon(vec, zero_method="wilcox", alternative="two-sided").pvalue)
        except Exception:
            p_w = 1.0
    return p_sf, p_w, "MC_100000_SEED_20261122", G


# --------------------------------------------------------------------------- #
# CV Engine, Metrics & Benchmarks EXP1..EXP6
# --------------------------------------------------------------------------- #
def _fold_key_of(cv_scheme):
    if cv_scheme == "LOSO_SITE":
        return "site_id"
    if cv_scheme == "LOSD_SITE_DATE":
        return "unit_id"
    if cv_scheme == "LODO_CAMPAIGN":
        return "campaign_month"
    if cv_scheme == "LO_SEASON":
        return "season_id"
    if cv_scheme == "LEAVE_ONE_CELL_OUT":
        return "cell_id"
    raise ValueError(cv_scheme)


def run_cv_config(
    units_sub, exp_id, sub_cohort, support_id, weighting_mode, target_id, cv_scheme, model_id, pred_rows_out
):
    """Run full grouped OOF cross-validation for one configuration."""
    fkey = _fold_key_of(cv_scheme)
    # Inner CV group key: use outer fkey (except LOSD_SITE_DATE -> unit_id as well)
    inner_key = fkey
    folds_raw = collections.defaultdict(list)
    for u in units_sub:
        folds_raw[u[fkey]].append(u)
    fold_ids = sorted(folds_raw)
    G = len(fold_ids)
    assert G >= 2, (exp_id, sub_cohort, cv_scheme, G)

    preds = []
    for fid in fold_ids:
        te_u = sorted(folds_raw[fid], key=lambda x: x["unit_id"])
        te_set = {x["unit_id"] for x in te_u}
        tr_u = [x for x in units_sub if x["unit_id"] not in te_set]
        assert len(tr_u) >= 1 and len(te_u) >= 1
        y_te, yhat, a_star, kkt = fit_predict_single_model(
            tr_u, te_u, support_id, target_id, model_id, inner_key, weighting_mode
        )
        for idx, u in enumerate(te_u):
            yo = float(y_te[idx])
            yp = float(yhat[idx])
            err = yp - yo
            preds.append(
                {
                    "experiment_id": exp_id,
                    "sub_cohort": sub_cohort,
                    "support_id": support_id,
                    "weighting_mode": weighting_mode,
                    "target_id": target_id,
                    "cv_scheme": cv_scheme,
                    "sensor_scope": sensor_scope_of(model_id),
                    "model_id": model_id,
                    "model_diagnostic_flag": diag_flag_of(model_id),
                    "unit_id": u["unit_id"],
                    "site_id": u["site_id"],
                    "fold_id": str(fid),
                    "n_train_fold": str(len(tr_u)),
                    "y_obs": numfmt(yo, 6),
                    "y_pred": numfmt(yp, 6),
                    "residual": numfmt(err, 6),
                    "sq_error": numfmt(err * err, 8),
                    "abs_error": numfmt(abs(err), 6),
                    "alpha_selected": str(a_star),
                    "kkt_residual": f"{kkt:.3e}",
                    "provenance_tier": PROVENANCE_TIER,
                    "_y": yo,
                    "_p": yp,
                    "_kkt": kkt,
                }
            )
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
    n_obs = len(preds)
    G = len(gs)
    n_sites = len({p["site_id"] for p in preds})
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

    row = {
        "experiment_id": p0["experiment_id"],
        "sub_cohort": p0["sub_cohort"],
        "support_id": p0["support_id"],
        "weighting_mode": p0["weighting_mode"],
        "target_id": p0["target_id"],
        "cv_scheme": p0["cv_scheme"],
        "sensor_scope": p0["sensor_scope"],
        "model_id": model_id,
        "model_diagnostic_flag": p0["model_diagnostic_flag"],
        "rmse_pooled": numfmt(rmse, 6),
        "rel_rmse_pct": numfmt(100.0 * rmse / mean_y, 4) if abs(mean_y) > 1e-15 else "NOT_APPLICABLE",
        "mae_pooled": numfmt(mae, 6),
        "bias_pooled": numfmt(float(np.mean(ps - ys)), 6),
        "r2_oof_vs_fold_mean": numfmt(r2_oof, 6),
        "spearman_rho": numfmt(spearman_rho(ys, ps), 6),
        "pearson_r": numfmt(pearson_r(ys, ps), 6),
        "rmse_group_equal": numfmt(rmse_ge, 6),
        "mae_group_equal": numfmt(mae_ge, 6),
        "n_obs": str(n_obs),
        "n_sites": str(n_sites),
        "n_groups": str(G),
        "g_groups": str(G),
        "n_negative_preds": str(int(np.sum(ps < 0.0))),
        "max_kkt_residual": f"{max(p['_kkt'] for p in preds):.3e}",
        "p_vs_m0_mse": numfmt(pm, 6),
        "p_vs_m0_mae": numfmt(pa, 6),
        "p_wilcoxon_mse": numfmt(wm, 6),
        "p_wilcoxon_mae": numfmt(wa, 6),
        "p_method": pmeth,
        "provenance_tier": PROVENANCE_TIER,
    }
    return row


def _models_for(sensors_avail, target_id, weighting_mode="UNWEIGHTED", allow_awd_diag=False):
    is_frac = target_id == "T4_LIVE_FRAC"
    if weighting_mode == "PREC_WEIGHTED":
        ms = ["M0_FOLD_MEAN", "M0_PREC_WEIGHTED"]
    elif weighting_mode == "COORD_TIER_ADJUSTED":
        ms = ["M0_FOLD_MEAN", "M0_COORD_OFFSET"]
    else:
        ms = ["M0_FOLD_MEAN"]

    if "S2" in sensors_avail:
        ms.extend(S2_MODELS_FRAC if is_frac else S2_MODELS_EXT)
    if "S1" in sensors_avail:
        ms.extend(S1_MODELS)
        if allow_awd_diag and target_id != "AWD_CM" and weighting_mode == "UNWEIGHTED":
            ms.append("M_S1_PLUS_AWD")
    if "PS" in sensors_avail:
        ms.extend(PS_MODELS_FRAC if is_frac else PS_MODELS_EXT)
    if "S2" in sensors_avail and "S1" in sensors_avail:
        ms.extend(FUSE_S2_S1_MODELS)
    if "PS" in sensors_avail and "S2" in sensors_avail:
        ms.extend(FUSE_PS_S2_MODELS)
    if "S2" in sensors_avail and "S1" in sensors_avail and "PS" in sensors_avail:
        ms.append("M_FUSE_ALL3")
    return ms


def filter_units(units, cohort_pred, req_sensors, support_id, causal_only=False):
    out = []
    for u in units:
        if not cohort_pred(u):
            continue
        f = u["feats"][support_id]
        ok = True
        for sb in req_sensors:
            if not f[f"_ok_{sb}"]:
                ok = False
                break
            if causal_only and not f[f"_causal_{sb}"]:
                ok = False
                break
        if ok:
            out.append(u)
    return sorted(out, key=lambda x: x["unit_id"])


def run_all_experiments(unit_objs):
    pred_rows = []
    oof_rows = []
    pred_store = {}  # key: (exp_id, sub_cohort, support_id, weighting_mode, target_id, cv_scheme, model_id) -> preds

    def run_block(exp_id, sub_cohort, u_sub, support_id, weighting_mode, targets, cvs, sensors_avail, allow_awd=False, explicit_models=None):
        for tid in targets:
            for cv in cvs:
                ms = (
                    explicit_models(tid)
                    if explicit_models is not None
                    else _models_for(sensors_avail, tid, weighting_mode, allow_awd_diag=allow_awd)
                )
                m0_preds = None
                for mid in ms:
                    preds = run_cv_config(
                        u_sub, exp_id, sub_cohort, support_id, weighting_mode, tid, cv, mid, pred_rows
                    )
                    if mid == "M0_FOLD_MEAN":
                        m0_preds = preds
                    pred_store[(exp_id, sub_cohort, support_id, weighting_mode, tid, cv, mid)] = preds
                    oof_rows.append(summarize_oof(preds, m0_preds))

    pf_pred = lambda u: u["has_pflux_biomass"]
    mk2_pred = lambda u: u["has_mk_biomass"] and u["date"].startswith("2015")
    mk3_pred = lambda u: u["has_mk_biomass"] and u["date"].startswith("2017")
    mklai_pred = lambda u: u["has_mk_lai"]
    mkden_pred = lambda u: u["has_mk_density6m2"]

    # ------------------------------------------------------------------ #
    # EXP1: PFLUX_TYPHA_SD (G <= 9 sites, C10 primary)
    # ------------------------------------------------------------------ #
    exp1_targets = [
        "T1_LIVE_DRY", "T1_LIVE_C", "T2_CANOPY_LD_DRY", "T2_CANOPY_LD_C",
        "T3_TOTAL_AG_DRY", "T3_TOTAL_AG_C", "T4_LIVE_FRAC",
    ]
    exp1_cvs = ["LOSO_SITE", "LOSD_SITE_DATE", "LODO_CAMPAIGN"]
    exp1_specs = [
        ("S2_FULL", ["S2_VSWIR_10B"], False, ["S2"]),
        ("S2_CAUSAL", ["S2_VSWIR_10B"], True, ["S2"]),
        ("S1_FULL", ["S1_SAR_IW"], False, ["S1"]),
        ("S1_CAUSAL", ["S1_SAR_IW"], True, ["S1"]),
        ("PS_FULL", ["PS_3m"], False, ["PS"]),
        ("PS_CAUSAL", ["PS_3m"], True, ["PS"]),
        ("ALL3_INTERSECTION", ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], False, ["S2", "S1", "PS"]),
    ]
    for sc, req, causal, sens in exp1_specs:
        usub = filter_units(unit_objs, pf_pred, req, "C10", causal)
        run_block("EXP1_PFLUX_EXPANDED", sc, usub, "C10", "UNWEIGHTED", exp1_targets, exp1_cvs, sens)

    # ------------------------------------------------------------------ #
    # EXP2: MK_THIRD (15 sites x 15 plots, C10 + C20)
    # ------------------------------------------------------------------ #
    for sid in ("C10", "C20"):
        usub = filter_units(unit_objs, mk3_pred, ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], sid)
        run_block(
            "EXP2_MK2017_15SITES", "MK3_ALL3", usub, sid, "UNWEIGHTED",
            exp1_targets, ["LOSO_SITE"], ["S2", "S1", "PS"], allow_awd=True,
        )

    # ------------------------------------------------------------------ #
    # EXP3: POOLED 24 SITES (9 PF + 15 MK3, plus 15 MK2 S1)
    # ------------------------------------------------------------------ #
    exp3_targets = ["T1_LIVE_DRY", "T2_CANOPY_LD_DRY", "T2_CANOPY_LD_C", "T3_TOTAL_AG_DRY", "T4_LIVE_FRAC"]
    pf_mk3_pred = lambda u: pf_pred(u) or mk3_pred(u)
    pf_mk2_mk3_pred = lambda u: pf_pred(u) or mk2_pred(u) or mk3_pred(u)
    for sid in ("C10", "C20"):
        for sc, pred_fn, req, sens in [
            ("POOL_PF_MK3_ALL3", pf_mk3_pred, ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], ["S2", "S1", "PS"]),
            ("POOL_PF_MK3_S1", pf_mk3_pred, ["S1_SAR_IW"], ["S1"]),
            ("POOL_PF_MK2_MK3_S1", pf_mk2_mk3_pred, ["S1_SAR_IW"], ["S1"]),
        ]:
            usub = filter_units(unit_objs, pred_fn, req, sid)
            run_block("EXP3_POOLED_24SITES_AND_TRANSFER", sc, usub, sid, "UNWEIGHTED", exp3_targets, ["LOSO_SITE", "LEAVE_ONE_CELL_OUT"], sens)
            run_block("EXP3_POOLED_24SITES_AND_TRANSFER", sc, usub, sid, "PREC_WEIGHTED", exp3_targets, ["LOSO_SITE", "LEAVE_ONE_CELL_OUT"], sens)
            run_block("EXP3_POOLED_24SITES_AND_TRANSFER", sc, usub, sid, "COORD_TIER_ADJUSTED", exp3_targets, ["LOSO_SITE"], sens)

        for sc, pred_fn, req, sens in [
            ("POOL_PF_MK3_S2", pf_mk3_pred, ["S2_VSWIR_10B"], ["S2"]),
            ("POOL_PF_MK3_PS", pf_mk3_pred, ["PS_3m"], ["PS"]),
        ]:
            usub = filter_units(unit_objs, pred_fn, req, sid)
            run_block("EXP3_POOLED_24SITES_AND_TRANSFER", sc, usub, sid, "UNWEIGHTED", exp3_targets, ["LOSO_SITE"], sens)

    # ------------------------------------------------------------------ #
    # EXP4: MK_LAI (45 units across 15 sites, 3 seasons)
    # ------------------------------------------------------------------ #
    for sid in ("C10", "C20"):
        for sc, req, sens in [
            ("S2_VSWIR_37", ["S2_VSWIR_10B"], ["S2"]),
            ("S1_SAR_45", ["S1_SAR_IW"], ["S1"]),
            ("PS_3m_28", ["PS_3m"], ["PS"]),
            ("S2_S1_37", ["S2_VSWIR_10B", "S1_SAR_IW"], ["S2", "S1"]),
            ("ALL3_20", ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], ["S2", "S1", "PS"]),
        ]:
            usub = filter_units(unit_objs, mklai_pred, req, sid)
            run_block("EXP4_OPTICAL_LAI2200_BRIDGE", sc, usub, sid, "UNWEIGHTED", ["LAI_2200"], ["LOSO_SITE", "LO_SEASON"], sens)

    # ------------------------------------------------------------------ #
    # EXP5: MK_DENSITY_6M2 (90 units across 15 sites x 6 seasons)
    # ------------------------------------------------------------------ #
    exp5_targets = ["LIVE_SHOOTS_M2", "DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2", "LIVE_SHOOT_FRAC", "AWD_CM"]
    for sid in ("C10", "C20"):
        for sc, req, sens, allow_awd in [
            ("S1_SAR_90", ["S1_SAR_IW"], ["S1"], True),
            ("S2_VSWIR_74", ["S2_VSWIR_10B"], ["S2"], False),
            ("PS_3m_73", ["PS_3m"], ["PS"], False),
            ("ALL3_57", ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], ["S2", "S1", "PS"], True),
        ]:
            usub = filter_units(unit_objs, mkden_pred, req, sid)
            run_block(
                "EXP5_6M2_STEM_DENSITY_AND_WATER_DEPTH", sc, usub, sid, "UNWEIGHTED",
                exp5_targets, ["LOSO_SITE", "LO_SEASON"], sens, allow_awd=allow_awd,
            )

    # ------------------------------------------------------------------ #
    # EXP6: TWO-STAGE COMPOSITIONAL (Canopy x LiveFrac)
    # ------------------------------------------------------------------ #
    exp6_targets = ["T1_LIVE_DRY", "T1_LIVE_C", "T2_CANOPY_LD_C"]
    twostg_s2 = ["M0_FOLD_MEAN", "M_S2_NIR_WA", "M_S2_VSWIR_RIDGE",
                 "M_2STG_S2NIRWA_X_NDSVI", "M_2STG_S2VSWIR_X_NDSVI", "M_2STG_S2VSWIR_X_UNMIX"]
    twostg_all3 = [
        "M0_FOLD_MEAN", "M_S2_NIR_WA", "M_S2_VSWIR_RIDGE", "M_PS_NIR_WA", "M_FUSE_ALL3",
        "M_2STG_S2NIRWA_X_NDSVI", "M_2STG_S2VSWIR_X_NDSVI", "M_2STG_S2VSWIR_X_UNMIX",
        "M_2STG_FUSEALL3_X_NDSVI", "M_2STG_FUSEALL3_X_UNMIX", "M_2STG_FUSEALL3_X_FUSEALL3",
        "M_2STG_FUSEPSS2_X_NDSVI", "M_2STG_FUSES2S1_X_NDSVI",
    ]
    # EXP1 S2_FULL & ALL3_INTERSECTION
    run_block(
        "EXP6_TWO_STAGE_SWIR_LIVE_FRAC_AND_C20", "EXP1_S2_FULL",
        filter_units(unit_objs, pf_pred, ["S2_VSWIR_10B"], "C10"), "C10", "UNWEIGHTED",
        exp6_targets, ["LOSO_SITE", "LOSD_SITE_DATE"], ["S2"], explicit_models=lambda _t: twostg_s2,
    )
    run_block(
        "EXP6_TWO_STAGE_SWIR_LIVE_FRAC_AND_C20", "EXP1_ALL3_INTERSECTION",
        filter_units(unit_objs, pf_pred, ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], "C10"), "C10", "UNWEIGHTED",
        exp6_targets, ["LOSO_SITE", "LOSD_SITE_DATE"], ["S2", "S1", "PS"], explicit_models=lambda _t: twostg_all3,
    )
    # EXP2 C10 & C20
    for sid in ("C10", "C20"):
        run_block(
            "EXP6_TWO_STAGE_SWIR_LIVE_FRAC_AND_C20", "EXP2_MK3_ALL3",
            filter_units(unit_objs, mk3_pred, ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], sid), sid, "UNWEIGHTED",
            exp6_targets, ["LOSO_SITE"], ["S2", "S1", "PS"], explicit_models=lambda _t: twostg_all3,
        )
    # EXP3 C10 & C20 (UNWEIGHTED & PREC_WEIGHTED)
    for sid in ("C10", "C20"):
        usub = filter_units(unit_objs, pf_mk3_pred, ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], sid)
        for wm in ("UNWEIGHTED", "PREC_WEIGHTED"):
            run_block(
                "EXP6_TWO_STAGE_SWIR_LIVE_FRAC_AND_C20", "EXP3_POOL_PF_MK3_ALL3",
                usub, sid, wm, exp6_targets, ["LOSO_SITE"], ["S2", "S1", "PS"], explicit_models=lambda _t: twostg_all3,
            )

    return pred_rows, oof_rows, pred_store


# --------------------------------------------------------------------------- #
# Paired Comparisons Builder
# --------------------------------------------------------------------------- #
def _compute_pair_row(kind, label_a, label_b, preds_a, preds_b):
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
    n_beat_mse = sum(1 for v in dm.values() if v < -1e-12)
    n_beat_mae = sum(1 for v in da.values() if v < -1e-12)

    p0 = preds_a[0]
    return {
        "comparison_kind": kind,
        "experiment_id": p0["experiment_id"],
        "sub_cohort": p0["sub_cohort"],
        "support_A": preds_a[0]["support_id"],
        "support_B": preds_b[0]["support_id"],
        "weighting_A": preds_a[0]["weighting_mode"],
        "weighting_B": preds_b[0]["weighting_mode"],
        "target_id": p0["target_id"],
        "cv_scheme": p0["cv_scheme"],
        "model_A": label_a,
        "model_B": label_b,
        "n_obs_A": str(len(preds_a)),
        "n_obs_B": str(len(preds_b)),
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
        "n_groups_A_beats_B_mse": str(n_beat_mse),
        "n_groups_A_beats_B_mae": str(n_beat_mae),
        "p_exact_or_mc_mse": numfmt(pm, 6),
        "p_exact_or_mc_mae": numfmt(pa_p, 6),
        "p_wilcoxon_mse": numfmt(wm, 6),
        "p_wilcoxon_mae": numfmt(wa, 6),
        "p_method": pmeth,
        "provenance_tier": PROVENANCE_TIER,
    }


def build_paired_comparisons(pred_store):
    rows = []
    # Index unique (exp_id, sub_cohort, support_id, weighting_mode, target_id, cv_scheme)
    buckets = collections.defaultdict(dict)
    for (exp_id, sc, sid, wm, tid, cv, mid), preds in pred_store.items():
        buckets[(exp_id, sc, sid, wm, tid, cv)][mid] = preds

    # 1. Within-cohort model pairs (Fusion vs single, SWIR vs VIS-NIR, PS vs S2 vs S1, S1+AWD vs S1, Two-Stage vs 1-Stage)
    for (exp_id, sc, sid, wm, tid, cv), mdict in sorted(buckets.items()):
        is_frac = tid == "T4_LIVE_FRAC"
        vis_s2 = "M_S2_NDVI" if is_frac else "M_S2_NIR_WA"
        vis_ps = "M_PS_NDVI" if is_frac else "M_PS_NIR_WA"

        pair_specs = [
            ("FUSION_VS_SINGLE", "M_FUSE_ALL3", "M_S2_VSWIR_RIDGE"),
            ("FUSION_VS_SINGLE", "M_FUSE_ALL3", vis_ps),
            ("FUSION_VS_SINGLE", "M_FUSE_ALL3", "M_S1_DUALPOL_RIDGE"),
            ("FUSION_VS_SINGLE", "M_FUSE_S2_S1", "M_S2_VSWIR_RIDGE"),
            ("FUSION_VS_SINGLE", "M_FUSE_S2_S1", "M_S1_DUALPOL_RIDGE"),
            ("FUSION_VS_SINGLE", "M_FUSE_PS_S2SWIR", vis_ps),
            ("FUSION_VS_SINGLE", "M_FUSE_PS_S2SWIR", "M_S2_VSWIR_RIDGE"),
            ("SWIR_VS_VISNIR", "M_S2_VSWIR_RIDGE", vis_s2),
            ("SWIR_VS_VISNIR", "M_S2_SWIR_NDII_STI", vis_s2),
            ("SWIR_VS_VISNIR", "M_S2_SWIR_NDSVI_NDTI", vis_s2),
            ("SWIR_VS_VISNIR", "M_S2_UNMIX_3EM", vis_s2),
            ("SWIR_VS_VISNIR", "M_S2_RE_PSRI", vis_s2),
            ("SWIR_VS_VISNIR", "M_S2_VSWIR_RIDGE", vis_ps),
            ("SWIR_VS_VISNIR", "M_S2_SWIR_NDSVI_NDTI", vis_ps),
            ("SWIR_VS_VISNIR", "M_S2_UNMIX_3EM", vis_ps),
            ("SENSOR_CROSS_MODALITY", vis_ps, vis_s2),
            ("SENSOR_CROSS_MODALITY", "M_PS_TEX_HURDLE", "M_S2_VSWIR_RIDGE"),
            ("SENSOR_CROSS_MODALITY", "M_S2_VSWIR_RIDGE", "M_S1_DUALPOL_RIDGE"),
            ("SENSOR_CROSS_MODALITY", vis_ps, "M_S1_DUALPOL_RIDGE"),
            ("SENSOR_CROSS_MODALITY", vis_s2, "M_S1_VH_DB"),
            ("AWD_DIAG_VS_RS_SAR", "M_S1_PLUS_AWD", "M_S1_DUALPOL_RIDGE"),
        ]
        if exp_id == "EXP6_TWO_STAGE_SWIR_LIVE_FRAC_AND_C20":
            for m2s in TWOSTAGE_SPECS:
                for m1s in ("M_FUSE_ALL3", "M_S2_VSWIR_RIDGE", "M_S2_NIR_WA", "M_PS_NIR_WA"):
                    pair_specs.append(("TWOSTAGE_VS_1STAGE", m2s, m1s))
        if wm == "PREC_WEIGHTED":
            pair_specs.append(("PREC_WEIGHTED_M0", "M0_PREC_WEIGHTED", "M0_FOLD_MEAN"))
            for mid in mdict:
                if mid not in ("M0_FOLD_MEAN", "M0_PREC_WEIGHTED"):
                    pair_specs.append(("MODEL_VS_M0_PREC", mid, "M0_PREC_WEIGHTED"))

        for kind, ma, mb in pair_specs:
            if ma in mdict and mb in mdict:
                rows.append(_compute_pair_row(kind, ma, mb, mdict[ma], mdict[mb]))

    # 2. C10 vs C20 matched support comparisons across EXP2, EXP3, EXP4, EXP5, EXP6
    for (exp_id, sc, sid, wm, tid, cv), mdict in sorted(buckets.items()):
        if sid != "C10":
            continue
        k20 = (exp_id, sc, "C20", wm, tid, cv)
        if k20 not in buckets:
            continue
        mdict20 = buckets[k20]
        for mid in sorted(set(mdict) & set(mdict20)):
            if mid == "M0_FOLD_MEAN":
                continue
            rows.append(_compute_pair_row("C10_VS_C20", mid, mid, mdict[mid], mdict20[mid]))

    # 3. Weighting / Coord-tier comparisons in EXP3 (PREC_WEIGHTED vs UNWEIGHTED, COORD_TIER_ADJUSTED vs UNWEIGHTED)
    for (exp_id, sc, sid, wm, tid, cv), mdict in sorted(buckets.items()):
        if wm != "UNWEIGHTED" or exp_id not in ("EXP3_POOLED_24SITES_AND_TRANSFER", "EXP6_TWO_STAGE_SWIR_LIVE_FRAC_AND_C20"):
            continue
        for wm_alt, kind in [
            ("PREC_WEIGHTED", "PREC_WEIGHTED_VS_UNWEIGHTED"),
            ("COORD_TIER_ADJUSTED", "COORD_TIER_ADJ_VS_UNWEIGHTED"),
        ]:
            k_alt = (exp_id, sc, sid, wm_alt, tid, cv)
            if k_alt not in buckets:
                continue
            mdict_alt = buckets[k_alt]
            for mid in sorted(set(mdict) & set(mdict_alt)):
                if mid == "M0_FOLD_MEAN":
                    continue
                rows.append(_compute_pair_row(kind, mid, mid, mdict_alt[mid], mdict[mid]))

    rows.sort(
        key=lambda r: (
            r["comparison_kind"], r["experiment_id"], r["sub_cohort"],
            r["support_A"], r["support_B"], r["weighting_A"], r["weighting_B"],
            r["target_id"], r["cv_scheme"], r["model_A"], r["model_B"],
        )
    )
    return rows


# --------------------------------------------------------------------------- #
# Zero-Shot Transfers & Hydrology Diagnostics (transfer_and_hydrology.csv)
# --------------------------------------------------------------------------- #
def _ols_residual(y, x):
    """Residual of simple OLS y ~ 1 + x."""
    x_arr = np.asarray(x, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    xm = float(np.mean(x_arr))
    ym = float(np.mean(y_arr))
    var = float(np.sum((x_arr - xm) ** 2))
    if var < 1e-18:
        return y_arr - ym, 0.0, 0.0
    slope = float(np.sum((x_arr - xm) * (y_arr - ym)) / var)
    yhat = ym + slope * (x_arr - xm)
    sse = float(np.sum((y_arr - yhat) ** 2))
    sst = float(np.sum((y_arr - ym) ** 2))
    r2 = 1.0 - sse / sst if sst > 1e-18 else 0.0
    return y_arr - yhat, slope, r2


def _hydro_corr_row(scope, support_id, target_var, feature_var, control_var, x_vals, y_vals, ctrl_vals=None):
    xa = np.asarray(x_vals, dtype=np.float64)
    ya = np.asarray(y_vals, dtype=np.float64)
    n = len(xa)
    rho = spearman_rho(xa, ya)
    r = pearson_r(xa, ya)
    _, slope, r2 = _ols_residual(ya, xa)

    p_rho = None
    p_r = None
    if ctrl_vals is not None and n >= 5:
        ca = np.asarray(ctrl_vals, dtype=np.float64)
        rx, _, _ = _ols_residual(xa, ca)
        ry, _, _ = _ols_residual(ya, ca)
        p_r = pearson_r(rx, ry)
        r_rx, _, _ = _ols_residual(_rankdata(xa), _rankdata(ca))
        r_ry, _, _ = _ols_residual(_rankdata(ya), _rankdata(ca))
        p_rho = pearson_r(r_rx, r_ry)

    return {
        "record_kind": "HYDROLOGY_CORR",
        "experiment_id": "EXP5_HYDROLOGY_CONFOUNDING",
        "transfer_or_scope": scope,
        "train_cohort": "NOT_APPLICABLE",
        "eval_cohort": "NOT_APPLICABLE",
        "support_id": support_id,
        "target_id": target_var,
        "model_id": feature_var,
        "control_var": control_var if control_var else "NONE",
        "n_train": "NOT_APPLICABLE",
        "n_eval": str(n),
        "rmse_eval": "NOT_APPLICABLE",
        "rel_rmse_pct": "NOT_APPLICABLE",
        "mae_eval": "NOT_APPLICABLE",
        "bias_eval": "NOT_APPLICABLE",
        "r2_vs_train_mean": numfmt(r2, 6),
        "r2_vs_eval_mean": "NOT_APPLICABLE",
        "spearman_rho": numfmt(rho, 6),
        "pearson_r": numfmt(r, 6),
        "ols_slope": numfmt(slope, 6),
        "partial_spearman_rho": numfmt(p_rho, 6),
        "partial_pearson_r": numfmt(p_r, 6),
        "alpha_selected": "NOT_APPLICABLE",
        "max_kkt_residual": "NOT_APPLICABLE",
        "provenance_tier": PROVENANCE_TIER,
    }


def run_transfers_and_hydrology(unit_objs, pred_store):
    rows = []

    def run_transfer(exp_id, label, tr_name, ev_name, tr_units, ev_units, support_id, target_id, models):
        # Use site_id for inner CV on training cohort
        for mid in models:
            y_ev, yhat, a_star, kkt = fit_predict_single_model(
                tr_units, ev_units, support_id, target_id, mid, "site_id", "UNWEIGHTED"
            )
            y_tr_mean = float(np.mean([u["targets"][target_id] for u in tr_units]))
            y_ev_mean = float(np.mean(y_ev))
            rmse = math.sqrt(float(np.mean((y_ev - yhat) ** 2)))
            mae = float(np.mean(np.abs(y_ev - yhat)))
            bias = float(np.mean(yhat - y_ev))
            sse_tr = float(np.sum((y_ev - y_tr_mean) ** 2))
            sse_ev = float(np.sum((y_ev - y_ev_mean) ** 2))
            r2_tr = 1.0 - float(np.sum((y_ev - yhat) ** 2)) / sse_tr if sse_tr > 1e-15 else None
            r2_ev = 1.0 - float(np.sum((y_ev - yhat) ** 2)) / sse_ev if sse_ev > 1e-15 else None
            rows.append(
                {
                    "record_kind": "ZERO_SHOT_TRANSFER",
                    "experiment_id": exp_id,
                    "transfer_or_scope": label,
                    "train_cohort": tr_name,
                    "eval_cohort": ev_name,
                    "support_id": support_id,
                    "target_id": target_id,
                    "model_id": mid,
                    "control_var": "NOT_APPLICABLE",
                    "n_train": str(len(tr_units)),
                    "n_eval": str(len(ev_units)),
                    "rmse_eval": numfmt(rmse, 6),
                    "rel_rmse_pct": numfmt(100.0 * rmse / y_ev_mean, 4) if abs(y_ev_mean) > 1e-15 else "NOT_APPLICABLE",
                    "mae_eval": numfmt(mae, 6),
                    "bias_eval": numfmt(bias, 6),
                    "r2_vs_train_mean": numfmt(r2_tr, 6),
                    "r2_vs_eval_mean": numfmt(r2_ev, 6),
                    "spearman_rho": numfmt(spearman_rho(y_ev, yhat), 6),
                    "pearson_r": numfmt(pearson_r(y_ev, yhat), 6),
                    "ols_slope": "NOT_APPLICABLE",
                    "partial_spearman_rho": "NOT_APPLICABLE",
                    "partial_pearson_r": "NOT_APPLICABLE",
                    "alpha_selected": str(a_star),
                    "max_kkt_residual": f"{kkt:.3e}",
                    "provenance_tier": PROVENANCE_TIER,
                }
            )

    pf_pred = lambda u: u["has_pflux_biomass"]
    mk2_pred = lambda u: u["has_mk_biomass"] and u["date"].startswith("2015")
    mk3_pred = lambda u: u["has_mk_biomass"] and u["date"].startswith("2017")
    ctbio_pred = lambda u: u["has_ct_biomass"]
    mklai_pred = lambda u: u["has_mk_lai"]
    mkden_pred = lambda u: u["has_mk_density6m2"]
    ctlai_nov_pred = lambda u: u["has_ct_lai"] and u["date"].startswith("2015-11")

    xfer_targets = [
        "T1_LIVE_DRY", "T1_LIVE_C", "T2_CANOPY_LD_DRY", "T2_CANOPY_LD_C",
        "T3_TOTAL_AG_DRY", "T4_LIVE_FRAC",
    ]
    for sid in ("C10", "C20"):
        pf_all3 = filter_units(unit_objs, pf_pred, ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], sid)
        mk3_all3 = filter_units(unit_objs, mk3_pred, ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], sid)
        pf_s2 = filter_units(unit_objs, pf_pred, ["S2_VSWIR_10B"], sid)
        pf_s1 = filter_units(unit_objs, pf_pred, ["S1_SAR_IW"], sid)
        pf_ps = filter_units(unit_objs, pf_pred, ["PS_3m"], sid)
        mk2_s1 = filter_units(unit_objs, mk2_pred, ["S1_SAR_IW"], sid)
        mk3_s1 = filter_units(unit_objs, mk3_pred, ["S1_SAR_IW"], sid)
        ct_s1 = filter_units(unit_objs, ctbio_pred, ["S1_SAR_IW"], sid)

        for tid in xfer_targets:
            ms_all3 = _models_for(["S2", "S1", "PS"], tid)
            ms_s2 = _models_for(["S2"], tid)
            ms_s1 = _models_for(["S1"], tid)
            ms_ps = _models_for(["PS"], tid)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "PF_TO_MK3_ALL3", "PFLUX_ALL3", "MK_THIRD_ALL3", pf_all3, mk3_all3, sid, tid, ms_all3)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "MK3_TO_PF_ALL3", "MK_THIRD_ALL3", "PFLUX_ALL3", mk3_all3, pf_all3, sid, tid, ms_all3)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "PF_TO_MK3_S2", "PFLUX_S2", "MK_THIRD_S2", pf_s2, mk3_all3, sid, tid, ms_s2)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "MK3_TO_PF_S2", "MK_THIRD_S2", "PFLUX_S2", mk3_all3, pf_s2, sid, tid, ms_s2)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "PF_TO_MK3_PS", "PFLUX_PS", "MK_THIRD_PS", pf_ps, mk3_all3, sid, tid, ms_ps)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "MK3_TO_PF_PS", "MK_THIRD_PS", "PFLUX_PS", mk3_all3, pf_ps, sid, tid, ms_ps)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "PF_TO_MK3_S1", "PFLUX_S1", "MK_THIRD_S1", pf_s1, mk3_s1, sid, tid, ms_s1)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "MK3_TO_PF_S1", "MK_THIRD_S1", "PFLUX_S1", mk3_s1, pf_s1, sid, tid, ms_s1)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "MK2_TO_MK3_S1", "MK_SECOND_S1", "MK_THIRD_S1", mk2_s1, mk3_s1, sid, tid, ms_s1)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "MK3_TO_MK2_S1", "MK_THIRD_S1", "MK_SECOND_S1", mk3_s1, mk2_s1, sid, tid, ms_s1)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "PF_MK3_TO_CT_FINAL_S1", "PF_PLUS_MK3_S1", "CT_FINAL_S1", pf_s1 + mk3_s1, ct_s1, sid, tid, ms_s1)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "PF_MK2_MK3_TO_CT_FINAL_S1", "PF_MK2_MK3_S1", "CT_FINAL_S1", pf_s1 + mk2_s1 + mk3_s1, ct_s1, sid, tid, ms_s1)
            run_transfer("EXP3_POOLED_24SITES_AND_TRANSFER", "MK2_MK3_TO_CT_FINAL_S1", "MK2_PLUS_MK3_S1", "CT_FINAL_S1", mk2_s1 + mk3_s1, ct_s1, sid, tid, ms_s1)

        # EXP4: MK_LAI -> CT_LAI_NOV (S2_VSWIR_10B)
        mk_lai_s2 = filter_units(unit_objs, mklai_pred, ["S2_VSWIR_10B"], sid)
        ct_lai_s2 = filter_units(unit_objs, ctlai_nov_pred, ["S2_VSWIR_10B"], sid)
        run_transfer(
            "EXP4_OPTICAL_LAI2200_BRIDGE", "MK_LAI_TO_CT_LAI_NOV_S2",
            "MK_LAI_S2", "CT_LAI_NOV_S2", mk_lai_s2, ct_lai_s2, sid, "LAI_2200",
            _models_for(["S2"], "LAI_2200"),
        )

    # Hydrology correlation & confounding diagnostics
    den_units = [u for u in unit_objs if u["has_mk_density6m2"]]
    assert len(den_units) == 90
    for sid in ("C10", "C20"):
        # Direct biological stem density vs AWD_CM (n=90, once at C10/C20)
        if sid == "C10":
            awd90 = [u["targets"]["AWD_CM"] for u in den_units]
            for tv in ("LIVE_SHOOTS_M2", "DEAD_SHOOTS_M2", "TOTAL_SHOOTS_M2", "LIVE_SHOOT_FRAC"):
                vals = [u["targets"][tv] for u in den_units]
                rows.append(_hydro_corr_row("MK_DENSITY_90", "NOT_APPLICABLE", "AWD_CM", tv, "NONE", awd90, vals))

        # S1 SAR vs AWD_CM (n=90)
        s1_90 = filter_units(unit_objs, mkden_pred, ["S1_SAR_IW"], sid)
        awd_s1 = [u["targets"]["AWD_CM"] for u in s1_90]
        tot_s1 = [u["targets"]["TOTAL_SHOOTS_M2"] for u in s1_90]
        live_s1 = [u["targets"]["LIVE_SHOOTS_M2"] for u in s1_90]
        for fv in ("vv_gamma0_db", "vh_gamma0_db", "vh_db", "vh_vv_db", "rvi"):
            fvals = [u["feats"][sid][fv] for u in s1_90]
            rows.append(_hydro_corr_row("MK_DENSITY_S1_90", sid, "AWD_CM", fv, "TOTAL_SHOOTS_M2", awd_s1, fvals, tot_s1))
            rows.append(_hydro_corr_row("MK_DENSITY_S1_90", sid, "AWD_CM", fv, "LIVE_SHOOTS_M2", awd_s1, fvals, live_s1))

        # S2 VSWIR vs AWD_CM (n=74 C10 / 73 C20)
        s2_den = filter_units(unit_objs, mkden_pred, ["S2_VSWIR_10B"], sid)
        awd_s2 = [u["targets"]["AWD_CM"] for u in s2_den]
        tot_s2 = [u["targets"]["TOTAL_SHOOTS_M2"] for u in s2_den]
        for fv in ("s2_b8a", "ndii_b11", "ndsvi", "ndre1", "s2_ndvi"):
            fvals = [u["feats"][sid][fv] for u in s2_den]
            rows.append(_hydro_corr_row("MK_DENSITY_S2", sid, "AWD_CM", fv, "TOTAL_SHOOTS_M2", awd_s2, fvals, tot_s2))

        # PS_3m vs AWD_CM (n=73)
        ps_den = filter_units(unit_objs, mkden_pred, ["PS_3m"], sid)
        awd_ps = [u["targets"]["AWD_CM"] for u in ps_den]
        tot_ps = [u["targets"]["TOTAL_SHOOTS_M2"] for u in ps_den]
        for fv in ("ps_nir", "ps_ndvi"):
            fvals = [u["feats"][sid][fv] for u in ps_den]
            rows.append(_hydro_corr_row("MK_DENSITY_PS", sid, "AWD_CM", fv, "TOTAL_SHOOTS_M2", awd_ps, fvals, tot_ps))

        # MK_THIRD n=15 overlapping harvest + AWD_CM rows
        mk3_15 = filter_units(unit_objs, mk3_pred, ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"], sid)
        assert len(mk3_15) == 15
        awd15 = [u["targets"]["AWD_CM"] for u in mk3_15]
        t2_15 = [u["targets"]["T2_CANOPY_LD_DRY"] for u in mk3_15]
        t3_15 = [u["targets"]["T3_TOTAL_AG_DRY"] for u in mk3_15]
        sb_15 = [u["targets"]["SHOOTBASE_DRY"] for u in mk3_15]
        if sid == "C10":
            for tv in ("T1_LIVE_DRY", "T2_CANOPY_LD_DRY", "T3_TOTAL_AG_DRY", "SHOOTBASE_DRY", "T4_LIVE_FRAC"):
                vals = [u["targets"][tv] for u in mk3_15]
                rows.append(_hydro_corr_row("MK_THIRD_15", "NOT_APPLICABLE", "AWD_CM", tv, "NONE", awd15, vals))
            res_t3_t2, _, _ = _ols_residual(t3_15, t2_15)
            res_sb_t2, _, _ = _ols_residual(sb_15, t2_15)
            rows.append(_hydro_corr_row("MK_THIRD_15", "NOT_APPLICABLE", "AWD_CM", "RESID_T3_AG_ON_T2_CANOPY", "NONE", awd15, res_t3_t2))
            rows.append(_hydro_corr_row("MK_THIRD_15", "NOT_APPLICABLE", "AWD_CM", "RESID_SHOOTBASE_ON_T2_CANOPY", "NONE", awd15, res_sb_t2))

        for fv in ("vv_gamma0_db", "vh_gamma0_db", "rvi", "s2_b8a", "ndii_b11", "ndsvi"):
            fvals = [u["feats"][sid][fv] for u in mk3_15]
            rows.append(_hydro_corr_row("MK_THIRD_15", sid, "AWD_CM", fv, "T2_CANOPY_LD_DRY", awd15, fvals, t2_15))

        # OOF residuals of T3_TOTAL_AG_DRY & T2_CANOPY_LD_DRY from EXP2 vs AWD_CM
        for tid, mid in [
            ("T3_TOTAL_AG_DRY", "M_S1_DUALPOL_RIDGE"),
            ("T3_TOTAL_AG_DRY", "M_S2_VSWIR_RIDGE"),
            ("T3_TOTAL_AG_DRY", "M_FUSE_ALL3"),
            ("T2_CANOPY_LD_DRY", "M_S1_DUALPOL_RIDGE"),
            ("T2_CANOPY_LD_DRY", "M_S2_VSWIR_RIDGE"),
            ("T2_CANOPY_LD_DRY", "M_FUSE_ALL3"),
        ]:
            preds = pred_store[("EXP2_MK2017_15SITES", "MK3_ALL3", sid, "UNWEIGHTED", tid, "LOSO_SITE", mid)]
            pmap = {p["unit_id"]: p["_p"] - p["_y"] for p in preds}
            res_oof = [pmap[u["unit_id"]] for u in mk3_15]
            rows.append(_hydro_corr_row("MK_THIRD_15_OOF_RESID", sid, "AWD_CM", f"OOF_ERR_{tid}_{mid}", "NONE", awd15, res_oof))

    rows.sort(
        key=lambda r: (
            r["record_kind"], r["experiment_id"], r["transfer_or_scope"],
            r["support_id"], r["target_id"], r["model_id"], r["control_var"],
        )
    )
    return rows


# --------------------------------------------------------------------------- #
# Summary & Validation & Provenance
# --------------------------------------------------------------------------- #
def build_summary_rows(target_rows, oof_rows, comp_rows, xfer_rows):
    rows = []

    def add(scope, metric, value, unit_of_count, source_table, note=""):
        rows.append(
            {
                "scope": scope,
                "metric": metric,
                "value": str(value),
                "unit_of_count": unit_of_count,
                "source_table": source_table,
                "note": note,
            }
        )

    for cpg in COORD_PREC_GROUPS:
        add("ROSTER_COORD_PREC_GROUP", cpg, sum(1 for r in target_rows if r["coord_precision_group"] == cpg),
            "units", "targets_harmonized.csv", "full predeclared coord_precision_group enum")

    for bc in ["PFLUX_TYPHA_SD", "MK_SECOND", "MK_THIRD", "CT_FINAL", "NOT_APPLICABLE"]:
        add("ROSTER_BIOMASS_COHORT", bc, sum(1 for r in target_rows if r["biomass_cohort"] == bc),
            "units", "targets_harmonized.csv", "full predeclared biomass_cohort enum")

    for exp in EXPERIMENTS:
        add("OOF_EXPERIMENT_ROWS", exp, sum(1 for r in oof_rows if r["experiment_id"] == exp),
            "oof_configs", "oof_metrics.csv", "full predeclared experiment_id enum")

    for pm in P_METHODS:
        add("OOF_P_METHOD", pm, sum(1 for r in oof_rows if r["p_method"] == pm),
            "oof_configs", "oof_metrics.csv", "full predeclared p_method enum")

    for wm in WEIGHTING_MODES:
        add("OOF_WEIGHTING_MODE", wm, sum(1 for r in oof_rows if r["weighting_mode"] == wm),
            "oof_configs", "oof_metrics.csv", "full predeclared weighting_mode enum")

    for df in DIAG_FLAGS:
        add("OOF_DIAG_FLAG", df, sum(1 for r in oof_rows if r["model_diagnostic_flag"] == df),
            "oof_configs", "oof_metrics.csv", "full predeclared model_diagnostic_flag enum")

    for pm in P_METHODS:
        if pm == "NOT_APPLICABLE_M0_BASELINE":
            continue
        add("PAIRED_P_METHOD", pm, sum(1 for r in comp_rows if r["p_method"] == pm),
            "paired_comparisons", "paired_comparisons.csv", "full predeclared paired p_method enum")

    add("OOF_SIGNIFICANCE", "R2_GT_ZERO_COUNT",
        sum(1 for r in oof_rows if r["r2_oof_vs_fold_mean"] != "NOT_APPLICABLE" and float(r["r2_oof_vs_fold_mean"]) > 0.0),
        "oof_configs", "oof_metrics.csv", "configs with R2_OOF > 0")
    add("OOF_SIGNIFICANCE", "EXACT_OR_MC_P_MSE_LT_005",
        sum(1 for r in oof_rows if r["p_vs_m0_mse"] != "NOT_APPLICABLE" and float(r["p_vs_m0_mse"]) < 0.05 and float(r["r2_oof_vs_fold_mean"]) > 0.0),
        "oof_configs", "oof_metrics.csv", "configs beating M0 with p_mse < 0.05")
    m0_mae_lookup = {
        (r["experiment_id"], r["sub_cohort"], r["support_id"], r["weighting_mode"], r["target_id"], r["cv_scheme"]): float(r["mae_pooled"])
        for r in oof_rows
        if r["model_id"] == "M0_FOLD_MEAN"
    }
    add("OOF_SIGNIFICANCE", "EXACT_OR_MC_P_MAE_LT_005",
        sum(
            1
            for r in oof_rows
            if r["p_vs_m0_mae"] != "NOT_APPLICABLE"
            and float(r["p_vs_m0_mae"]) < 0.05
            and float(r["mae_pooled"]) < m0_mae_lookup[(r["experiment_id"], r["sub_cohort"], r["support_id"], r["weighting_mode"], r["target_id"], r["cv_scheme"])]
        ),
        "oof_configs", "oof_metrics.csv", "configs beating M0 with p_mae < 0.05")

    # Best positive-R2 RS_ONLY model per (experiment_id, target_id, support_id) at primary CV
    best_groups = collections.defaultdict(list)
    for r in oof_rows:
        if r["model_diagnostic_flag"] != "RS_ONLY" or r["model_id"].startswith("M0"):
            continue
        if r["cv_scheme"] != "LOSO_SITE":
            continue
        best_groups[(r["experiment_id"], r["sub_cohort"], r["support_id"], r["weighting_mode"], r["target_id"])].append(r)

    for (exp_id, sc, sid, wm, tid), grp in sorted(best_groups.items()):
        best = max(grp, key=lambda x: float(x["r2_oof_vs_fold_mean"]))
        add(
            f"BEST_LOSO_{exp_id}",
            f"{sc}__{sid}__{wm}__{tid}__{best['model_id']}",
            best["r2_oof_vs_fold_mean"],
            "R2_OOF",
            "oof_metrics.csv",
            f"RMSE={best['rmse_pooled']}, MAE={best['mae_pooled']}, p_mse={best['p_vs_m0_mse']} ({best['p_method']})",
        )

    add("TABLE_COUNTS", "TARGETS_HARMONIZED_ROWS", len(target_rows), "rows", "targets_harmonized.csv", "")
    add("TABLE_COUNTS", "OOF_METRICS_ROWS", len(oof_rows), "rows", "oof_metrics.csv", "")
    add("TABLE_COUNTS", "PAIRED_COMPARISONS_ROWS", len(comp_rows), "rows", "paired_comparisons.csv", "")
    add("TABLE_COUNTS", "TRANSFER_AND_HYDROLOGY_ROWS", len(xfer_rows), "rows", "transfer_and_hydrology.csv", "")

    rows.sort(key=lambda r: (r["scope"], r["metric"]))
    return rows


def build_validation_rows(
    unit_objs, target_rows, pred_rows, oof_rows, comp_rows, xfer_rows, sum_rows,
    meta, before_snap, pycache_before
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

    v(
        "roster", "exact_178_targets_harmonized_and_pflux_126_quadrats",
        "178 units (27 PF from 126 foliar quads, 15 MK2, 15 MK3, 45 MK_LAI, 90 MK_DEN, 18 CT_FINAL, 32 CT_LAI)",
        f"{len(target_rows)} units (PF_quads={meta['pf_foliar_quadrats']}, "
        f"MK2={sum(1 for u in unit_objs if u['biomass_cohort']=='MK_SECOND')}, "
        f"MK3={sum(1 for u in unit_objs if u['biomass_cohort']=='MK_THIRD')}, "
        f"LAI={sum(1 for u in unit_objs if u['has_mk_lai'])}, "
        f"DEN={sum(1 for u in unit_objs if u['has_mk_density6m2'])}, "
        f"CT_BIO={sum(1 for u in unit_objs if u['has_ct_biomass'])}, "
        f"CT_LAI={sum(1 for u in unit_objs if u['has_ct_lai'])})",
        (
            len(target_rows) == 178
            and meta["pf_foliar_quadrats"] == 126
            and sum(1 for u in unit_objs if u["biomass_cohort"] == "MK_SECOND") == 15
            and sum(1 for u in unit_objs if u["biomass_cohort"] == "MK_THIRD") == 15
            and sum(1 for u in unit_objs if u["has_mk_lai"]) == 45
            and sum(1 for u in unit_objs if u["has_mk_density6m2"]) == 90
            and sum(1 for u in unit_objs if u["has_ct_biomass"]) == 18
            and sum(1 for u in unit_objs if u["has_ct_lai"]) == 32
        ),
    )

    v(
        "dedup_and_tc", "mk2017_exact_duplicate_block_and_missing_tc_flags",
        "mk17_dup_mismatches=0, MK3_2015_ag_c=NOT_APPLICABLE, PF_F3_2015_qc=3/4, CT_FINAL=TC_FLAG_Q",
        f"dup_mismatches={meta['mk_d17_dup_mismatches']}",
        (
            meta["mk_d17_dup_mismatches"] == 0
            and any(r["unit_id"] == "MK_MK3_2015-10-08" and r["t3_total_ag_c"] == "NOT_APPLICABLE" and r["tc_flag"] == "MISSING_SHOOTBASE_TC" for r in target_rows)
            and any(r["unit_id"] == "PF_STA2_C1_F3_2015-11-16" and r["n_quadrats_dry"] == "4" and r["n_quadrats_c"] == "3" for r in target_rows)
            and all(r["tc_flag"] == "TC_FLAG_Q" for r in target_rows if r["biomass_cohort"] == "CT_FINAL")
        ),
    )

    forbidden = {"ee", "AuthGEE", "AuthGEESTAs34", "torch", "phaseL1_r3_producer", "phaseL2_r3_producer"}
    loaded_bad = sorted(m for m in forbidden if m in sys.modules)
    v(
        "quarantine", "offline_zero_gee_auth_torch_and_bytecode",
        "dont_write_bytecode=True, loaded_bad=[]",
        f"dont_write_bytecode={sys.dont_write_bytecode}, loaded_bad={loaded_bad}",
        sys.dont_write_bytecode is True and len(loaded_bad) == 0,
    )

    max_kkt = max(float(r["max_kkt_residual"]) for r in oof_rows)
    v(
        "solver", "closed_form_ridge_and_wa_kkt_residual",
        f"<= {KKT_TOL:.1e}",
        f"{max_kkt:.3e}",
        max_kkt <= KKT_TOL,
    )

    # Independent check of M_S2_UNMIX_3EM weights >= 0, sum == 1, strictly train-only endmembers
    unmix_ok = True
    u_pf = filter_units(unit_objs, lambda u: u["has_pflux_biomass"], ["S2_VSWIR_10B"], "C10")
    V_tr = np.array([[u["feats"]["C10"][c] for c in S2_VSWIR6_COLS] for u in u_pf[:15]], dtype=np.float64)
    V_te = np.array([[u["feats"]["C10"][c] for c in S2_VSWIR6_COLS] for u in u_pf[15:]], dtype=np.float64)
    U_tr, U_te = _unmix_3em_features(V_tr, V_te)
    if np.any(U_tr[:, :2] < -1e-12) or np.any(U_te[:, :2] < -1e-12) or np.any(U_tr[:, :2].sum(axis=1) > 1.0 + 1e-9):
        unmix_ok = False
    v("solver", "unmix_3em_nnls_bounds_and_sum_le_1", "True", str(unmix_ok), unmix_ok)

    # Exact 2^G vs MC vs Underpowered inference checks
    p_methods_seen = {r["p_method"] for r in oof_rows}
    expected_pm = {"EXACT_2G", "MC_100000_SEED_20261122", "UNDERPOWERED_LT_6", "NOT_APPLICABLE_M0_BASELINE"}
    bad_pm = False
    for r in oof_rows:
        g = int(r["g_groups"])
        pm = r["p_method"]
        if r["model_id"] == "M0_FOLD_MEAN":
            if pm != "NOT_APPLICABLE_M0_BASELINE":
                bad_pm = True
        elif g < 6:
            if pm != "UNDERPOWERED_LT_6" or r["p_vs_m0_mse"] != "NOT_APPLICABLE":
                bad_pm = True
        elif 6 <= g <= 15:
            if pm != "EXACT_2G" or r["p_vs_m0_mse"] == "NOT_APPLICABLE":
                bad_pm = True
        else:
            if pm != "MC_100000_SEED_20261122" or r["p_vs_m0_mse"] == "NOT_APPLICABLE":
                bad_pm = True
    v(
        "inference", "exact_2g_mc100k_and_underpowered_dispatch",
        f"methods={sorted(expected_pm)}, bad=False",
        f"methods={sorted(p_methods_seen)}, bad={bad_pm}",
        p_methods_seen == expected_pm and not bad_pm,
    )

    # Check zero UNKNOWN / blank / NaN / Inf across all output tables
    bad_tokens = {"UNKNOWN", "", "None", "nan", "NaN", "inf", "-inf", "Inf", "NA"}
    bad_hits = 0
    for tbl in (target_rows, pred_rows, oof_rows, comp_rows, xfer_rows, sum_rows):
        for r in tbl:
            for k, val in r.items():
                if k == "note":
                    continue
                if str(val) in bad_tokens:
                    bad_hits += 1
    v(
        "schema", "zero_unknown_blank_nan_inf_across_all_tables",
        "0",
        str(bad_hits),
        bad_hits == 0,
    )

    # Check T4_LIVE_FRAC predicted probabilities strictly in (0, 1)
    t4_preds = [float(r["y_pred"]) for r in pred_rows if r["target_id"] == "T4_LIVE_FRAC"]
    t4_ok = len(t4_preds) > 0 and min(t4_preds) > 0.0 and max(t4_preds) < 1.0
    v("schema", "t4_live_frac_predictions_in_unit_interval", "0 < pred < 1", f"[{min(t4_preds):.4f}, {max(t4_preds):.4f}]", t4_ok)

    # Preservation check
    cur_snap = snapshot_art()
    pre_frozen = {p: val for p, val in before_snap.items() if not os.path.basename(p).startswith(PFX)}
    n_pre_unch = sum(1 for p, val in pre_frozen.items() if cur_snap.get(p) == val)
    pres = preservation_rows(before_snap, cur_snap)
    n_mod = sum(1 for r in pres if r["status"] == "MODIFIED")
    n_del = sum(1 for r in pres if r["status"] == "DELETED")
    bad_add = [r["path"] for r in pres if r["status"] == "ADDED" and not os.path.basename(r["path"]).startswith(PFX)]
    pycache_now = len(
        [f for f in os.listdir(os.path.join(ART, "__pycache__")) if os.path.isfile(os.path.join(ART, "__pycache__", f))]
    )
    if DRY_RUN:
        ok_pres = cur_snap == before_snap and n_pre_unch == len(pre_frozen) == 1095 and pycache_now == pycache_before == 12
        v(
            "preservation", "dry_run_zero_files_written_and_1095_unchanged",
            "1095/1095 unchanged, added=0, pycache=12",
            f"{n_pre_unch}/{len(pre_frozen)} unchanged, added={len(cur_snap)-len(before_snap)}, pycache={pycache_now}",
            ok_pres,
        )
    else:
        ok_pres = n_pre_unch == len(pre_frozen) == 1095 and n_mod == 0 and n_del == 0 and len(bad_add) == 0 and pycache_now == pycache_before == 12
        v(
            "preservation", "preexisting_1095_files_unchanged_and_pycache_12",
            "1095/1095 unchanged, mod=0, del=0, bad_add=0, pycache=12",
            f"{n_pre_unch}/{len(pre_frozen)} unchanged, mod={n_mod}, del={n_del}, bad_add={len(bad_add)}, pycache={pycache_now}",
            ok_pres,
        )
    return rows


def build_protocol_md(utc_start, producer_sha, target_rows, oof_rows, comp_rows, xfer_rows):
    return "\n".join(
        [
            "# Phase L3b-2b Protocol: 100% Offline Multi-Sensor Fusion & Optical LAI-2200 / 6 m2 Validation Bridge",
            "",
            f"- **Prefix:** `{PFX}`",
            f"- **Provenance Tier:** `{PROVENANCE_TIER}`",
            f"- **UTC Started:** `{utc_start}`",
            f"- **Producer:** `{PFX}producer.py` (SHA-256 `{producer_sha}`)",
            f"- **Python:** `{sys.executable}` (`dont_write_bytecode={sys.dont_write_bytecode}`)",
            f"- **Packages:** `numpy={np.__version__}`, `scipy={scipy.__version__}`",
            "- **Offline Quarantine:** `gee_calls=0`, `network_calls=0`, `auth_json_files_touched=0`, `authgee_imported=False`, `torch_imported=False`",
            f"- **Harmonized Units:** `{len(target_rows)}` (`27 PFLUX_TYPHA_SD` from `126` foliar quadrats, `15 MK_SECOND`, `15 MK_THIRD`, `45 MK_LAI`, `90 MK_DENSITY_6M2`, `18 CT_FINAL`, `32 CT_LAI`)",
            f"- **Closed-Form Modeling:** Strict training-fold standardization, automatic zero-variance column dropping, inner-CV `ALPHAS={ALPHAS}` (`alpha=1.0` fallback when `G_train < 3` or `n < 6`), water-anchored `NIR > {WATER_NIR_ANCHOR}`, training-fold `nnls` 3-EM unmixing (`M_S2_UNMIX_3EM`), `RAW_IDENTITY` except `T4_LIVE_FRAC` via `logit(clip(y, {PHI_CLIP_LO}, {PHI_CLIP_HI})) -> sigmoid`",
            f"- **Inference:** Exact `2^G` sign-flip (`6 <= G <= 15`), fixed-seed `{MC_DRAWS}`-draw MC (`seed={MC_SEED}`, `(1+hits)/(B+1)`) + `scipy.stats.wilcoxon` (`G > 15`), and `UNDERPOWERED_LT_6` (`G < 6`)",
            f"- **Outputs Summary:** `oof_metrics={len(oof_rows)}`, `paired_comparisons={len(comp_rows)}`, `transfer_and_hydrology={len(xfer_rows)}`",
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
        log(f"Phase L3b-2b starting (dry_run={DRY_RUN}, pre_snap={len(before_snap)}, pycache={pycache_before})")
        unit_objs, target_rows, input_manifest, meta = load_inputs_and_harmonize()
        log(
            f"Harmonized {len(target_rows)} targets (PF_quads={meta['pf_foliar_quadrats']}, "
            f"mk17_dup_mismatches={meta['mk_d17_dup_mismatches']})"
        )
        pred_rows, oof_rows, pred_store = run_all_experiments(unit_objs)
        pred_rows.sort(
            key=lambda r: (
                r["experiment_id"], r["sub_cohort"], r["support_id"], r["weighting_mode"],
                r["target_id"], r["cv_scheme"], r["model_id"], r["unit_id"],
            )
        )
        oof_rows.sort(
            key=lambda r: (
                r["experiment_id"], r["sub_cohort"], r["support_id"], r["weighting_mode"],
                r["target_id"], r["cv_scheme"], r["model_id"],
            )
        )
        log(f"Completed EXP1..EXP6 OOF modeling: oof_metrics={len(oof_rows)}, oof_predictions={len(pred_rows)}")

        comp_rows = build_paired_comparisons(pred_store)
        log(f"Completed paired_comparisons: rows={len(comp_rows)}")

        xfer_rows = run_transfers_and_hydrology(unit_objs, pred_store)
        log(f"Completed transfer_and_hydrology: rows={len(xfer_rows)}")

        sum_rows = build_summary_rows(target_rows, oof_rows, comp_rows, xfer_rows)
        log(f"Built summary: rows={len(sum_rows)}")

        if not DRY_RUN:
            write_csv("targets_harmonized.csv", list(target_rows[0].keys()), target_rows)
            pub_pred_fields = [
                "experiment_id", "sub_cohort", "support_id", "weighting_mode", "target_id",
                "cv_scheme", "sensor_scope", "model_id", "model_diagnostic_flag",
                "unit_id", "site_id", "fold_id", "n_train_fold",
                "y_obs", "y_pred", "residual", "sq_error", "abs_error",
                "alpha_selected", "kkt_residual", "provenance_tier",
            ]
            write_csv("oof_predictions.csv", pub_pred_fields, pred_rows)
            write_csv("oof_metrics.csv", list(oof_rows[0].keys()), oof_rows)
            write_csv("paired_comparisons.csv", list(comp_rows[0].keys()), comp_rows)
            write_csv("transfer_and_hydrology.csv", list(xfer_rows[0].keys()), xfer_rows)
            write_csv("summary.csv", list(sum_rows[0].keys()), sum_rows)
            write_csv("input_manifest.csv", list(input_manifest[0].keys()), input_manifest)
            with open(os.path.join(ART, PFX + "protocol.md"), "w", encoding="utf-8") as fh:
                fh.write(build_protocol_md(utc_start, producer_sha, target_rows, oof_rows, comp_rows, xfer_rows))
            log("Wrote 7 CSVs and protocol.md")
    finally:
        if not DRY_RUN:
            close_progress_log()

    val_rows = build_validation_rows(
        unit_objs, target_rows, pred_rows, oof_rows, comp_rows, xfer_rows, sum_rows,
        meta, before_snap, pycache_before,
    )
    n_pass = sum(1 for r in val_rows if r["result"] == "PASS")
    n_fail = len(val_rows) - n_pass
    elapsed = time.time() - t0
    utc_end = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

    if DRY_RUN:
        sys.stdout.write(
            f"DRY_RUN PASS={n_pass} FAIL={n_fail} total={len(val_rows)} | "
            f"targets={len(target_rows)} oof={len(oof_rows)} preds={len(pred_rows)} "
            f"comp={len(comp_rows)} xfer={len(xfer_rows)} sum={len(sum_rows)} | "
            f"elapsed={elapsed:.2f}s peak_rss={peak_rss_mb():.1f}MB\n"
        )
        for r in val_rows:
            sys.stdout.write(f"  [{r['result']}] {r['section']}/{r['check']}: {r['observed']}\n")
        return 1 if n_fail else 0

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
        ("targets_harmonized_rows", str(len(target_rows))),
        ("oof_predictions_rows", str(len(pred_rows))),
        ("oof_metrics_rows", str(len(oof_rows))),
        ("paired_comparisons_rows", str(len(comp_rows))),
        ("transfer_and_hydrology_rows", str(len(xfer_rows))),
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
        f
        for f in os.listdir(ART)
        if f.startswith(PFX)
        and f != PFX + "output_manifest.csv"
        and os.path.isfile(os.path.join(ART, f))
    )
    assert len(non_manifest) == 13, (len(non_manifest), non_manifest)
    row_counts = {
        PFX + "targets_harmonized.csv": str(len(target_rows)),
        PFX + "oof_predictions.csv": str(len(pred_rows)),
        PFX + "oof_metrics.csv": str(len(oof_rows)),
        PFX + "paired_comparisons.csv": str(len(comp_rows)),
        PFX + "transfer_and_hydrology.csv": str(len(xfer_rows)),
        PFX + "summary.csv": str(len(sum_rows)),
        PFX + "validation.csv": str(len(val_rows)),
        PFX + "input_manifest.csv": str(len(input_manifest)),
        PFX + "preservation_manifest.csv": str(len(pres_rows)),
        PFX + "run_metadata.csv": str(len(rm_rows)),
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
    assert len(added) == 13, (len(added), added)
    assert all(os.path.basename(p).startswith(PFX) for p in added)
    assert all(final_snap[p] == before_snap[p] for p in before_snap)
    pycache_after = len([f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))])
    assert pycache_after == pycache_before == 12, (pycache_after, pycache_before)

    sys.stdout.write(
        f"PHASE L3B-2B COMPLETE: PASS={n_pass} FAIL={n_fail} | "
        f"targets={len(target_rows)} oof={len(oof_rows)} preds={len(pred_rows)} "
        f"comp={len(comp_rows)} xfer={len(xfer_rows)} | "
        f"pre={n_pre_unch}/{len(pre_frozen)} pycache={pycache_after} elapsed={elapsed:.2f}s\n"
    )
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
