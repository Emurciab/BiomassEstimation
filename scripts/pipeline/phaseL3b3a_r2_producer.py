#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase L3b-3a producer -- blinded multi-source feature extraction & strictly causal local GPU SR.

Strict invariants:
  - sys.dont_write_bytecode = True before any non-stdlib import; zero .pyc files created.
  - Strict outcome quarantine (OUTCOME_COLUMN_READS == 0): never reads biomass, carbon,
    dry weight, TC%, LAI, cattail stem density, MK AWD, or banned outcome files.
  - Zero access to /mnt/TOSHIBA_EXT1/PhD/SR/Auth/*.json; zero AuthGEE / AuthGEESTAs34 imports.
  - Strictly causal SR (s_{-2} < s_{-1} < s_0) and strictly causal 365-d HLS/S1 integrals
    (img_date <= harvest_date), using bounded computePixels (<= 400).
  - Non-overwriting writers (FileExistsError / O_EXCL) and full preservation manifest.
"""
import sys

sys.dont_write_bytecode = True

import argparse
import collections
import concurrent.futures
import csv
import datetime
import hashlib
import io
import json
import math
import os
import re
import resource
import threading
import time
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pyproj
import shapely
import torch
import torch.nn.functional as F

ART = "/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
SR_REPO = "/mnt/TOSHIBA_EXT1/PhD/SR"
DOCS_ROOT = "/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation"
CKPT_PATH = (
    "/mnt/TOSHIBA_EXT1/PhD/SR/checkpoints/"
    "multires_multioutput_schedPer_t0.5_adaptive_learnedUps_full/best_model.pt"
)
CKPT_EXPECTED_SHA256 = "b3161eb9c96514890e5a62c502ec25bd8cc6ef4d965beb5f73b59eeac39c2ae5"
PFX = "phaseL3b3a_r2_"
PROVENANCE_TIER = "POST_L3_REFORMULATED_PROSPECTIVE"

MAX_COMPUTE_PIXELS = 400
TILE_DEG = 0.007
HALF_DEG = TILE_DEG / 2.0
N10_LR = 77
N20_LR = 38
N10_SR = 256
N20_SR = 128
CROP10_R0 = 108
CROP10_C0 = 108
CROP10_SIZE = 40
CROP20_R0 = 54
CROP20_C0 = 54
CROP20_SIZE = 20
SCALE_S2 = 10000.0
INDEX_DENOM_TOL = 1e-6

G377_LAT = 26.395833
G378_LAT = 26.363472
NGVD29_TO_NAVD88_FT = -1.48
FT_TO_M = 0.3048

FWD = pyproj.Transformer.from_crs(4326, 32617, always_xy=True)

BANNED_PATH_FRAGMENTS = (
    "phaseL3b2b_",
    "phaseL3b1_",
    "phaseA_",
    "phaseI_",
    "phaseK4_",
    "phaseL0_component_links",
    "/Auth/",
)
BANNED_BASENAME_FRAGMENTS = ("weight", "biomass")

BANNED_OUTCOME_COLUMNS = frozenset(
    {
        "dry_g_m2",
        "carbon_gc_m2",
        "carbon_g_m2",
        "dry_available",
        "carbon_available",
        "dry_mass",
        "carbon",
        "biomass",
        "agb",
        "target_value",
        "outcome",
        "label",
        "drywt_g_quadrat",
        "dry_mass_g_quadrat",
        "dry weight",
        "dry_weight",
        "tc_pct",
        "leaf area index",
        "lai",
        "quadrat_area_m2",
        "area_m2",
        "cattail m2",
        "total cattail m2",
        "adults m2",
        "juv m2",
        "dead m2",
        "a/j ratio",
        "live_g_m2",
        "dead_g_m2",
        "live_leaves_g_m2",
        "dead_leaves_g_m2",
        "shootbase_g_m2",
        "roots_g_m2",
        "rhizomes_g_m2",
    }
)

SR_TEMPORAL_MODES = ["CAUSAL_3FRAME_T2", "CAUSAL_2FRAME_T1", "SINGLE_FRAME_T1"]
SR_SUPPORT_STATUSES = ["PASS_PRIMARY_100PCT", "PASS_FALLBACK_90PCT", "WITHHELD_LT_90PCT"]
STAGE_COVERAGE_FLAGS = [
    "LOCAL_G377_G378",
    "FIELD_STA1W_JUMP_AWD",
    "DBHYDRO_EXTERNAL",
    "NO_LOCAL_GAUGE_COVERAGE",
]
GEDI_STATUSES = ["HIT_WITHIN_50M", "NO_GEDI_HIT"]
SAV_COHORTS = ["SAV_STA2_C1_2015", "SAV_STA2_C3_K5"]
SAV_S2_LAG_REGIMES = [
    "CAUSAL_PRE_OR_SAMEDAY_21D",
    "POST_HARVEST_FALLBACK_14D",
    "NO_QUALIFYING_SCENE",
    "NOT_APPLICABLE_HLS_COHORT",
]

SR3_METRICS = ["sr_b2", "sr_b3", "sr_b4", "sr_vari", "sr_exg", "sr_gli"]
SR6_METRICS = [
    "sr6_b2",
    "sr6_b3",
    "sr6_b4",
    "sr6_b5",
    "sr6_b8a",
    "sr_ndvi_8a",
    "sr_ndre1_8a",
    "sr_cire_8a",
    "sr_psri",
    "sr_gndvi_8a",
]
SR_STATS = ["mean", "median", "p10", "p90", "iqr", "std", "cv"]

HLS_BANDS = ["NIR", "NDVI", "EVI2", "NDMI", "NDSVI", "STI", "MNDWI"]
S1_BANDS = ["VV_dB", "VH_dB", "VH_minus_VV", "RVI"]

OUTPUT_FILES = [
    "producer.py",
    "protocol.md",
    "sr_features_c10_c20.csv",
    "patches_sr.npz",
    "phenology_365d.csv",
    "hydrology_topo.csv",
    "sav_features.csv",
    "gedi_overlap.csv",
    "summary.csv",
    "validation.csv",
    "run_metadata.csv",
    "input_manifest.csv",
    "preservation_manifest.csv",
    "progress.log",
    "output_manifest.csv",
]

COLUMN_ACCESS_LOG = {}
XLSX_ACCESS_LOG = {}
OUTCOME_COLUMN_READS = 0
AUTH_JSON_TOUCHED = 0
FETCH_CALLS = 0
GEE_DISCOVERY_RPCS = 0
_LOCK = threading.Lock()
_EE = None
_LOG_SAVED_FDS = None


def log(msg):
    with _LOCK:
        print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def jdump(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def numfmt(v, nd=6):
    if v is None:
        return "UNKNOWN"
    f = float(v)
    if math.isnan(f) or math.isinf(f):
        return "UNKNOWN"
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


def snapshot_sr_scripts_pyc():
    pyc = {}
    scripts_dir = os.path.join(SR_REPO, "scripts")
    for root, _, filenames in os.walk(scripts_dir, followlinks=False):
        for f in sorted(filenames):
            if f.endswith(".pyc"):
                p = os.path.join(root, f)
                st = os.lstat(p)
                pyc[os.path.relpath(p, scripts_dir)] = (st.st_size, st.st_mtime_ns)
    return pyc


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
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    with os.fdopen(fd, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="raise")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "UNKNOWN") for k in fields})
    return path


def _assert_safe_path(path):
    bn_low = os.path.basename(path).lower()
    for frag in BANNED_PATH_FRAGMENTS:
        if frag in path:
            raise AssertionError(f"Quarantine violation: forbidden path {path}")
    for frag in BANNED_BASENAME_FRAGMENTS:
        if frag in bn_low:
            raise AssertionError(f"Quarantine violation: forbidden basename {path}")


def _assert_not_banned(col_names, source_label):
    global OUTCOME_COLUMN_READS
    for c in col_names:
        low = str(c).strip().lower()
        if low in BANNED_OUTCOME_COLUMNS:
            OUTCOME_COLUMN_READS += 1
            raise AssertionError(
                f"Outcome quarantine violation: requested banned column {c!r} from {source_label}"
            )


def rd_cols_abs(path, cols, log_key=None):
    """Read ONLY allowlisted columns from CSV under strict quarantine."""
    _assert_safe_path(path)
    _assert_not_banned(cols, path)
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.reader(fh)
        hdr = next(rd)
        idx = {}
        for c in cols:
            if c not in hdr:
                raise KeyError(f"Column {c!r} missing from {path}")
            idx[c] = hdr.index(c)
        COLUMN_ACCESS_LOG[log_key or path] = sorted(cols)
        out = []
        for row in rd:
            if not row:
                continue
            out.append({c: row[i] for c, i in idx.items()})
    return out


# --------------------------------------------------------------------------- #
# Pure-Python stdlib XML .xlsx readers (zero openpyxl; strict cell quarantine)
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
    m = re.fullmatch(r"(\d{1,2})/(\d{1,2})/(\d{2,4})", v)
    if m:
        mm, dd, yy = int(m.group(1)), int(m.group(2)), int(m.group(3))
        if yy < 100:
            yy += 2000
        return datetime.date(yy, mm, dd).isoformat()
    fv = float(v)
    return (datetime.date(1899, 12, 30) + datetime.timedelta(days=int(round(fv)))).isoformat()


def _open_xlsx_sheet(path, sheet_name):
    _assert_safe_path(path)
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
        root = ET.fromstring(z.read(target))
    return root, sst, ns


def _cell_val(c_el, sst, ns):
    t = c_el.attrib.get("t", "")
    if t == "s":
        v = c_el.find("s:v", ns)
        return sst[int(v.text)] if (v is not None and v.text is not None) else ""
    if t == "inlineStr":
        is_el = c_el.find("s:is", ns)
        return (
            "".join(x.text or "" for x in is_el.findall(".//s:t", ns))
            if is_el is not None
            else ""
        )
    v = c_el.find("s:v", ns)
    return v.text if (v is not None and v.text is not None) else ""


def read_sta34_historical_stage_xlsx(path):
    """Read raw NGVD29 G377B/D_T and G378C/E_H stage columns from Stage Data sheet."""
    cols_wanted = [
        "Date_Inflow",
        "G377B_T (Stage)",
        "G377D_T (Stage)",
        "Date_Outflow",
        "G378C_H (Stage)",
        "G378E_H (Stage)",
    ]
    _assert_not_banned(cols_wanted, f"{path}::Stage Data")
    root, sst, ns = _open_xlsx_sheet(path, "Stage Data")
    all_rows = root.findall(".//s:sheetData/s:row", ns)
    # Row 1 (0-indexed) has headers: col 0=Date, 1=G377B_T, 2=G377D_T, 5=Date, 6=G378C_H, 7=G378E_H
    hdr_map = {}
    for c_el in all_rows[1].findall("s:c", ns):
        ci = _xlsx_col_to_idx(c_el.attrib.get("r", ""))
        if ci in (0, 1, 2, 5, 6, 7):
            hdr_map[ci] = str(_cell_val(c_el, sst, ns)).strip()
    assert hdr_map.get(1) == "G377B_T (Stage)" and hdr_map.get(2) == "G377D_T (Stage)", hdr_map
    assert hdr_map.get(6) == "G378C_H (Stage)" and hdr_map.get(7) == "G378E_H (Stage)", hdr_map
    XLSX_ACCESS_LOG[f"{path}::Stage Data"] = cols_wanted

    inflow_by_date = {}
    outflow_by_date = {}
    for r_el in all_rows[2:]:
        vals = {}
        for c_el in r_el.findall("s:c", ns):
            ci = _xlsx_col_to_idx(c_el.attrib.get("r", ""))
            if ci in (0, 1, 2, 5, 6, 7):
                vals[ci] = str(_cell_val(c_el, sst, ns)).strip()
        if vals.get(0):
            d_in = _parse_excel_date(vals[0])
            vs = [float(vals[ci]) for ci in (1, 2) if vals.get(ci) not in (None, "", ".")]
            if d_in and vs:
                inflow_by_date[d_in] = sum(vs) / len(vs)
        if vals.get(5):
            d_out = _parse_excel_date(vals[5])
            vs = [float(vals[ci]) for ci in (6, 7) if vals.get(ci) not in (None, "", ".")]
            if d_out and vs:
                outflow_by_date[d_out] = sum(vs) / len(vs)
    return inflow_by_date, outflow_by_date


def read_sta1w_jump_water_depth(path):
    """Read ONLY allowlisted plot/date/water-depth columns from STA-1W JUMP sheet."""
    allow = ["STA", "Event", "Date", "Plot", "Zone", "WD1, cm", "WD2, cm", "WD3, cm", "WD4, cm", "AWD, cm"]
    _assert_not_banned(allow, f"{path}::JUMP")
    root, sst, ns = _open_xlsx_sheet(path, "JUMP")
    all_rows = root.findall(".//s:sheetData/s:row", ns)
    # Find header row containing Plot, Date, AWD, cm (inspecting only <=10 columns or exact matching)
    hdr_idx = None
    col_map = {}
    for r_pos, r_el in enumerate(all_rows[:5]):
        tmp = {}
        for c_el in r_el.findall("s:c", ns):
            ci = _xlsx_col_to_idx(c_el.attrib.get("r", ""))
            val = str(_cell_val(c_el, sst, ns)).strip()
            if val in allow:
                tmp[ci] = val
        if "Plot" in tmp.values() and "Date" in tmp.values() and "AWD, cm" in tmp.values():
            hdr_idx = r_pos
            col_map = tmp
            break
    if hdr_idx is None:
        raise ValueError(f"Header row with allowlisted JUMP columns not found in {path}")
    assert set(col_map.values()) == set(allow), col_map
    XLSX_ACCESS_LOG[f"{path}::JUMP"] = sorted(allow)

    out = []
    for r_el in all_rows[hdr_idx + 1 :]:
        rec = {}
        for c_el in r_el.findall("s:c", ns):
            ci = _xlsx_col_to_idx(c_el.attrib.get("r", ""))
            if ci not in col_map:
                continue
            rec[col_map[ci]] = str(_cell_val(c_el, sst, ns)).strip()
        if rec.get("Plot") == "Plot" or rec.get("Date") == "Date":
            continue
        if rec.get("Plot") and rec.get("Date") and rec.get("AWD, cm"):
            rec["Date_iso"] = _parse_excel_date(rec["Date"])
            rec["awd_cm_float"] = float(rec["AWD, cm"])
            out.append(rec)
    return out


def read_sav_field_sheet_2015(path):
    """Read ONLY rows < 20 and cols < 11 from In, Midflow, Outflow (ZERO Dry Weight reads)."""
    global OUTCOME_COLUMN_READS
    sheets = [("In", "IN"), ("Midflow", "MID"), ("Outflow", "OUT")]
    records = []
    for sh_name, site_code in sheets:
        root, sst, ns = _open_xlsx_sheet(path, sh_name)
        all_rows = root.findall(".//s:sheetData/s:row", ns)
        grid = {}
        for seq_r, r_el in enumerate(all_rows):
            r_num = int(r_el.attrib.get("r", seq_r + 1)) - 1
            if r_num >= 20:
                continue
            rm = {}
            for seq_c, c_el in enumerate(r_el.findall("s:c", ns)):
                ref = c_el.attrib.get("r", "")
                ci = _xlsx_col_to_idx(ref) if ref else seq_c
                if ci >= 11:
                    continue
                val = str(_cell_val(c_el, sst, ns)).strip()
                if "dry weight" in val.lower() or "drywt" in val.lower():
                    OUTCOME_COLUMN_READS += 1
                    raise AssertionError(
                        f"SAV quarantine breach: found {val!r} at {sh_name} r{r_num}c{ci}"
                    )
                rm[ci] = val
            grid[r_num] = rm
        XLSX_ACCESS_LOG[f"{path}::{sh_name}"] = ["rows<20", "cols<11", "Date", "Quadrat", "Lat", "Lon", "WaterDepth", "Species_RD"]

        date_str = grid[1][5].replace("Date:", "").strip()
        iso_date = _parse_excel_date(date_str)
        assert iso_date == "2015-11-19", (sh_name, iso_date)
        gps_by_q = {}
        for rn in (6, 7, 8, 9):
            q = str(int(float(grid[rn][1])))
            lat = float(grid[rn][2])
            lon = -abs(float(grid[rn][4]))
            assert 26.35 <= lat <= 26.45 and -80.60 <= lon <= -80.50, (sh_name, q, lat, lon)
            gps_by_q[q] = (lat, lon)

        for rn in (14, 15, 16, 17):
            q = str(int(float(grid[rn][0])))
            depth_cm = float(grid[rn][1])
            sp1 = grid[rn].get(2, "")
            rd1 = grid[rn].get(3, "")
            sp2 = grid[rn].get(4, "")
            rd2 = grid[rn].get(5, "")
            if sh_name == "In":
                detail = f"{sp1}:{rd1}" + (f";{sp2}:{rd2}" if sp2 else "")
            else:
                rate1 = grid[rn].get(4, "")
                sp2_m = grid[rn].get(5, "")
                rd2_m = grid[rn].get(6, "")
                rate2_m = grid[rn].get(7, "")
                sp3_m = grid[rn].get(8, "")
                rd3_m = grid[rn].get(9, "")
                rate3_m = grid[rn].get(10, "")
                parts = [f"{sp1}(RD={rd1},R={rate1})"]
                if sp2_m:
                    parts.append(f"{sp2_m}(RD={rd2_m},R={rate2_m})")
                if sp3_m:
                    parts.append(f"{sp3_m}(RD={rd3_m},R={rate3_m})")
                detail = ";".join(parts)
            lat, lon = gps_by_q[q]
            records.append(
                {
                    "sav_key": f"STA2|C1|{site_code}|Q{q}|{iso_date}",
                    "cohort": "SAV_STA2_C1_2015",
                    "STA": "STA2",
                    "cell": "C1",
                    "site": site_code,
                    "quadrat": q,
                    "date": iso_date,
                    "lat": lat,
                    "lon": lon,
                    "water_depth_cm": depth_cm,
                    "dominant_species": sp1,
                    "species_detail_or_rd": detail,
                    "chara_present": "YES" if sp1 == "Ch" else "NO",
                    "community_completeness_supported": "NOT_APPLICABLE_BASELINE_SHEET",
                    "organic_carbon_basis_supported": "NOT_APPLICABLE_BASELINE_SHEET",
                }
            )
    return records


def load_csv_stage_series(path):
    """Read daily stage CSV (STA34_G377_T / STA34_G378_H) into {(station, date): val}."""
    _assert_safe_path(path)
    out = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.reader(fh)
        hdr = None
        for row in rd:
            if row and row[0] == "Station":
                hdr = row
                _assert_not_banned(hdr[:5], path)
                COLUMN_ACCESS_LOG[path] = ["Station", "Daily Date", "Data Value"]
                continue
            if hdr and len(row) >= 4 and row[2].strip() and row[3].strip():
                st = row[0].strip()
                dt = datetime.datetime.strptime(row[2].strip(), "%d-%b-%y").date().isoformat()
                out[(st, dt)] = float(row[3])
    return out


# --------------------------------------------------------------------------- #
# Earth Engine helper
# --------------------------------------------------------------------------- #
def gee_init():
    global _EE
    if _EE is None:
        import ee

        ee.Initialize(project="stas16to19")
        _EE = ee
    return _EE


def ee_call_with_retry(fn, label="ee_call", max_attempts=5):
    last = None
    for attempt in range(max_attempts):
        try:
            return fn()
        except Exception as exc:
            last = exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"{label} failed after {max_attempts} attempts: {type(last).__name__}: {last}")


def compute_pixels_npy(img, bounds, bands, width, height):
    global FETCH_CALLS
    ee = gee_init()
    request = {
        "expression": img.select(bands).toFloat().unmask(-9999.0, False),
        "fileFormat": "NPY",
        "grid": {
            "dimensions": {"width": width, "height": height},
            "affineTransform": {
                "scaleX": (bounds[2] - bounds[0]) / width,
                "shearX": 0,
                "translateX": bounds[0],
                "scaleY": -(bounds[3] - bounds[1]) / height,
                "shearY": 0,
                "translateY": bounds[3],
            },
            "crsCode": "EPSG:4326",
        },
    }

    def _run():
        raw = ee.data.computePixels(request)
        arr = np.load(io.BytesIO(raw))
        assert arr.shape == (height, width), (arr.shape, (height, width))
        return np.stack([arr[b].astype(np.float32) for b in bands], axis=-1)

    res = ee_call_with_retry(_run, label="computePixels")
    with _LOCK:
        FETCH_CALLS += 1
    return res


# --------------------------------------------------------------------------- #
# Module 1: Causal GPU Super-Resolution (SR_3m + SR_6m) for 117 valid S2 units
# --------------------------------------------------------------------------- #
def load_sr_units():
    p_u = os.path.join(ART, "phaseL3b2a_units.csv")
    p_f = os.path.join(ART, "phaseL3b2a_features_c10_c20.csv")
    u_rows = rd_cols_abs(
        p_u,
        [
            "unit_id",
            "cohort_family",
            "site_id",
            "STA",
            "CELL",
            "site_or_plot",
            "date",
            "lat",
            "lon",
            "E0_utm",
            "N0_utm",
            "coord_tier",
        ],
    )
    f_rows = rd_cols_abs(
        p_f,
        [
            "unit_id",
            "cohort_family",
            "site_id",
            "date",
            "lat",
            "lon",
            "E0_utm",
            "N0_utm",
            "coord_tier",
            "sensor_branch",
            "support_id",
            "support_radius_m",
            "scene_id",
            "scene_date",
            "signed_lag_days",
            "lag_regime",
            "coverage_tier",
            "support_status",
        ],
    )
    c10 = [
        r
        for r in f_rows
        if r["sensor_branch"] == "S2_VSWIR_10B"
        and r["support_id"] == "C10"
        and r["coverage_tier"] != "NO_QUALIFYING_SCENE"
    ]
    c20 = [
        r
        for r in f_rows
        if r["sensor_branch"] == "S2_VSWIR_10B"
        and r["support_id"] == "C20"
        and r["coverage_tier"] != "NO_QUALIFYING_SCENE"
    ]
    assert len(c10) == 117 and len(c20) == 117, (len(c10), len(c20))
    assert [r["unit_id"] for r in c10] == [r["unit_id"] for r in c20]
    c20_by_uid = {r["unit_id"]: r for r in c20}
    return u_rows, c10, c20_by_uid


def discover_sr_causal_stacks(s2_c10_rows, dry_run=False):
    """Discover up to 2 strictly earlier clear S2 scenes [d0-90d, d0) per unit."""
    global GEE_DISCOVERY_RPCS
    stacks = {}
    if dry_run:
        for r in s2_c10_rows:
            d0 = datetime.date.fromisoformat(r["scene_date"])
            dm1 = (d0 - datetime.timedelta(days=5)).isoformat()
            dm2 = (d0 - datetime.timedelta(days=10)).isoformat()
            s0 = r["scene_id"]
            sm1 = f"DRY_M1_{dm1.replace('-', '')}"
            sm2 = f"DRY_M2_{dm2.replace('-', '')}"
            stacks[r["unit_id"]] = {
                "frames": [sm2, sm1, s0],
                "frame_dates": [dm2, dm1, r["scene_date"]],
                "t_target": 2,
                "n_prior_frames": 2,
                "sr_temporal_mode": "CAUSAL_3FRAME_T2",
                "s_m2_scene_id": sm2,
                "s_m2_scene_date": dm2,
                "s_m1_scene_id": sm1,
                "s_m1_scene_date": dm1,
                "s0_c20_valid_frac": 1.0,
            }
        return stacks

    ee = gee_init()
    # Deduplicate candidate discovery by (round(lon,5), round(lat,5), scene_id)
    key_to_rep = {}
    uid_to_key = {}
    for r in s2_c10_rows:
        k = (round(float(r["lon"]), 5), round(float(r["lat"]), 5), r["scene_id"])
        uid_to_key[r["unit_id"]] = k
        if k not in key_to_rep:
            key_to_rep[k] = r

    reps = list(key_to_rep.values())
    cand_results = {}

    def _discover_group_batch(s0_id, d0_str, batch):
        global GEE_DISCOVERY_RPCS
        feats = [
            ee.Feature(
                ee.Geometry.Point([float(r["lon"]), float(r["lat"])]),
                {
                    "uid": r["unit_id"],
                    "lon": float(r["lon"]),
                    "lat": float(r["lat"]),
                },
            )
            for r in batch
        ]
        fc = ee.FeatureCollection(feats)
        s0_img = ee.Image("COPERNICUS/S2_SR_HARMONIZED/" + s0_id)
        s0_valid_img = (
            s0_img.select("SCL").gte(4).And(s0_img.select("SCL").lte(7))
            .And(s0_img.select("B2").gt(0))
            .And(s0_img.select("B5").gt(0))
            .unmask(0, False)
            .rename("ok")
        )
        d0 = ee.Date(d0_str)

        def per_feat(feat):
            lon = ee.Number(feat.get("lon"))
            lat = ee.Number(feat.get("lat"))
            pt = feat.geometry()
            c20_geom = pt.buffer(20.0, 0.5)
            tile_geom = ee.Geometry.Rectangle(
                [lon.subtract(HALF_DEG), lat.subtract(HALF_DEG), lon.add(HALF_DEG), lat.add(HALF_DEG)],
                None,
                False,
            )

            def _eval_img(img):
                scl = img.select("SCL")
                scl_ok = scl.gte(4).And(scl.lte(7))
                band_ok = (
                    img.select("B2").gt(0)
                    .And(img.select("B3").gt(0))
                    .And(img.select("B4").gt(0))
                    .And(img.select("B5").gt(0))
                    .And(img.select("B8A").gt(0))
                    .And(img.select("B2").mask())
                    .And(img.select("B5").mask())
                )
                valid = scl_ok.And(band_ok).unmask(0, False).rename("ok")
                c20_v = valid.reduceRegion(ee.Reducer.mean(), c20_geom, 20).get("ok")
                tile_v = valid.reduceRegion(ee.Reducer.mean(), tile_geom, 20).get("ok")
                return ee.Feature(
                    None,
                    {
                        "idx": img.get("system:index"),
                        "utc_date": img.date().format("YYYY-MM-dd"),
                        "mgrs": img.get("MGRS_TILE"),
                        "c20_clear": c20_v,
                        "tile_clear": tile_v,
                    },
                )

            s0_c20 = s0_valid_img.reduceRegion(ee.Reducer.mean(), c20_geom, 20).get("ok")
            col = (
                ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED")
                .filterBounds(tile_geom)
                .filterDate(d0.advance(-90, "day"), d0)
            )
            return feat.set({"cands": col.map(_eval_img).toList(100), "s0_c20_clear": s0_c20})

        res = ee_call_with_retry(lambda: fc.map(per_feat).getInfo()["features"], label=f"sr_discover_{s0_id}")
        with _LOCK:
            GEE_DISCOVERY_RPCS += 1
        return res

    by_s0 = collections.defaultdict(list)
    for r in reps:
        by_s0[(r["scene_id"], r["scene_date"])].append(r)

    for (s0_id, d0_str), grp in sorted(by_s0.items()):
        for i in range(0, len(grp), 20):
            feats = _discover_group_batch(s0_id, d0_str, grp[i : i + 20])
            for f in feats:
                p = f["properties"]
                cand_results[p["uid"]] = (p["cands"], float(p.get("s0_c20_clear") or 0.0))

    for r in s2_c10_rows:
        k = uid_to_key[r["unit_id"]]
        rep_uid = key_to_rep[k]["unit_id"]
        raw_cands, s0_c20_clear = cand_results[rep_uid]
        d0_str = r["scene_date"]
        s0_id = r["scene_id"]
        s0_mgrs = s0_id.split("_")[-1]

        # Group qualifying strictly-earlier candidates by distinct calendar date
        by_date = collections.defaultdict(list)
        for c in raw_cands:
            cp = c["properties"]
            dt = str(cp["utc_date"])
            if not (dt < d0_str):
                continue
            c20_c = cp.get("c20_clear")
            til_c = cp.get("tile_clear")
            if c20_c is None or til_c is None:
                continue
            if float(c20_c) >= 0.90 and float(til_c) >= 0.75:
                same_tile = 1 if str(cp.get("mgrs", "")) == s0_mgrs else 0
                by_date[dt].append((same_tile, float(til_c), float(c20_c), str(cp["idx"])))

        chosen_prior = []
        for dt in sorted(by_date.keys(), reverse=True):
            best = max(by_date[dt])
            chosen_prior.append((dt, best[3]))
            if len(chosen_prior) == 2:
                break
        chosen_prior.reverse()  # chronological: oldest first

        if len(chosen_prior) == 2:
            dm2, sm2 = chosen_prior[0]
            dm1, sm1 = chosen_prior[1]
            frames = [sm2, sm1, s0_id]
            fdates = [dm2, dm1, d0_str]
            t_tgt = 2
            mode = "CAUSAL_3FRAME_T2"
        elif len(chosen_prior) == 1:
            dm1, sm1 = chosen_prior[0]
            dm2, sm2 = "NONE", "NONE"
            frames = [sm1, s0_id, s0_id]
            fdates = [dm1, d0_str, d0_str]
            t_tgt = 1
            mode = "CAUSAL_2FRAME_T1"
        else:
            dm2, sm2 = "NONE", "NONE"
            dm1, sm1 = "NONE", "NONE"
            frames = [s0_id, s0_id, s0_id]
            fdates = [d0_str, d0_str, d0_str]
            t_tgt = 1
            mode = "SINGLE_FRAME_T1"

        stacks[r["unit_id"]] = {
            "frames": frames,
            "frame_dates": fdates,
            "t_target": t_tgt,
            "n_prior_frames": len(chosen_prior),
            "sr_temporal_mode": mode,
            "s_m2_scene_id": sm2,
            "s_m2_scene_date": dm2,
            "s_m1_scene_id": sm1,
            "s_m1_scene_date": dm1,
            "s0_c20_valid_frac": s0_c20_clear,
        }
    return stacks


def _clean_frame_bands(raw_bands, scl_raw):
    """Cloud-safe spatial median fill for one temporal frame (H, W, C)."""
    scl_i = np.round(scl_raw).astype(np.int32)
    scl_ok = np.isin(scl_i, [4, 5, 6, 7])
    out = np.empty_like(raw_bands, dtype=np.float32)
    valid_all = scl_ok.copy()
    for c in range(raw_bands.shape[-1]):
        b = raw_bands[..., c]
        v = np.isfinite(b) & (b > 0.0) & scl_ok
        valid_all &= v
        refl = np.clip(b / SCALE_S2, 0.0, 1.0)
        med = float(np.median(refl[v])) if np.any(v) else 0.0
        out[..., c] = np.where(v, refl, med)
    return out, float(np.mean(valid_all))


def fetch_sr_lr_tiles(s2_c10_rows, stacks, dry_run=False):
    """Fetch 77x77 (12 bands) and 38x38 (9 bands) per unique (lon, lat, s0_scene_id)."""
    lr_cache = {}
    if dry_run:
        rng = np.random.default_rng(20261123)
        for r in s2_c10_rows:
            k = (round(float(r["lon"]), 5), round(float(r["lat"]), 5), r["scene_id"])
            if k not in lr_cache:
                lr10 = rng.uniform(0.02, 0.12, size=(3, N10_LR, N10_LR, 3)).astype(np.float32)
                lr20 = rng.uniform(0.05, 0.30, size=(3, N20_LR, N20_LR, 2)).astype(np.float32)
                lr_cache[k] = (lr10, lr20, 1.0)
        return lr_cache

    ee = gee_init()
    unique_jobs = {}
    for r in s2_c10_rows:
        k = (round(float(r["lon"]), 5), round(float(r["lat"]), 5), r["scene_id"])
        if k not in unique_jobs:
            unique_jobs[k] = (r, stacks[r["unit_id"]])

    def _run_job(item):
        k, (r, st) = item
        lon = float(r["lon"])
        lat = float(r["lat"])
        bounds = [lon - HALF_DEG, lat - HALF_DEG, lon + HALF_DEG, lat + HALF_DEG]
        frames = st["frames"]
        imgs10 = []
        imgs20 = []
        bands10 = []
        bands20 = []
        for t_idx, fid in enumerate(frames):
            im = ee.Image("COPERNICUS/S2_SR_HARMONIZED/" + fid)
            b10_names = [f"f{t_idx}_B2", f"f{t_idx}_B3", f"f{t_idx}_B4", f"f{t_idx}_SCL"]
            b20_names = [f"f{t_idx}_B5", f"f{t_idx}_B8A", f"f{t_idx}_SCL"]
            imgs10.append(im.select(["B2", "B3", "B4", "SCL"], b10_names).toFloat().unmask(-9999.0, False))
            imgs20.append(im.select(["B5", "B8A", "SCL"], b20_names).toFloat().unmask(-9999.0, False))
            bands10.extend(b10_names)
            bands20.extend(b20_names)

        raw10 = compute_pixels_npy(ee.Image.cat(imgs10), bounds, bands10, N10_LR, N10_LR)
        raw20 = compute_pixels_npy(ee.Image.cat(imgs20), bounds, bands20, N20_LR, N20_LR)

        lr10_frames = []
        lr20_frames = []
        v10_t = 0.0
        v20_t = 0.0
        for t_idx in range(3):
            c10, vf10 = _clean_frame_bands(
                raw10[..., t_idx * 4 : t_idx * 4 + 3], raw10[..., t_idx * 4 + 3]
            )
            c20, vf20 = _clean_frame_bands(
                raw20[..., t_idx * 3 : t_idx * 3 + 2], raw20[..., t_idx * 3 + 2]
            )
            lr10_frames.append(c10)
            lr20_frames.append(c20)
            if t_idx == st["t_target"]:
                v10_t = vf10
                v20_t = vf20
        return k, (np.stack(lr10_frames, axis=0), np.stack(lr20_frames, axis=0), min(v10_t, v20_t))

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for k, val in ex.map(_run_job, list(unique_jobs.items())):
            lr_cache[k] = val
    return lr_cache


def _safe_corrcoef(a, b):
    a = np.asarray(a, dtype=np.float64).ravel()
    b = np.asarray(b, dtype=np.float64).ravel()
    if a.size < 3 or np.std(a) <= 1e-12 or np.std(b) <= 1e-12:
        return 0.0
    return float(np.corrcoef(a, b)[0, 1])


def _summary_stats_unweighted(arr):
    v = np.asarray(arr, dtype=np.float64)
    mu = float(np.mean(v))
    med = float(np.median(v))
    p10 = float(np.percentile(v, 10))
    p90 = float(np.percentile(v, 90))
    iqr = p90 - p10
    sd = float(np.std(v, ddof=0))
    cv = sd / max(abs(mu), 1e-6)
    return {"mean": mu, "median": med, "p10": p10, "p90": p90, "iqr": iqr, "std": sd, "cv": cv}


def _safe_div(num, den):
    safe = np.where(np.abs(den) > INDEX_DENOM_TOL, den, np.where(den >= 0.0, INDEX_DENOM_TOL, -INDEX_DENOM_TOL))
    return num / safe


def _disk_mask(lon_min, lat_min, lon_max, lat_max, E0, N0, r0, c0, h, w, H_full, W_full, radius_m):
    cols = np.arange(c0, c0 + w, dtype=np.float64) + 0.5
    rows = np.arange(r0, r0 + h, dtype=np.float64) + 0.5
    lon_c = lon_min + cols * (lon_max - lon_min) / W_full
    lat_c = lat_max - rows * (lat_max - lat_min) / H_full
    lg, bg = np.meshgrid(lon_c, lat_c)
    eg, ng = FWD.transform(lg, bg)
    dist = np.hypot(eg - E0, ng - N0)
    return dist <= radius_m


def run_sr_inference_and_features(s2_c10_rows, c20_by_uid, stacks, lr_cache, dry_run=False):
    """Run local GPU MultiOutputTemporalSRLearnedUps inference and extract C10/C20 SR stats."""
    ckpt_sha = sha256_of(CKPT_PATH)
    assert ckpt_sha == CKPT_EXPECTED_SHA256, f"Checkpoint SHA mismatch: {ckpt_sha}"

    sr_device = "cpu"
    model = None
    if not dry_run:
        for p in (
            os.path.join(SR_REPO, "scripts/evaluation"),
            os.path.join(SR_REPO, "scripts/training"),
            os.path.join(SR_REPO, "scripts/training/models"),
            os.path.join(SR_REPO, "scripts/training/variants/multioutput_schedper"),
        ):
            if p not in sys.path:
                sys.path.insert(0, p)
        from evaluate_models import load_model  # noqa: E402

        dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        sr_device = str(dev)
        model, _ = load_model(Path(CKPT_PATH), dev)
        assert type(model).__name__ == "MultiOutputTemporalSRLearnedUps", type(model).__name__
        model.eval()
        log(f"Loaded MultiOutputTemporalSRLearnedUps on {sr_device} (SHA256={ckpt_sha[:12]}...)")

    sr_rows = []
    patch_uids = []
    patch_sr10 = []
    patch_sr20 = []
    patch_lon_min, patch_lat_min, patch_lon_max, patch_lat_max = [], [], [], []
    patch_e0, patch_n0 = [], []
    patch_t_target, patch_modes, patch_fids, patch_fdates = [], [], [], []
    sr_infer_cache = {}

    for r in s2_c10_rows:
        uid = r["unit_id"]
        st = stacks[uid]
        lon = float(r["lon"])
        lat = float(r["lat"])
        E0 = float(r["E0_utm"])
        N0 = float(r["N0_utm"])
        lon_min, lat_min, lon_max, lat_max = lon - HALF_DEG, lat - HALF_DEG, lon + HALF_DEG, lat + HALF_DEG
        k = (round(lon, 5), round(lat, 5), r["scene_id"])
        lr10, lr20, s0_tile_vf = lr_cache[k]
        t_tgt = st["t_target"]

        if k not in sr_infer_cache:
            if dry_run:
                t10 = torch.from_numpy(lr10[t_tgt]).permute(2, 0, 1).unsqueeze(0)
                t20 = torch.from_numpy(lr20[t_tgt]).permute(2, 0, 1).unsqueeze(0)
                o10_t = F.interpolate(t10, size=(N10_SR, N10_SR), mode="bilinear", align_corners=False)
                o20_t = F.interpolate(t20, size=(N20_SR, N20_SR), mode="bilinear", align_corners=False)
            else:
                x10 = torch.from_numpy(lr10).float().permute(0, 3, 1, 2).unsqueeze(0).to(dev)
                x20 = torch.from_numpy(lr20).float().permute(0, 3, 1, 2).unsqueeze(0).to(dev)
                with torch.no_grad():
                    o10, o20 = model(x10, x20, target_size_10m=(N10_SR, N10_SR), target_size_20m=(N20_SR, N20_SR))
                o10_t = o10[:, t_tgt].detach().cpu()
                o20_t = o20[:, t_tgt].detach().cpu()

            sr10 = o10_t[0].permute(1, 2, 0).numpy().astype(np.float32)
            sr20 = o20_t[0].permute(1, 2, 0).numpy().astype(np.float32)

            p10 = F.interpolate(o10_t, size=(N10_LR, N10_LR), mode="area")[0].permute(1, 2, 0).numpy()
            p20 = F.interpolate(o20_t, size=(N20_LR, N20_LR), mode="area")[0].permute(1, 2, 0).numpy()
            ref10 = lr10[t_tgt]
            ref20 = lr20[t_tgt]
            fidelity = {
                "sr10_area_mad": float(np.mean(np.abs(p10 - ref10))),
                "sr10_area_r": _safe_corrcoef(p10, ref10),
                "sr20_area_mad": float(np.mean(np.abs(p20 - ref20))),
                "sr20_area_r": _safe_corrcoef(p20, ref20),
                "sr10_ctr_mad": float(np.mean(np.abs(p10[37:40, 37:40] - ref10[37:40, 37:40]))),
                "sr20_ctr_mad": float(np.mean(np.abs(p20[18:21, 18:21] - ref20[18:21, 18:21]))),
            }
            sr_infer_cache[k] = (sr10, sr20, fidelity)

        sr10, sr20, fidelity = sr_infer_cache[k]
        crop10 = sr10[CROP10_R0 : CROP10_R0 + CROP10_SIZE, CROP10_C0 : CROP10_C0 + CROP10_SIZE, :]
        crop20 = sr20[CROP20_R0 : CROP20_R0 + CROP20_SIZE, CROP20_C0 : CROP20_C0 + CROP20_SIZE, :]
        crop10_pooled = crop10.reshape(CROP20_SIZE, 2, CROP20_SIZE, 2, 3).mean(axis=(1, 3))

        patch_uids.append(uid)
        patch_sr10.append(crop10)
        patch_sr20.append(crop20)
        patch_lon_min.append(lon_min)
        patch_lat_min.append(lat_min)
        patch_lon_max.append(lon_max)
        patch_lat_max.append(lat_max)
        patch_e0.append(E0)
        patch_n0.append(N0)
        patch_t_target.append(t_tgt)
        patch_modes.append(st["sr_temporal_mode"])
        patch_fids.append(st["frames"])
        patch_fdates.append(st["frame_dates"])

        for sid, rad_m in [("C10", 10.0), ("C20", 20.0)]:
            src_row = r if sid == "C10" else c20_by_uid[uid]
            m3 = _disk_mask(
                lon_min, lat_min, lon_max, lat_max, E0, N0, CROP10_R0, CROP10_C0, CROP10_SIZE, CROP10_SIZE, N10_SR, N10_SR, rad_m
            )
            m6 = _disk_mask(
                lon_min, lat_min, lon_max, lat_max, E0, N0, CROP20_R0, CROP20_C0, CROP20_SIZE, CROP20_SIZE, N20_SR, N20_SR, rad_m
            )
            n3 = int(np.sum(m3))
            n6 = int(np.sum(m6))
            assert n3 >= 1 and n6 >= 1, (uid, sid, n3, n6)

            p3 = crop10[m3].astype(np.float64)
            b2_3, b3_3, b4_3 = p3[:, 0], p3[:, 1], p3[:, 2]
            sr3_vals = {
                "sr_b2": b2_3,
                "sr_b3": b3_3,
                "sr_b4": b4_3,
                "sr_vari": _safe_div(b3_3 - b4_3, b3_3 + b4_3 - b2_3),
                "sr_exg": 2.0 * b3_3 - b4_3 - b2_3,
                "sr_gli": _safe_div(2.0 * b3_3 - b4_3 - b2_3, 2.0 * b3_3 + b4_3 + b2_3),
            }

            p6_10 = crop10_pooled[m6].astype(np.float64)
            p6_20 = crop20[m6].astype(np.float64)
            b2_6, b3_6, b4_6 = p6_10[:, 0], p6_10[:, 1], p6_10[:, 2]
            b5_6, b8a_6 = p6_20[:, 0], p6_20[:, 1]
            ndre1_6 = _safe_div(b8a_6 - b5_6, b8a_6 + b5_6)
            sr6_vals = {
                "sr6_b2": b2_6,
                "sr6_b3": b3_6,
                "sr6_b4": b4_6,
                "sr6_b5": b5_6,
                "sr6_b8a": b8a_6,
                "sr_ndvi_8a": _safe_div(b8a_6 - b4_6, b8a_6 + b4_6),
                "sr_ndre1_8a": ndre1_6,
                "sr_cire_8a": _safe_div(b8a_6, b5_6) - 1.0,
                "sr_psri": _safe_div(b4_6 - b2_6, b5_6),
                "sr_gndvi_8a": _safe_div(b8a_6 - b3_6, b8a_6 + b3_6),
            }

            row_out = {
                "unit_id": uid,
                "cohort_family": src_row["cohort_family"],
                "site_id": src_row["site_id"],
                "date": src_row["date"],
                "lat": src_row["lat"],
                "lon": src_row["lon"],
                "E0_utm": src_row["E0_utm"],
                "N0_utm": src_row["N0_utm"],
                "coord_tier": src_row["coord_tier"],
                "support_id": sid,
                "support_radius_m": f"{rad_m:.1f}",
                "scene_id": src_row["scene_id"],
                "scene_date": src_row["scene_date"],
                "signed_lag_days": src_row["signed_lag_days"],
                "lag_regime": src_row["lag_regime"],
                "coverage_tier": src_row["coverage_tier"],
                "support_status": src_row["support_status"],
                "sr_temporal_mode": st["sr_temporal_mode"],
                "t_target": str(t_tgt),
                "n_prior_frames": str(st["n_prior_frames"]),
                "s_m2_scene_id": st["s_m2_scene_id"],
                "s_m2_scene_date": st["s_m2_scene_date"],
                "s_m1_scene_id": st["s_m1_scene_id"],
                "s_m1_scene_date": st["s_m1_scene_date"],
                "s0_tile_valid_frac": numfmt(s0_tile_vf, 6),
                "s0_c20_valid_frac": numfmt(st["s0_c20_valid_frac"], 6),
                "sr10_area_mad": numfmt(fidelity["sr10_area_mad"], 6),
                "sr10_area_r": numfmt(fidelity["sr10_area_r"], 6),
                "sr20_area_mad": numfmt(fidelity["sr20_area_mad"], 6),
                "sr20_area_r": numfmt(fidelity["sr20_area_r"], 6),
                "sr10_ctr_mad": numfmt(fidelity["sr10_ctr_mad"], 6),
                "sr20_ctr_mad": numfmt(fidelity["sr20_ctr_mad"], 6),
                "n_pix_sr3m": str(n3),
                "n_pix_sr6m": str(n6),
                "sr_fveg_b8a_gt12": numfmt(float(np.mean(b8a_6 > 0.12)), 6),
                "sr_fveg_b8a_gt15": numfmt(float(np.mean(b8a_6 > 0.15)), 6),
                "sr_fveg_b8a_gt20": numfmt(float(np.mean(b8a_6 > 0.20)), 6),
                "sr_fveg_ndre_gt25": numfmt(float(np.mean(ndre1_6 > 0.25)), 6),
            }
            for mname, marr in sr3_vals.items():
                st_m = _summary_stats_unweighted(marr)
                for sk, sv in st_m.items():
                    row_out[f"{mname}_{sk}"] = numfmt(sv, 6)
            for mname, marr in sr6_vals.items():
                st_m = _summary_stats_unweighted(marr)
                for sk, sv in st_m.items():
                    row_out[f"{mname}_{sk}"] = numfmt(sv, 6)
            sr_rows.append(row_out)

    patches_payload = {
        "unit_id": np.array(patch_uids),
        "sr10_crop": np.stack(patch_sr10, axis=0).astype(np.float32),
        "sr20_crop": np.stack(patch_sr20, axis=0).astype(np.float32),
        "lon_min": np.array(patch_lon_min, dtype=np.float64),
        "lat_min": np.array(patch_lat_min, dtype=np.float64),
        "lon_max": np.array(patch_lon_max, dtype=np.float64),
        "lat_max": np.array(patch_lat_max, dtype=np.float64),
        "E0_utm": np.array(patch_e0, dtype=np.float64),
        "N0_utm": np.array(patch_n0, dtype=np.float64),
        "r0_10": np.int32(CROP10_R0),
        "c0_10": np.int32(CROP10_C0),
        "r0_20": np.int32(CROP20_R0),
        "c0_20": np.int32(CROP20_C0),
        "t_target": np.array(patch_t_target, dtype=np.int32),
        "sr_temporal_mode": np.array(patch_modes),
        "frame_ids": np.array(patch_fids),
        "frame_dates": np.array(patch_fdates),
    }
    return sr_rows, patches_payload, ckpt_sha, sr_device


# --------------------------------------------------------------------------- #
# Module 2: Causal 365-Day HLS + Sentinel-1 Phenology & Flooding (178 units)
# --------------------------------------------------------------------------- #
def extract_phenology_365d(units, dry_run=False):
    """Extract causal 365d, 90d, and prior275d HLS + S1_GRD_FLOAT stats for all 178 units."""
    by_date = collections.defaultdict(list)
    for u in units:
        by_date[u["date"]].append(u)
    assert len(by_date) == 48, len(by_date)

    results_by_uid = {}
    if dry_run:
        for u in units:
            rec = {
                "unit_id": u["unit_id"],
                "cohort_family": u["cohort_family"],
                "site_id": u["site_id"],
                "date": u["date"],
                "lat": u["lat"],
                "lon": u["lon"],
                "hls_n_clear_365d": "20",
                "hls_n_clear_90d": "5",
                "hls_n_clear_prior275d": "15",
                "hls_max_img_date": u["date"],
                "hls_90d_available": "True",
                "hls_flood_frac_365d": "0.200000",
                "hls_flood_frac_90d": "0.100000",
                "hls_flood_frac_prior275d": "0.233333",
                "hls_senescence_drop_ndvi": "0.150000",
                "hls_senescence_drop_ndmi": "0.120000",
                "hls_thatch_delta_ndsvi": "0.080000",
                "s1_n_365d": "30",
                "s1_n_90d": "8",
                "s1_n_prior275d": "22",
                "s1_max_img_date": u["date"],
            }
            for b in HLS_BANDS:
                bl = b.lower()
                for st in ("mean", "p10", "p50", "p90", "std"):
                    rec[f"hls_{bl}_{st}_365d"] = "0.250000"
                rec[f"hls_{bl}_mean_90d"] = "0.220000"
                rec[f"hls_{bl}_mean_prior275d"] = "0.260000"
            for b in S1_BANDS:
                bl = b.lower()
                for st in ("mean", "p10", "p50", "p90", "std"):
                    rec[f"s1_{bl}_{st}_365d"] = "-12.000000" if "db" in bl or "vv" in bl else "0.500000"
                rec[f"s1_{bl}_mean_90d"] = "-12.000000" if "db" in bl or "vv" in bl else "0.500000"
                rec[f"s1_{bl}_mean_prior275d"] = "-12.000000" if "db" in bl or "vv" in bl else "0.500000"
            results_by_uid[u["unit_id"]] = rec
        return [results_by_uid[u["unit_id"]] for u in units]

    ee = gee_init()

    def _days_to_iso(dval):
        if dval is None:
            return "NO_IMAGE"
        return (datetime.date(1970, 1, 1) + datetime.timedelta(days=int(math.floor(float(dval))))).isoformat()

    def _process_date_group(item):
        d_str, u_list = item
        fc = ee.FeatureCollection(
            [
                ee.Feature(
                    ee.Geometry.Point([float(u["lon"]), float(u["lat"])]).buffer(20.0, 0.5),
                    {"unit_id": u["unit_id"]},
                )
                for u in u_list
            ]
        )
        d0 = ee.Date(d_str)
        d_end = d0.advance(1, "day")
        d_90 = d0.advance(-90, "day")
        d_365 = d0.advance(-365, "day")

        def _prep_hls(img, src_bands):
            sel = img.select(src_bands, ["BLUE", "GREEN", "RED", "NIR", "SWIR1", "SWIR2", "Fmask"])
            fm = sel.select("Fmask")
            clear = (
                fm.bitwiseAnd(30).eq(0)
                .And(sel.select("NIR").mask())
                .And(sel.select("RED").mask())
                .And(sel.select("GREEN").mask())
                .And(sel.select("SWIR1").mask())
            )
            b = sel.select(["BLUE", "GREEN", "RED", "NIR", "SWIR1", "SWIR2"]).clamp(0.0, 1.0)
            nir = b.select("NIR")
            red = b.select("RED")
            grn = b.select("GREEN")
            sw1 = b.select("SWIR1")
            sw2 = b.select("SWIR2")
            ndvi = nir.subtract(red).divide(nir.add(red).max(1e-6)).rename("NDVI")
            evi2 = nir.subtract(red).multiply(2.5).divide(nir.add(red.multiply(2.4)).add(1.0)).rename("EVI2")
            ndmi = nir.subtract(sw1).divide(nir.add(sw1).max(1e-6)).rename("NDMI")
            ndsvi = sw1.subtract(red).divide(sw1.add(red).max(1e-6)).rename("NDSVI")
            sti = sw1.divide(sw2.max(1e-4)).rename("STI")
            mndwi = grn.subtract(sw1).divide(grn.add(sw1).max(1e-6)).rename("MNDWI")
            flood = mndwi.gt(-0.10).toFloat().rename("FLOOD_IND")
            t_days = ee.Image.constant(img.date().millis().divide(86400000.0)).toDouble().rename("IMG_DAYS")
            return (
                ee.Image.cat([nir.rename("NIR"), ndvi, evi2, ndmi, ndsvi, sti, mndwi, flood, t_days])
                .updateMask(clear)
                .copyProperties(img, ["system:time_start"])
            )

        l30 = (
            ee.ImageCollection("NASA/HLS/HLSL30/v002")
            .filterBounds(fc.geometry())
            .filterDate(d_365, d_end)
            .map(lambda i: _prep_hls(i, ["B2", "B3", "B4", "B5", "B6", "B7", "Fmask"]))
        )
        s30 = (
            ee.ImageCollection("NASA/HLS/HLSS30/v002")
            .filterBounds(fc.geometry())
            .filterDate(d_365, d_end)
            .map(lambda i: _prep_hls(i, ["B2", "B3", "B4", "B8A", "B11", "B12", "Fmask"]))
        )
        hls_all = l30.merge(s30)
        hls_vars = HLS_BANDS + ["FLOOD_IND"]
        hls_365 = hls_all.select(hls_vars).reduce(
            ee.Reducer.mean()
            .combine(ee.Reducer.percentile([10, 50, 90]), "", True)
            .combine(ee.Reducer.stdDev(), "", True)
        )
        hls_cnt = hls_all.select("NIR").count().rename("hls_n_clear_365d")
        hls_maxd = hls_all.select("IMG_DAYS").max().rename("hls_max_days")

        hls_90_col = hls_all.filterDate(d_90, d_end)
        hls_90_cnt = hls_90_col.select("NIR").count().rename("hls_n_clear_90d")
        hls_90_mean = hls_90_col.select(hls_vars).mean().regexpRename("$", "_90d")

        hls_275_col = hls_all.filterDate(d_365, d_90)
        hls_275_cnt = hls_275_col.select("NIR").count().rename("hls_n_clear_prior275d")
        hls_275_mean = hls_275_col.select(hls_vars).mean().regexpRename("$", "_prior275d")

        hls_img = ee.Image.cat([hls_365, hls_cnt, hls_maxd, hls_90_cnt, hls_90_mean, hls_275_cnt, hls_275_mean])
        hls_feats = ee_call_with_retry(
            lambda: hls_img.reduceRegions(fc, ee.Reducer.mean(), 30).getInfo()["features"],
            label=f"hls_{d_str}",
        )

        def _prep_s1(img):
            vv = img.select("VV").max(1e-10)
            vh = img.select("VH").max(1e-10)
            vv_db = vv.log10().multiply(10.0).rename("VV_dB")
            vh_db = vh.log10().multiply(10.0).rename("VH_dB")
            vh_vv = vh_db.subtract(vv_db).rename("VH_minus_VV")
            rvi = vh.multiply(4.0).divide(vv.add(vh).max(1e-10)).rename("RVI")
            t_days = ee.Image.constant(img.date().millis().divide(86400000.0)).toDouble().rename("S1_IMG_DAYS")
            msk = img.select("VV").mask().And(img.select("VH").mask())
            return (
                ee.Image.cat([vv_db, vh_db, vh_vv, rvi, t_days])
                .updateMask(msk)
                .copyProperties(img, ["system:time_start"])
            )

        s1_all = (
            ee.ImageCollection("COPERNICUS/S1_GRD_FLOAT")
            .filterBounds(fc.geometry())
            .filterDate(d_365, d_end)
            .filter(ee.Filter.eq("instrumentMode", "IW"))
            .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
            .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH"))
            .map(_prep_s1)
        )
        s1_365 = s1_all.select(S1_BANDS).reduce(
            ee.Reducer.mean()
            .combine(ee.Reducer.percentile([10, 50, 90]), "", True)
            .combine(ee.Reducer.stdDev(), "", True)
        )
        s1_cnt = s1_all.select("VV_dB").count().rename("s1_n_365d")
        s1_maxd = s1_all.select("S1_IMG_DAYS").max().rename("s1_max_days")

        s1_90_col = s1_all.filterDate(d_90, d_end)
        s1_90_cnt = s1_90_col.select("VV_dB").count().rename("s1_n_90d")
        s1_90_mean = s1_90_col.select(S1_BANDS).mean().regexpRename("$", "_90d")

        s1_275_col = s1_all.filterDate(d_365, d_90)
        s1_275_cnt = s1_275_col.select("VV_dB").count().rename("s1_n_prior275d")
        s1_275_mean = s1_275_col.select(S1_BANDS).mean().regexpRename("$", "_prior275d")

        s1_img = ee.Image.cat([s1_365, s1_cnt, s1_maxd, s1_90_cnt, s1_90_mean, s1_275_cnt, s1_275_mean])
        s1_feats = ee_call_with_retry(
            lambda: s1_img.reduceRegions(fc, ee.Reducer.mean(), 10).getInfo()["features"],
            label=f"s1_{d_str}",
        )

        hls_map = {f["properties"]["unit_id"]: f["properties"] for f in hls_feats}
        s1_map = {f["properties"]["unit_id"]: f["properties"] for f in s1_feats}
        out_recs = []
        for u in u_list:
            uid = u["unit_id"]
            hp = hls_map[uid]
            sp = s1_map[uid]
            n365_h = int(round(float(hp.get("hls_n_clear_365d") or 0)))
            n90_h = int(round(float(hp.get("hls_n_clear_90d") or 0)))
            n275_h = int(round(float(hp.get("hls_n_clear_prior275d") or 0)))
            n365_s = int(round(float(sp.get("s1_n_365d") or 0)))
            n90_s = int(round(float(sp.get("s1_n_90d") or 0)))
            n275_s = int(round(float(sp.get("s1_n_prior275d") or 0)))

            hls_max_dt = _days_to_iso(hp.get("hls_max_days"))
            s1_max_dt = _days_to_iso(sp.get("s1_max_days"))
            has_90 = n90_h >= 1 and hp.get("NDVI_90d") is not None

            rec = {
                "unit_id": uid,
                "cohort_family": u["cohort_family"],
                "site_id": u["site_id"],
                "date": u["date"],
                "lat": u["lat"],
                "lon": u["lon"],
                "hls_n_clear_365d": str(n365_h),
                "hls_n_clear_90d": str(n90_h),
                "hls_n_clear_prior275d": str(n275_h),
                "hls_max_img_date": hls_max_dt,
                "hls_90d_available": "True" if has_90 else "False",
                "hls_flood_frac_365d": numfmt(hp.get("FLOOD_IND_mean"), 6),
                "hls_flood_frac_90d": numfmt(hp.get("FLOOD_IND_90d"), 6) if has_90 else "NO_CLEAR_OBS_90D",
                "hls_flood_frac_prior275d": (
                    numfmt(hp.get("FLOOD_IND_prior275d"), 6) if n275_h >= 1 and hp.get("FLOOD_IND_prior275d") is not None else "NO_CLEAR_OBS_275D"
                ),
                "hls_senescence_drop_ndvi": (
                    numfmt(float(hp["NDVI_p90"]) - float(hp["NDVI_90d"]), 6) if has_90 else "NO_CLEAR_OBS_90D"
                ),
                "hls_senescence_drop_ndmi": (
                    numfmt(float(hp["NDMI_p90"]) - float(hp["NDMI_90d"]), 6) if has_90 else "NO_CLEAR_OBS_90D"
                ),
                "hls_thatch_delta_ndsvi": (
                    numfmt(float(hp["NDSVI_90d"]) - float(hp["NDSVI_p10"]), 6) if has_90 else "NO_CLEAR_OBS_90D"
                ),
                "s1_n_365d": str(n365_s),
                "s1_n_90d": str(n90_s),
                "s1_n_prior275d": str(n275_s),
                "s1_max_img_date": s1_max_dt,
            }
            for b in HLS_BANDS:
                bl = b.lower()
                for st_in, st_out in [("mean", "mean"), ("p10", "p10"), ("p50", "p50"), ("p90", "p90"), ("stdDev", "std")]:
                    rec[f"hls_{bl}_{st_out}_365d"] = numfmt(hp.get(f"{b}_{st_in}"), 6)
                rec[f"hls_{bl}_mean_90d"] = numfmt(hp.get(f"{b}_90d"), 6) if has_90 else "NO_CLEAR_OBS_90D"
                rec[f"hls_{bl}_mean_prior275d"] = (
                    numfmt(hp.get(f"{b}_prior275d"), 6) if n275_h >= 1 and hp.get(f"{b}_prior275d") is not None else "NO_CLEAR_OBS_275D"
                )
            for b in S1_BANDS:
                bl = b.lower()
                for st_in, st_out in [("mean", "mean"), ("p10", "p10"), ("p50", "p50"), ("p90", "p90"), ("stdDev", "std")]:
                    rec[f"s1_{bl}_{st_out}_365d"] = numfmt(sp.get(f"{b}_{st_in}"), 6)
                rec[f"s1_{bl}_mean_90d"] = numfmt(sp.get(f"{b}_90d"), 6) if n90_s >= 1 and sp.get(f"{b}_90d") is not None else "NO_OBS_90D"
                rec[f"s1_{bl}_mean_prior275d"] = (
                    numfmt(sp.get(f"{b}_prior275d"), 6) if n275_s >= 1 and sp.get(f"{b}_prior275d") is not None else "NO_OBS_275D"
                )
            out_recs.append(rec)
        return out_recs

    date_items = sorted(by_date.items())
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for recs in ex.map(_process_date_group, date_items):
            for r in recs:
                results_by_uid[r["unit_id"]] = r
    return [results_by_uid[u["unit_id"]] for u in units]


# --------------------------------------------------------------------------- #
# Module 3: 3DEP Topography, Local Stage/Depth, GEDI, and SAV Bio-Optics
# --------------------------------------------------------------------------- #
def _load_dbhydro_external(dbhydro_dir):
    """Load optional external DBHYDRO stage CSVs (sta,cell,station_id,position,date,stage_ft,datum)."""
    if not dbhydro_dir:
        return {}, 0
    if not os.path.isdir(dbhydro_dir):
        raise FileNotFoundError(f"--dbhydro-dir not found: {dbhydro_dir}")
    files = sorted(f for f in os.listdir(dbhydro_dir) if f.endswith(".csv"))
    req_cols = ["sta", "cell", "station_id", "position", "date", "stage_ft", "datum"]
    by_sc = collections.defaultdict(lambda: {"inflow": collections.defaultdict(list), "outflow": collections.defaultdict(list)})
    for fn in files:
        fp = os.path.join(dbhydro_dir, fn)
        rows = rd_cols_abs(fp, req_cols)
        for r in rows:
            pos = r["position"].strip().lower()
            if pos in ("in", "inflow"):
                by_sc[(r["sta"].strip(), r["cell"].strip())]["inflow"][r["date"].strip()].append(float(r["stage_ft"]))
            elif pos in ("out", "outflow"):
                by_sc[(r["sta"].strip(), r["cell"].strip())]["outflow"][r["date"].strip()].append(float(r["stage_ft"]))
    return by_sc, len(files)


def _window_stage_stats(interp_map, date_str, days):
    d0 = datetime.date.fromisoformat(date_str)
    vals = []
    for k in range(days + 1):
        dk = (d0 - datetime.timedelta(days=k)).isoformat()
        if dk in interp_map:
            vals.append(interp_map[dk])
    if not vals:
        return None, None
    return float(sum(vals) / len(vals)), float(max(vals))


def extract_hydrology_topo(units, dbhydro_dir=None, dry_run=False):
    """Sample 3DEP 1m/10m, merge G377/G378 + STA-1W JUMP AWD + optional DBHYDRO."""
    p_g377 = os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_G377_T Stage_Data_2015_2017.csv")
    p_g378 = os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_G378_H_Stage_Data_2015_2017.csv")
    p_hist = os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2015 Wet Season/G377_T_G378-H_Historical_Data.xlsx")
    p_jump = os.path.join(DOCS_ROOT, "Data/Data/STA1W Cell2A_Monitoring Data/Cattail Density/STA 1W_plant_density_analyses_2015.xlsx")

    # 1. Local STA-3/4 stage series & overlap assertion
    hist_in, hist_out = read_sta34_historical_stage_xlsx(p_hist)
    csv_377 = load_csv_stage_series(p_g377)
    csv_378 = load_csv_stage_series(p_g378)

    csv_in = {}
    for d in sorted({dt for _, dt in csv_377}):
        vs = [csv_377[(st, d)] for st in ("G377B_T", "G377D_T") if (st, d) in csv_377]
        if vs:
            csv_in[d] = sum(vs) / len(vs)
    csv_out = {}
    for d in sorted({dt for _, dt in csv_378}):
        vs = [csv_378[(st, d)] for st in ("G378C_H", "G378E_H") if (st, d) in csv_378]
        if vs:
            csv_out[d] = sum(vs) / len(vs)

    ov_in = sorted(set(hist_in) & set(csv_in))
    ov_out = sorted(set(hist_out) & set(csv_out))
    max_ov_in = max(abs(hist_in[d] - csv_in[d]) for d in ov_in)
    max_ov_out = max(abs(hist_out[d] - csv_out[d]) for d in ov_out)
    overlap_max_diff = max(max_ov_in, max_ov_out)
    assert len(ov_in) == 7 and len(ov_out) == 7 and overlap_max_diff <= 0.02, (len(ov_in), len(ov_out), overlap_max_diff)

    merged_in = dict(hist_in)
    merged_in.update(csv_in)
    merged_out = dict(hist_out)
    merged_out.update(csv_out)

    # 2. Local STA-1W JUMP water depth (quarantined cols only)
    jump_rows = read_sta1w_jump_water_depth(p_jump)
    jump_by_plot = collections.defaultdict(list)
    for jr in jump_rows:
        jump_by_plot[jr["Plot"].strip()].append(jr)

    # 3. External DBHYDRO (optional)
    dbhydro_data, dbhydro_files_loaded = _load_dbhydro_external(dbhydro_dir)

    # 4. USGS/3DEP 1m & 10m over all unique (lat, lon) points (covering 42/42 sites)
    unique_pts = {}
    for u in units:
        pk = (u["lat"], u["lon"])
        if pk not in unique_pts:
            unique_pts[pk] = f"PT_{len(unique_pts)}"

    dem_vals = {}
    if dry_run:
        for pk in unique_pts:
            dem_vals[pk] = {"1m_c10": 3.10, "1m_c20": 3.10, "10m_c10": 3.09, "10m_c20": 3.09}
    else:
        ee = gee_init()
        dem1 = ee.ImageCollection("USGS/3DEP/1m").mosaic().select("elevation")
        dem10 = ee.ImageCollection("USGS/3DEP/10m_collection").mosaic().select("elevation")
        fc_c10 = ee.FeatureCollection(
            [ee.Feature(ee.Geometry.Point([float(lon), float(lat)]).buffer(10.0, 0.5), {"pt_id": pid}) for (lat, lon), pid in unique_pts.items()]
        )
        fc_c20 = ee.FeatureCollection(
            [ee.Feature(ee.Geometry.Point([float(lon), float(lat)]).buffer(20.0, 0.5), {"pt_id": pid}) for (lat, lon), pid in unique_pts.items()]
        )
        r_1_10 = {f["properties"]["pt_id"]: f["properties"]["mean"] for f in ee_call_with_retry(lambda: dem1.reduceRegions(fc_c10, ee.Reducer.mean(), 1).getInfo()["features"], "3dep_1m_c10")}
        r_1_20 = {f["properties"]["pt_id"]: f["properties"]["mean"] for f in ee_call_with_retry(lambda: dem1.reduceRegions(fc_c20, ee.Reducer.mean(), 1).getInfo()["features"], "3dep_1m_c20")}
        r_10_10 = {f["properties"]["pt_id"]: f["properties"]["mean"] for f in ee_call_with_retry(lambda: dem10.reduceRegions(fc_c10, ee.Reducer.mean(), 10).getInfo()["features"], "3dep_10m_c10")}
        r_10_20 = {f["properties"]["pt_id"]: f["properties"]["mean"] for f in ee_call_with_retry(lambda: dem10.reduceRegions(fc_c20, ee.Reducer.mean(), 10).getInfo()["features"], "3dep_10m_c20")}
        for pk, pid in unique_pts.items():
            dem_vals[pk] = {
                "1m_c10": float(r_1_10[pid]),
                "1m_c20": float(r_1_20[pid]),
                "10m_c10": float(r_10_10[pid]),
                "10m_c20": float(r_10_20[pid]),
            }

    # Compute per-site medians for cell and STA relative elevation
    site_dem = collections.defaultdict(list)
    site_meta = {}
    for u in units:
        d_c10 = dem_vals[(u["lat"], u["lon"])]["1m_c10"]
        site_dem[u["site_id"]].append(d_c10)
        site_meta[u["site_id"]] = (u["STA"], u["CELL"])
    site_med = {sid: float(np.median(vs)) for sid, vs in site_dem.items()}

    cell_groups = collections.defaultdict(list)
    sta_groups = collections.defaultdict(list)
    for sid, val in site_med.items():
        sta, cell = site_meta[sid]
        cell_groups[(sta, cell)].append(val)
        sta_groups[sta].append(val)
    cell_med = {k: float(np.median(vs)) for k, vs in cell_groups.items()}
    sta_med = {k: float(np.median(vs)) for k, vs in sta_groups.items()}

    rows = []
    for u in units:
        lat = float(u["lat"])
        dv = dem_vals[(u["lat"], u["lon"])]
        rel_cell = dv["1m_c10"] - cell_med[(u["STA"], u["CELL"])]
        rel_sta = dv["1m_c10"] - sta_med[u["STA"]]

        flag = "NO_LOCAL_GAUGE_COVERAGE"
        h_in = h_out = h_drop = f_pos = h_int = None
        h30m = h30x = h90m = h90x = h180m = h180x = est_cm = None
        field_awd = "NOT_APPLICABLE"
        obs_lag = "NOT_APPLICABLE"

        # Check STA-3/4 Cell 2A local G377/G378
        if u["STA"] == "STA34" and u["CELL"] == "2A" and u["date"] in merged_in and u["date"] in merged_out:
            flag = "LOCAL_G377_G378"
            f_pos = float(np.clip((G377_LAT - lat) / (G377_LAT - G378_LAT), 0.0, 1.0))
            h_in = merged_in[u["date"]]
            h_out = merged_out[u["date"]]
            h_drop = h_in - h_out
            h_int = (1.0 - f_pos) * h_in + f_pos * h_out
            interp_series = {
                dt: (1.0 - f_pos) * merged_in[dt] + f_pos * merged_out[dt]
                for dt in (set(merged_in) & set(merged_out))
            }
            h30m, h30x = _window_stage_stats(interp_series, u["date"], 30)
            h90m, h90x = _window_stage_stats(interp_series, u["date"], 90)
            h180m, h180x = _window_stage_stats(interp_series, u["date"], 180)
            est_cm = ((h_int + NGVD29_TO_NAVD88_FT) * FT_TO_M - dv["1m_c10"]) * 100.0
        elif (u["STA"], u["CELL"]) in dbhydro_data:
            db_sc = dbhydro_data[(u["STA"], u["CELL"])]
            d_in = {d: sum(vs) / len(vs) for d, vs in db_sc["inflow"].items() if vs}
            d_out = {d: sum(vs) / len(vs) for d, vs in db_sc["outflow"].items() if vs}
            if u["date"] in d_in and u["date"] in d_out:
                flag = "DBHYDRO_EXTERNAL"
                f_pos = 0.5
                h_in = d_in[u["date"]]
                h_out = d_out[u["date"]]
                h_drop = h_in - h_out
                h_int = 0.5 * (h_in + h_out)
                interp_series = {dt: 0.5 * (d_in[dt] + d_out[dt]) for dt in (set(d_in) & set(d_out))}
                h30m, h30x = _window_stage_stats(interp_series, u["date"], 30)
                h90m, h90x = _window_stage_stats(interp_series, u["date"], 90)
                h180m, h180x = _window_stage_stats(interp_series, u["date"], 180)
                est_cm = ((h_int + NGVD29_TO_NAVD88_FT) * FT_TO_M - dv["1m_c10"]) * 100.0
        elif u["cohort_family"] == "CT_STA1W_EXT":
            d0 = datetime.date.fromisoformat(u["date"])
            cands = []
            for jr in jump_by_plot.get(u["site_or_plot"], []):
                lag = (datetime.date.fromisoformat(jr["Date_iso"]) - d0).days
                if abs(lag) <= 7:
                    cands.append((abs(lag), 0 if lag <= 0 else 1, lag, jr["awd_cm_float"]))
            if cands:
                cands.sort()
                _, _, lag_best, awd_val = cands[0]
                flag = "FIELD_STA1W_JUMP_AWD"
                field_awd = numfmt(awd_val, 4)
                obs_lag = str(lag_best)

        def _sfmt(val):
            return numfmt(val, 6) if val is not None else "NOT_AVAILABLE"

        rows.append(
            {
                "unit_id": u["unit_id"],
                "cohort_family": u["cohort_family"],
                "site_id": u["site_id"],
                "STA": u["STA"],
                "CELL": u["CELL"],
                "site_or_plot": u["site_or_plot"],
                "date": u["date"],
                "lat": u["lat"],
                "lon": u["lon"],
                "dem_1m_c10_mean": numfmt(dv["1m_c10"], 6),
                "dem_1m_c20_mean": numfmt(dv["1m_c20"], 6),
                "dem_10m_c10_mean": numfmt(dv["10m_c10"], 6),
                "dem_10m_c20_mean": numfmt(dv["10m_c20"], 6),
                "dem_1m_rel_cell": numfmt(rel_cell, 6),
                "dem_1m_rel_sta": numfmt(rel_sta, 6),
                "stage_coverage_flag": flag,
                "H_inflow_ft": _sfmt(h_in),
                "H_outflow_ft": _sfmt(h_out),
                "head_drop_ft": _sfmt(h_drop),
                "f_pos": _sfmt(f_pos),
                "H_interp_ft": _sfmt(h_int),
                "H_interp_mean_30d_ft": _sfmt(h30m),
                "H_interp_max_30d_ft": _sfmt(h30x),
                "H_interp_mean_90d_ft": _sfmt(h90m),
                "H_interp_max_90d_ft": _sfmt(h90x),
                "H_interp_mean_180d_ft": _sfmt(h180m),
                "H_interp_max_180d_ft": _sfmt(h180x),
                "est_depth_dem_cm": _sfmt(est_cm),
                "field_awd_cm": field_awd,
                "stage_obs_lag_days": obs_lag,
            }
        )
    meta = {
        "n_sites_3dep": len(site_med),
        "overlap_max_diff_ft": overlap_max_diff,
        "dbhydro_external_files_loaded": dbhydro_files_loaded,
    }
    return rows, meta


def extract_gedi_overlap(units, dry_run=False):
    """Query LARSE/GEDI/GEDI02_A_002_MONTHLY (2019-04-01..2019-11-01) within 50 m of 2019-10 units."""
    u19 = [u for u in units if u["date"].startswith("2019-10")]
    assert len(u19) == 6, len(u19)

    if dry_run:
        rows = []
        for idx, u in enumerate(u19):
            hit = idx in (1, 2)
            rows.append(
                {
                    "unit_id": u["unit_id"],
                    "site_id": u["site_id"],
                    "date": u["date"],
                    "lat": u["lat"],
                    "lon": u["lon"],
                    "search_radius_m": "50.0",
                    "window_start": "2019-04-01",
                    "window_end": "2019-11-01",
                    "gedi_status": "HIT_WITHIN_50M" if hit else "NO_GEDI_HIT",
                    "gedi_month_img": "201910_084W_024N" if hit else "NONE",
                    "rh98": "2.900000" if hit else "NOT_AVAILABLE",
                    "rh75": "0.900000" if hit else "NOT_AVAILABLE",
                    "rh50": "-0.100000" if hit else "NOT_AVAILABLE",
                    "elev_lowestmode": "-22.500000" if hit else "NOT_AVAILABLE",
                    "elev_highestreturn": "-18.600000" if hit else "NOT_AVAILABLE",
                    "quality_flag": "1" if hit else "NOT_AVAILABLE",
                    "degrade_flag": "0" if hit else "NOT_AVAILABLE",
                    "sensitivity": "0.920000" if hit else "NOT_AVAILABLE",
                }
            )
        return rows

    ee = gee_init()
    fc = ee.FeatureCollection(
        [
            ee.Feature(
                ee.Geometry.Point([float(u["lon"]), float(u["lat"])]).buffer(50.0, 0.5),
                {"unit_id": u["unit_id"]},
            )
            for u in u19
        ]
    )
    gedi = (
        ee.ImageCollection("LARSE/GEDI/GEDI02_A_002_MONTHLY")
        .filterBounds(fc.geometry())
        .filterDate("2019-04-01", "2019-11-01")
    )
    bands = [
        "rh98",
        "rh75",
        "rh50",
        "elev_lowestmode",
        "elev_highestreturn",
        "quality_flag",
        "degrade_flag",
        "sensitivity",
    ]
    res = ee_call_with_retry(
        lambda: gedi.map(
            lambda img: img.select(bands)
            .reduceRegions(fc, ee.Reducer.mean(), 25)
            .map(lambda f: f.set("gedi_month_img", img.get("system:index")))
        )
        .flatten()
        .getInfo()["features"],
        label="gedi_overlap",
    )
    hits_by_uid = {}
    for f in res:
        p = f["properties"]
        if p.get("rh98") is not None:
            hits_by_uid.setdefault(p["unit_id"], []).append(p)

    rows = []
    for u in u19:
        uid = u["unit_id"]
        cands = hits_by_uid.get(uid, [])
        if cands:
            cands.sort(key=lambda x: (-(float(x.get("quality_flag") or 0)), str(x["gedi_month_img"])))
            h = cands[0]
            rows.append(
                {
                    "unit_id": uid,
                    "site_id": u["site_id"],
                    "date": u["date"],
                    "lat": u["lat"],
                    "lon": u["lon"],
                    "search_radius_m": "50.0",
                    "window_start": "2019-04-01",
                    "window_end": "2019-11-01",
                    "gedi_status": "HIT_WITHIN_50M",
                    "gedi_month_img": str(h["gedi_month_img"]),
                    "rh98": numfmt(h["rh98"], 6),
                    "rh75": numfmt(h["rh75"], 6),
                    "rh50": numfmt(h["rh50"], 6),
                    "elev_lowestmode": numfmt(h["elev_lowestmode"], 6),
                    "elev_highestreturn": numfmt(h["elev_highestreturn"], 6),
                    "quality_flag": numfmt(h["quality_flag"], 0),
                    "degrade_flag": numfmt(h["degrade_flag"], 0),
                    "sensitivity": numfmt(h["sensitivity"], 6),
                }
            )
        else:
            rows.append(
                {
                    "unit_id": uid,
                    "site_id": u["site_id"],
                    "date": u["date"],
                    "lat": u["lat"],
                    "lon": u["lon"],
                    "search_radius_m": "50.0",
                    "window_start": "2019-04-01",
                    "window_end": "2019-11-01",
                    "gedi_status": "NO_GEDI_HIT",
                    "gedi_month_img": "NONE",
                    "rh98": "NOT_AVAILABLE",
                    "rh75": "NOT_AVAILABLE",
                    "rh50": "NOT_AVAILABLE",
                    "elev_lowestmode": "NOT_AVAILABLE",
                    "elev_highestreturn": "NOT_AVAILABLE",
                    "quality_flag": "NOT_AVAILABLE",
                    "degrade_flag": "NOT_AVAILABLE",
                    "sensitivity": "NOT_AVAILABLE",
                }
            )
    return rows


def extract_sav_features(dry_run=False):
    """Extract SAV_STA2_C1_2015 (12 quadrats) + SAV_STA2_C3_K5 (17 quadrats) bio-optics."""
    p_sav15 = os.path.join(DOCS_ROOT, "data biomass/data biomass/SAV Field Sheet baseline 11.15.xlsx")
    p_k5 = os.path.join(ART, "phaseK5_targetdefinitions_sav.csv")
    p_l0 = os.path.join(ART, "phaseL0_units.csv")

    sav15 = read_sav_field_sheet_2015(p_sav15)
    assert len(sav15) == 12, len(sav15)

    allow_k5 = [
        "harvest_key",
        "STA",
        "cell",
        "site",
        "quadrat",
        "harvest_date",
        "chara_present",
        "community_completeness_supported",
        "organic_carbon_basis_supported",
    ]
    k5_rows = rd_cols_abs(p_k5, allow_k5)
    l0_rows = rd_cols_abs(
        p_l0, ["STA", "cell", "site", "quadrat", "harvest_date", "reference_latitude", "reference_longitude"]
    )
    l0_map = {(r["STA"], r["cell"], r["site"], r["quadrat"], r["harvest_date"]): r for r in l0_rows}

    sav_k5 = []
    for r in k5_rows:
        key = (r["STA"], r["cell"], r["site"], r["quadrat"], r["harvest_date"])
        u = l0_map[key]
        sav_k5.append(
            {
                "sav_key": r["harvest_key"],
                "cohort": "SAV_STA2_C3_K5",
                "STA": r["STA"],
                "cell": r["cell"],
                "site": r["site"],
                "quadrat": r["quadrat"],
                "date": r["harvest_date"],
                "lat": float(u["reference_latitude"]),
                "lon": float(u["reference_longitude"]),
                "water_depth_cm": "NOT_AVAILABLE",
                "dominant_species": "Ch" if r["chara_present"] == "YES" else "MIXED_SAV",
                "species_detail_or_rd": f"chara_present={r['chara_present']}",
                "chara_present": r["chara_present"],
                "community_completeness_supported": r["community_completeness_supported"],
                "organic_carbon_basis_supported": r["organic_carbon_basis_supported"],
            }
        )
    assert len(sav_k5) == 17, len(sav_k5)
    all_sav = sav15 + sav_k5
    assert len(all_sav) == 29

    if dry_run:
        out = []
        for rec in all_sav:
            is_c1 = rec["cohort"] == "SAV_STA2_C1_2015"
            w_start = "2015-10-01" if is_c1 else (datetime.date.fromisoformat(rec["date"]) - datetime.timedelta(days=365)).isoformat()
            out.append(
                {
                    "sav_key": rec["sav_key"],
                    "cohort": rec["cohort"],
                    "STA": rec["STA"],
                    "cell": rec["cell"],
                    "site": rec["site"],
                    "quadrat": rec["quadrat"],
                    "date": rec["date"],
                    "lat": numfmt(rec["lat"], 6),
                    "lon": numfmt(rec["lon"], 6),
                    "water_depth_cm": numfmt(rec["water_depth_cm"], 1) if is_c1 else "NOT_AVAILABLE",
                    "dominant_species": rec["dominant_species"],
                    "species_detail_or_rd": rec["species_detail_or_rd"],
                    "chara_present": rec["chara_present"],
                    "community_completeness_supported": rec["community_completeness_supported"],
                    "organic_carbon_basis_supported": rec["organic_carbon_basis_supported"],
                    "dem_1m_c10_mean": "3.200000",
                    "hls_window_start": w_start,
                    "hls_window_end": rec["date"],
                    "hls_n_clear": "1" if is_c1 else "15",
                    "hls_blue": "0.025000",
                    "hls_green": "0.055000",
                    "hls_red": "0.045000",
                    "hls_nir": "0.150000",
                    "hls_swir1": "0.075000",
                    "hls_green_blue": "2.200000",
                    "hls_red_green": "0.818182",
                    "hls_ndvi": "0.538462",
                    "hls_ndti": "-0.100000",
                    "hls_mndwi": "-0.153846",
                    "hls_ndci_s30": "NOT_APPLICABLE_NO_S30" if is_c1 else "0.100000",
                    "hls_ln_blue": numfmt(math.log(0.025), 6),
                    "hls_ln_green": numfmt(math.log(0.055), 6),
                    "hls_ln_red": numfmt(math.log(0.045), 6),
                    "s2_scene_id": "NOT_APPLICABLE" if is_c1 else "DRY_S2",
                    "s2_scene_date": "NOT_APPLICABLE" if is_c1 else rec["date"],
                    "s2_signed_lag_days": "NOT_APPLICABLE" if is_c1 else "0",
                    "s2_lag_regime": "NOT_APPLICABLE_HLS_COHORT" if is_c1 else "CAUSAL_PRE_OR_SAMEDAY_21D",
                    "s2_b2": "NOT_APPLICABLE" if is_c1 else "0.025000",
                    "s2_b3": "NOT_APPLICABLE" if is_c1 else "0.055000",
                    "s2_b4": "NOT_APPLICABLE" if is_c1 else "0.045000",
                    "s2_b5": "NOT_APPLICABLE" if is_c1 else "0.065000",
                    "s2_b8": "NOT_APPLICABLE" if is_c1 else "0.150000",
                    "s2_b8a": "NOT_APPLICABLE" if is_c1 else "0.160000",
                    "s2_b11": "NOT_APPLICABLE" if is_c1 else "0.075000",
                    "s2_ndci": "NOT_APPLICABLE" if is_c1 else "0.181818",
                    "s2_mndwi": "NOT_APPLICABLE" if is_c1 else "-0.153846",
                    "s2_ndti": "NOT_APPLICABLE" if is_c1 else "-0.100000",
                }
            )
        return out

    ee = gee_init()
    fc_all = ee.FeatureCollection(
        [
            ee.Feature(
                ee.Geometry.Point([rec["lon"], rec["lat"]]).buffer(10.0, 0.5),
                {"sav_key": rec["sav_key"]},
            )
            for rec in all_sav
        ]
    )
    dem1 = ee.ImageCollection("USGS/3DEP/1m").mosaic().select("elevation")
    dem_map = {
        f["properties"]["sav_key"]: float(f["properties"]["mean"])
        for f in ee_call_with_retry(
            lambda: dem1.reduceRegions(fc_all, ee.Reducer.mean(), 1).getInfo()["features"],
            "sav_dem1m",
        )
    }

    def _query_hls_sav(sub_recs, w_start, w_end):
        fc = ee.FeatureCollection(
            [
                ee.Feature(
                    ee.Geometry.Point([r["lon"], r["lat"]]).buffer(10.0, 0.5),
                    {"sav_key": r["sav_key"]},
                )
                for r in sub_recs
            ]
        )

        def _prep(img, src_bands):
            sel = img.select(src_bands, ["BLUE", "GREEN", "RED", "NIR", "SWIR1", "Fmask"])
            ok = sel.select("Fmask").bitwiseAnd(30).eq(0)
            return sel.select(["BLUE", "GREEN", "RED", "NIR", "SWIR1"]).updateMask(ok)

        l30 = (
            ee.ImageCollection("NASA/HLS/HLSL30/v002")
            .filterBounds(fc.geometry())
            .filterDate(w_start, w_end)
            .map(lambda i: _prep(i, ["B2", "B3", "B4", "B5", "B6", "Fmask"]))
        )
        s30 = (
            ee.ImageCollection("NASA/HLS/HLSS30/v002")
            .filterBounds(fc.geometry())
            .filterDate(w_start, w_end)
            .map(lambda i: _prep(i, ["B2", "B3", "B4", "B8A", "B11", "Fmask"]))
        )
        hls = l30.merge(s30)
        mean_im = hls.mean()
        cnt_im = hls.select("BLUE").count().rename("hls_n_clear")
        s30_re = (
            ee.ImageCollection("NASA/HLS/HLSS30/v002")
            .filterBounds(fc.geometry())
            .filterDate(w_start, w_end)
            .map(
                lambda i: i.select(["B4", "B5"])
                .updateMask(i.select("Fmask").bitwiseAnd(30).eq(0))
                .expression("(b('B5') - b('B4')) / max(b('B5') + b('B4'), 1e-6)")
                .rename("ndci_s30")
            )
            .mean()
        )
        comb = ee.Image.cat([mean_im, cnt_im, s30_re])
        feats = ee_call_with_retry(
            lambda: comb.reduceRegions(fc, ee.Reducer.mean(), 30).getInfo()["features"],
            label=f"sav_hls_{w_start}",
        )
        return {f["properties"]["sav_key"]: f["properties"] for f in feats}

    hls_map = {}
    hls_map.update(_query_hls_sav(sav15, "2015-10-01", "2015-11-20"))
    k5_by_date = collections.defaultdict(list)
    for rec in sav_k5:
        k5_by_date[rec["date"]].append(rec)
    for dt, sub in sorted(k5_by_date.items()):
        w_start = (datetime.date.fromisoformat(dt) - datetime.timedelta(days=365)).isoformat()
        w_end = (datetime.date.fromisoformat(dt) + datetime.timedelta(days=1)).isoformat()
        hls_map.update(_query_hls_sav(sub, w_start, w_end))

    # Causal S2 discovery + sampling for SAV_STA2_C3_K5
    fc_k5 = ee.FeatureCollection(
        [
            ee.Feature(
                ee.Geometry.Point([r["lon"], r["lat"]]).buffer(10.0, 0.5),
                {"sav_key": r["sav_key"], "date": r["date"]},
            )
            for r in sav_k5
        ]
    )

    def _s2_discover_sav(feat):
        buf = feat.geometry()
        d0 = ee.Date(feat.get("date"))
        col = (
            ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED")
            .filterBounds(buf)
            .filterDate(d0.advance(-30, "day"), d0.advance(15, "day"))
        )

        def _ev(img):
            scl = img.select("SCL")
            ok = scl.gte(4).And(scl.lte(7)).And(img.select("B2").gt(0)).unmask(0, False).rename("ok")
            st = (
                img.select(["B2", "B3", "B4", "B5", "B8", "B8A", "B11"])
                .divide(SCALE_S2)
                .addBands(ok)
                .reduceRegion(ee.Reducer.mean(), buf, 10)
            )
            return ee.Feature(
                None,
                {
                    "idx": img.get("system:index"),
                    "utc_date": img.date().format("YYYY-MM-dd"),
                    "ok": st.get("ok"),
                    "B2": st.get("B2"),
                    "B3": st.get("B3"),
                    "B4": st.get("B4"),
                    "B5": st.get("B5"),
                    "B8": st.get("B8"),
                    "B8A": st.get("B8A"),
                    "B11": st.get("B11"),
                },
            )

        return feat.set("cands", col.map(_ev).toList(100))

    s2_res = {
        f["properties"]["sav_key"]: f["properties"]["cands"]
        for f in ee_call_with_retry(lambda: fc_k5.map(_s2_discover_sav).getInfo()["features"], "sav_k5_s2")
    }

    out = []
    for rec in all_sav:
        sk = rec["sav_key"]
        is_c1 = rec["cohort"] == "SAV_STA2_C1_2015"
        hp = hls_map[sk]
        n_clr = int(round(float(hp.get("hls_n_clear") or 0)))
        assert n_clr >= 1, (sk, hp)
        b_b = float(hp["BLUE"])
        b_g = float(hp["GREEN"])
        b_r = float(hp["RED"])
        b_n = float(hp["NIR"])
        b_s = float(hp["SWIR1"])
        b_b_pos = max(b_b, 1e-4)
        b_g_pos = max(b_g, 1e-4)
        b_r_pos = max(b_r, 1e-4)

        w_start = "2015-10-01" if is_c1 else (datetime.date.fromisoformat(rec["date"]) - datetime.timedelta(days=365)).isoformat()

        s2_fields = {
            "s2_scene_id": "NOT_APPLICABLE",
            "s2_scene_date": "NOT_APPLICABLE",
            "s2_signed_lag_days": "NOT_APPLICABLE",
            "s2_lag_regime": "NOT_APPLICABLE_HLS_COHORT" if is_c1 else "NO_QUALIFYING_SCENE",
            "s2_b2": "NOT_APPLICABLE",
            "s2_b3": "NOT_APPLICABLE",
            "s2_b4": "NOT_APPLICABLE",
            "s2_b5": "NOT_APPLICABLE",
            "s2_b8": "NOT_APPLICABLE",
            "s2_b8a": "NOT_APPLICABLE",
            "s2_b11": "NOT_APPLICABLE",
            "s2_ndci": "NOT_APPLICABLE",
            "s2_mndwi": "NOT_APPLICABLE",
            "s2_ndti": "NOT_APPLICABLE",
        }
        if not is_c1:
            d_harv = datetime.date.fromisoformat(rec["date"])
            qual_21 = []
            qual_fb = []
            for c in s2_res[sk]:
                cp = c["properties"]
                okv = float(cp.get("ok") or 0.0)
                if okv < 0.90:
                    continue
                lag = (datetime.date.fromisoformat(cp["utc_date"]) - d_harv).days
                if -21 <= lag <= 0:
                    qual_21.append((abs(lag), -okv, str(cp["idx"]), lag, cp))
                elif -30 <= lag <= 14:
                    qual_fb.append((0 if lag <= 0 else 1, abs(lag), -okv, str(cp["idx"]), lag, cp))
            chosen = None
            lag_reg = "NO_QUALIFYING_SCENE"
            if qual_21:
                qual_21.sort()
                _, _, _, lag, chosen = qual_21[0]
                lag_reg = "CAUSAL_PRE_OR_SAMEDAY_21D"
            elif qual_fb:
                qual_fb.sort()
                _, _, _, _, lag, chosen = qual_fb[0]
                lag_reg = "POST_HARVEST_FALLBACK_14D"
            if chosen is not None:
                sb2, sb3, sb4, sb5, sb8, sb8a, sb11 = (
                    float(chosen["B2"]),
                    float(chosen["B3"]),
                    float(chosen["B4"]),
                    float(chosen["B5"]),
                    float(chosen["B8"]),
                    float(chosen["B8A"]),
                    float(chosen["B11"]),
                )
                s2_fields = {
                    "s2_scene_id": str(chosen["idx"]),
                    "s2_scene_date": str(chosen["utc_date"]),
                    "s2_signed_lag_days": str(lag),
                    "s2_lag_regime": lag_reg,
                    "s2_b2": numfmt(sb2, 6),
                    "s2_b3": numfmt(sb3, 6),
                    "s2_b4": numfmt(sb4, 6),
                    "s2_b5": numfmt(sb5, 6),
                    "s2_b8": numfmt(sb8, 6),
                    "s2_b8a": numfmt(sb8a, 6),
                    "s2_b11": numfmt(sb11, 6),
                    "s2_ndci": numfmt((sb5 - sb4) / max(abs(sb5 + sb4), 1e-6), 6),
                    "s2_mndwi": numfmt((sb3 - sb11) / max(abs(sb3 + sb11), 1e-6), 6),
                    "s2_ndti": numfmt((sb4 - sb3) / max(abs(sb4 + sb3), 1e-6), 6),
                }

        row_out = {
            "sav_key": sk,
            "cohort": rec["cohort"],
            "STA": rec["STA"],
            "cell": rec["cell"],
            "site": rec["site"],
            "quadrat": rec["quadrat"],
            "date": rec["date"],
            "lat": numfmt(rec["lat"], 6),
            "lon": numfmt(rec["lon"], 6),
            "water_depth_cm": numfmt(rec["water_depth_cm"], 1) if is_c1 else "NOT_AVAILABLE",
            "dominant_species": rec["dominant_species"],
            "species_detail_or_rd": rec["species_detail_or_rd"],
            "chara_present": rec["chara_present"],
            "community_completeness_supported": rec["community_completeness_supported"],
            "organic_carbon_basis_supported": rec["organic_carbon_basis_supported"],
            "dem_1m_c10_mean": numfmt(dem_map[sk], 6),
            "hls_window_start": w_start,
            "hls_window_end": rec["date"],
            "hls_n_clear": str(n_clr),
            "hls_blue": numfmt(b_b, 6),
            "hls_green": numfmt(b_g, 6),
            "hls_red": numfmt(b_r, 6),
            "hls_nir": numfmt(b_n, 6),
            "hls_swir1": numfmt(b_s, 6),
            "hls_green_blue": numfmt(b_g / b_b_pos, 6),
            "hls_red_green": numfmt(b_r / b_g_pos, 6),
            "hls_ndvi": numfmt((b_n - b_r) / max(abs(b_n + b_r), 1e-6), 6),
            "hls_ndti": numfmt((b_r - b_g) / max(abs(b_r + b_g), 1e-6), 6),
            "hls_mndwi": numfmt((b_g - b_s) / max(abs(b_g + b_s), 1e-6), 6),
            "hls_ndci_s30": numfmt(hp["ndci_s30"], 6) if hp.get("ndci_s30") is not None else "NOT_APPLICABLE_NO_S30",
            "hls_ln_blue": numfmt(math.log(b_b_pos), 6),
            "hls_ln_green": numfmt(math.log(b_g_pos), 6),
            "hls_ln_red": numfmt(math.log(b_r_pos), 6),
        }
        row_out.update(s2_fields)
        out.append(row_out)
    return out


# --------------------------------------------------------------------------- #
# Summary, Validation, Manifests & Protocol
# --------------------------------------------------------------------------- #
def build_summary_rows(sr_rows, pheno_rows, hydro_rows, gedi_rows, sav_rows, sr_device):
    rows = []

    def add(scope, metric, count_or_val, unit, detail=""):
        rows.append(
            {
                "scope": scope,
                "metric": metric,
                "value": str(count_or_val),
                "unit": unit,
                "detail": detail,
            }
        )

    c10_sr = [r for r in sr_rows if r["support_id"] == "C10"]
    for sid in ("C10", "C20"):
        sub = [r for r in sr_rows if r["support_id"] == sid]
        for mode in SR_TEMPORAL_MODES:
            add(f"SR_TEMPORAL_MODE_{sid}", mode, sum(1 for r in sub if r["sr_temporal_mode"] == mode), "units")
        for st in SR_SUPPORT_STATUSES:
            add(f"SR_SUPPORT_STATUS_{sid}", st, sum(1 for r in sub if r["support_status"] == st), "units")

    for col in ("sr10_area_r", "sr20_area_r", "sr10_area_mad", "sr20_area_mad", "sr10_ctr_mad", "sr20_ctr_mad"):
        vals = [float(r[col]) for r in c10_sr]
        add("SR_FIDELITY", f"{col}_min", numfmt(min(vals), 6), "unitless", "over 117 SR units")
        add("SR_FIDELITY", f"{col}_median", numfmt(float(np.median(vals)), 6), "unitless", "over 117 SR units")
        add("SR_FIDELITY", f"{col}_max", numfmt(max(vals), 6), "unitless", "over 117 SR units")

    for fl in STAGE_COVERAGE_FLAGS:
        add("STAGE_COVERAGE_ALL", fl, sum(1 for r in hydro_rows if r["stage_coverage_flag"] == fl), "units")

    for st in GEDI_STATUSES:
        add("GEDI_OVERLAP", st, sum(1 for r in gedi_rows if r["gedi_status"] == st), "units")

    for coh in SAV_COHORTS:
        add("SAV_COHORT", coh, sum(1 for r in sav_rows if r["cohort"] == coh), "rows")
    for lr in SAV_S2_LAG_REGIMES:
        add("SAV_S2_LAG_REGIME", lr, sum(1 for r in sav_rows if r["s2_lag_regime"] == lr), "rows")

    for col in ("hls_n_clear_365d", "hls_n_clear_90d", "s1_n_365d"):
        vals = [int(r[col]) for r in pheno_rows]
        add("PHENOLOGY_COUNTS", f"{col}_min", min(vals), "images")
        add("PHENOLOGY_COUNTS", f"{col}_median", int(round(float(np.median(vals)))), "images")
        add("PHENOLOGY_COUNTS", f"{col}_max", max(vals), "images")

    add("COMPUTE_BUDGET", "total_computepixels_calls", FETCH_CALLS, "calls", f"limit<={MAX_COMPUTE_PIXELS}")
    add("COMPUTE_BUDGET", "gee_discovery_rpcs", GEE_DISCOVERY_RPCS, "rpcs")
    add("COMPUTE_BUDGET", "sr_device", sr_device, "device")
    return rows


def build_input_manifest(dbhydro_dir=None):
    specs = [
        (os.path.join(ART, "phaseL3b2a_units.csv"), "178 deduplicated study units"),
        (os.path.join(ART, "phaseL3b2a_features_c10_c20.csv"), "S2 C10/C20 scene IDs & carried-forward metadata"),
        (CKPT_PATH, "Frozen MultiOutputTemporalSRLearnedUps primary checkpoint"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_G377_T Stage_Data_2015_2017.csv"), "STA34 Cell 2A G377 inflow stage CSV (2015-2017)"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_G378_H_Stage_Data_2015_2017.csv"), "STA34 Cell 2A G378 outflow stage CSV (2015-2017)"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2015 Wet Season/G377_T_G378-H_Historical_Data.xlsx"), "STA34 Cell 2A historical G377/G378 NGVD29 stage"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA1W Cell2A_Monitoring Data/Cattail Density/STA 1W_plant_density_analyses_2015.xlsx"), "STA-1W JUMP water depth columns only (quarantined)"),
        (os.path.join(DOCS_ROOT, "data biomass/data biomass/SAV Field Sheet baseline 11.15.xlsx"), "STA-2 C1 SAV baseline rows<20 cols<11 only (quarantined)"),
        (os.path.join(ART, "phaseK5_targetdefinitions_sav.csv"), "17 STA-2 C3 SAV keys (allowlisted columns only)"),
        (os.path.join(ART, "phaseL0_units.csv"), "Canonical geo-coordinates for 17 phaseK5 SAV keys"),
    ]
    if dbhydro_dir and os.path.isdir(dbhydro_dir):
        for fn in sorted(f for f in os.listdir(dbhydro_dir) if f.endswith(".csv")):
            specs.append((os.path.join(dbhydro_dir, fn), "External DBHYDRO stage CSV"))
    rows = []
    for p, role in sorted(specs):
        ok = os.path.isfile(p)
        rows.append(
            {
                "path": p,
                "sha256": sha256_of(p) if ok else "MISSING",
                "size_bytes": str(os.path.getsize(p) if ok else 0),
                "role": role,
                "availability": "PRESENT" if ok else "MISSING",
            }
        )
    return rows


def build_validation_rows(
    sr_rows,
    patches_payload,
    pheno_rows,
    hydro_rows,
    hydro_meta,
    gedi_rows,
    sav_rows,
    ckpt_sha,
    before_snap,
    pycache_before,
    sr_pyc_before,
    dry_run,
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
        "blinding",
        "outcome_quarantine_and_checkpoint_sha",
        f"outcome_reads=0, auth_json=0, dont_write_bytecode=True, authgee=False, ckpt={CKPT_EXPECTED_SHA256[:12]}",
        f"outcome_reads={OUTCOME_COLUMN_READS}, auth_json={AUTH_JSON_TOUCHED}, "
        f"dont_write_bytecode={sys.dont_write_bytecode}, "
        f"authgee={'AuthGEE' in sys.modules or 'AuthGEESTAs34' in sys.modules}, ckpt={ckpt_sha[:12]}",
        (
            OUTCOME_COLUMN_READS == 0
            and AUTH_JSON_TOUCHED == 0
            and sys.dont_write_bytecode is True
            and "AuthGEE" not in sys.modules
            and "AuthGEESTAs34" not in sys.modules
            and ckpt_sha == CKPT_EXPECTED_SHA256
        ),
    )

    if dry_run:
        v("budget", "dry_run_zero_computepixels", "0 calls", f"{FETCH_CALLS} calls", FETCH_CALLS == 0)
    else:
        v(
            "budget",
            "computepixels_within_400",
            f"0 < calls <= {MAX_COMPUTE_PIXELS}",
            f"{FETCH_CALLS} calls",
            0 < FETCH_CALLS <= MAX_COMPUTE_PIXELS,
        )

    bad_tokens = {"", "UNKNOWN", "None", "nan", "NaN", "inf", "-inf", "Inf"}
    sr_bad = sum(
        1 for r in sr_rows for val in r.values() if str(val) in bad_tokens
    )
    c10_sr = [r for r in sr_rows if r["support_id"] == "C10"]
    med_r20 = float(np.median([float(r["sr20_area_r"]) for r in c10_sr]))
    med_r10 = float(np.median([float(r["sr10_area_r"]) for r in c10_sr]))
    t_match = all(
        (r["sr_temporal_mode"] == "CAUSAL_3FRAME_T2" and r["t_target"] == "2")
        or (r["sr_temporal_mode"] in ("CAUSAL_2FRAME_T1", "SINGLE_FRAME_T1") and r["t_target"] == "1")
        for r in sr_rows
    )
    min_pix_ok = all(int(r["n_pix_sr3m"]) >= 1 and int(r["n_pix_sr6m"]) >= 1 for r in sr_rows)
    # Also verify exact recomputation from saved crop array for first & last C10 unit
    recomp_err = 0.0
    for idx_u in (0, len(c10_sr) - 1):
        r0 = c10_sr[idx_u]
        m3 = _disk_mask(
            float(patches_payload["lon_min"][idx_u]),
            float(patches_payload["lat_min"][idx_u]),
            float(patches_payload["lon_max"][idx_u]),
            float(patches_payload["lat_max"][idx_u]),
            float(patches_payload["E0_utm"][idx_u]),
            float(patches_payload["N0_utm"][idx_u]),
            int(patches_payload["r0_10"]),
            int(patches_payload["c0_10"]),
            CROP10_SIZE,
            CROP10_SIZE,
            N10_SR,
            N10_SR,
            10.0,
        )
        b2_mean = float(np.mean(patches_payload["sr10_crop"][idx_u][m3][:, 0]))
        recomp_err = max(recomp_err, abs(b2_mean - float(r0["sr_b2_mean"])))

    v(
        "sr_quality",
        "sr_117_units_234_rows_clean_and_causal_t_target",
        "234 rows, sr_bad=0, min_pix>=1, t_match=True, recomp_err<=1e-5",
        f"rows={len(sr_rows)}, sr_bad={sr_bad}, min_pix_ok={min_pix_ok}, t_match={t_match}, recomp_err={recomp_err:.2e}",
        len(sr_rows) == 234 and sr_bad == 0 and min_pix_ok and t_match and recomp_err <= 1e-5,
    )
    v(
        "sr_quality",
        "sr_area_pooled_correlation_ge_085",
        "med_sr20_r >= 0.85, med_sr10_r >= 0.85",
        f"med_sr20_r={med_r20:.4f}, med_sr10_r={med_r10:.4f}",
        med_r20 >= 0.85 and med_r10 >= 0.85,
    )

    pheno_bad = sum(
        1 for r in pheno_rows for val in r.values() if str(val) in bad_tokens
    )
    pheno_causal = all(
        r["hls_max_img_date"] <= r["date"]
        and r["s1_max_img_date"] <= r["date"]
        and int(r["hls_n_clear_365d"]) >= 1
        and int(r["s1_n_365d"]) >= 1
        for r in pheno_rows
    )
    v(
        "phenology_hydro",
        "phenology_178_units_causal_and_finite",
        "178 rows, bad=0, hls>=1, s1>=1, max_date<=harvest_date",
        f"rows={len(pheno_rows)}, bad={pheno_bad}, causal_and_covered={pheno_causal}",
        len(pheno_rows) == 178 and pheno_bad == 0 and pheno_causal,
    )

    hydro_bad = sum(
        1 for r in hydro_rows for val in r.values() if str(val) in bad_tokens
    )
    v(
        "phenology_hydro",
        "hydro_178_rows_42_sites_3dep_and_g377_overlap",
        "178 rows, 42 sites, overlap<=0.02ft, bad=0",
        f"rows={len(hydro_rows)}, sites={hydro_meta['n_sites_3dep']}, overlap_max={hydro_meta['overlap_max_diff_ft']:.4f}, bad={hydro_bad}",
        len(hydro_rows) == 178 and hydro_meta["n_sites_3dep"] == 42 and hydro_meta["overlap_max_diff_ft"] <= 0.02 and hydro_bad == 0,
    )

    sav_bad = sum(1 for r in sav_rows for val in r.values() if str(val) in bad_tokens)
    gedi_hits = sum(1 for r in gedi_rows if r["gedi_status"] == "HIT_WITHIN_50M")
    v(
        "phenology_hydro",
        "sav_29_rows_and_gedi_6_rows",
        "sav=29 (12+17, bad=0), gedi=6 (hits=2)",
        f"sav={len(sav_rows)} (bad={sav_bad}), gedi={len(gedi_rows)} (hits={gedi_hits})",
        len(sav_rows) == 29 and sav_bad == 0 and len(gedi_rows) == 6 and gedi_hits == 2,
    )

    cur_snap = snapshot_art()
    pre_frozen = {p: val for p, val in before_snap.items() if not os.path.basename(p).startswith(PFX)}
    n_pre_unch = sum(1 for p, val in pre_frozen.items() if cur_snap.get(p) == val)
    pres = preservation_rows(before_snap, cur_snap)
    n_mod = sum(1 for r in pres if r["status"] == "MODIFIED")
    n_del = sum(1 for r in pres if r["status"] == "DELETED")
    bad_add = [r["path"] for r in pres if r["status"] == "ADDED" and not os.path.basename(r["path"]).startswith(PFX)]
    pycache_now = len([f for f in os.listdir(os.path.join(ART, "__pycache__")) if os.path.isfile(os.path.join(ART, "__pycache__", f))])
    sr_pyc_now = snapshot_sr_scripts_pyc()

    if dry_run:
        ok_pres = (
            cur_snap == before_snap
            and n_pre_unch == len(pre_frozen) == 1111
            and pycache_now == pycache_before == 12
            and sr_pyc_now == sr_pyc_before
        )
        v(
            "preservation",
            "dry_run_zero_files_written_and_1111_unchanged",
            "1111/1111 unchanged, added=0, pycache=12, sr_pyc_unchanged=True",
            f"{n_pre_unch}/{len(pre_frozen)} unchanged, added={len(cur_snap)-len(before_snap)}, pycache={pycache_now}, sr_pyc_same={sr_pyc_now==sr_pyc_before}",
            ok_pres,
        )
    else:
        ok_pres = (
            n_pre_unch == len(pre_frozen) == 1111
            and n_mod == 0
            and n_del == 0
            and len(bad_add) == 0
            and pycache_now == pycache_before == 12
            and sr_pyc_now == sr_pyc_before
        )
        v(
            "preservation",
            "preexisting_1111_files_unchanged_and_zero_pyc",
            "1111/1111 unchanged, mod=0, del=0, bad_add=0, pycache=12, sr_pyc_same=True",
            f"{n_pre_unch}/{len(pre_frozen)} unchanged, mod={n_mod}, del={n_del}, bad_add={len(bad_add)}, pycache={pycache_now}, sr_pyc_same={sr_pyc_now==sr_pyc_before}",
            ok_pres,
        )
    return rows


def build_protocol_md(utc_start, producer_sha, ckpt_sha, sr_device, sr_rows, pheno_rows, hydro_rows, sav_rows, gedi_rows, hydro_meta):
    return "\n".join(
        [
            "# Phase L3b-3a Protocol: Blinded Multi-Source Feature Extraction & Strictly Causal GPU SR",
            "",
            f"- **Prefix:** `{PFX}`",
            f"- **Provenance Tier:** `{PROVENANCE_TIER}`",
            f"- **UTC Started:** `{utc_start}`",
            f"- **Producer:** `{PFX}producer.py` (SHA-256 `{producer_sha}`)",
            f"- **Python:** `{sys.executable}` (`dont_write_bytecode={sys.dont_write_bytecode}`)",
            f"- **Packages:** `numpy={np.__version__}`, `torch={torch.__version__}`, `pyproj={pyproj.__version__}`, `shapely={shapely.__version__}`",
            f"- **Frozen SR Checkpoint:** `{CKPT_PATH}` (SHA-256 `{ckpt_sha}`, device `{sr_device}`)",
            f"- **Quarantine:** `OUTCOME_COLUMN_READS={OUTCOME_COLUMN_READS}`, `auth_json_touched={AUTH_JSON_TOUCHED}`, `authgee_imported=False`",
            f"- **Module 1 (Causal GPU SR):** `{len(sr_rows)//2}` S2 units (`{len(sr_rows)}` `C10`/`C20` rows), `[d_0-90d, d_0)` clear frames (`c20>=0.90, tile>=0.75`), median-filled (no `.unmask(0)`), `computePixels={FETCH_CALLS}/{MAX_COMPUTE_PIXELS}`",
            f"- **Module 2 (Causal 365-d Phenology):** `{len(pheno_rows)}` units across `48` dates (`HLS L30+S30` `Fmask&30==0` + `S1_GRD_FLOAT` `IW VV/VH`), `img_date <= harvest_date`",
            f"- **Module 3 (Topo/Stage/GEDI/SAV):** `{len(hydro_rows)}` hydro rows (`42/42` sites `3DEP 1m/10m`; `G377/G378` overlap max diff `{hydro_meta['overlap_max_diff_ft']:.4f} ft`; `STA1W JUMP AWD`; `dbhydro_external_files_loaded={hydro_meta['dbhydro_external_files_loaded']}`), `{len(gedi_rows)}` `GEDI` rows, `{len(sav_rows)}` `SAV` rows (`12 C1_2015` + `17 C3_K5`)",
            "",
        ]
    )


def main():
    parser = argparse.ArgumentParser(description="Phase L3b-3a blinded multi-source extraction & causal SR.")
    parser.add_argument("--dry-run", action="store_true", help="Run structural & quarantine dry-run with zero disk writes or GEE calls.")
    parser.add_argument("--dbhydro-dir", type=str, default=None, help="Optional directory containing external DBHYDRO stage CSVs.")
    args = parser.parse_args()
    dry_run = args.dry_run

    t0 = time.time()
    utc_start = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    before_snap = snapshot_art()
    pycache_dir = os.path.join(ART, "__pycache__")
    pycache_before = len([f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))])
    sr_pyc_before = snapshot_sr_scripts_pyc()
    producer_path = os.path.abspath(__file__)
    producer_sha = before_snap[os.path.relpath(producer_path, ART)][0]

    if not dry_run:
        for fn in OUTPUT_FILES:
            if fn == "producer.py":
                continue
            fp = os.path.join(ART, PFX + fn)
            if os.path.exists(fp):
                raise FileExistsError(f"Refusing to overwrite existing {fp}")
        open_progress_log(os.path.join(ART, PFX + "progress.log"))

    try:
        log(f"Phase L3b-3a starting (dry_run={dry_run}, pre_snap={len(before_snap)}, pycache={pycache_before}, sr_pyc={len(sr_pyc_before)})")
        u_rows, s2_c10, c20_by_uid = load_sr_units()
        assert len(u_rows) == 178, len(u_rows)
        log(f"Loaded {len(u_rows)} roster units and {len(s2_c10)} valid S2 units (C10+C20)")

        # Module 1: Causal SR
        stacks = discover_sr_causal_stacks(s2_c10, dry_run=dry_run)
        lr_cache = fetch_sr_lr_tiles(s2_c10, stacks, dry_run=dry_run)
        sr_rows, patches_payload, ckpt_sha, sr_device = run_sr_inference_and_features(
            s2_c10, c20_by_uid, stacks, lr_cache, dry_run=dry_run
        )
        log(f"Module 1 complete: {len(sr_rows)} SR rows, computePixels={FETCH_CALLS}, device={sr_device}")

        # Module 2: Causal 365-d HLS + S1 Phenology
        pheno_rows = extract_phenology_365d(u_rows, dry_run=dry_run)
        log(f"Module 2 complete: {len(pheno_rows)} 365d phenology rows")

        # Module 3: 3DEP + Local Stage/AWD + GEDI + SAV
        hydro_rows, hydro_meta = extract_hydrology_topo(u_rows, dbhydro_dir=args.dbhydro_dir, dry_run=dry_run)
        gedi_rows = extract_gedi_overlap(u_rows, dry_run=dry_run)
        sav_rows = extract_sav_features(dry_run=dry_run)
        log(
            f"Module 3 complete: hydro={len(hydro_rows)} (overlap_diff={hydro_meta['overlap_max_diff_ft']:.4f}ft, "
            f"dbhydro={hydro_meta['dbhydro_external_files_loaded']}), gedi={len(gedi_rows)}, sav={len(sav_rows)}"
        )

        sum_rows = build_summary_rows(sr_rows, pheno_rows, hydro_rows, gedi_rows, sav_rows, sr_device)
        inp_rows = build_input_manifest(dbhydro_dir=args.dbhydro_dir)

        if not dry_run:
            npz_path = os.path.join(ART, PFX + "patches_sr.npz")
            fd_npz = os.open(npz_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
            with os.fdopen(fd_npz, "wb") as fnpz:
                np.savez_compressed(fnpz, **patches_payload)
            write_csv("sr_features_c10_c20.csv", list(sr_rows[0].keys()), sr_rows)
            write_csv("phenology_365d.csv", list(pheno_rows[0].keys()), pheno_rows)
            write_csv("hydrology_topo.csv", list(hydro_rows[0].keys()), hydro_rows)
            write_csv("gedi_overlap.csv", list(gedi_rows[0].keys()), gedi_rows)
            write_csv("sav_features.csv", list(sav_rows[0].keys()), sav_rows)
            write_csv("summary.csv", list(sum_rows[0].keys()), sum_rows)
            write_csv("input_manifest.csv", list(inp_rows[0].keys()), inp_rows)
            proto_path = os.path.join(ART, PFX + "protocol.md")
            fd_pr = os.open(proto_path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
            with os.fdopen(fd_pr, "w", encoding="utf-8") as fh:
                fh.write(
                    build_protocol_md(
                        utc_start, producer_sha, ckpt_sha, sr_device, sr_rows, pheno_rows, hydro_rows, sav_rows, gedi_rows, hydro_meta
                    )
                )
            log("Wrote patches_sr.npz, 7 feature/summary/input CSVs, and protocol.md")
    finally:
        if not dry_run:
            close_progress_log()

    val_rows = build_validation_rows(
        sr_rows,
        patches_payload,
        pheno_rows,
        hydro_rows,
        hydro_meta,
        gedi_rows,
        sav_rows,
        ckpt_sha,
        before_snap,
        pycache_before,
        sr_pyc_before,
        dry_run,
    )
    n_pass = sum(1 for r in val_rows if r["result"] == "PASS")
    n_fail = len(val_rows) - n_pass
    elapsed = time.time() - t0
    utc_end = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

    if dry_run:
        sys.stdout.write(
            f"DRY_RUN PASS={n_pass} FAIL={n_fail} total={len(val_rows)} | "
            f"sr_rows={len(sr_rows)} pheno={len(pheno_rows)} hydro={len(hydro_rows)} sav={len(sav_rows)} gedi={len(gedi_rows)} | "
            f"outcome_reads={OUTCOME_COLUMN_READS} elapsed={elapsed:.2f}s peak_rss={peak_rss_mb():.1f}MB\n"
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
        ("producer_script", producer_path),
        ("producer_sha256", producer_sha),
        ("checkpoint_path", CKPT_PATH),
        ("checkpoint_sha256", ckpt_sha),
        ("sr_device", sr_device),
        ("sr_units", str(len(sr_rows) // 2)),
        ("sr_c10_c20_rows", str(len(sr_rows))),
        ("phenology_rows", str(len(pheno_rows))),
        ("hydrology_rows", str(len(hydro_rows))),
        ("sav_rows", str(len(sav_rows))),
        ("gedi_rows", str(len(gedi_rows))),
        ("total_computepixels_calls", str(FETCH_CALLS)),
        ("gee_discovery_rpcs", str(GEE_DISCOVERY_RPCS)),
        ("dbhydro_external_files_loaded", str(hydro_meta["dbhydro_external_files_loaded"])),
        ("outcome_column_reads", str(OUTCOME_COLUMN_READS)),
        ("auth_json_files_touched", str(AUTH_JSON_TOUCHED)),
        ("authgee_imported", str("AuthGEE" in sys.modules or "AuthGEESTAs34" in sys.modules)),
        ("preexisting_frozen_files", str(len(pre_frozen))),
        ("preexisting_unchanged", str(n_pre_unch)),
        ("pycache_count", str(pycache_before)),
        ("validation_pass", str(n_pass)),
        ("validation_fail", str(n_fail)),
        ("csv_column_access_log", jdump(COLUMN_ACCESS_LOG)),
        ("xlsx_column_access_log", jdump(XLSX_ACCESS_LOG)),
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
        if f.startswith(PFX) and f != PFX + "output_manifest.csv" and os.path.isfile(os.path.join(ART, f))
    )
    assert len(non_manifest) == 14, (len(non_manifest), non_manifest)
    out_man = [
        {
            "path": os.path.join(ART, fn),
            "sha256": sha256_of(os.path.join(ART, fn)),
            "size_bytes": str(os.path.getsize(os.path.join(ART, fn))),
            "role": PFX + "progress_log" if fn.endswith("progress.log") else PFX + "output",
            "availability": "PRESENT",
        }
        for fn in non_manifest
    ]
    write_csv("output_manifest.csv", ["path", "sha256", "size_bytes", "role", "availability"], out_man)

    final_snap = snapshot_art()
    assert all(final_snap[p] == before_snap[p] for p in before_snap)
    added = sorted(set(final_snap) - set(before_snap))
    assert len(added) == 14 and all(os.path.basename(p).startswith(PFX) for p in added), added
    pycache_after = len([f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))])
    assert pycache_after == pycache_before == 12, pycache_after

    sys.stdout.write(
        f"PHASE L3B-3A COMPLETE: PASS={n_pass} FAIL={n_fail} | "
        f"sr={len(sr_rows)} pheno={len(pheno_rows)} hydro={len(hydro_rows)} sav={len(sav_rows)} gedi={len(gedi_rows)} | "
        f"calls={FETCH_CALLS} device={sr_device} pre={n_pre_unch}/{len(pre_frozen)} pycache={pycache_after} elapsed={elapsed:.2f}s\n"
    )
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
