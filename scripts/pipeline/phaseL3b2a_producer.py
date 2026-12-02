#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase L3b-2a producer -- bounded GEE multi-sensor extraction & cohort harmonization.

Strict outcome quarantine (outcome_column_reads = 0): reads ONLY plot/site
identifiers, dates, and coordinates from CSV, pure-Python stdlib XML `.xlsx`,
and Garmin MapSource `.gdb` inputs. Zero access to biomass, carbon, LAI, stem
density, or water depth columns; zero Auth/*.json access; zero AuthGEE or torch
imports; sys.dont_write_bytecode = True before any import.
"""
import sys

sys.dont_write_bytecode = True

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
import struct
import threading
import time
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import pyproj
import shapely
import shapely.geometry as sg

ART = "/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
DOCS_ROOT = "/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation"
PFX = "phaseL3b2a_"
PROVENANCE_TIER = "POST_L3_REFORMULATED_PROSPECTIVE"

if ART not in sys.path:
    sys.path.insert(0, ART)
import phaseL1_r3_producer as L1  # noqa: E402

DRY_RUN = "--dry-run" in sys.argv
MAX_GEE_CALLS = 800
INDEX_DENOM_TOL = 1e-6
R_C10 = 10.0
R_C20 = 20.0
SUPPORTS = [("C10", R_C10), ("C20", R_C20)]
SENSORS = ["S2_VSWIR_10B", "S1_SAR_IW", "PS_3m"]

BANNED_OUTCOME_COLUMNS = frozenset(
    set(L1.BANNED_OUTCOME_COLUMNS)
    | {
        "dry_g_m2",
        "carbon_gc_m2",
        "carbon_g_m2",
        "drywt_g_quadrat",
        "dry_mass_g_quadrat",
        "tc_pct",
        "leaf area index",
        "lai",
        "awd, cm",
        "awd, ft",
        "total cattail m2",
        "adults m2",
        "juv m2",
        "dead m2",
        "a/j ratio",
        "quadrat_area_m2",
        "area_m2",
    }
)

COHORT_FAMILIES = [
    "PFLUX_TYPHA_SD",
    "MK_BIOMASS",
    "MK_OPTICAL_BRIDGE",
    "CT_STA1W_EXT",
]
COORD_TIERS = [
    "SITE_DATE_CENTROID_PRIMARY",
    "SITE_DATE_CENTROID_FALLBACK",
    "STATION_REFERENCE",
    "PLOT_GARMIN_GDB",
]
LAG_REGIMES = [
    "CAUSAL_PRE_OR_SAMEDAY",
    "POST_HARVEST_SYMMETRIC",
    "NO_QUALIFYING_SCENE",
]
COVERAGE_TIERS = [
    "PRIMARY_100PCT",
    "FALLBACK_90PCT",
    "BELOW_90PCT",
    "NO_QUALIFYING_SCENE",
]
SUPPORT_STATUSES = [
    "PASS_PRIMARY_100PCT",
    "PASS_FALLBACK_90PCT",
    "WITHHELD_LT_90PCT",
    "NO_QUALIFYING_SCENE",
]
INDEX_STATUSES = [
    "COMPUTED",
    "UNRESOLVED_DENOM",
    "WITHHELD_INCOMPLETE_SUPPORT",
    "NOT_APPLICABLE_NO_SCENE",
]

OUTPUT_FILES = [
    "units.csv",
    "scene_manifest.csv",
    "features_c10_c20.csv",
    "patches_s2_vswir.npz",
    "patches_s1_float.npz",
    "patches_ps.npz",
    "summary.csv",
    "validation.csv",
    "input_manifest.csv",
    "preservation_manifest.csv",
    "run_metadata.csv",
    "protocol.md",
    "progress.log",
    "output_manifest.csv",
]

COLUMN_ACCESS_LOG = {}
XLSX_ACCESS_LOG = {}
OUTCOME_COLUMN_READS = 0
_LOCK = threading.Lock()
_LOG_SAVED_FDS = None
_EE = None
PATCHES = {}
FETCH_CALLS = 0
S1_PROJ_CACHE = {}
PS_PROJ_CACHE = {}
DISCOVERY_RPC_CALLS = 0


def log(msg):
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
        raise FileExistsError(f"refusing to overwrite {path}")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="raise")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "UNKNOWN") for k in fields})
    return path


def _assert_not_banned(col_names, source_label):
    global OUTCOME_COLUMN_READS
    for c in col_names:
        low = str(c).strip().lower()
        if low in BANNED_OUTCOME_COLUMNS:
            OUTCOME_COLUMN_READS += 1
            raise AssertionError(
                f"Outcome quarantine violation: requested banned column {c!r} from {source_label}"
            )


def rd_cols_abs(path, cols):
    """Read ONLY allow-listed columns from a CSV (zero outcome columns touched)."""
    _assert_not_banned(cols, path)
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.reader(fh)
        hdr = next(rd)
        idx = {}
        for c in cols:
            if c not in hdr:
                raise KeyError(f"Column {c!r} missing from {path}")
            idx[c] = hdr.index(c)
        COLUMN_ACCESS_LOG[path] = sorted(cols)
        out = []
        for row in rd:
            out.append({c: row[i] for c, i in idx.items()})
    return out


# --------------------------------------------------------------------------- #
# Pure-Python stdlib XML .xlsx reader (zero openpyxl; allow-list columns only)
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


def read_xlsx_plot_date(path, sheet_name):
    """Read ONLY Plot & Date columns from an xlsx sheet via stdlib zipfile+ET."""
    _assert_not_banned(["Plot", "Date"], f"{path}::{sheet_name}")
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
        plot_col = None
        date_col = None
        for k, r_el in enumerate(all_rows):
            row_map = {}
            for idx_seq, c_el in enumerate(r_el.findall("s:c", ns)):
                ref = c_el.attrib.get("r", "")
                idx = _xlsx_col_to_idx(ref) if ref else idx_seq
                row_map[idx] = _cell_val(c_el)
            lows = {str(v).strip().lower(): idx for idx, v in row_map.items()}
            if "plot" in lows and "date" in lows:
                hdr_pos = k
                plot_col = lows["plot"]
                date_col = lows["date"]
                break
        if hdr_pos is None:
            raise ValueError(f"Header row with Plot & Date not found in {path}::{sheet_name}")

        XLSX_ACCESS_LOG[f"{path}::{sheet_name}"] = ["Date", "Plot"]
        out = []
        for r_el in all_rows[hdr_pos + 1 :]:
            p_val = ""
            d_val = ""
            # Only decode cells belonging to plot_col or date_col; outcome columns are never read.
            for idx_seq, c_el in enumerate(r_el.findall("s:c", ns)):
                ref = c_el.attrib.get("r", "")
                idx = _xlsx_col_to_idx(ref) if ref else idx_seq
                if idx == plot_col:
                    p_val = str(_cell_val(c_el)).strip()
                elif idx == date_col:
                    d_val = str(_cell_val(c_el)).strip()
            if p_val.lower() == "plot" and d_val.lower() == "date":
                continue
            if p_val or d_val:
                out.append((p_val, _parse_excel_date(d_val)))
        return out


def parse_garmin_gdb_ct(gdb_path):
    """Extract WCt1..WCt18 semicircle coordinates from Garmin MapSource .gdb."""
    with open(gdb_path, "rb") as fh:
        blob = fh.read()
    scale = 180.0 / (2 ** 31)
    coords = {}
    all_names = []
    for m in re.finditer(rb"(WCt\d+)\x00", blob):
        wname = m.group(1).decode("ascii")
        all_names.append(wname)
        pos = m.end()
        for off in range(0, 48 - 7):
            lat_i, lon_i = struct.unpack_from("<ii", blob, pos + off)
            lat = lat_i * scale
            lon = lon_i * scale
            if 26.2 <= lat <= 26.8 and -80.9 <= lon <= -80.2:
                ct_name = "CT" + wname[3:]
                coords[ct_name] = (lat, lon)
                break
    return coords, sorted(all_names)


# --------------------------------------------------------------------------- #
# Roster construction (178 unique units)
# --------------------------------------------------------------------------- #
def build_roster():
    p_gt = os.path.join(ART, "phaseA_master_groundtruth.csv")
    p_ce = os.path.join(ART, "phaseA_master_coordinate_evidence.csv")
    p_cand = os.path.join(ART, "phaseD_additional_biomass_target_candidates.csv")
    p_wq = os.path.join(
        DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/STA34 WQ & Well Coordinates.csv"
    )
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
    p_gdb = os.path.join(
        DOCS_ROOT,
        "Data/Data/STA34 Cell2A_2015_2018/2015 Wet Season/1st Monitoring/GPS Data File/2015-06.gdb",
    )
    p_ct_lai = os.path.join(
        DOCS_ROOT,
        "Data/Data/STA1W Cell2A_Monitoring Data/Cattail Density/STA 1W_LeafGroth_LAI_photo_2015.xlsx",
    )

    # 1. PFLUX_TYPHA_SD (27 site-dates across 9 sites)
    gt_rows = rd_cols_abs(
        p_gt, ["date", "STA", "CELL", "SITE", "subsite_derived", "SPECIES"]
    )
    ty_subs = sorted(
        {
            (r["date"], r["STA"], r["CELL"], r["SITE"], r["subsite_derived"])
            for r in gt_rows
            if "typha" in r["SPECIES"].lower()
        }
    )
    ce_rows = rd_cols_abs(
        p_ce,
        [
            "date",
            "STA",
            "CELL",
            "SITE",
            "subsite_derived",
            "primary_lat",
            "primary_lon",
            "fallback_lat",
            "fallback_lon",
            "flag_a3_2015_invalid",
        ],
    )
    ce_map = {
        (r["date"], r["STA"], r["CELL"], r["SITE"], r["subsite_derived"]): r
        for r in ce_rows
    }
    pf_groups = collections.defaultdict(list)
    for k in ty_subs:
        r = ce_map[k]
        has_p = (
            r["primary_lat"] not in ("", "NA", "UNKNOWN")
            and r["primary_lon"] not in ("", "NA", "UNKNOWN")
            and r["flag_a3_2015_invalid"] != "True"
        )
        if has_p:
            pt = (float(r["primary_lat"]), float(r["primary_lon"]), "primary")
        elif r["fallback_lat"] not in ("", "NA", "UNKNOWN") and r["fallback_lon"] not in (
            "",
            "NA",
            "UNKNOWN",
        ):
            pt = (float(r["fallback_lat"]), float(r["fallback_lon"]), "fallback")
        else:
            pt = (None, None, "missing")
        pf_groups[(k[0], k[1], k[2], k[3])].append(pt)

    units = []
    for sd, pts in sorted(pf_groups.items()):
        date, sta, cell, site = sd
        valid_pts = [p for p in pts if p[0] is not None]
        assert valid_pts, f"No valid coords for PFLUX {sd}"
        lat = sum(p[0] for p in valid_pts) / len(valid_pts)
        lon = sum(p[1] for p in valid_pts) / len(valid_pts)
        E0, N0 = L1.FWD.transform(lon, lat)
        used_primary = any(p[2] == "primary" for p in valid_pts)
        coord_tier = (
            "SITE_DATE_CENTROID_PRIMARY"
            if used_primary
            else "SITE_DATE_CENTROID_FALLBACK"
        )
        units.append(
            {
                "unit_id": f"PF_{sta}_{cell}_{site}_{date}",
                "cohort_family": "PFLUX_TYPHA_SD",
                "site_id": f"{sta}_{cell}_{site}",
                "STA": sta,
                "CELL": cell,
                "site_or_plot": site,
                "date": date,
                "lat": lat,
                "lon": lon,
                "E0_utm": E0,
                "N0_utm": N0,
                "coord_tier": coord_tier,
                "n_subsites_valid": len(valid_pts),
                "n_subsites_total": len(pts),
                "has_pflux_biomass": True,
                "has_mk_biomass": False,
                "has_mk_lai": False,
                "has_mk_density6m2": False,
                "has_ct_biomass": False,
                "has_ct_lai": False,
            }
        )

    # 2. MK cohorts (115 unique (plot, date) units across MK1..MK15)
    wq_rows = rd_cols_abs(p_wq, ["Name", "Type", "Latitude", "Longitude"])
    mk_coords = {
        r["Name"].strip(): (float(r["Latitude"]), float(r["Longitude"]))
        for r in wq_rows
        if re.fullmatch(r"MK\d+", r["Name"].strip())
    }
    assert len(mk_coords) == 15, f"Expected 15 MK coords, got {len(mk_coords)}"

    cand_rows = rd_cols_abs(
        p_cand, ["dataset_id", "STA", "CELL", "site_plot", "mass_collection_date"]
    )
    mk_bio = {
        (r["site_plot"].strip(), r["mass_collection_date"].strip())
        for r in cand_rows
        if r["dataset_id"] in ("MK_SECOND", "MK_THIRD")
    }
    mk_lai_raw = [
        (p, d)
        for p, d in read_xlsx_plot_date(p_mk_lai, "Leaf Area Index")
        if re.fullmatch(r"MK\d+", p) and d
    ]
    mk_lai = set(mk_lai_raw)
    mk_d16_raw = [
        (p, d)
        for p, d in read_xlsx_plot_date(p_mk_d16, "Jump Data")
        if re.fullmatch(r"MK\d+", p) and d
    ]
    mk_d17_raw = [
        (p, d)
        for p, d in read_xlsx_plot_date(p_mk_d17, "JMP data")
        if re.fullmatch(r"MK\d+", p) and d
    ]
    mk_d16 = set(mk_d16_raw)
    mk_d17 = set(mk_d17_raw)
    mk_den = mk_d16 | mk_d17
    mk_all = sorted(mk_bio | mk_lai | mk_den)

    assert len(mk_bio) == 30, len(mk_bio)
    assert len(mk_lai) == 45, len(mk_lai)
    assert len(mk_d16) == 45, len(mk_d16)
    assert len(mk_d17) == 45, len(mk_d17)
    assert len(mk_den) == 90, len(mk_den)
    assert len(mk_all) == 115, len(mk_all)

    for plot, date in mk_all:
        lat, lon = mk_coords[plot]
        E0, N0 = L1.FWD.transform(lon, lat)
        has_b = (plot, date) in mk_bio
        units.append(
            {
                "unit_id": f"MK_{plot}_{date}",
                "cohort_family": "MK_BIOMASS" if has_b else "MK_OPTICAL_BRIDGE",
                "site_id": f"STA34_2A_{plot}",
                "STA": "STA34",
                "CELL": "2A",
                "site_or_plot": plot,
                "date": date,
                "lat": lat,
                "lon": lon,
                "E0_utm": E0,
                "N0_utm": N0,
                "coord_tier": "STATION_REFERENCE",
                "n_subsites_valid": 1,
                "n_subsites_total": 1,
                "has_pflux_biomass": False,
                "has_mk_biomass": has_b,
                "has_mk_lai": (plot, date) in mk_lai,
                "has_mk_density6m2": (plot, date) in mk_den,
                "has_ct_biomass": False,
                "has_ct_lai": False,
            }
        )

    # 3. CT_STA1W_EXT (CT1..CT18 -> 36 unique (plot, date) units)
    ct_coords, gdb_wpts = parse_garmin_gdb_ct(p_gdb)
    assert len(ct_coords) == 18, f"Expected 18 CT gdb coords, got {len(ct_coords)}"

    ct_bio_all = {
        (r["site_plot"].strip(), r["mass_collection_date"].strip())
        for r in cand_rows
        if r["dataset_id"] == "CT_FINAL"
    }
    ct_bio_excluded = sorted(p for p, _ in ct_bio_all if p not in ct_coords)
    ct_bio = {(p, d) for p, d in ct_bio_all if p in ct_coords}
    assert len(ct_bio) == 18, len(ct_bio)

    ct_lai_raw = [
        (p, d)
        for p, d in read_xlsx_plot_date(p_ct_lai, "Leaf Area Index")
        if p in ct_coords and d and d[:7] in ("2015-09", "2015-11")
    ]
    ct_lai_sept_overlap = {(p, d) for p, d in ct_lai_raw if d[:7] == "2015-09" and (p, d) in ct_bio}
    ct_lai_sept_offset = sorted((p, d) for p, d in ct_lai_raw if d[:7] == "2015-09" and (p, d) not in ct_bio)
    ct_lai_nov = {(p, d) for p, d in ct_lai_raw if d[:7] == "2015-11"}
    ct_lai = ct_lai_sept_overlap | ct_lai_nov
    assert len(ct_lai_sept_overlap) == 14, len(ct_lai_sept_overlap)
    assert len(ct_lai_nov) == 18, len(ct_lai_nov)

    ct_all = sorted(ct_bio | ct_lai)
    assert len(ct_all) == 36, len(ct_all)

    for plot, date in ct_all:
        lat, lon = ct_coords[plot]
        E0, N0 = L1.FWD.transform(lon, lat)
        units.append(
            {
                "unit_id": f"CT_{plot}_{date}",
                "cohort_family": "CT_STA1W_EXT",
                "site_id": f"STA1W_2A_{plot}",
                "STA": "STA1W",
                "CELL": "2A",
                "site_or_plot": plot,
                "date": date,
                "lat": lat,
                "lon": lon,
                "E0_utm": E0,
                "N0_utm": N0,
                "coord_tier": "PLOT_GARMIN_GDB",
                "n_subsites_valid": 1,
                "n_subsites_total": 1,
                "has_pflux_biomass": False,
                "has_mk_biomass": False,
                "has_mk_lai": False,
                "has_mk_density6m2": False,
                "has_ct_biomass": (plot, date) in ct_bio,
                "has_ct_lai": (plot, date) in ct_lai,
            }
        )

    units.sort(key=lambda u: u["unit_id"])
    assert len(units) == 178, f"Expected 178 unique units, got {len(units)}"
    assert len({u["unit_id"] for u in units}) == 178
    roster_meta = {
        "n_pflux": sum(1 for u in units if u["cohort_family"] == "PFLUX_TYPHA_SD"),
        "n_mk_biomass": sum(1 for u in units if u["has_mk_biomass"]),
        "n_mk_lai": sum(1 for u in units if u["has_mk_lai"]),
        "n_mk_density6m2": sum(1 for u in units if u["has_mk_density6m2"]),
        "n_mk_total": sum(1 for u in units if u["cohort_family"] in ("MK_BIOMASS", "MK_OPTICAL_BRIDGE")),
        "n_ct_biomass": sum(1 for u in units if u["has_ct_biomass"]),
        "n_ct_lai": sum(1 for u in units if u["has_ct_lai"]),
        "n_ct_total": sum(1 for u in units if u["cohort_family"] == "CT_STA1W_EXT"),
        "mk_d17_raw_rows": len(mk_d17_raw),
        "mk_d17_unique_rows": len(mk_d17),
        "ct_excluded_no_gps": ct_bio_excluded,
        "ct_sept_offset_lai_excluded": ct_lai_sept_offset,
        "gdb_waypoints": gdb_wpts,
    }
    return units, roster_meta


# --------------------------------------------------------------------------- #
# GEE discovery & bounded computePixels extraction
# --------------------------------------------------------------------------- #
def gee_init():
    global _EE
    if _EE is None:
        _EE = L1.gee_init()
    return _EE


def iso_days(scene_date_str, unit_date_str):
    da = datetime.date.fromisoformat(scene_date_str)
    db = datetime.date.fromisoformat(unit_date_str)
    return (da - db).days


def _discover_sensor_batch(sensor, batch):
    global DISCOVERY_RPC_CALLS
    ee = gee_init()
    feats = [
        ee.Feature(ee.Geometry.Point([u["lon"], u["lat"]]), {"uid": u["unit_id"], "date": u["date"]})
        for u in batch
    ]
    fc = ee.FeatureCollection(feats)

    def per_feat(feat):
        pt = feat.geometry()
        buf = pt.buffer(11.0, 0.5)
        d0 = ee.Date(feat.get("date"))
        if sensor == "S2_VSWIR_10B":
            col = (
                ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED")
                .filterBounds(buf)
                .filterDate(d0.advance(-16, "day"), d0.advance(17, "day"))
            )

            def map_img(img):
                scl = img.select("SCL")
                clear = scl.eq(4).Or(scl.eq(5)).Or(scl.eq(6))
                valid = (
                    img.select("B2").mask()
                    .And(img.select("B3").mask())
                    .And(img.select("B4").mask())
                    .And(img.select("B5").mask())
                    .And(img.select("B6").mask())
                    .And(img.select("B7").mask())
                    .And(img.select("B8").mask())
                    .And(img.select("B8A").mask())
                    .And(img.select("B11").mask())
                    .And(img.select("B12").mask())
                )
                ok = clear.And(valid).rename("ok")
                st = ok.reduceRegion(
                    ee.Reducer.min().combine(ee.Reducer.mean(), "", True), buf, 20
                )
                return ee.Feature(
                    None,
                    {
                        "idx": img.get("system:index"),
                        "utc_date": img.date().format("YYYY-MM-dd"),
                        "ok_min": st.get("ok_min"),
                        "ok_mean": st.get("ok_mean"),
                    },
                )

            return feat.set("cands", col.map(map_img).toList(100))

        if sensor == "S1_SAR_IW":
            col = (
                ee.ImageCollection("COPERNICUS/S1_GRD_FLOAT")
                .filterBounds(buf)
                .filterDate(d0.advance(-17, "day"), d0.advance(18, "day"))
                .filter(ee.Filter.eq("instrumentMode", "IW"))
                .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
                .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH"))
            )

            def map_img(img):
                ok = (
                    img.select("VV").mask()
                    .And(img.select("VH").mask())
                    .And(img.select("angle").mask())
                    .rename("ok")
                )
                st = ok.reduceRegion(
                    ee.Reducer.min().combine(ee.Reducer.mean(), "", True), buf, 10
                )
                return ee.Feature(
                    None,
                    {
                        "idx": img.get("system:index"),
                        "utc_date": img.date().format("YYYY-MM-dd"),
                        "orbit": img.get("orbitProperties_pass"),
                        "relOrbit": img.get("relativeOrbitNumber_start"),
                        "ok_min": st.get("ok_min"),
                        "ok_mean": st.get("ok_mean"),
                    },
                )

            return feat.set("cands", col.map(map_img).toList(100))

        col = (
            ee.ImageCollection("projects/stas16to19/assets/STAs20162019")
            .filterBounds(buf)
            .filterDate(d0.advance(-15, "day"), d0.advance(16, "day"))
        )

        def map_img(img):
            ok = (
                img.select("Q1").eq(1)
                .multiply(img.select("Q2").eq(0))
                .multiply(img.select("Q3").eq(0))
                .multiply(img.select("Q4").eq(0))
                .multiply(img.select("Q5").eq(0))
                .multiply(img.select("Q6").eq(0))
                .multiply(img.select("Q7").gte(80))
                .multiply(img.select("Q8").eq(0))
                .multiply(img.select("B1").gte(0))
                .multiply(img.select("B2").gte(0))
                .multiply(img.select("B3").gte(0))
                .multiply(img.select("B4").gt(0))
                .multiply(img.select("B1").lte(10000))
                .multiply(img.select("B2").lte(10000))
                .multiply(img.select("B3").lte(10000))
                .multiply(img.select("B4").lte(10000))
                .multiply(img.select("B1").mask())
                .multiply(img.select("B2").mask())
                .multiply(img.select("B3").mask())
                .multiply(img.select("B4").mask())
            ).eq(1).rename("ok")
            st = ok.reduceRegion(
                ee.Reducer.min().combine(ee.Reducer.mean(), "", True), buf, 3
            )
            return ee.Feature(
                None,
                {
                    "idx": img.get("system:index"),
                    "utc_date": img.date().format("YYYY-MM-dd"),
                    "ok_min": st.get("ok_min"),
                    "ok_mean": st.get("ok_mean"),
                },
            )

        return feat.set("cands", col.map(map_img).toList(100))

    res = fc.map(per_feat).getInfo()["features"]
    DISCOVERY_RPC_CALLS += 1
    return res


def _select_best_candidate(cands, unit_date, sensor):
    max_lag = {"S2_VSWIR_10B": 15, "S1_SAR_IW": 16, "PS_3m": 14}[sensor]
    qual = []
    in_window = 0
    for c in cands:
        p = c["properties"]
        lag = iso_days(p["utc_date"], unit_date)
        if abs(lag) > max_lag:
            continue
        in_window += 1
        om = p.get("ok_min")
        omen = p.get("ok_mean")
        if om is None or omen is None:
            continue
        if om == 1 or omen >= 0.90:
            causal_rank = 0 if lag <= 0 else 1
            tier_rank = 0 if om == 1 else 1
            if sensor == "S1_SAR_IW":
                orb = str(p.get("orbit", ""))
                ro = p.get("relOrbit")
                asc_rank = 0 if (orb == "ASCENDING" and ro == 48) else (1 if orb == "ASCENDING" else 2)
                key = (asc_rank, causal_rank, tier_rank, abs(lag), str(p["idx"]))
            else:
                key = (causal_rank, tier_rank, abs(lag), str(p["idx"]))
            qual.append(
                (
                    key,
                    {
                        "scene_id": (
                            "projects/stas16to19/assets/STAs20162019/" + str(p["idx"])
                            if sensor == "PS_3m"
                            else str(p["idx"])
                        ),
                        "scene_date": p["utc_date"],
                        "signed_lag_days": lag,
                        "lag_regime": (
                            "CAUSAL_PRE_OR_SAMEDAY" if lag <= 0 else "POST_HARVEST_SYMMETRIC"
                        ),
                        "ok_min": int(om),
                        "ok_mean": float(omen),
                        "selection_tier": "FULL_100PCT" if om == 1 else "PARTIAL_GE_90PCT",
                        "s1_orbit_pass": str(p.get("orbit", "NOT_APPLICABLE")),
                        "s1_rel_orbit": (
                            str(int(p["relOrbit"]))
                            if p.get("relOrbit") is not None
                            else "NOT_APPLICABLE"
                        ),
                    },
                )
            )
    if not qual:
        return None, in_window, 0
    qual.sort(key=lambda x: x[0])
    return qual[0][1], in_window, len(qual)


def discover_all_scenes(units):
    """Discover scenes in batches of 30 units per sensor (or mock in dry-run)."""
    selections = {}
    if DRY_RUN:
        for idx_u, u in enumerate(units):
            selections[(u["unit_id"], "S2_VSWIR_10B")] = {
                "scene_id": f"DRY_S2_{u['date'].replace('-', '')}T160509_T17RNK",
                "scene_date": u["date"],
                "signed_lag_days": 0,
                "lag_regime": "CAUSAL_PRE_OR_SAMEDAY",
                "ok_min": 1,
                "ok_mean": 1.0,
                "selection_tier": "FULL_100PCT",
                "s1_orbit_pass": "NOT_APPLICABLE",
                "s1_rel_orbit": "NOT_APPLICABLE",
                "cands_in_window": 1,
                "cands_qualifying": 1,
            }
            selections[(u["unit_id"], "S1_SAR_IW")] = {
                "scene_id": f"DRY_S1_{u['date'].replace('-', '')}",
                "scene_date": u["date"],
                "signed_lag_days": 0,
                "lag_regime": "CAUSAL_PRE_OR_SAMEDAY",
                "ok_min": 1,
                "ok_mean": 1.0,
                "selection_tier": "FULL_100PCT",
                "s1_orbit_pass": "ASCENDING",
                "s1_rel_orbit": "48",
                "cands_in_window": 1,
                "cands_qualifying": 1,
            }
            if not u["date"].startswith("2015"):
                selections[(u["unit_id"], "PS_3m")] = {
                    "scene_id": f"projects/stas16to19/assets/STAs20162019/DRY_PS_{u['date'].replace('-', '')}",
                    "scene_date": u["date"],
                    "signed_lag_days": 0,
                    "lag_regime": "CAUSAL_PRE_OR_SAMEDAY",
                    "ok_min": 1,
                    "ok_mean": 1.0,
                    "selection_tier": "FULL_100PCT",
                    "s1_orbit_pass": "NOT_APPLICABLE",
                    "s1_rel_orbit": "NOT_APPLICABLE",
                    "cands_in_window": 1,
                    "cands_qualifying": 1,
                }
            else:
                selections[(u["unit_id"], "PS_3m")] = {
                    "scene_id": "NOT_APPLICABLE",
                    "scene_date": "NOT_APPLICABLE",
                    "signed_lag_days": "NOT_APPLICABLE",
                    "lag_regime": "NO_QUALIFYING_SCENE",
                    "ok_min": 0,
                    "ok_mean": 0.0,
                    "selection_tier": "NO_QUALIFYING_SCENE",
                    "s1_orbit_pass": "NOT_APPLICABLE",
                    "s1_rel_orbit": "NOT_APPLICABLE",
                    "cands_in_window": 0,
                    "cands_qualifying": 0,
                }
        return selections

    umap = {u["unit_id"]: u for u in units}
    for sensor in SENSORS:
        raw_feats = []
        for i in range(0, len(units), 30):
            raw_feats.extend(_discover_sensor_batch(sensor, units[i : i + 30]))
        for f in raw_feats:
            uid = f["properties"]["uid"]
            u = umap[uid]
            sel, n_win, n_qual = _select_best_candidate(
                f["properties"]["cands"], u["date"], sensor
            )
            if sel is None:
                selections[(uid, sensor)] = {
                    "scene_id": "NOT_APPLICABLE",
                    "scene_date": "NOT_APPLICABLE",
                    "signed_lag_days": "NOT_APPLICABLE",
                    "lag_regime": "NO_QUALIFYING_SCENE",
                    "ok_min": 0,
                    "ok_mean": 0.0,
                    "selection_tier": "NO_QUALIFYING_SCENE",
                    "s1_orbit_pass": "NOT_APPLICABLE",
                    "s1_rel_orbit": "NOT_APPLICABLE",
                    "cands_in_window": n_win,
                    "cands_qualifying": n_qual,
                }
            else:
                sel["cands_in_window"] = n_win
                sel["cands_qualifying"] = n_qual
                selections[(uid, sensor)] = sel
        n_sel = sum(
            1
            for u in units
            if selections[(u["unit_id"], sensor)]["scene_id"] != "NOT_APPLICABLE"
        )
        log(f"discovered {sensor}: {n_sel}/{len(units)} units selected ({DISCOVERY_RPC_CALLS} batch RPCs total)")
    return selections


def cache_projections(units, selections):
    """Cache unique S1 VV and PS B1 native projections sequentially."""
    s1_scenes = sorted(
        {
            selections[(u["unit_id"], "S1_SAR_IW")]["scene_id"]
            for u in units
            if selections[(u["unit_id"], "S1_SAR_IW")]["scene_id"] != "NOT_APPLICABLE"
        }
    )
    ps_assets = sorted(
        {
            selections[(u["unit_id"], "PS_3m")]["scene_id"]
            for u in units
            if selections[(u["unit_id"], "PS_3m")]["scene_id"] != "NOT_APPLICABLE"
        }
    )
    if DRY_RUN:
        for sc in s1_scenes:
            S1_PROJ_CACHE[sc] = ("EPSG:32617", [10.0, 0.0, 382720.0, 0.0, -10.0, 2945710.0])
        for asset in ps_assets:
            PS_PROJ_CACHE[asset] = ("EPSG:32617", [3.0, 0.0, 541083.0, 0.0, -3.0, 2924040.0])
        return

    ee = gee_init()
    for sc in s1_scenes:
        proj = ee.Image("COPERNICUS/S1_GRD_FLOAT/" + sc).select("VV").projection().getInfo()
        crs = proj["crs"]
        tr = [float(x) for x in proj["transform"]]
        assert crs == "EPSG:32617", (sc, crs)
        assert tr[0] > 0 and tr[4] < 0 and tr[1] == 0.0 and tr[3] == 0.0, (sc, tr)
        S1_PROJ_CACHE[sc] = (crs, tr)

    for asset in ps_assets:
        proj = ee.Image(asset).select("B1").projection().getInfo()
        crs = proj["crs"]
        tr = [float(x) for x in proj["transform"]]
        assert crs == "EPSG:32617", (asset, crs)
        assert tr[0] > 0 and tr[4] < 0 and tr[1] == 0.0 and tr[3] == 0.0, (asset, tr)
        PS_PROJ_CACHE[asset] = (crs, tr)
    log(
        f"cached native projections: {len(S1_PROJ_CACHE)} S1 scenes, {len(PS_PROJ_CACHE)} PS assets"
    )


def _compute_pixels(img, bands, x0, y0, dx, dy, w, h, crs_code):
    global FETCH_CALLS
    ee = gee_init()
    sel = img.select(bands).toFloat().unmask(-9999.0, False)
    msk = (
        img.select(bands)
        .mask()
        .toFloat()
        .unmask(0.0, False)
        .rename(["mask_" + b for b in bands])
    )
    both = sel.addBands(msk)
    req = {
        "expression": both,
        "fileFormat": "NPY",
        "grid": {
            "dimensions": {"width": w, "height": h},
            "affineTransform": {
                "scaleX": dx,
                "shearX": 0,
                "translateX": x0,
                "scaleY": -abs(dy),
                "shearY": 0,
                "translateY": y0,
            },
            "crsCode": crs_code,
        },
    }
    last = None
    for attempt in range(4):
        try:
            arr = np.load(io.BytesIO(ee.data.computePixels(req)))
            with _LOCK:
                FETCH_CALLS += 1
            out = {}
            for b in bands:
                out[b] = np.asarray(arr[b], dtype=np.float64).reshape(h, w)
                out["mask_" + b] = np.asarray(arr["mask_" + b], dtype=np.float64).reshape(
                    h, w
                )
            return out
        except Exception as exc:
            last = exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"computePixels failed: {type(last).__name__}: {last}")


def _synth_dry_patch(sensor, bands, h, w):
    data = {}
    for b in bands:
        if b == "SCL":
            fill = 4.0
        elif b == "Q1":
            fill = 1.0
        elif b in ("Q2", "Q3", "Q4", "Q5", "Q6", "Q8"):
            fill = 0.0
        elif b == "Q7":
            fill = 95.0
        elif b == "VV":
            fill = 0.06
        elif b == "VH":
            fill = 0.012
        elif b == "angle":
            fill = 35.0
        elif b in ("B8", "B8A"):
            fill = 3200.0
        elif b in ("B5", "B6", "B7"):
            fill = 1500.0
        elif b in ("B11", "B12"):
            fill = 1200.0
        elif b == "B4" and sensor == "PS_3m":
            fill = 3100.0
        else:
            fill = 600.0
        data[b] = np.full((h, w), fill, dtype=np.float64)
        data["mask_" + b] = np.ones((h, w), dtype=np.float64)
    return data


def _fetch_window(task):
    pid = task["patch_id"]
    with _LOCK:
        if pid in PATCHES:
            return PATCHES[pid]
    if DRY_RUN:
        data = _synth_dry_patch(task["sensor"], task["bands"], task["h"], task["w"])
    else:
        img = gee_init().Image(task["asset_id"])
        data = _compute_pixels(
            img,
            task["bands"],
            task["origin_x"],
            task["origin_y"],
            task["dx"],
            task["dy"],
            task["w"],
            task["h"],
            task["crs"],
        )
    rec = dict(task, data=data)
    with _LOCK:
        PATCHES.setdefault(pid, rec)
    return rec


def plan_and_fetch_patches(units, selections):
    """Build exact deduplicated window tasks, assert <= MAX_GEE_CALLS, and fetch."""
    tasks = []
    seen_keys = {}
    unit_patch_map = {}

    S2_20M_BANDS = ["B5", "B6", "B7", "B8A", "B11", "B12", "SCL"]
    S2_10M_BANDS = ["B2", "B3", "B4", "B8"]
    S1_BANDS = ["VV", "VH", "angle"]
    PS_BANDS = ["B1", "B2", "B3", "B4", "Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7", "Q8"]

    for u in units:
        uid = u["unit_id"]
        E0, N0 = u["E0_utm"], u["N0_utm"]

        # 1. S2_VSWIR_10B: deduplicate by (c20, r20, scene_id)
        sel_s2 = selections[(uid, "S2_VSWIR_10B")]
        if sel_s2["scene_id"] != "NOT_APPLICABLE":
            sc = sel_s2["scene_id"]
            c20 = math.floor((E0 - L1.S2_X0) / 20.0)
            r20 = math.floor((L1.S2_Y0 - N0) / 20.0)
            col0_20, row0_20 = c20 - 4, r20 - 4
            k_s2 = ("S2", c20, r20, sc)
            if k_s2 not in seen_keys:
                pid20 = f"S2_c{c20}_r{r20}_{sc}_20m"
                pid10 = f"S2_c{c20}_r{r20}_{sc}_10m"
                asset = "COPERNICUS/S2_SR_HARMONIZED/" + sc
                tasks.append(
                    {
                        "patch_id": pid20,
                        "sensor": "S2_VSWIR_10B",
                        "archive": "patches_s2_vswir.npz",
                        "asset_id": asset,
                        "scene_id": sc,
                        "bands": S2_20M_BANDS,
                        "col0": col0_20,
                        "row0": row0_20,
                        "w": 9,
                        "h": 9,
                        "crs": "EPSG:32617",
                        "dx": 20.0,
                        "dy": -20.0,
                        "gx0": L1.S2_X0,
                        "gy0": L1.S2_Y0,
                        "origin_x": L1.S2_X0 + col0_20 * 20.0,
                        "origin_y": L1.S2_Y0 - row0_20 * 20.0,
                        "native_transform": "20;0;499980;0;-20;3000000",
                    }
                )
                tasks.append(
                    {
                        "patch_id": pid10,
                        "sensor": "S2_VSWIR_10B",
                        "archive": "patches_s2_vswir.npz",
                        "asset_id": asset,
                        "scene_id": sc,
                        "bands": S2_10M_BANDS,
                        "col0": 2 * col0_20,
                        "row0": 2 * row0_20,
                        "w": 18,
                        "h": 18,
                        "crs": "EPSG:32617",
                        "dx": 10.0,
                        "dy": -10.0,
                        "gx0": L1.S2_X0,
                        "gy0": L1.S2_Y0,
                        "origin_x": L1.S2_X0 + (2 * col0_20) * 10.0,
                        "origin_y": L1.S2_Y0 - (2 * row0_20) * 10.0,
                        "native_transform": "10;0;499980;0;-10;3000000",
                    }
                )
                seen_keys[k_s2] = (pid20, pid10)
            unit_patch_map[(uid, "S2_VSWIR_10B")] = seen_keys[k_s2]

        # 2. S1_SAR_IW: deduplicate by (scene_id, col0, row0, crs, transform_tuple)
        sel_s1 = selections[(uid, "S1_SAR_IW")]
        if sel_s1["scene_id"] != "NOT_APPLICABLE":
            sc = sel_s1["scene_id"]
            crs, tr = S1_PROJ_CACHE[sc]
            dx, dy, gx0, gy0 = tr[0], tr[4], tr[2], tr[5]
            col_c = math.floor((E0 - gx0) / dx)
            row_c = math.floor((gy0 - N0) / abs(dy))
            col0, row0 = col_c - 4, row_c - 4
            k_s1 = ("S1", sc, col0, row0, crs, tuple(tr))
            if k_s1 not in seen_keys:
                pid = f"S1_{sc}_c{col0}_r{row0}"
                tasks.append(
                    {
                        "patch_id": pid,
                        "sensor": "S1_SAR_IW",
                        "archive": "patches_s1_float.npz",
                        "asset_id": "COPERNICUS/S1_GRD_FLOAT/" + sc,
                        "scene_id": sc,
                        "bands": S1_BANDS,
                        "col0": col0,
                        "row0": row0,
                        "w": 9,
                        "h": 9,
                        "crs": crs,
                        "dx": dx,
                        "dy": dy,
                        "gx0": gx0,
                        "gy0": gy0,
                        "origin_x": gx0 + col0 * dx,
                        "origin_y": gy0 - row0 * abs(dy),
                        "native_transform": ";".join(f"{x:.10g}" for x in tr),
                    }
                )
                seen_keys[k_s1] = pid
            unit_patch_map[(uid, "S1_SAR_IW")] = seen_keys[k_s1]

        # 3. PS_3m: deduplicate by (asset_id, col0, row0)
        sel_ps = selections[(uid, "PS_3m")]
        if sel_ps["scene_id"] != "NOT_APPLICABLE":
            asset = sel_ps["scene_id"]
            crs, tr = PS_PROJ_CACHE[asset]
            dx, dy, gx0, gy0 = tr[0], tr[4], tr[2], tr[5]
            col_c = math.floor((E0 - gx0) / dx)
            row_c = math.floor((gy0 - N0) / abs(dy))
            col0, row0 = col_c - 20, row_c - 20
            k_ps = ("PS", asset, col0, row0)
            if k_ps not in seen_keys:
                tail = asset.split("/")[-1]
                pid = f"PS_{tail}_c{col0}_r{row0}"
                tasks.append(
                    {
                        "patch_id": pid,
                        "sensor": "PS_3m",
                        "archive": "patches_ps.npz",
                        "asset_id": asset,
                        "scene_id": asset,
                        "bands": PS_BANDS,
                        "col0": col0,
                        "row0": row0,
                        "w": 41,
                        "h": 41,
                        "crs": crs,
                        "dx": dx,
                        "dy": dy,
                        "gx0": gx0,
                        "gy0": gy0,
                        "origin_x": gx0 + col0 * dx,
                        "origin_y": gy0 - row0 * abs(dy),
                        "native_transform": ";".join(f"{x:.10g}" for x in tr),
                    }
                )
                seen_keys[k_ps] = pid
            unit_patch_map[(uid, "PS_3m")] = seen_keys[k_ps]

    assert len(tasks) <= MAX_GEE_CALLS, (
        f"Planned {len(tasks)} unique computePixels windows exceeds MAX_GEE_CALLS={MAX_GEE_CALLS}"
    )
    log(
        f"planned {len(tasks)} unique computePixels windows (budget <= {MAX_GEE_CALLS}): "
        f"S2={sum(1 for t in tasks if t['sensor']=='S2_VSWIR_10B')}, "
        f"S1={sum(1 for t in tasks if t['sensor']=='S1_SAR_IW')}, "
        f"PS={sum(1 for t in tasks if t['sensor']=='PS_3m')}"
    )

    if DRY_RUN:
        for t in tasks:
            _fetch_window(t)
    else:
        done = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            for _ in ex.map(_fetch_window, tasks):
                done += 1
                if done % 80 == 0 or done == len(tasks):
                    log(f"  fetched {done}/{len(tasks)} windows (calls={FETCH_CALLS})")
        assert FETCH_CALLS == len(tasks) == len(PATCHES), (
            FETCH_CALLS,
            len(tasks),
            len(PATCHES),
        )
    return tasks, unit_patch_map


# --------------------------------------------------------------------------- #
# Geometry + exact support-weighted feature extractors
# --------------------------------------------------------------------------- #
def rect_cell_poly_xy(gx0, gy0, dx, dy, col, row):
    adx = abs(dx)
    ady = abs(dy)
    return sg.box(
        gx0 + col * adx,
        gy0 - (row + 1) * ady,
        gx0 + (col + 1) * adx,
        gy0 - row * ady,
    )


def _disk_cells(rec, cx, cy, R, geom_stats):
    """Intersect Shapely quad_segs=2048 disk with axis-aligned raster cells."""
    disk = sg.Point(cx, cy).buffer(R, quad_segs=2048)
    darea = disk.area
    dx = abs(rec["dx"])
    dy = abs(rec["dy"])
    gx0, gy0 = rec["gx0"], rec["gy0"]
    cmin, cmax = rec["col0"], rec["col0"] + rec["w"] - 1
    rmin, rmax = rec["row0"], rec["row0"] + rec["h"] - 1
    c0 = max(cmin, math.floor((cx - R - gx0) / dx))
    c1 = min(cmax, math.floor((cx + R - gx0) / dx))
    r0 = max(rmin, math.floor((gy0 - (cy + R)) / dy))
    r1 = min(rmax, math.floor((gy0 - (cy - R)) / dy))
    cells = []
    if c0 <= c1 and r0 <= r1:
        for col in range(c0, c1 + 1):
            for row in range(r0, r1 + 1):
                poly = rect_cell_poly_xy(gx0, gy0, dx, dy, col, row)
                if not poly.intersects(disk):
                    continue
                inter = disk.intersection(poly).area
                if inter <= 1e-9:
                    continue
                if abs(dx - dy) <= 1e-9:
                    indep = L1.circle_rect_area(
                        R,
                        cx,
                        cy,
                        gx0 + col * dx,
                        gy0 - (row + 1) * dy,
                        gx0 + (col + 1) * dx,
                        gy0 - row * dy,
                    )
                    w_diff = abs((inter / darea) - (indep / (math.pi * R * R)))
                    margin_excess = abs(inter - indep) - ((math.pi * R * R - darea) + 1e-9)
                    geom_stats["max_norm_weight_diff"] = max(
                        geom_stats["max_norm_weight_diff"], w_diff
                    )
                    geom_stats["max_chord_margin_excess"] = max(
                        geom_stats["max_chord_margin_excess"], margin_excess
                    )
                cells.append((col, row, inter, inter / darea, dx * dy))
    w_sum_inpatch = sum(c[3] for c in cells)
    w_off = max(0.0, 1.0 - w_sum_inpatch)
    return cells, darea, w_off


def _weighted_stats(vals, weights, nonneg_cv=True):
    v = np.asarray(vals, dtype=float)
    w = np.asarray(weights, dtype=float)
    w = w / np.sum(w)
    mu = float(np.sum(w * v))
    var = float(np.sum(w * (v - mu) ** 2))
    sd = math.sqrt(max(0.0, var))
    cv = sd / max(mu if nonneg_cv else abs(mu), 1e-6)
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
    return {"mean": mu, "std": sd, "cv": cv, "p10": p10, "p50": p50, "p90": p90, "iqr": p90 - p10}


def _safe_ratio(num, den):
    if abs(den) <= INDEX_DENOM_TOL:
        return None
    return num / den


def _classify_s2_vswir_10m_cell(rec10, rec20, col, row):
    """Classify one 10 m S2 cell with its 20 m parent (SCL + all 20 m bands)."""
    if not (
        rec10["col0"] <= col < rec10["col0"] + rec10["w"]
        and rec10["row0"] <= row < rec10["row0"] + rec10["h"]
    ):
        return "INVALID_DATA", None
    i10, j10 = row - rec10["row0"], col - rec10["col0"]
    pc, pr = col // 2, row // 2
    if not (
        rec20["col0"] <= pc < rec20["col0"] + rec20["w"]
        and rec20["row0"] <= pr < rec20["row0"] + rec20["h"]
    ):
        return "INVALID_DATA", None
    i20, j20 = pr - rec20["row0"], pc - rec20["col0"]

    b10 = {b: float(rec10["data"][b][i10, j10]) for b in ("B2", "B3", "B4", "B8")}
    m10 = {b: float(rec10["data"]["mask_" + b][i10, j10]) for b in ("B2", "B3", "B4", "B8")}
    b20 = {
        b: float(rec20["data"][b][i20, j20])
        for b in ("B5", "B6", "B7", "B8A", "B11", "B12")
    }
    m20 = {
        b: float(rec20["data"]["mask_" + b][i20, j20])
        for b in ("B5", "B6", "B7", "B8A", "B11", "B12")
    }
    scl = float(rec20["data"]["SCL"][i20, j20])
    mscl = float(rec20["data"]["mask_SCL"][i20, j20])
    all_b = dict(b10, **b20)
    all_m = dict(m10, **m20)
    cat, _reason = L1.classify_s2_bandset(all_b, all_m, scl, mscl)
    if cat != "PASS":
        return cat, None
    return "PASS", {b: b10[b] / 10000.0 for b in b10}


def _classify_s2_vswir_20m_cell(rec10, rec20, col, row):
    """Classify one 20 m S2 cell (B5,B6,B7,B8A,B11,B12,SCL + 4 nested 10 m subcells)."""
    if not (
        rec20["col0"] <= col < rec20["col0"] + rec20["w"]
        and rec20["row0"] <= row < rec20["row0"] + rec20["h"]
    ):
        return "INVALID_DATA", None
    i20, j20 = row - rec20["row0"], col - rec20["col0"]
    b20 = {
        b: float(rec20["data"][b][i20, j20])
        for b in ("B5", "B6", "B7", "B8A", "B11", "B12")
    }
    m20 = {
        b: float(rec20["data"]["mask_" + b][i20, j20])
        for b in ("B5", "B6", "B7", "B8A", "B11", "B12")
    }
    scl = float(rec20["data"]["SCL"][i20, j20])
    mscl = float(rec20["data"]["mask_SCL"][i20, j20])
    coarse_cat, _ = L1.classify_s2_bandset(b20, m20, scl, mscl)
    fine_cats = []
    for dc in (0, 1):
        for dr in (0, 1):
            fc, _ = _classify_s2_vswir_10m_cell(rec10, rec20, 2 * col + dc, 2 * row + dr)
            fine_cats.append(fc)
    if all(c == "INVALID_DATA" for c in fine_cats) and coarse_cat == "INVALID_DATA":
        cat = "INVALID_DATA"
    else:
        cat = L1.worst(fine_cats + [coarse_cat])
    if cat != "PASS":
        return cat, None
    vals = {b: b20[b] / 10000.0 for b in b20}
    vals["SCL"] = int(round(scl))
    return "PASS", vals


def extract_s2_vswir_support(rec10, rec20, E0, N0, R, geom_stats):
    cells10, _, w_off10 = _disk_cells(rec10, E0, N0, R, geom_stats)
    cells20, _, w_off20 = _disk_cells(rec20, E0, N0, R, geom_stats)

    c10_pass, w10_p, w10_i, w10_r, w10_u = [], 0.0, w_off10, 0.0, 0.0
    for col, row, inter, w, area in cells10:
        cat, vals = _classify_s2_vswir_10m_cell(rec10, rec20, col, row)
        if cat == "PASS":
            w10_p += w
            c10_pass.append((col, row, w, inter, area, vals))
        elif cat == "INVALID_DATA":
            w10_i += w
        elif cat == "REJECTED_QUALITY":
            w10_r += w
        else:
            w10_u += w

    c20_pass, w20_p, w20_i, w20_r, w20_u = [], 0.0, w_off20, 0.0, 0.0
    for col, row, inter, w, area in cells20:
        cat, vals = _classify_s2_vswir_20m_cell(rec10, rec20, col, row)
        if cat == "PASS":
            w20_p += w
            c20_pass.append((col, row, w, inter, area, vals))
        elif cat == "INVALID_DATA":
            w20_i += w
        elif cat == "REJECTED_QUALITY":
            w20_r += w
        else:
            w20_u += w

    # Joint partition on the 20 m grid (passing 20 m requires all 4 nested 10 m subcells pass,
    # so w20_p + w20_i + w20_r + w20_u == 1.0 exactly and w20_p <= w10_p always).
    w_joint = w20_p
    w_inv = w20_i
    w_rej = w20_r
    w_unr = w20_u
    w_off = max(w_off10, w_off20)
    primary = w_joint >= 1.0 - 1e-6 and w10_p >= 1.0 - 1e-6 and w_unr <= 1e-9
    diag90 = w_joint >= 0.90 and w10_p >= 0.90 and w_unr <= 1e-9
    union_area = sum(c[4] for c in cells20)
    bloat = union_area / (math.pi * R * R)

    if not diag90 or not c10_pass or not c20_pass:
        return {
            "n_cells_total": len(cells10),
            "n_cells_pass": len(c10_pass),
            "union_area_m2": union_area,
            "bloat_ratio": bloat,
            "w_pass": w_joint,
            "w_pass_10m": w10_p,
            "w_pass_20m": w20_p,
            "w_invalid": w_inv,
            "w_rejected": w_rej,
            "w_unresolved": w_unr,
            "w_offgrid": w_off,
            "primary_100pct_pass": False,
            "diag_90pct_pass": False,
            "coverage_tier": "BELOW_90PCT",
            "support_status": "WITHHELD_LT_90PCT",
            "index_status": "WITHHELD_INCOMPLETE_SUPPORT",
            "features": {},
        }

    wsum10 = sum(c[2] for c in c10_pass)
    wsum20 = sum(c[2] for c in c20_pass)
    b_means = {}
    for b in ("B2", "B3", "B4", "B8"):
        b_means[b] = sum(c[2] * c[5][b] for c in c10_pass) / wsum10
    for b in ("B5", "B6", "B7", "B8A", "B11", "B12"):
        b_means[b] = sum(c[2] * c[5][b] for c in c20_pass) / wsum20

    scl_weights = collections.defaultdict(float)
    for c in c20_pass:
        scl_weights[c[5]["SCL"]] += c[2]
    scl_mode = min(scl_weights.items(), key=lambda kv: (-kv[1], kv[0]))[0]

    B2, B3, B4, B8 = b_means["B2"], b_means["B3"], b_means["B4"], b_means["B8"]
    B5, B6, B7, B8A, B11, B12 = (
        b_means["B5"],
        b_means["B6"],
        b_means["B7"],
        b_means["B8A"],
        b_means["B11"],
        b_means["B12"],
    )
    idxs = {
        "ndvi": _safe_ratio(B8 - B4, B8 + B4),
        "evi2": _safe_ratio(2.5 * (B8 - B4), B8 + 2.4 * B4 + 1.0),
        "ndre1": _safe_ratio(B8A - B5, B8A + B5),
        "ndre2": _safe_ratio(B8A - B6, B8A + B6),
        "ci_re": None if _safe_ratio(B8A, B5) is None else (_safe_ratio(B8A, B5) - 1.0),
        "psri_b6": _safe_ratio(B4 - B2, B6),
        "psri_b5": _safe_ratio(B4 - B2, B5),
        "ndii_b11": _safe_ratio(B8A - B11, B8A + B11),
        "ndwi_b12": _safe_ratio(B8A - B12, B8A + B12),
        "ndsvi": _safe_ratio(B11 - B4, B11 + B4),
        "sti": _safe_ratio(B11, B12),
        "ndti_swir": _safe_ratio(B11 - B12, B11 + B12),
        "swir_ratio": _safe_ratio(B12, B8A),
        "gv_npv_contrast": (B8A - B11) - (B11 - B4),
    }
    any_unresolved = any(v is None for v in idxs.values())
    feats = {
        "blue_refl": B2,
        "green_refl": B3,
        "red_refl": B4,
        "nir_refl": B8,
        "s2_b2": B2,
        "s2_b3": B3,
        "s2_b4": B4,
        "s2_b5": B5,
        "s2_b6": B6,
        "s2_b7": B7,
        "s2_b8": B8,
        "s2_b8a": B8A,
        "s2_b11": B11,
        "s2_b12": B12,
        "scl_mode": str(scl_mode),
    }
    feats.update(idxs)
    return {
        "n_cells_total": len(cells10),
        "n_cells_pass": len(c10_pass),
        "union_area_m2": union_area,
        "bloat_ratio": bloat,
        "w_pass": w_joint,
        "w_pass_10m": w10_p,
        "w_pass_20m": w20_p,
        "w_invalid": w_inv,
        "w_rejected": w_rej,
        "w_unresolved": w_unr,
        "w_offgrid": w_off,
        "primary_100pct_pass": primary,
        "diag_90pct_pass": True,
        "coverage_tier": "PRIMARY_100PCT" if primary else "FALLBACK_90PCT",
        "support_status": "PASS_PRIMARY_100PCT" if primary else "PASS_FALLBACK_90PCT",
        "index_status": "UNRESOLVED_DENOM" if any_unresolved else "COMPUTED",
        "features": feats,
    }


def _classify_s1_cell(rec, col, row):
    if not (
        rec["col0"] <= col < rec["col0"] + rec["w"]
        and rec["row0"] <= row < rec["row0"] + rec["h"]
    ):
        return "INVALID_DATA", None
    i, j = row - rec["row0"], col - rec["col0"]
    vals = {}
    for b in ("VV", "VH", "angle"):
        m = float(rec["data"]["mask_" + b][i, j])
        v = float(rec["data"][b][i, j])
        if m <= 0.0 or not np.isfinite(v) or v == -9999.0:
            return "INVALID_DATA", None
        vals[b] = v
    if vals["VV"] <= 0.0 or vals["VH"] <= 0.0 or not (0.0 <= vals["angle"] < 90.0):
        return "REJECTED_QUALITY", None
    return "PASS", vals


def extract_s1_sar_support(rec, E0, N0, R, geom_stats):
    cells, _, w_off = _disk_cells(rec, E0, N0, R, geom_stats)
    c_pass, w_p, w_i, w_r, w_u = [], 0.0, w_off, 0.0, 0.0
    for col, row, inter, w, area in cells:
        cat, vals = _classify_s1_cell(rec, col, row)
        if cat == "PASS":
            w_p += w
            c_pass.append((col, row, w, inter, area, vals))
        elif cat == "INVALID_DATA":
            w_i += w
        elif cat == "REJECTED_QUALITY":
            w_r += w
        else:
            w_u += w

    primary = w_p >= 1.0 - 1e-6 and w_u <= 1e-9
    diag90 = w_p >= 0.90 and w_u <= 1e-9
    union_area = sum(c[4] for c in cells)
    bloat = union_area / (math.pi * R * R)

    if not diag90 or not c_pass:
        return {
            "n_cells_total": len(cells),
            "n_cells_pass": len(c_pass),
            "union_area_m2": union_area,
            "bloat_ratio": bloat,
            "w_pass": w_p,
            "w_pass_10m": w_p,
            "w_pass_20m": "NOT_APPLICABLE",
            "w_invalid": w_i,
            "w_rejected": w_r,
            "w_unresolved": w_u,
            "w_offgrid": w_off,
            "primary_100pct_pass": False,
            "diag_90pct_pass": False,
            "coverage_tier": "BELOW_90PCT",
            "support_status": "WITHHELD_LT_90PCT",
            "index_status": "WITHHELD_INCOMPLETE_SUPPORT",
            "features": {},
        }

    ws = [c[2] for c in c_pass]
    vv_st = _weighted_stats([c[5]["VV"] for c in c_pass], ws, nonneg_cv=True)
    vh_st = _weighted_stats([c[5]["VH"] for c in c_pass], ws, nonneg_cv=True)
    ang_st = _weighted_stats([c[5]["angle"] for c in c_pass], ws, nonneg_cv=True)

    vv_m, vh_m, ang_m = vv_st["mean"], vh_st["mean"], ang_st["mean"]
    cos_ang = math.cos(math.radians(ang_m))
    if vv_m <= 1e-12 or vh_m <= 1e-12 or abs(cos_ang) <= INDEX_DENOM_TOL or (vv_m + vh_m) <= INDEX_DENOM_TOL:
        return {
            "n_cells_total": len(cells),
            "n_cells_pass": len(c_pass),
            "union_area_m2": union_area,
            "bloat_ratio": bloat,
            "w_pass": w_p,
            "w_pass_10m": w_p,
            "w_pass_20m": "NOT_APPLICABLE",
            "w_invalid": w_i,
            "w_rejected": w_r,
            "w_unresolved": w_u,
            "w_offgrid": w_off,
            "primary_100pct_pass": primary,
            "diag_90pct_pass": True,
            "coverage_tier": "PRIMARY_100PCT" if primary else "FALLBACK_90PCT",
            "support_status": "PASS_PRIMARY_100PCT" if primary else "PASS_FALLBACK_90PCT",
            "index_status": "UNRESOLVED_DENOM",
            "features": {
                "vv_lin_mean": vv_m,
                "vh_lin_mean": vh_m,
                "vv_lin_std": vv_st["std"],
                "vh_lin_std": vh_st["std"],
                "angle_deg_mean": ang_m,
                "vv_db": None,
                "vh_db": None,
                "vv_gamma0_db": None,
                "vh_gamma0_db": None,
                "vh_vv_ratio_lin": None,
                "vh_vv_db": None,
                "rvi": None,
            },
        }

    # Linear power spatial averaging strictly BEFORE log10 / dB conversion
    vv_db = 10.0 * math.log10(vv_m)
    vh_db = 10.0 * math.log10(vh_m)
    c_db = 10.0 * math.log10(cos_ang)
    feats = {
        "vv_lin_mean": vv_m,
        "vh_lin_mean": vh_m,
        "vv_lin_std": vv_st["std"],
        "vh_lin_std": vh_st["std"],
        "angle_deg_mean": ang_m,
        "vv_db": vv_db,
        "vh_db": vh_db,
        "vv_gamma0_db": vv_db - c_db,
        "vh_gamma0_db": vh_db - c_db,
        "vh_vv_ratio_lin": vh_m / vv_m,
        "vh_vv_db": vh_db - vv_db,
        "rvi": 4.0 * vh_m / (vv_m + vh_m),
    }
    return {
        "n_cells_total": len(cells),
        "n_cells_pass": len(c_pass),
        "union_area_m2": union_area,
        "bloat_ratio": bloat,
        "w_pass": w_p,
        "w_pass_10m": w_p,
        "w_pass_20m": "NOT_APPLICABLE",
        "w_invalid": w_i,
        "w_rejected": w_r,
        "w_unresolved": w_u,
        "w_offgrid": w_off,
        "primary_100pct_pass": primary,
        "diag_90pct_pass": True,
        "coverage_tier": "PRIMARY_100PCT" if primary else "FALLBACK_90PCT",
        "support_status": "PASS_PRIMARY_100PCT" if primary else "PASS_FALLBACK_90PCT",
        "index_status": "COMPUTED",
        "features": feats,
    }


def _classify_ps_cell(rec, col, row):
    if not (
        rec["col0"] <= col < rec["col0"] + rec["w"]
        and rec["row0"] <= row < rec["row0"] + rec["h"]
    ):
        return "INVALID_DATA", None
    i, j = row - rec["row0"], col - rec["col0"]
    band = {b: float(rec["data"][b][i, j]) for b in ("B1", "B2", "B3", "B4")}
    q = {f"Q{k}": float(rec["data"][f"Q{k}"][i, j]) for k in range(1, 9)}
    mb = {b: float(rec["data"]["mask_" + b][i, j]) for b in ("B1", "B2", "B3", "B4")}
    mq = {f"Q{k}": float(rec["data"][f"mask_Q{k}"][i, j]) for k in range(1, 9)}
    cat, _ = L1.classify_ps(band, q, mb, mq)
    if cat != "PASS":
        return cat, None
    return "PASS", {
        "blue": band["B1"] / 10000.0,
        "green": band["B2"] / 10000.0,
        "red": band["B3"] / 10000.0,
        "nir": band["B4"] / 10000.0,
    }


def extract_ps_support(rec, E0, N0, R, geom_stats):
    cells, _, w_off = _disk_cells(rec, E0, N0, R, geom_stats)
    c_pass, w_p, w_i, w_r, w_u = [], 0.0, w_off, 0.0, 0.0
    for col, row, inter, w, area in cells:
        cat, vals = _classify_ps_cell(rec, col, row)
        if cat == "PASS":
            w_p += w
            c_pass.append((col, row, w, inter, area, vals))
        elif cat == "INVALID_DATA":
            w_i += w
        elif cat == "REJECTED_QUALITY":
            w_r += w
        else:
            w_u += w

    primary = w_p >= 1.0 - 1e-6 and w_u <= 1e-9
    diag90 = w_p >= 0.90 and w_u <= 1e-9
    union_area = sum(c[4] for c in cells)
    bloat = union_area / (math.pi * R * R)

    if not diag90 or not c_pass:
        return {
            "n_cells_total": len(cells),
            "n_cells_pass": len(c_pass),
            "union_area_m2": union_area,
            "bloat_ratio": bloat,
            "w_pass": w_p,
            "w_pass_10m": "NOT_APPLICABLE",
            "w_pass_20m": "NOT_APPLICABLE",
            "w_invalid": w_i,
            "w_rejected": w_r,
            "w_unresolved": w_u,
            "w_offgrid": w_off,
            "primary_100pct_pass": False,
            "diag_90pct_pass": False,
            "coverage_tier": "BELOW_90PCT",
            "support_status": "WITHHELD_LT_90PCT",
            "index_status": "WITHHELD_INCOMPLETE_SUPPORT",
            "features": {},
        }

    ws = [c[2] for c in c_pass]
    wsum = sum(ws)
    blue = sum(c[2] * c[5]["blue"] for c in c_pass) / wsum
    green = sum(c[2] * c[5]["green"] for c in c_pass) / wsum
    red = sum(c[2] * c[5]["red"] for c in c_pass) / wsum
    nir = sum(c[2] * c[5]["nir"] for c in c_pass) / wsum

    nir_st = _weighted_stats([c[5]["nir"] for c in c_pass], ws, nonneg_cv=True)
    veg_ws = []
    veg_nirs = []
    for c in c_pass:
        v = c[5]
        dn = v["green"] + v["nir"]
        if abs(dn) > INDEX_DENOM_TOL:
            ndwi_c = (v["green"] - v["nir"]) / dn
            if v["nir"] > 0.08 and ndwi_c < 0.15:
                veg_ws.append(c[2])
                veg_nirs.append(v["nir"])
    f_veg_nir = float(sum(veg_ws) / wsum)
    nir_veg_only_mean = (
        float(sum(w * x for w, x in zip(veg_ws, veg_nirs)) / sum(veg_ws))
        if veg_ws
        else nir
    )

    idxs = {
        "ndvi": _safe_ratio(nir - red, nir + red),
        "evi2": _safe_ratio(2.5 * (nir - red), nir + 2.4 * red + 1.0),
        "dvi": nir - red,
        "vari": _safe_ratio(green - red, green + red - blue),
        "ndwi_mcfeeters": _safe_ratio(green - nir, green + nir),
    }
    any_unresolved = any(v is None for v in idxs.values())
    feats = {
        "blue_refl": blue,
        "green_refl": green,
        "red_refl": red,
        "nir_refl": nir,
        "nir_p10": nir_st["p10"],
        "nir_p50": nir_st["p50"],
        "nir_p90": nir_st["p90"],
        "nir_std": nir_st["std"],
        "nir_cv": nir_st["cv"],
        "nir_iqr": nir_st["iqr"],
        "f_veg_nir": f_veg_nir,
        "nir_veg_only_mean": nir_veg_only_mean,
    }
    feats.update(idxs)
    return {
        "n_cells_total": len(cells),
        "n_cells_pass": len(c_pass),
        "union_area_m2": union_area,
        "bloat_ratio": bloat,
        "w_pass": w_p,
        "w_pass_10m": "NOT_APPLICABLE",
        "w_pass_20m": "NOT_APPLICABLE",
        "w_invalid": w_i,
        "w_rejected": w_r,
        "w_unresolved": w_u,
        "w_offgrid": w_off,
        "primary_100pct_pass": primary,
        "diag_90pct_pass": True,
        "coverage_tier": "PRIMARY_100PCT" if primary else "FALLBACK_90PCT",
        "support_status": "PASS_PRIMARY_100PCT" if primary else "PASS_FALLBACK_90PCT",
        "index_status": "UNRESOLVED_DENOM" if any_unresolved else "COMPUTED",
        "features": feats,
    }


# --------------------------------------------------------------------------- #
# Synthetic checks SYN-01 .. SYN-04 & cross-check vs phaseL2_r3_support_features
# --------------------------------------------------------------------------- #
def run_synthetic_checks():
    gs = {"max_norm_weight_diff": 0.0, "max_chord_margin_excess": -1.0}
    results = []

    # SYN-01: S1 linear power averaging strictly before dB conversion
    E0, N0 = 500005.0, 2920005.0
    s1_data = {
        "VV": np.full((9, 9), 0.01, dtype=np.float64),
        "VH": np.full((9, 9), 0.002, dtype=np.float64),
        "angle": np.full((9, 9), 35.0, dtype=np.float64),
        "mask_VV": np.ones((9, 9), dtype=np.float64),
        "mask_VH": np.ones((9, 9), dtype=np.float64),
        "mask_angle": np.ones((9, 9), dtype=np.float64),
    }
    # Left half (cols 0..3) = 0.01/0.002; right half (cols 4..8) = 0.09/0.018
    s1_data["VV"][:, 4:] = 0.09
    s1_data["VH"][:, 4:] = 0.018
    rec_s1 = {
        "col0": -4,
        "row0": -4,
        "w": 9,
        "h": 9,
        "dx": 10.0,
        "dy": -10.0,
        "gx0": 500000.0,
        "gy0": 2920010.0,
        "data": s1_data,
    }
    out_s1 = extract_s1_sar_support(rec_s1, E0, N0, R_C10, gs)
    f1 = out_s1["features"]
    # Exact symmetric split around E=500000 vs cell (0,0) -> wait: disk center at 500005, boundary at x=500000!
    # Check against direct linear cell-weighted values vs wrong dB-first average
    cells_s1, _, _ = _disk_cells(rec_s1, E0, N0, R_C10, gs)
    w_left = sum(w for c, r, _, w, _ in cells_s1 if c < 0)
    w_right = sum(w for c, r, _, w, _ in cells_s1 if c >= 0)
    exp_vv_lin = w_left * 0.01 + w_right * 0.09
    exp_vv_db = 10.0 * math.log10(exp_vv_lin)
    wrong_db_avg = w_left * 10.0 * math.log10(0.01) + w_right * 10.0 * math.log10(0.09)
    exp_rvi = 4.0 * (w_left * 0.002 + w_right * 0.018) / (exp_vv_lin + (w_left * 0.002 + w_right * 0.018))
    diff_s1 = max(abs(f1["vv_db"] - exp_vv_db), abs(f1["rvi"] - exp_rvi))
    jensen_gap = abs(f1["vv_db"] - wrong_db_avg)
    results.append(
        {
            "test_id": "SYN-01",
            "desc": "S1 linear power averaged before dB/gamma0/RVI conversion",
            "ok": out_s1["primary_100pct_pass"] and diff_s1 <= 1e-12 and jensen_gap > 1.0,
            "detail": f"diff={diff_s1:.3e}, jensen_gap={jensen_gap:.3f} dB",
        }
    )

    # SYN-02: S2 10-band VSWIR indices + zero-denominator guard + SCL reject
    s2_d20 = {
        "B5": np.full((9, 9), 1500.0),
        "B6": np.full((9, 9), 2000.0),
        "B7": np.full((9, 9), 2400.0),
        "B8A": np.full((9, 9), 3000.0),
        "B11": np.full((9, 9), 1800.0),
        "B12": np.full((9, 9), 900.0),
        "SCL": np.full((9, 9), 4.0),
    }
    s2_d10 = {
        "B2": np.full((18, 18), 400.0),
        "B3": np.full((18, 18), 700.0),
        "B4": np.full((18, 18), 600.0),
        "B8": np.full((18, 18), 3100.0),
    }
    for d in (s2_d20, s2_d10):
        for k in list(d):
            d["mask_" + k] = np.ones_like(d[k])
    r20 = {"col0": -4, "row0": -4, "w": 9, "h": 9, "dx": 20.0, "dy": -20.0, "gx0": L1.S2_X0, "gy0": L1.S2_Y0, "data": s2_d20}
    r10 = {"col0": -8, "row0": -8, "w": 18, "h": 18, "dx": 10.0, "dy": -10.0, "gx0": L1.S2_X0, "gy0": L1.S2_Y0, "data": s2_d10}
    out_s2 = extract_s2_vswir_support(r10, r20, L1.S2_X0 + 10.0, L1.S2_Y0 - 10.0, R_C10, gs)
    f2 = out_s2["features"]
    exp_ndii = (0.30 - 0.18) / (0.30 + 0.18)
    exp_sti = 0.18 / 0.09
    exp_gv = (0.30 - 0.18) - (0.18 - 0.06)
    diff_s2 = max(
        abs(f2["ndii_b11"] - exp_ndii),
        abs(f2["sti"] - exp_sti),
        abs(f2["gv_npv_contrast"] - exp_gv),
    )
    # Zero denominator check on B12=0
    s2_d20_z = {k: v.copy() for k, v in s2_d20.items()}
    s2_d20_z["B12"][:] = 0.0
    out_s2_z = extract_s2_vswir_support(
        r10, dict(r20, data=s2_d20_z), L1.S2_X0 + 10.0, L1.S2_Y0 - 10.0, R_C10, gs
    )
    # SCL=9 reject check
    s2_d20_c = {k: v.copy() for k, v in s2_d20.items()}
    s2_d20_c["SCL"][4, 4] = 9.0
    out_s2_c = extract_s2_vswir_support(
        r10, dict(r20, data=s2_d20_c), L1.S2_X0 + 10.0, L1.S2_Y0 - 10.0, R_C10, gs
    )
    results.append(
        {
            "test_id": "SYN-02",
            "desc": "S2 10-band VSWIR indices + denom=0 guard + SCL cloud rejection",
            "ok": (
                out_s2["index_status"] == "COMPUTED"
                and diff_s2 <= 1e-12
                and out_s2_z["index_status"] == "UNRESOLVED_DENOM"
                and out_s2_z["features"]["sti"] is None
                and not out_s2_c["diag_90pct_pass"]
            ),
            "detail": f"diff={diff_s2:.3e}, zero_status={out_s2_z['index_status']}, cloud_w_pass={out_s2_c['w_pass']:.3f}",
        }
    )

    # SYN-03: PS UDM2 quality mask + mergesort weighted quantiles + f_veg_nir
    ps_d = {
        "B1": np.full((41, 41), 400.0),
        "B2": np.full((41, 41), 700.0),
        "B3": np.full((41, 41), 600.0),
        "B4": np.full((41, 41), 2500.0),
        "Q1": np.ones((41, 41)),
        "Q2": np.zeros((41, 41)),
        "Q3": np.zeros((41, 41)),
        "Q4": np.zeros((41, 41)),
        "Q5": np.zeros((41, 41)),
        "Q6": np.zeros((41, 41)),
        "Q7": np.full((41, 41), 92.0),
        "Q8": np.zeros((41, 41)),
    }
    ps_d["B4"][:, 20:] = 3500.0
    for k in list(ps_d):
        ps_d["mask_" + k] = np.ones((41, 41))
    rec_ps = {
        "col0": -20,
        "row0": -20,
        "w": 41,
        "h": 41,
        "dx": 3.0,
        "dy": -3.0,
        "gx0": 500000.0,
        "gy0": 2920000.0,
        "data": ps_d,
    }
    out_ps = extract_ps_support(rec_ps, 500000.0, 2920000.0, R_C10, gs)
    f3 = out_ps["features"]
    # Quality reject check (Q7=75 < 80)
    ps_bad = {k: v.copy() for k, v in ps_d.items()}
    ps_bad["Q7"][:] = 75.0
    out_ps_bad = extract_ps_support(dict(rec_ps, data=ps_bad), 500000.0, 2920000.0, R_C10, gs)
    results.append(
        {
            "test_id": "SYN-03",
            "desc": "PS UDM2 quality screening + weighted quantiles + f_veg_nir",
            "ok": (
                out_ps["primary_100pct_pass"]
                and abs(f3["nir_p10"] - 0.25) <= 1e-12
                and abs(f3["nir_p90"] - 0.35) <= 1e-12
                and abs(f3["nir_iqr"] - 0.10) <= 1e-12
                and abs(f3["f_veg_nir"] - 1.0) <= 1e-12
                and out_ps_bad["w_rejected"] >= 1.0 - 1e-9
            ),
            "detail": f"p10={f3['nir_p10']:.4f}, p90={f3['nir_p90']:.4f}, f_veg={f3['f_veg_nir']:.4f}, rej={out_ps_bad['w_rejected']:.3f}",
        }
    )

    # SYN-04: Shapely quad_segs=2048 vs L1.circle_rect_area & L1.ngon_clip_area at C10 and C20
    max_w_diff = 0.0
    max_margin_ex = -1.0
    max_ngon_diff = 0.0
    for R in (R_C10, R_C20):
        cx, cy = 500005.3, 2920003.7
        d = sg.Point(cx, cy).buffer(R, quad_segs=2048)
        for dx in (3.0, 10.0, 20.0):
            for c in range(-3, 8):
                for r in range(-3, 8):
                    x1, x2 = 500000.0 + c * dx, 500000.0 + (c + 1) * dx
                    y1, y2 = 2920010.0 - (r + 1) * dx, 2920010.0 - r * dx
                    poly = sg.box(x1, y1, x2, y2)
                    if not poly.intersects(d):
                        continue
                    a_s = d.intersection(poly).area
                    if a_s <= 1e-9:
                        continue
                    a_i = L1.circle_rect_area(R, cx, cy, x1, y1, x2, y2)
                    a_ng = L1.ngon_clip_area(R, cx, cy, list(poly.exterior.coords)[:-1])
                    max_w_diff = max(max_w_diff, abs(a_s / d.area - a_i / (math.pi * R * R)))
                    max_margin_ex = max(max_margin_ex, abs(a_s - a_i) - ((math.pi * R * R - d.area) + 1e-9))
                    max_ngon_diff = max(max_ngon_diff, abs(a_s - a_ng))
    results.append(
        {
            "test_id": "SYN-04",
            "desc": "Shapely quad_segs=2048 vs L1.circle_rect_area & 8192-gon clipper (C10 & C20)",
            "ok": max_w_diff <= 1e-6 and max_margin_ex <= 0.0 and max_ngon_diff <= 1e-9,
            "detail": f"max_w_diff={max_w_diff:.3e}, max_chord_excess={max_margin_ex:.3e}, max_ngon={max_ngon_diff:.3e}",
        }
    )
    return results


def cross_check_l2(unit_patch_map, selections):
    """Cross-check against phaseL2_r3_support_features.csv on shared S2_scene & PS_asset C10."""
    p_l2 = os.path.join(ART, "phaseL2_r3_support_features.csv")
    p_led = os.path.join(ART, "phaseD_qualified_cohort_v3_ledger.csv")
    p_l0 = os.path.join(ART, "phaseL0_units.csv")
    l2_rows = rd_cols_abs(
        p_l2,
        [
            "eval_id",
            "cohort",
            "source_unit_id",
            "source_row_id",
            "product_branch",
            "asset_or_seq_id",
            "support_id",
            "shift_id",
            "primary_100pct_pass",
            "blue_refl",
            "green_refl",
            "red_refl",
            "re_refl",
            "nir_refl",
            "ndvi",
            "ndwi_mcfeeters",
        ],
    )
    led_rows = rd_cols_abs(
        p_led, ["component_record_id", "reference_latitude", "reference_longitude"]
    )
    led_map = {r["component_record_id"]: r for r in led_rows}
    l0_rows = rd_cols_abs(
        p_l0, ["cohort", "source_unit_id", "reference_latitude", "reference_longitude"]
    )
    l0_k2_map = {r["source_unit_id"]: r for r in l0_rows if r["cohort"] == "K2"}

    # Index fetched patches by (sensor, scene_id)
    s2_by_scene = collections.defaultdict(list)
    ps_by_asset = collections.defaultdict(list)
    for pid, rec in PATCHES.items():
        if rec["sensor"] == "S2_VSWIR_10B" and pid.endswith("_20m"):
            pid10 = pid[:-4] + "_10m"
            s2_by_scene[rec["scene_id"]].append((rec, PATCHES[pid10]))
        elif rec["sensor"] == "PS_3m":
            ps_by_asset[rec["scene_id"]].append(rec)

    gs = {"max_norm_weight_diff": 0.0, "max_chord_margin_excess": -1.0}
    n_s2 = 0
    n_ps = 0
    max_s2_diff = 0.0
    max_ps_diff = 0.0

    for r in l2_rows:
        if (
            r["support_id"] != "C10"
            or r["shift_id"] != "S0"
            or r["primary_100pct_pass"] != "True"
        ):
            continue
        br = r["product_branch"]
        if br not in ("S2_10m", "S2_20m_COARSEST", "PS_3m"):
            continue
        if r["cohort"] == "PHASE_F":
            lr = led_map.get(r["source_row_id"])
            if not lr:
                continue
            lat, lon = float(lr["reference_latitude"]), float(lr["reference_longitude"])
        else:
            lr = l0_k2_map.get(r["source_unit_id"])
            if not lr or lr["reference_latitude"] in ("", "UNKNOWN"):
                continue
            lat, lon = float(lr["reference_latitude"]), float(lr["reference_longitude"])
        E0, N0 = L1.FWD.transform(lon, lat)

        if br in ("S2_10m", "S2_20m_COARSEST"):
            cands = s2_by_scene.get(r["asset_or_seq_id"], [])
            for rec20, rec10 in cands:
                # Check if C10 disk fits cleanly inside rec20 window
                x_min = rec20["origin_x"]
                x_max = x_min + rec20["w"] * 20.0
                y_max = rec20["origin_y"]
                y_min = y_max - rec20["h"] * 20.0
                if not (x_min <= E0 - 20.5 and E0 + 20.5 <= x_max and y_min <= N0 - 20.5 and N0 + 20.5 <= y_max):
                    continue
                out = extract_s2_vswir_support(rec10, rec20, E0, N0, R_C10, gs)
                if not out["primary_100pct_pass"]:
                    continue
                f = out["features"]
                if br == "S2_10m":
                    diffs = [
                        abs(f["s2_b2"] - float(r["blue_refl"])),
                        abs(f["s2_b3"] - float(r["green_refl"])),
                        abs(f["s2_b4"] - float(r["red_refl"])),
                        abs(f["s2_b8"] - float(r["nir_refl"])),
                        abs(f["ndvi"] - float(r["ndvi"])),
                    ]
                else:
                    diffs = [
                        abs(f["s2_b5"] - float(r["re_refl"])),
                        abs(f["s2_b8a"] - float(r["nir_refl"])),
                    ]
                max_s2_diff = max(max_s2_diff, max(diffs))
                n_s2 += 1
                break
        elif br == "PS_3m":
            cands = ps_by_asset.get(r["asset_or_seq_id"], [])
            for rec in cands:
                x_min = rec["origin_x"]
                x_max = x_min + rec["w"] * abs(rec["dx"])
                y_max = rec["origin_y"]
                y_min = y_max - rec["h"] * abs(rec["dy"])
                if not (x_min <= E0 - 20.5 and E0 + 20.5 <= x_max and y_min <= N0 - 20.5 and N0 + 20.5 <= y_max):
                    continue
                out = extract_ps_support(rec, E0, N0, R_C10, gs)
                if not out["primary_100pct_pass"]:
                    continue
                f = out["features"]
                diffs = [
                    abs(f["blue_refl"] - float(r["blue_refl"])),
                    abs(f["green_refl"] - float(r["green_refl"])),
                    abs(f["red_refl"] - float(r["red_refl"])),
                    abs(f["nir_refl"] - float(r["nir_refl"])),
                    abs(f["ndvi"] - float(r["ndvi"])),
                    abs(f["ndwi_mcfeeters"] - float(r["ndwi_mcfeeters"])),
                ]
                max_ps_diff = max(max_ps_diff, max(diffs))
                n_ps += 1
                break

    return {
        "n_s2_matched": n_s2,
        "max_s2_diff": max_s2_diff,
        "n_ps_matched": n_ps,
        "max_ps_diff": max_ps_diff,
    }


# --------------------------------------------------------------------------- #
# Table & archive builders
# --------------------------------------------------------------------------- #
FEATURE_FIELDS = [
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
    "nominal_support_area_m2",
    "scene_id",
    "scene_date",
    "signed_lag_days",
    "lag_regime",
    "s1_orbit_pass",
    "s1_rel_orbit",
    "selection_tier",
    "n_cells_total",
    "n_cells_pass",
    "union_area_m2",
    "bloat_ratio",
    "w_pass",
    "w_pass_10m",
    "w_pass_20m",
    "w_invalid",
    "w_rejected",
    "w_unresolved",
    "w_offgrid",
    "primary_100pct_pass",
    "diag_90pct_pass",
    "coverage_tier",
    "support_status",
    "index_status",
    "blue_refl",
    "green_refl",
    "red_refl",
    "nir_refl",
    "ndvi",
    "evi2",
    "s2_b2",
    "s2_b3",
    "s2_b4",
    "s2_b5",
    "s2_b6",
    "s2_b7",
    "s2_b8",
    "s2_b8a",
    "s2_b11",
    "s2_b12",
    "scl_mode",
    "ndre1",
    "ndre2",
    "ci_re",
    "psri_b6",
    "psri_b5",
    "ndii_b11",
    "ndwi_b12",
    "ndsvi",
    "sti",
    "ndti_swir",
    "swir_ratio",
    "gv_npv_contrast",
    "dvi",
    "vari",
    "ndwi_mcfeeters",
    "nir_p10",
    "nir_p50",
    "nir_p90",
    "nir_std",
    "nir_cv",
    "nir_iqr",
    "f_veg_nir",
    "nir_veg_only_mean",
    "vv_lin_mean",
    "vh_lin_mean",
    "vv_lin_std",
    "vh_lin_std",
    "angle_deg_mean",
    "vv_db",
    "vh_db",
    "vv_gamma0_db",
    "vh_gamma0_db",
    "vh_vv_ratio_lin",
    "vh_vv_db",
    "rvi",
]

OPTICAL_SHARED_COLS = ["blue_refl", "green_refl", "red_refl", "nir_refl", "ndvi", "evi2"]
S2_ONLY_COLS = [
    "s2_b2",
    "s2_b3",
    "s2_b4",
    "s2_b5",
    "s2_b6",
    "s2_b7",
    "s2_b8",
    "s2_b8a",
    "s2_b11",
    "s2_b12",
    "scl_mode",
    "ndre1",
    "ndre2",
    "ci_re",
    "psri_b6",
    "psri_b5",
    "ndii_b11",
    "ndwi_b12",
    "ndsvi",
    "sti",
    "ndti_swir",
    "swir_ratio",
    "gv_npv_contrast",
]
PS_ONLY_COLS = [
    "dvi",
    "vari",
    "ndwi_mcfeeters",
    "nir_p10",
    "nir_p50",
    "nir_p90",
    "nir_std",
    "nir_cv",
    "nir_iqr",
    "f_veg_nir",
    "nir_veg_only_mean",
]
S1_ONLY_COLS = [
    "vv_lin_mean",
    "vh_lin_mean",
    "vv_lin_std",
    "vh_lin_std",
    "angle_deg_mean",
    "vv_db",
    "vh_db",
    "vv_gamma0_db",
    "vh_gamma0_db",
    "vh_vv_ratio_lin",
    "vh_vv_db",
    "rvi",
]


def build_feature_rows(units, selections, unit_patch_map, geom_stats):
    rows = []
    for u in units:
        uid = u["unit_id"]
        E0, N0 = u["E0_utm"], u["N0_utm"]
        for sensor in SENSORS:
            sel = selections[(uid, sensor)]
            for sid, R in SUPPORTS:
                nom = math.pi * R * R
                base = {
                    "unit_id": uid,
                    "cohort_family": u["cohort_family"],
                    "site_id": u["site_id"],
                    "date": u["date"],
                    "lat": f"{u['lat']:.8f}",
                    "lon": f"{u['lon']:.8f}",
                    "E0_utm": f"{E0:.4f}",
                    "N0_utm": f"{N0:.4f}",
                    "coord_tier": u["coord_tier"],
                    "sensor_branch": sensor,
                    "support_id": sid,
                    "support_radius_m": f"{R:.1f}",
                    "nominal_support_area_m2": f"{nom:.6f}",
                    "scene_id": sel["scene_id"],
                    "scene_date": sel["scene_date"],
                    "signed_lag_days": str(sel["signed_lag_days"]),
                    "lag_regime": sel["lag_regime"],
                    "s1_orbit_pass": sel["s1_orbit_pass"],
                    "s1_rel_orbit": sel["s1_rel_orbit"],
                    "selection_tier": sel["selection_tier"],
                }
                for col in OPTICAL_SHARED_COLS + S2_ONLY_COLS + PS_ONLY_COLS + S1_ONLY_COLS:
                    base[col] = "NOT_APPLICABLE"

                if sel["scene_id"] == "NOT_APPLICABLE":
                    base.update(
                        {
                            "n_cells_total": "0",
                            "n_cells_pass": "0",
                            "union_area_m2": "0.000000",
                            "bloat_ratio": "0.000000",
                            "w_pass": "0.000000000",
                            "w_pass_10m": "NOT_APPLICABLE",
                            "w_pass_20m": "NOT_APPLICABLE",
                            "w_invalid": "1.000000000",
                            "w_rejected": "0.000000000",
                            "w_unresolved": "0.000000000",
                            "w_offgrid": "1.000000000",
                            "primary_100pct_pass": "False",
                            "diag_90pct_pass": "False",
                            "coverage_tier": "NO_QUALIFYING_SCENE",
                            "support_status": "NO_QUALIFYING_SCENE",
                            "index_status": "NOT_APPLICABLE_NO_SCENE",
                        }
                    )
                    rows.append(base)
                    continue

                if sensor == "S2_VSWIR_10B":
                    pid20, pid10 = unit_patch_map[(uid, sensor)]
                    res = extract_s2_vswir_support(
                        PATCHES[pid10], PATCHES[pid20], E0, N0, R, geom_stats
                    )
                    app_cols = OPTICAL_SHARED_COLS + S2_ONLY_COLS
                elif sensor == "S1_SAR_IW":
                    pid = unit_patch_map[(uid, sensor)]
                    res = extract_s1_sar_support(PATCHES[pid], E0, N0, R, geom_stats)
                    app_cols = S1_ONLY_COLS
                else:
                    pid = unit_patch_map[(uid, sensor)]
                    res = extract_ps_support(PATCHES[pid], E0, N0, R, geom_stats)
                    app_cols = OPTICAL_SHARED_COLS + PS_ONLY_COLS

                base.update(
                    {
                        "n_cells_total": str(res["n_cells_total"]),
                        "n_cells_pass": str(res["n_cells_pass"]),
                        "union_area_m2": numfmt(res["union_area_m2"], 6),
                        "bloat_ratio": numfmt(res["bloat_ratio"], 6),
                        "w_pass": numfmt(res["w_pass"], 9),
                        "w_pass_10m": (
                            res["w_pass_10m"]
                            if isinstance(res["w_pass_10m"], str)
                            else numfmt(res["w_pass_10m"], 9)
                        ),
                        "w_pass_20m": (
                            res["w_pass_20m"]
                            if isinstance(res["w_pass_20m"], str)
                            else numfmt(res["w_pass_20m"], 9)
                        ),
                        "w_invalid": numfmt(res["w_invalid"], 9),
                        "w_rejected": numfmt(res["w_rejected"], 9),
                        "w_unresolved": numfmt(res["w_unresolved"], 9),
                        "w_offgrid": numfmt(res["w_offgrid"], 9),
                        "primary_100pct_pass": str(res["primary_100pct_pass"]),
                        "diag_90pct_pass": str(res["diag_90pct_pass"]),
                        "coverage_tier": res["coverage_tier"],
                        "support_status": res["support_status"],
                        "index_status": res["index_status"],
                    }
                )
                if res["diag_90pct_pass"]:
                    fdict = res["features"]
                    for col in app_cols:
                        if col == "scl_mode":
                            base[col] = fdict["scl_mode"]
                        elif fdict.get(col) is None:
                            base[col] = "UNKNOWN"
                        else:
                            base[col] = numfmt(fdict[col], 8)
                rows.append(base)
    rows.sort(key=lambda r: (r["unit_id"], r["sensor_branch"], r["support_id"]))
    return rows


def build_unit_rows(units):
    rows = []
    for u in units:
        rows.append(
            {
                "unit_id": u["unit_id"],
                "cohort_family": u["cohort_family"],
                "site_id": u["site_id"],
                "STA": u["STA"],
                "CELL": u["CELL"],
                "site_or_plot": u["site_or_plot"],
                "date": u["date"],
                "lat": f"{u['lat']:.8f}",
                "lon": f"{u['lon']:.8f}",
                "E0_utm": f"{u['E0_utm']:.4f}",
                "N0_utm": f"{u['N0_utm']:.4f}",
                "coord_tier": u["coord_tier"],
                "n_subsites_valid": str(u["n_subsites_valid"]),
                "n_subsites_total": str(u["n_subsites_total"]),
                "has_pflux_biomass": str(u["has_pflux_biomass"]),
                "has_mk_biomass": str(u["has_mk_biomass"]),
                "has_mk_lai": str(u["has_mk_lai"]),
                "has_mk_density6m2": str(u["has_mk_density6m2"]),
                "has_ct_biomass": str(u["has_ct_biomass"]),
                "has_ct_lai": str(u["has_ct_lai"]),
            }
        )
    return rows


def build_scene_manifest_rows(units, selections, unit_patch_map):
    rows = []
    for u in units:
        uid = u["unit_id"]
        for sensor in SENSORS:
            sel = selections[(uid, sensor)]
            if sel["scene_id"] == "NOT_APPLICABLE":
                rows.append(
                    {
                        "unit_id": uid,
                        "cohort_family": u["cohort_family"],
                        "site_id": u["site_id"],
                        "date": u["date"],
                        "sensor_branch": sensor,
                        "scene_id": "NOT_APPLICABLE",
                        "scene_date": "NOT_APPLICABLE",
                        "signed_lag_days": "NOT_APPLICABLE",
                        "lag_regime": "NO_QUALIFYING_SCENE",
                        "selection_tier": "NO_QUALIFYING_SCENE",
                        "cands_in_window": str(sel["cands_in_window"]),
                        "cands_qualifying": str(sel["cands_qualifying"]),
                        "discover_ok_min": "0",
                        "discover_ok_mean": "0.000000",
                        "s1_orbit_pass": "NOT_APPLICABLE",
                        "s1_rel_orbit": "NOT_APPLICABLE",
                        "archive_npz_file": "NOT_APPLICABLE",
                        "patch_id_primary": "NOT_APPLICABLE",
                        "patch_id_secondary": "NOT_APPLICABLE",
                        "crs": "NOT_APPLICABLE",
                        "native_transform": "NOT_APPLICABLE",
                        "patch_col_start": "NOT_APPLICABLE",
                        "patch_row_start": "NOT_APPLICABLE",
                        "patch_width": "NOT_APPLICABLE",
                        "patch_height": "NOT_APPLICABLE",
                        "origin_x": "NOT_APPLICABLE",
                        "origin_y": "NOT_APPLICABLE",
                    }
                )
                continue

            if sensor == "S2_VSWIR_10B":
                pid_p, pid_s = unit_patch_map[(uid, sensor)]
            else:
                pid_p, pid_s = unit_patch_map[(uid, sensor)], "NOT_APPLICABLE"
            rec = PATCHES[pid_p]
            rows.append(
                {
                    "unit_id": uid,
                    "cohort_family": u["cohort_family"],
                    "site_id": u["site_id"],
                    "date": u["date"],
                    "sensor_branch": sensor,
                    "scene_id": sel["scene_id"],
                    "scene_date": sel["scene_date"],
                    "signed_lag_days": str(sel["signed_lag_days"]),
                    "lag_regime": sel["lag_regime"],
                    "selection_tier": sel["selection_tier"],
                    "cands_in_window": str(sel["cands_in_window"]),
                    "cands_qualifying": str(sel["cands_qualifying"]),
                    "discover_ok_min": str(sel["ok_min"]),
                    "discover_ok_mean": numfmt(sel["ok_mean"], 6),
                    "s1_orbit_pass": sel["s1_orbit_pass"],
                    "s1_rel_orbit": sel["s1_rel_orbit"],
                    "archive_npz_file": PFX + rec["archive"],
                    "patch_id_primary": pid_p,
                    "patch_id_secondary": pid_s,
                    "crs": rec["crs"],
                    "native_transform": rec["native_transform"],
                    "patch_col_start": str(rec["col0"]),
                    "patch_row_start": str(rec["row0"]),
                    "patch_width": str(rec["w"]),
                    "patch_height": str(rec["h"]),
                    "origin_x": f"{rec['origin_x']:.6f}",
                    "origin_y": f"{rec['origin_y']:.6f}",
                }
            )
    rows.sort(key=lambda r: (r["unit_id"], r["sensor_branch"]))
    return rows


def write_npz_archives():
    buckets = collections.defaultdict(dict)
    for pid in sorted(PATCHES):
        rec = PATCHES[pid]
        arc = rec["archive"]
        for k in sorted(rec["data"]):
            buckets[arc][f"{pid}__{k}"] = np.asarray(rec["data"][k], dtype=np.float64)
    out = []
    for arc in ("patches_s2_vswir.npz", "patches_s1_float.npz", "patches_ps.npz"):
        path = os.path.join(ART, PFX + arc)
        if os.path.exists(path):
            raise FileExistsError(f"refusing to overwrite {path}")
        np.savez_compressed(path, **buckets.get(arc, {}))
        out.append({"archive": arc, "path": path, "keys": len(buckets.get(arc, {}))})
    return out


def build_summary_rows(unit_rows, scene_rows, feat_rows, roster_meta, xcheck):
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

    for cf in COHORT_FAMILIES:
        add(
            "ROSTER_COHORT_FAMILY",
            cf,
            sum(1 for r in unit_rows if r["cohort_family"] == cf),
            "units",
            "units.csv",
            "full predeclared cohort_family enum",
        )
    for ct in COORD_TIERS:
        add(
            "ROSTER_COORD_TIER",
            ct,
            sum(1 for r in unit_rows if r["coord_tier"] == ct),
            "units",
            "units.csv",
            "full predeclared coord_tier enum",
        )
    for flag in (
        "has_pflux_biomass",
        "has_mk_biomass",
        "has_mk_lai",
        "has_mk_density6m2",
        "has_ct_biomass",
        "has_ct_lai",
    ):
        add(
            "ROSTER_LINKAGE_FLAG",
            flag,
            sum(1 for r in unit_rows if r[flag] == "True"),
            "units",
            "units.csv",
            "True count across 178 deduplicated units",
        )
    for p in roster_meta["ct_excluded_no_gps"]:
        add(
            "EXCLUSIONS",
            f"EXCLUDED_NO_GPS_WAYPOINT_{p}",
            1,
            "plots",
            "2015-06.gdb",
            f"{p} EXCLUDED_NO_GPS_WAYPOINT (no WCt waypoint in Garmin .gdb)",
        )
    for p, d in roster_meta["ct_sept_offset_lai_excluded"]:
        add(
            "EXCLUSIONS",
            f"CT_SEPT_OFFSET_LAI_NOTE_{p}_{d}",
            1,
            "rows",
            "STA 1W_LeafGroth_LAI_photo_2015.xlsx",
            f"{p} {d} is 8 days prior to CT_FINAL 2015-09-29; excluded to preserve 36 CT units",
        )
    add(
        "DEDUP_LOG",
        "MK_2017_DENSITY_DEDUP",
        roster_meta["mk_d17_unique_rows"],
        "unique_plot_dates",
        "STA34_Cattail Density_2017_2018.xlsx",
        f"deduplicated from {roster_meta['mk_d17_raw_rows']} raw JMP data rows",
    )

    for cf in COHORT_FAMILIES:
        for sb in SENSORS:
            for sid, _ in SUPPORTS:
                sub = [
                    r
                    for r in feat_rows
                    if r["cohort_family"] == cf
                    and r["sensor_branch"] == sb
                    and r["support_id"] == sid
                ]
                for st in SUPPORT_STATUSES:
                    add(
                        f"COVERAGE_{cf}_{sb}_{sid}",
                        st,
                        sum(1 for r in sub if r["support_status"] == st),
                        "unit_sensor_support_rows",
                        "features_c10_c20.csv",
                        "full predeclared support_status enum",
                    )
                for lr in LAG_REGIMES:
                    add(
                        f"LAG_REGIME_{cf}_{sb}_{sid}",
                        lr,
                        sum(1 for r in sub if r["lag_regime"] == lr),
                        "unit_sensor_support_rows",
                        "features_c10_c20.csv",
                        "full predeclared lag_regime enum",
                    )
    for ct in COVERAGE_TIERS:
        add(
            "ALL_COVERAGE_TIER",
            ct,
            sum(1 for r in feat_rows if r["coverage_tier"] == ct),
            "unit_sensor_support_rows",
            "features_c10_c20.csv",
            "full predeclared coverage_tier enum",
        )
    for ist in INDEX_STATUSES:
        add(
            "ALL_INDEX_STATUS",
            ist,
            sum(1 for r in feat_rows if r["index_status"] == ist),
            "unit_sensor_support_rows",
            "features_c10_c20.csv",
            "full predeclared index_status enum",
        )
    add(
        "GEE_BUDGET",
        "TOTAL_COMPUTEPIXELS_CALLS",
        FETCH_CALLS,
        "calls",
        "run_metadata.csv",
        f"budget <= {MAX_GEE_CALLS}; unique_windows={len(PATCHES)}",
    )
    add(
        "CROSS_CHECK_L2_R3",
        "S2_MATCHED_C10_COUNT",
        xcheck["n_s2_matched"],
        "rows",
        "phaseL2_r3_support_features.csv",
        f"max_abs_diff={xcheck['max_s2_diff']:.3e}",
    )
    add(
        "CROSS_CHECK_L2_R3",
        "PS_MATCHED_C10_COUNT",
        xcheck["n_ps_matched"],
        "rows",
        "phaseL2_r3_support_features.csv",
        f"max_abs_diff={xcheck['max_ps_diff']:.3e}",
    )
    rows.sort(key=lambda r: (r["scope"], r["metric"]))
    return rows


def build_input_manifest(roster_paths):
    specs = roster_paths + [
        (os.path.join(ART, "phaseL2_r3_support_features.csv"), "Frozen Phase L2 support features for C10 cross-check"),
        (os.path.join(ART, "phaseD_qualified_cohort_v3_ledger.csv"), "Allow-listed non-outcome coords for L2_r3 cross-check"),
        (os.path.join(ART, "phaseL0_units.csv"), "Allow-listed K2 coords for L2_r3 cross-check"),
        (os.path.join(ART, "phaseL1_r3_producer.py"), "Frozen L1 geometry/quality module"),
    ]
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
    unit_rows,
    scene_rows,
    feat_rows,
    tasks,
    synth,
    geom_stats,
    xcheck,
    before_snap,
    pycache_before,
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
        "roster",
        "exact_178_unique_units",
        "178 (27 PF + 115 MK + 36 CT)",
        f"{len(unit_rows)} ({sum(1 for u in unit_rows if u['cohort_family']=='PFLUX_TYPHA_SD')} PF + "
        f"{sum(1 for u in unit_rows if u['cohort_family'] in ('MK_BIOMASS','MK_OPTICAL_BRIDGE'))} MK + "
        f"{sum(1 for u in unit_rows if u['cohort_family']=='CT_STA1W_EXT')} CT)",
        len(unit_rows) == 178 and len({u["unit_id"] for u in unit_rows}) == 178,
    )
    v(
        "roster",
        "mk_and_ct_linkage_counts",
        "mk_bio=30, mk_lai=45, mk_den=90, ct_bio=18, ct_lai=32",
        f"mk_bio={sum(1 for u in unit_rows if u['has_mk_biomass']=='True')}, "
        f"mk_lai={sum(1 for u in unit_rows if u['has_mk_lai']=='True')}, "
        f"mk_den={sum(1 for u in unit_rows if u['has_mk_density6m2']=='True')}, "
        f"ct_bio={sum(1 for u in unit_rows if u['has_ct_biomass']=='True')}, "
        f"ct_lai={sum(1 for u in unit_rows if u['has_ct_lai']=='True')}",
        (
            sum(1 for u in unit_rows if u["has_mk_biomass"] == "True") == 30
            and sum(1 for u in unit_rows if u["has_mk_lai"] == "True") == 45
            and sum(1 for u in unit_rows if u["has_mk_density6m2"] == "True") == 90
            and sum(1 for u in unit_rows if u["has_ct_biomass"] == "True") == 18
            and sum(1 for u in unit_rows if u["has_ct_lai"] == "True") == 32
        ),
    )

    v(
        "quarantine",
        "zero_outcome_column_reads_and_forbidden_modules",
        "outcome_reads=0, dont_write_bytecode=True, authgee=False, torch=False",
        f"outcome_reads={OUTCOME_COLUMN_READS}, dont_write_bytecode={sys.dont_write_bytecode}, "
        f"authgee={'AuthGEE' in sys.modules or 'AuthGEESTAs34' in sys.modules}, "
        f"torch={'torch' in sys.modules}",
        (
            OUTCOME_COLUMN_READS == 0
            and sys.dont_write_bytecode is True
            and "AuthGEE" not in sys.modules
            and "AuthGEESTAs34" not in sys.modules
            and "torch" not in sys.modules
            and "phaseL2_r3_producer" not in sys.modules
        ),
    )

    if DRY_RUN:
        v(
            "gee",
            "dry_run_planned_windows_within_budget",
            f"<= {MAX_GEE_CALLS} planned, 0 live calls",
            f"planned={len(tasks)}, calls={FETCH_CALLS}",
            len(tasks) <= MAX_GEE_CALLS and FETCH_CALLS == 0,
        )
    else:
        v(
            "gee",
            "computepixels_budget_and_exact_dedup",
            f"0 < calls == unique_windows <= {MAX_GEE_CALLS}",
            f"calls={FETCH_CALLS}, unique_windows={len(PATCHES)}, tasks={len(tasks)}",
            0 < FETCH_CALLS == len(PATCHES) == len(tasks) <= MAX_GEE_CALLS,
        )

    v(
        "geometry",
        "shapely_vs_circle_rect_area_invariants",
        "max_norm_weight_diff <= 1e-6, chord_margin_excess <= 0",
        f"max_w_diff={geom_stats['max_norm_weight_diff']:.3e}, margin_ex={geom_stats['max_chord_margin_excess']:.3e}",
        geom_stats["max_norm_weight_diff"] <= 1e-6 and geom_stats["max_chord_margin_excess"] <= 0.0,
    )

    for s in synth:
        v("synthetic", f"{s['test_id']}: {s['desc']}", "True", s["ok"], s["ok"], s["detail"])

    if DRY_RUN:
        v(
            "cross_phase",
            "l2_r3_cross_check_skipped_in_dry_run",
            "dry-run mock patches",
            "skipped live L2_r3 check",
            True,
        )
    else:
        v(
            "cross_phase",
            "s2_c10_vs_phaseL2_r3_support_features",
            "n >= 1 and max_abs_diff <= 1e-6",
            f"n={xcheck['n_s2_matched']}, max_abs_diff={xcheck['max_s2_diff']:.3e}",
            xcheck["n_s2_matched"] >= 1 and xcheck["max_s2_diff"] <= 1e-6,
        )
        v(
            "cross_phase",
            "ps_c10_vs_phaseL2_r3_support_features",
            "n >= 1 and max_abs_diff <= 1e-6",
            f"n={xcheck['n_ps_matched']}, max_abs_diff={xcheck['max_ps_diff']:.3e}",
            xcheck["n_ps_matched"] >= 1 and xcheck["max_ps_diff"] <= 1e-6,
        )

    # Check schema hygiene: 0 UNKNOWN / blank / NaN / Inf in computed rows
    bad_tokens = {"UNKNOWN", "", "None", "nan", "NaN", "inf", "-inf", "Inf"}
    bad_hits = 0
    for r in feat_rows:
        if r["index_status"] == "COMPUTED" and r["support_status"].startswith("PASS"):
            sb = r["sensor_branch"]
            check_cols = (
                OPTICAL_SHARED_COLS + S2_ONLY_COLS
                if sb == "S2_VSWIR_10B"
                else (S1_ONLY_COLS if sb == "S1_SAR_IW" else OPTICAL_SHARED_COLS + PS_ONLY_COLS)
            )
            for col in check_cols:
                if str(r[col]) in bad_tokens:
                    bad_hits += 1
        for col in ("w_pass", "w_invalid", "w_rejected", "w_unresolved", "w_offgrid"):
            if str(r[col]) in bad_tokens:
                bad_hits += 1
    v(
        "schema",
        "zero_unknown_blank_nan_inf_in_computed_features",
        "0 hits across 1,068 rows",
        f"{bad_hits} hits across {len(feat_rows)} rows",
        len(feat_rows) == 1068 and bad_hits == 0,
    )
    max_wsum_dev = max(
        abs(
            float(r["w_pass"])
            + float(r["w_invalid"])
            + float(r["w_rejected"])
            + float(r["w_unresolved"])
            - 1.0
        )
        for r in feat_rows
    )
    max_offgrid_sel = max(
        (float(r["w_offgrid"]) for r in feat_rows if r["support_status"] != "NO_QUALIFYING_SCENE"),
        default=0.0,
    )
    v(
        "geometry",
        "weight_partition_closure_and_zero_offgrid",
        "max_wsum_dev <= 2e-9, max_offgrid <= 1e-9",
        f"max_wsum_dev={max_wsum_dev:.3e}, max_offgrid={max_offgrid_sel:.3e}",
        max_wsum_dev <= 2e-9 and max_offgrid_sel <= 1e-9,
    )

    cur_snap = snapshot_art()
    pre_frozen = {
        p: val for p, val in before_snap.items() if not os.path.basename(p).startswith(PFX)
    }
    n_pre_unch = sum(1 for p, val in pre_frozen.items() if cur_snap.get(p) == val)
    pres = preservation_rows(before_snap, cur_snap)
    n_mod = sum(1 for r in pres if r["status"] == "MODIFIED")
    n_del = sum(1 for r in pres if r["status"] == "DELETED")
    bad_add = [
        r["path"]
        for r in pres
        if r["status"] == "ADDED" and not os.path.basename(r["path"]).startswith(PFX)
    ]
    pycache_now = len(
        [
            f
            for f in os.listdir(os.path.join(ART, "__pycache__"))
            if os.path.isfile(os.path.join(ART, "__pycache__", f))
        ]
    )
    if DRY_RUN:
        ok_pres = (
            cur_snap == before_snap
            and n_pre_unch == len(pre_frozen) == 1080
            and pycache_now == pycache_before == 12
        )
        v(
            "preservation",
            "dry_run_zero_files_written_and_1080_unchanged",
            "1080/1080 unchanged, added=0, pycache=12",
            f"{n_pre_unch}/{len(pre_frozen)} unchanged, added={len(cur_snap)-len(before_snap)}, pycache={pycache_now}",
            ok_pres,
        )
    else:
        ok_pres = (
            n_pre_unch == len(pre_frozen) == 1080
            and n_mod == 0
            and n_del == 0
            and len(bad_add) == 0
            and pycache_now == pycache_before == 12
        )
        v(
            "preservation",
            "preexisting_1080_files_unchanged_and_pycache_12",
            "1080/1080 unchanged, mod=0, del=0, bad_add=0, pycache=12",
            f"{n_pre_unch}/{len(pre_frozen)} unchanged, mod={n_mod}, del={n_del}, bad_add={len(bad_add)}, pycache={pycache_now}",
            ok_pres,
        )
    return rows


def build_protocol_md(utc_start, producer_sha, unit_rows, feat_rows, arcs):
    return "\n".join(
        [
            "# Phase L3b-2a Protocol: Bounded Multi-Sensor Extraction & Cohort Harmonization",
            "",
            f"- **Prefix:** `{PFX}`",
            f"- **Provenance Tier:** `{PROVENANCE_TIER}`",
            f"- **UTC Started:** `{utc_start}`",
            f"- **Producer:** `{PFX}producer.py` (SHA-256 `{producer_sha}`)",
            f"- **Python:** `{sys.executable}` (`dont_write_bytecode={sys.dont_write_bytecode}`)",
            f"- **Packages:** `numpy={np.__version__}`, `pyproj={pyproj.__version__}`, `shapely={shapely.__version__}`",
            f"- **Quarantine:** `outcome_column_reads={OUTCOME_COLUMN_READS}`, `auth_json_files_touched=0`, `authgee_imported=False`, `torch_imported=False`",
            f"- **Roster (`{len(unit_rows)}` units):** `27 PFLUX_TYPHA_SD` + `115 MK (30 biomass + 45 LAI + 90 density6m2)` + `36 CT_STA1W_EXT (18 CT_FINAL + 18 CT_LAI_NOV; CT19/20 excluded no GPS)`",
            f"- **Bounded GEE Extraction:** `ee.Initialize(project='stas16to19')`, `computePixels_calls={FETCH_CALLS}` (`<= {MAX_GEE_CALLS}`), `unique_windows={len(PATCHES)}`, `archives={len(arcs)}`",
            f"- **Supports:** `C10` (`r=10m`, primary) and `C20` (`r=20m`, sensitivity) across `{len(feat_rows)}` unit-sensor-support rows",
            "",
        ]
    )


def main():
    t0 = time.time()
    utc_start = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    before_snap = snapshot_art()
    pycache_dir = os.path.join(ART, "__pycache__")
    pycache_before = len(
        [f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))]
    )
    producer_path = os.path.abspath(__file__)
    producer_sha = before_snap[os.path.relpath(producer_path, ART)][0]

    if not DRY_RUN:
        for fn in OUTPUT_FILES:
            fp = os.path.join(ART, PFX + fn)
            if os.path.exists(fp):
                raise FileExistsError(f"Refusing to overwrite existing {fp}")
        open_progress_log(os.path.join(ART, PFX + "progress.log"))

    roster_paths = [
        (os.path.join(ART, "phaseA_master_groundtruth.csv"), "PFLUX Typha site-date identifiers"),
        (os.path.join(ART, "phaseA_master_coordinate_evidence.csv"), "PFLUX quadrat primary/fallback coords"),
        (os.path.join(ART, "phaseD_additional_biomass_target_candidates.csv"), "MK_SECOND/MK_THIRD/CT_FINAL plot-dates"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/STA34 WQ & Well Coordinates.csv"), "MK1..MK15 station coords"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_LeafGrowth_LAI_Photo_2016_2017.xlsx"), "MK LAI-2200 Plot/Date only"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_Cattail Density_2016_2017.xlsx"), "MK 2016 density Plot/Date only"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2017 Wet Season/STA34_Cattail Density_2017_2018.xlsx"), "MK 2017 density Plot/Date only (dedup)"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA34 Cell2A_2015_2018/2015 Wet Season/1st Monitoring/GPS Data File/2015-06.gdb"), "CT1..CT18 Garmin GDB waypoints"),
        (os.path.join(DOCS_ROOT, "Data/Data/STA1W Cell2A_Monitoring Data/Cattail Density/STA 1W_LeafGroth_LAI_photo_2015.xlsx"), "CT LAI-2200 Plot/Date only"),
    ]

    try:
        log(f"Phase L3b-2a starting (dry_run={DRY_RUN}, pre_snap={len(before_snap)}, pycache={pycache_before})")
        units, roster_meta = build_roster()
        log(
            f"Roster built: {len(units)} unique units "
            f"(PF={roster_meta['n_pflux']}, MK={roster_meta['n_mk_total']}, CT={roster_meta['n_ct_total']})"
        )
        selections = discover_all_scenes(units)
        cache_projections(units, selections)
        tasks, unit_patch_map = plan_and_fetch_patches(units, selections)

        geom_stats = {"max_norm_weight_diff": 0.0, "max_chord_margin_excess": -1.0}
        unit_rows = build_unit_rows(units)
        scene_rows = build_scene_manifest_rows(units, selections, unit_patch_map)
        feat_rows = build_feature_rows(units, selections, unit_patch_map, geom_stats)
        synth = run_synthetic_checks()
        xcheck = (
            {"n_s2_matched": 0, "max_s2_diff": 0.0, "n_ps_matched": 0, "max_ps_diff": 0.0}
            if DRY_RUN
            else cross_check_l2(unit_patch_map, selections)
        )
        sum_rows = build_summary_rows(unit_rows, scene_rows, feat_rows, roster_meta, xcheck)
        inp_rows = build_input_manifest(roster_paths)

        log(
            f"Built tables: units={len(unit_rows)}, scenes={len(scene_rows)}, "
            f"features={len(feat_rows)}, summary={len(sum_rows)}; "
            f"geom max_w_diff={geom_stats['max_norm_weight_diff']:.3e}"
        )

        if not DRY_RUN:
            arcs = write_npz_archives()
            write_csv("units.csv", list(unit_rows[0].keys()), unit_rows)
            write_csv("scene_manifest.csv", list(scene_rows[0].keys()), scene_rows)
            write_csv("features_c10_c20.csv", FEATURE_FIELDS, feat_rows)
            write_csv("summary.csv", list(sum_rows[0].keys()), sum_rows)
            write_csv("input_manifest.csv", list(inp_rows[0].keys()), inp_rows)
            proto_path = os.path.join(ART, PFX + "protocol.md")
            with open(proto_path, "w", encoding="utf-8") as fh:
                fh.write(build_protocol_md(utc_start, producer_sha, unit_rows, feat_rows, arcs))
            log(f"Wrote 3 NPZ archives, 5 CSVs, and protocol.md")
        else:
            arcs = []
    finally:
        if not DRY_RUN:
            close_progress_log()

    val_rows = build_validation_rows(
        unit_rows,
        scene_rows,
        feat_rows,
        tasks,
        synth,
        geom_stats,
        xcheck,
        before_snap,
        pycache_before,
    )
    n_pass = sum(1 for r in val_rows if r["result"] == "PASS")
    n_fail = len(val_rows) - n_pass
    elapsed = time.time() - t0
    utc_end = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

    if DRY_RUN:
        sys.stdout.write(
            f"DRY_RUN PASS={n_pass} FAIL={n_fail} total={len(val_rows)} | "
            f"units={len(unit_rows)} planned_windows={len(tasks)} | "
            f"outcome_reads={OUTCOME_COLUMN_READS} | elapsed={elapsed:.2f}s peak_rss={peak_rss_mb():.1f}MB\n"
        )
        for r in val_rows:
            sys.stdout.write(f"  [{r['result']}] {r['section']}/{r['check']}: {r['observed']}\n")
        return 1 if n_fail else 0

    write_csv("validation.csv", ["section", "check", "expected", "observed", "result", "detail"], val_rows)
    cur_snap = snapshot_art()
    pre_frozen = {
        p: val for p, val in before_snap.items() if not os.path.basename(p).startswith(PFX)
    }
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
        ("roster_units", str(len(unit_rows))),
        ("scene_manifest_rows", str(len(scene_rows))),
        ("features_c10_c20_rows", str(len(feat_rows))),
        ("total_computepixels_calls", str(FETCH_CALLS)),
        ("unique_fetched_windows", str(len(PATCHES))),
        ("discovery_batch_rpcs", str(DISCOVERY_RPC_CALLS)),
        ("outcome_column_reads", str(OUTCOME_COLUMN_READS)),
        ("auth_json_files_touched", "0"),
        ("authgee_imported", "False"),
        ("torch_imported", "False"),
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
        [
            "path",
            "sha256_before",
            "size_before_bytes",
            "sha256_after",
            "size_after_bytes",
            "status",
            "scope_note",
        ],
        pres_rows,
    )

    non_manifest = sorted(
        f
        for f in os.listdir(ART)
        if f.startswith(PFX)
        and f != PFX + "output_manifest.csv"
        and os.path.isfile(os.path.join(ART, f))
    )
    assert len(non_manifest) == 14, (len(non_manifest), non_manifest)
    out_man = []
    for fn in non_manifest:
        fp = os.path.join(ART, fn)
        out_man.append(
            {
                "path": fp,
                "sha256": sha256_of(fp),
                "size_bytes": str(os.path.getsize(fp)),
                "role": (PFX + "progress_log" if fn.endswith("progress.log") else PFX + "output"),
                "availability": "PRESENT",
            }
        )
    write_csv("output_manifest.csv", ["path", "sha256", "size_bytes", "role", "availability"], out_man)

    final_snap = snapshot_art()
    added = sorted(set(final_snap) - set(before_snap))
    assert len(added) == 14, (len(added), added)
    assert all(os.path.basename(p).startswith(PFX) for p in added)
    assert all(final_snap[p] == before_snap[p] for p in before_snap)
    pycache_after = len(
        [f for f in os.listdir(pycache_dir) if os.path.isfile(os.path.join(pycache_dir, f))]
    )
    assert pycache_after == pycache_before == 12, (pycache_after, pycache_before)

    sys.stdout.write(
        f"PHASE L3B-2A COMPLETE: PASS={n_pass} FAIL={n_fail} | "
        f"units={len(unit_rows)} calls={FETCH_CALLS} unique_windows={len(PATCHES)} | "
        f"l2_s2={xcheck['n_s2_matched']}({xcheck['max_s2_diff']:.2e}) "
        f"l2_ps={xcheck['n_ps_matched']}({xcheck['max_ps_diff']:.2e}) | "
        f"pre={n_pre_unch}/{len(pre_frozen)} pycache={pycache_after} elapsed={elapsed:.2f}s\n"
    )
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
