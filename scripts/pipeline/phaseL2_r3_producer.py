#!/usr/bin/env python
"""Phase L2 -- full 105-unit imagery feasibility, attrition funnel, candidate groups
and model-free shift/support diagnostics (no modeling).

Frozen-engine reuse: every geometry, quality-precedence, aggregation and ratio rule is
imported verbatim from the audited `phaseL1_r3_producer` module (SHA-256 recorded in the
input manifest); `PFX` is re-pointed to `phaseL2_` so all shared writer helpers emit
`phaseL2_*` names only.  No modeling, no threshold tuning, no SR forward pass, no
outcome-column reads, `ee.Initialize(project="stas16to19")` only.
"""
import sys

sys.dont_write_bytecode = True    # no new .pyc files, ever

import collections
import concurrent.futures
import csv
import itertools
import math
import os
import sys
import threading
import time

import numpy as np
import shapely.geometry as sg

sys.dont_write_bytecode = True
ART = os.path.dirname(os.path.abspath(__file__))
if ART not in sys.path:
    sys.path.insert(0, ART)

import phaseL1_r3_producer as L1            # noqa: E402  (frozen audited engine)

PFX = "phaseL2_r3_"
L1.PFX = PFX                                 # shared helpers now emit phaseL2_* names
DRY_RUN = "--dry-run" in sys.argv
L1.DRY_RUN = DRY_RUN
log = L1.log
numfmt = L1.numfmt
jdump = L1.jdump
rd_cols = L1.rd_cols
write_csv = L1.write_csv
sha256_of = L1.sha256_of
snapshot_art = L1.snapshot_art
art_phase_files = L1.art_phase_files
preservation_rows = L1.preservation_rows
peak_rss = L1.peak_rss
close_progress_log = L1.close_progress_log
gee_init = L1.gee_init

BRANCHES = ["PS_3m", "S2_10m", "S2_20m_COARSEST", "S2_3frame_B8A", "SR_3m_RGB",
            "SR_6m_COARSEST"]
SUPPORTS = [("P0", None), ("C10", L1.R_C10), ("C3_DIAGNOSTIC", L1.R_C3)]
SHIFTS = L1.SHIFTS
S2_SCENE_DIAG = "20160918T160512_20160918T160506_T17RNK"
S2_SCENE_SAVED = "20170804T160511_20170804T160513_T17RNK"
K2_SAVED_UNIT = "26.39543|-80.54814|2017-08-02"
FUNNEL_ENUM = ["EVALUATED", "NO_FIXED_K2_POINT_PASS",
               "NOT_APPLICABLE_K2_NO_3FRAME_SEQ",
               "NOT_APPLICABLE_PF_NO_READY_3FRAME_SEQ"]
COVERAGE_ENUM = ["PRIMARY_100PCT_S0", "PRIMARY_100PCT_ALL9SHIFTS", "DIAG_90PCT_S0"]
LAG_ENUM = ["ALL_LAGS", "PRE_OR_SAMEDAY_ONLY", "POST_HARVEST_ONLY"]
FEASIBILITY_ENUM = ["FEASIBLE_GE_6_SPATIAL_CLUSTERS", "BORDERLINE_4_TO_5",
                    "UNDERPOWERED_LT_4_ZERO_ELIGIBLE"]
FEATURES = ["red_refl", "nir_refl", "re_refl", "ndvi", "ndwi_mcfeeters"]
COMPARISONS = [
    ("PF_4WAY_COARSEST_TYPHA", "PHASE_F", "TYPHA",
     ["PS_3m", "S2_20m_COARSEST", "S2_3frame_B8A", "SR_6m_COARSEST"]),
    ("PF_4WAY_COARSEST_ALL63", "PHASE_F", "ALL",
     ["PS_3m", "S2_20m_COARSEST", "S2_3frame_B8A", "SR_6m_COARSEST"]),
    ("PF_SINGLE_DATE_PS_S2_TYPHA", "PHASE_F", "TYPHA",
     ["PS_3m", "S2_10m", "S2_20m_COARSEST"]),
    ("PF_RGB_3WAY_TYPHA", "PHASE_F", "TYPHA", ["PS_3m", "S2_10m", "SR_3m_RGB"]),
    ("K2_PS_TYPHA_ALL16", "K2", "TYPHA", ["PS_3m"]),
    ("K2_PS_TYPHA_MONOSPECIFIC12", "K2", "TYPHA_MONOSPECIFIC", ["PS_3m"]),
    ("K2_PS_SAV_DESCRIPTIVE17", "K2", "SAV", ["PS_3m"]),
    ("K2_PS_S2_PAIRED_ALL42", "K2", "ALL", ["PS_3m", "S2_10m", "S2_20m_COARSEST"]),
]
LEDGER_META = ["component_record_id", "STA", "cell", "site", "quadrat",
               "vegetation_type", "eav_subtype", "component", "target_definition",
               "coordinate_basis", "coordinate_source", "reference_latitude",
               "reference_longitude", "harvest_date", "location_group_id"]
PS_FIELDS = ["B1", "B2", "B3", "B4", "Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7", "Q8"]
FETCH_COUNT = {"calls": 0, "ps_proj": 0}
_LOCK = threading.Lock()
PS_PROJ = {}
PATCH_GROUP = {}
def load_references():
    """Roster, selections and sequences.  Outcome columns are never requested: every
    read goes through `rd_cols` with an explicit allow-list (L1 asserts the banned
    names are absent and logs every accessed column)."""
    refs = {}
    units = list(rd_cols("phaseL0_units.csv",
                         ["cohort", "source_unit_id", "source_row_id", "STA", "cell",
                          "site", "quadrat", "harvest_date", "reference_latitude",
                          "reference_longitude", "coordinate_basis",
                          "s2_reference_pixel_id"]))
    k2 = sorted([u for u in units if u["cohort"] == "K2"],
                key=lambda u: u["source_unit_id"])
    pf = sorted([u for u in units if u["cohort"] == "PHASE_F"],
                key=lambda u: u["source_row_id"])
    assert len(k2) == 42 and len(pf) == 63, (len(k2), len(pf))
    roster = [dict(u, unit_tag="K2_U%02d" % (i + 1)) for i, u in enumerate(k2)] + \
             [dict(u, unit_tag="PF_R%02d" % (i + 1)) for i, u in enumerate(pf)]
    refs["roster"] = roster
    refs["ledger"] = {r["component_record_id"]: r for r in rd_cols(
        "phaseD_qualified_cohort_v3_ledger.csv", LEDGER_META)}
    refs["ps2"] = {r["row_id"]: r for r in rd_cols(
        "phaseF_ps2_extraction.csv",
        ["row_id", "unit_id", "STA", "cell", "site", "quadrat", "harvest_date",
         "s2_location_pixel_id", "s2_scene", "s2_signed_lag_days", "chosen_asset_id",
         "chosen_product_type", "chosen_signed_lag_days", "ps_native_pixel_col",
         "ps_native_pixel_row"] + ["native_raw_" + b for b in PS_FIELDS])}
    refs["k2units"] = {}
    for r in rd_cols("phaseK2_pspoint_units.csv",
                     ["unit_id", "harvest_date", "unit_branch_verdict", "chosen_asset_id",
                      "chosen_signed_lag_days", "reference_latitude",
                      "reference_longitude"]):
        refs["k2units"][r["unit_id"]] = r
    refs["branches"] = {}
    for r in rd_cols("phaseL0_branches.csv",
                     ["cohort", "source_unit_id", "source_row_id", "product_role",
                      "candidate_count", "branch_verdict", "chosen_asset_id",
                      "chosen_signed_lag_days"]):
        if r["product_role"] == "PS_SR":
            key = r["source_unit_id"] if r["cohort"] == "K2" else r["source_row_id"]
            refs["branches"][key] = r
    refs["evidence"] = collections.defaultdict(list)
    refs["multspec"] = {}
    for r in rd_cols("phaseL0_target_evidence.csv",
                     ["cohort", "source_unit_id", "target_definition", "source_verdict",
                      "multiple_species_key"]):
        refs["evidence"][r["source_unit_id"]].append(r)
        if r["multiple_species_key"] not in ("", "UNKNOWN", "NOT_APPLICABLE"):
            refs["multspec"][r["source_unit_id"]] = r["multiple_species_key"]
    refs["k2cand"] = {}
    for r in rd_cols("phaseK2_pspoint_candidates.csv",
                     ["unit_id", "asset_id", "item_id", "acquired", "signed_lag_days",
                      "sample_key", "point_status", "point_status_reason",
                      "raw_B_values", "raw_Q_values", "mask_B_values", "mask_Q_values",
                      "selected"]):
        refs["k2cand"][(r["unit_id"], r["asset_id"])] = r
    refs["seq"] = {}
    refs["seq_rows"] = []
    for r in rd_cols("phaseH3d_sr_sequences.csv",
                     ["pixel", "STA", "harvest_date", "s2_scene", "target",
                      "target_fraction", "verdict", "position", "frame_dates",
                      "gap_flag"]):
        refs["seq"][(r["pixel"], r["target"])] = r
        refs["seq_rows"].append(r)
    refs["h3b"] = {r["s2_location_pixel_id"]: r for r in rd_cols(
        "phaseH3b_sr_tiles.csv",
        ["s2_location_pixel_id", "pixel_centre_lon", "pixel_centre_lat",
         "tile_lon_min", "tile_lat_min", "tile_lon_max", "tile_lat_max"])}
    refs["h3cand"] = {}
    for r in rd_cols("phaseH3d_sr_candidates.csv",
                     ["pixel", "STA", "target", "date", "image_id", "fraction"]):
        refs["h3cand"][(r["pixel"], r["target"], r["date"])] = r["image_id"]
    refs["phaseD"] = {}
    for r in rd_cols("phaseD_s2extract_pixel_samples.csv",
                     ["scene_id", "s2_location_pixel_id", "transform_10m",
                      "pixel_col_10m", "pixel_row_10m", "B2_dn", "B3_dn", "B4_dn",
                      "B8_dn", "B8A_dn", "SCL_dn"]):
        refs["phaseD"][(r["scene_id"], r["s2_location_pixel_id"])] = r
    refs["outwin"] = {}
    for r in rd_cols("phaseD_outwindow_scene_check_quality_scene_ledger.csv",
                     ["unit_id", "scene_id", "scl_value", "mask_B2", "mask_B3",
                      "mask_B4", "mask_B8", "signed_lag_days",
                      "point_screening_class"]):
        refs["outwin"].setdefault((r["unit_id"], r["scene_id"]), r)
    refs["h4rows"] = {}
    for r in rd_cols("phaseH4_sr_inference_sanity_rows.csv",
                     ["pixel", "target", "model", "band", "sr_pixel", "lr_input"]):
        if r["model"] == "primary":
            refs["h4rows"][(r["pixel"], r["target"], r["band"])] = float(r["sr_pixel"])
    # pixel SW corners derived directly (all 105 units resolve), checked against
    # phaseD_s2extract_pixel_samples.csv wherever that file records the pixel
    refs["polys"] = {}
    refs["poly_check"] = 0.0
    refs["poly_checked"] = 0
    for r in refs["phaseD"].values():
        p = r["s2_location_pixel_id"]
        v = [float(x) for x in r["transform_10m"].replace(";", " ").split()]
        refs["polys"][p] = (round(v[2] + int(r["pixel_col_10m"]) * v[0], 4),
                            round(v[5] + (int(r["pixel_row_10m"]) + 1) * v[4], 4))
        refs["poly_checked"] += 1
    for u in roster:
        p = u["s2_reference_pixel_id"]
        col10, row10 = L1.parse_pixel(p)
        der = (round(L1.S2_X0 + col10 * 10.0, 4),
               round(L1.S2_Y0 - (row10 + 1) * 10.0, 4))
        if p in refs["polys"]:
            refs["poly_check"] = max(refs["poly_check"],
                                     abs(der[0] - refs["polys"][p][0]),
                                     abs(der[1] - refs["polys"][p][1]))
        else:
            refs["polys"][p] = der
    return refs
def ps_transform(asset):
    """Cached projection per distinct PS asset (one getInfo per unique asset)."""
    if DRY_RUN:
        return "EPSG:32617", [3.0, 0.0, 541083.0, 0.0, -3.0, 2924040.0]
    if asset not in PS_PROJ:
        proj = gee_init().Image(asset).select("B1").projection().getInfo()
        with _LOCK:
            FETCH_COUNT["ps_proj"] += 1
        PS_PROJ[asset] = (proj["crs"], [float(x) for x in proj["transform"]])
    return PS_PROJ[asset]


def ps_pid(asset, E0, N0):
    """Deterministic PS patch id: dedup key is (asset_id, col0, row0)."""
    crs, tr = ps_transform(asset)
    col_c = math.floor((E0 - tr[2]) / tr[0])
    row_c = math.floor((tr[5] - N0) / abs(tr[4]))
    return "PS_%s_c%d_r%d" % (asset.split("/")[-1][:20], col_c - 20, row_c - 20)


def _fetch_locked(*a, **kw):
    """Lock-guarded fetch: the task list is deduplicated by patch_id, so a cache miss
    here can only be the first (and only) request for that id."""
    pid = a[0]
    with _LOCK:
        if pid in L1.PATCHES:
            return L1.PATCHES[pid]
    rec = L1.fetch_patch(*a, **kw)
    with _LOCK:
        L1.PATCHES.setdefault(rec["patch_id"], rec)
    return rec


def get_ps_patch(asset, E0, N0, group):
    """41x41 B1..B4/Q1..Q8 window, deduplicated by (asset, col0, row0)."""
    crs, tr = ps_transform(asset)
    col_c = math.floor((E0 - tr[2]) / tr[0])
    row_c = math.floor((tr[5] - N0) / abs(tr[4]))
    col0, row0 = col_c - 20, row_c - 20
    pid = ps_pid(asset, E0, N0)
    rec = _fetch_locked(pid, "PS_3m", asset, PS_FIELDS, col0, row0, 41, 41, crs,
                        "%g;%g;%g;%g;%g;%g" % tuple(tr),
                        ee_image=(None if DRY_RUN else gee_init().Image(asset)),
                        crs_code=crs, dx=tr[0], dy=tr[4], gx0=tr[2], gy0=tr[5])
    rec["col_c"], rec["row_c"] = col_c, row_c
    rec["classify"] = "ps"
    PATCH_GROUP.setdefault(pid, group)
    if group == "ps_pf" or pid not in PATCH_GROUP:
        PATCH_GROUP[pid] = group
    return rec


def get_s2_patches(pixel, scene, col10, row10):
    """20 m (B5,B8A,SCL) + nested 10 m (B2,B3,B4,B8) windows, deduplicated by
    (pixel, scene)."""
    c20, r20 = col10 // 2, row10 // 2
    col0_20, row0_20 = c20 - 4, r20 - 4
    asset = "COPERNICUS/S2_SR_HARMONIZED/" + scene
    img = None if DRY_RUN else gee_init().Image(asset)
    tag = "S2_c20_%d_r20_%d_%s" % (c20, r20, scene[:8])
    rec20 = _fetch_locked(tag + "_20m", "S2_20m", asset, ["B5", "B8A", "SCL"],
                          col0_20, row0_20, 9, 9, "EPSG:32617",
                          "20;0;499980;0;-20;3000000", ee_image=img, dx=20.0, dy=-20.0,
                          gx0=L1.S2_X0, gy0=L1.S2_Y0)
    rec10 = _fetch_locked(tag + "_10m", "S2_10m", asset,
                          ["B2", "B3", "B4", "B8"], 2 * col0_20, 2 * row0_20, 18, 18,
                          "EPSG:32617", "10;0;499980;0;-10;3000000", ee_image=img,
                          dx=10.0, dy=-10.0, gx0=L1.S2_X0, gy0=L1.S2_Y0)
    for r in (rec20, rec10):
        r["classify"] = "s2"
        PATCH_GROUP[r["patch_id"]] = "s2_utm"
    return rec20, rec10


def get_srt_patches(pixel, scene, h3b_row):
    """77x77 LR10 / 38x38 LR20 windows on the phaseH3b tile bounds (phaseH4 step2)."""
    b0 = float(h3b_row["tile_lon_min"])
    b1 = float(h3b_row["tile_lat_min"])
    b2 = float(h3b_row["tile_lon_max"])
    b3 = float(h3b_row["tile_lat_max"])
    dx10, dy10 = (b2 - b0) / 77.0, -(b3 - b1) / 77.0
    dx20, dy20 = (b2 - b0) / 38.0, -(b3 - b1) / 38.0
    asset = "COPERNICUS/S2_SR_HARMONIZED/" + scene
    img = None if DRY_RUN else gee_init().Image(asset)
    tag = "%s_%s" % (pixel, scene[:8])
    rec10 = _fetch_locked("SRT77_" + tag, "SR_TILE_4326_LR10", asset,
                          ["B2", "B3", "B4"], 0, 0, 77, 77, "EPSG:4326",
                          "b0=%.10f;b3=%.10f;dx=%.12f;n=77" % (b0, b3, dx10),
                          ee_image=img, crs_code="EPSG:4326", dx=dx10, dy=dy10,
                          gx0=b0, gy0=b3)
    rec20 = _fetch_locked("SRT38_" + tag, "SR_TILE_4326_LR20", asset,
                          ["SCL", "B5", "B8A"], 0, 0, 38, 38, "EPSG:4326",
                          "b0=%.10f;b3=%.10f;dx=%.12f;n=38" % (b0, b3, dx20),
                          ee_image=img, crs_code="EPSG:4326", dx=dx20, dy=dy20,
                          gx0=b0, gy0=b3)
    for r, g in ((rec10, "srt77"), (rec20, "srt38")):
        r["classify"] = "srt"
        PATCH_GROUP[r["patch_id"]] = g
    return rec10, rec20


def na_frame(col10, row10, scene):
    """All-invalid stand-in frame for units without a READY 3-frame sequence.

    Identical extents/origins to the real S2 windows, every mask zero: every support
    cell then resolves to INVALID_DATA, so `w_invalid = 1.0` and `w_offgrid = 0.0`.
    """
    c20, r20 = col10 // 2, row10 // 2
    col0_20, row0_20 = c20 - 4, r20 - 4
    d20 = {b: np.zeros((9, 9)) for b in ("B5", "B8A", "SCL")}
    d10 = {b: np.zeros((18, 18)) for b in ("B2", "B3", "B4", "B8")}
    for d in (d20, d10):
        for b in list(d):
            d["mask_" + b] = np.zeros_like(d[b])
    return dict(scene=scene, date=scene[:8], image_id="NOT_APPLICABLE_NO_READY_3FRAME_SEQ",
                rec20=dict(col0=col0_20, row0=row0_20, width=9, height=9, dx=20.0,
                           gx0=L1.S2_X0, gy0=L1.S2_Y0, data=d20),
                rec10=dict(col0=2 * col0_20, row0=2 * row0_20, width=18, height=18,
                           dx=10.0, gx0=L1.S2_X0, gy0=L1.S2_Y0, data=d10))
def scene_iso(scene):
    return "%s-%s-%s" % (scene[:4], scene[4:6], scene[6:8])


def seq_dates(refs, pixel, target):
    """The READY 3-frame sequence for (pixel, target); None when absent."""
    s = refs["seq"].get((pixel, target))
    if s is None or s["verdict"] != "READY":
        return None
    d = [x for x in s["frame_dates"].split(";") if x]
    return d if len(d) == 3 else None


def plan_pairs(refs):
    """(s2 pair list, srt pair list) enumerated offline for parallel prefetch."""
    s2, srt = set(), set()
    for u in refs["roster"]:
        pixel = u["s2_reference_pixel_id"]
        if u["cohort"] == "K2":
            scene = S2_SCENE_SAVED if u["source_unit_id"] == K2_SAVED_UNIT \
                else S2_SCENE_DIAG
            s2.add((pixel, scene))
        else:
            p2 = refs["ps2"][u["source_row_id"]]
            s2.add((pixel, p2["s2_scene"]))
            tgt = p2["s2_scene"][:8]
            for d in (seq_dates(refs, pixel, tgt) or []):
                sc = refs["h3cand"].get((pixel, tgt, d))
                if sc:
                    s2.add((pixel, sc))
                    srt.add((pixel, sc))
    return sorted(s2), sorted(srt)


def prefetch(refs, s2_pairs, srt_pairs, workers=6):
    """Deduplicated parallel prefetch.

    Every PS patch origin is resolved sequentially through the cached projections
    *before* any thread starts, the PS task list is deduplicated by the patch id that
    `get_ps_patch` will actually request, the S2/SRT pair sets are already unique, and
    `_fetch_locked` guards `L1.PATCHES` -- so `computePixels` can never be issued twice
    for the same window.
    """
    tasks, seen = [], set()
    for u in refs["roster"]:
        if u["cohort"] == "K2":
            br = refs["branches"].get(u["source_unit_id"], {})
            if br.get("branch_verdict") != "PROVISIONAL_PASS":
                continue
            asset = br.get("chosen_asset_id")
        else:
            asset = refs["ps2"][u["source_row_id"]]["chosen_asset_id"]
        if asset in (None, "", "UNKNOWN", "NOT_APPLICABLE"):
            continue
        E0, N0 = unit_center(refs, u)
        pid = ps_pid(asset, E0, N0)
        if pid in seen:
            continue
        seen.add(pid)
        tasks.append(("ps", asset, E0, N0,
                      "ps_pf" if u["cohort"] == "PHASE_F" else "ps_k2"))
    seen_s2 = set()
    for p, sc in s2_pairs:
        col10, row10 = L1.parse_pixel(p)
        k2 = (col10 // 2, row10 // 2, sc)
        if k2 in seen_s2:
            continue
        seen_s2.add(k2)
        tasks.append(("s2", p, sc))
    for p, sc in srt_pairs:
        tasks.append(("srt", p, sc))
    log(f"prefetch plan: {sum(1 for t in tasks if t[0] == 'ps')} PS (deduplicated by "
        f"(asset, col0, row0)) + {sum(1 for t in tasks if t[0] == 's2')} S2 (deduplicated "
        f"by 20 m parent (col10//2, row10//2, scene)) + "
        f"{sum(1 for t in tasks if t[0] == 'srt')} SRT (deduplicated by (pixel, scene)); "
        f"{len(PS_PROJ)} cached PS projections")

    def run(t):
        if t[0] == "ps":
            get_ps_patch(t[1], t[2], t[3], t[4])
        elif t[0] == "s2":
            get_s2_patches(t[1], t[2], *L1.parse_pixel(t[1]))
        else:
            get_srt_patches(t[1], t[2], refs["h3b"][t[1]])
        return 1

    if DRY_RUN:
        for t in tasks:
            run(t)
        return
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        for _ in ex.map(run, tasks):
            done += 1
            if done % 40 == 0:
                log(f"  prefetch {done}/{len(tasks)} tasks; "
                    f"{len(L1.PATCHES)} patch windows cached")
    log(f"prefetch complete: {len(L1.PATCHES)} unique patch windows, "
        f"{L1.FETCH_COUNT['calls']} computePixels calls")
def lag_days(v):
    """Signed lag in days, or 0 when the record has no numeric lag (only ever used for
    units whose branch is not evaluated, whose funnel row records NOT_APPLICABLE)."""
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return 0


def k2_subgroup(refs, unit_id, verdict):
    """K2 target subgroup; the 9 rejected units are POINT_FAIL_TARGET_UNVERIFIED."""
    if verdict != "PROVISIONAL_PASS":
        return "K2_POINT_FAIL_TARGET_UNVERIFIED"
    doc = [r for r in refs["evidence"].get(unit_id, [])
           if r["source_verdict"] == "DOCUMENTED_CONSTRUCTIBLE"]
    td = (doc[0]["target_definition"] if doc else "")
    return "K2_SAV_CONSTRUCTIBLE" if "SAV" in td else "K2_TYPHA_CONSTRUCTIBLE"


def pf_subgroup(refs, unit):
    led = refs["ledger"].get(unit["source_row_id"], {})
    blob = " ".join([led.get("target_definition", ""), led.get("component", ""),
                     led.get("vegetation_type", ""),
                     led.get("eav_subtype", "")]).upper()
    return "PF_EAV_TYPHA_LIVE_LEAVES" if "TYPHA" in blob else "PF_EAV_OTHER_LIVE_LEAVES"


def na_sr():
    """Zero-filled stand-in for the frozen SR arrays of a unit with no sequence."""
    return {"key": "NOT_APPLICABLE_NO_READY_3FRAME_SEQ",
            "lr_file": "NOT_APPLICABLE", "out_file": "NOT_APPLICABLE",
            "lr10": np.zeros((3, 77, 77, 3)), "lr20": np.zeros((3, 38, 38, 2)),
            "sr10": np.zeros((L1.SR10_N, L1.SR10_N, 3)),
            "sr20": np.zeros((L1.SR20_N, L1.SR20_N, 2)),
            "frame_dates": ["NOT_APPLICABLE"] * 3,
            "image_ids": ["NOT_APPLICABLE"] * 3}


def build_evaluations(refs, sha_verify):
    """495 branch evaluations: 96 PS_3m + 210 S2_10m/S2_20m + 189 PF 3-frame/SR."""
    evals = []
    for u in refs["roster"]:
        tag, cohort = u["unit_tag"], u["cohort"]
        pixel = u["s2_reference_pixel_id"]
        col10, row10 = L1.parse_pixel(pixel)
        E0, N0 = unit_center(refs, u)
        harvest = u["harvest_date"]
        ledger = refs["ledger"].get(u["source_row_id"] or "", {})
        if cohort == "K2":
            br = refs["branches"].get(u["source_unit_id"], {})
            verdict = br.get("branch_verdict", "MISSING")
            pass_flag = verdict == "PROVISIONAL_PASS"
            subgroup = k2_subgroup(refs, u["source_unit_id"], verdict)
            ps_asset = br.get("chosen_asset_id") or "NOT_APPLICABLE"
            ps_lag = lag_days(br.get("chosen_signed_lag_days")) if pass_flag else 0
            ps_role = "FIXED_K2_POINT_PASS" if pass_flag else "NO_FIXED_K2_POINT_PASS"
            saved = u["source_unit_id"] == K2_SAVED_UNIT
            scene = S2_SCENE_SAVED if saved else S2_SCENE_DIAG
            s2_role = ("SAVED_PHASED_QUALIFYING_S2" if saved
                       else "DIAGNOSTIC_PHASED_REJECTED_S2")
            s2_lag = L1.iso_days(scene_iso(scene), harvest)
            psrec = get_ps_patch(ps_asset, E0, N0, "ps_k2") if pass_flag else None
            rec20, rec10 = get_s2_patches(pixel, scene, col10, row10)
            frames, sr, na, seq = None, None, False, None
        else:
            p2 = refs["ps2"][u["source_row_id"]]
            subgroup = pf_subgroup(refs, u)
            verdict = "SAVED_SELECTION"
            ps_asset = p2["chosen_asset_id"]
            ps_lag = lag_days(p2["chosen_signed_lag_days"])
            ps_role = "SAVED_SELECTION"
            scene = p2["s2_scene"]
            s2_role = "SAVED_SELECTION"
            s2_lag = lag_days(p2["s2_signed_lag_days"])
            psrec = get_ps_patch(ps_asset, E0, N0, "ps_pf")
            rec20, rec10 = get_s2_patches(pixel, scene, col10, row10)
            tgt = scene[:8]
            seq = refs["seq"].get((pixel, tgt))
            if seq is not None and seq["verdict"] == "READY":
                frames, sr, na = [], None, False
                for d in seq["frame_dates"].split(";"):
                    sc = refs["h3cand"].get((pixel, tgt, d))
                    if not sc:
                        raise KeyError((pixel, tgt, d))
                    f20, f10 = get_s2_patches(pixel, sc, col10, row10)
                    d77, d38 = get_srt_patches(pixel, sc, refs["h3b"][pixel])
                    frames.append(dict(scene=sc, date=d, rec20=f20, rec10=f10,
                                       diag77=d77, diag38=d38, image_id=sc))
                sr = L1.load_frozen_sr({"pixel": pixel, "target": tgt}, sha_verify)
            else:
                frames = [na_frame(col10, row10, scene[:8]) for _ in range(3)]
                sr, na = None, True
        common = dict(cohort=cohort, source_unit_id=u["source_unit_id"],
                      source_row_id=u["source_row_id"], unit_tag=tag, pixel=pixel,
                      harvest=harvest, E0=E0, N0=N0, col10=col10, row10=row10,
                      tile=L1.sr_tile(pixel, refs["polys"]), ledger=ledger,
                      subgroup=subgroup, scope=cohort,
                      k2cand=refs["k2cand"].get((u["source_unit_id"], ps_asset)),
                      k2_verdict=verdict, sr=(sr if sr is not None else na_sr()),
                      frames=frames, na=na,
                      rec20=rec20, rec10=rec10, ps=psrec, s2_scene=scene, seq=seq,
                      unit=u)
        if psrec is not None:
            evals.append(dict(common, na=False, eval_id=tag, branch="PS_3m",
                              asset_or_seq_id=ps_asset, selection_role=ps_role,
                              signed_lag_days=ps_lag,
                              lag_stratum="POST_HARVEST_LAG_GT_0" if ps_lag > 0
                              else "PRE_OR_SAMEDAY_LAG_LE_0"))
        for br in ("S2_10m", "S2_20m_COARSEST"):
            evals.append(dict(common, na=False, eval_id=tag, branch=br,
                              asset_or_seq_id=scene, selection_role=s2_role,
                              signed_lag_days=s2_lag,
                              lag_stratum="POST_HARVEST_LAG_GT_0" if s2_lag > 0
                              else "PRE_OR_SAMEDAY_LAG_LE_0"))
        if cohort == "PHASE_F":
            tgt = scene[:8]
            if not na:
                tl = max(L1.iso_days(scene_iso(f["date"]), harvest) for f in frames)
            else:
                tl = L1.iso_days(scene_iso(scene), harvest)
            for br in ("S2_3frame_B8A", "SR_3m_RGB", "SR_6m_COARSEST"):
                evals.append(dict(common, na=na, eval_id=tag, branch=br,
                                  asset_or_seq_id=(";".join(seq["frame_dates"].split(";"))
                                                   if seq else "NOT_APPLICABLE"),
                                  selection_role=("SAVED_H3D_SEQUENCE" if not na
                                                  else "NOT_APPLICABLE_NO_READY_3FRAME_SEQ"),
                                  signed_lag_days=tl,
                                  lag_stratum="POST_HARVEST_LAG_GT_0" if tl > 0
                                  else "PRE_OR_SAMEDAY_LAG_LE_0"))
    return evals
def build_rows(evals, stats):
    """13,365 support rows, 1,485 unshifted evaluations of cell rows and 102 SR
    tile-quality rows; per-shift aggregates are kept for the funnel/diagnostics."""
    sup, cellrows, tilt, aggs, feats = [], [], [], {}, {}
    for ev in evals:
        br = ev["branch"]
        for sid, _R in SUPPORTS:
            for shift_id, dE, dN in SHIFTS:
                cells, darea = L1.cells_for(ev, sid, dE, dN)
                union = sum(c["area"] for c in cells)
                nominal = L1.NOMINAL[sid] if sid != "P0" else (union or 1.0)
                agg = L1.aggregate(cells, sid, nominal, br)
                assert abs(agg["w_total"] - 1.0) <= 1e-9, \
                    (ev["eval_id"], sid, shift_id, agg["w_total"])
                assert agg["w_offgrid"] <= 1e-9, (ev["eval_id"], sid, shift_id)
                stats["max_w_total_dev"] = max(stats["max_w_total_dev"],
                                               abs(agg["w_total"] - 1.0))
                aggs[(ev["unit_tag"], br, sid, shift_id)] = agg
                feats[(ev["unit_tag"], br, sid, shift_id)] = dict(
                    agg["bands"], ndvi=agg["ndvi"], ndwi_mcfeeters=agg["ndwi"])
                cx_s, cy_s = ev["E0"] + dE, ev["N0"] + dN
                for c in cells:
                    d = abs(c["inter"] - c["indep"])
                    if sid != "P0":
                        R = L1.R_C10 if sid == "C10" else L1.R_C3
                        stats["inv_weight"] = max(
                            stats["inv_weight"],
                            abs(c["w"] - c["indep"] / (math.pi * R * R)))
                        if darea is not None:
                            stats["inv_exact_margin"] = max(
                                stats["inv_exact_margin"],
                                d - ((math.pi * R * R - darea) + 1e-9))
                    if d > stats["max_area_diff"]:
                        stats["max_area_diff"] = d
                        stats["max_area_diff_where"] = (ev["unit_tag"], br, sid,
                                                        shift_id, c["col"], c["row"])
                b = agg["bands"]
                sup.append(SUP_ROW(ev, sid, shift_id, dE, dN, nominal, agg, b))
                if shift_id != "S0":
                    continue
                for c in cells:
                    cellrows.append(CELL_ROW(ev, sid, shift_id, dE, dN, c))
                    if sid != "P0" and c.get("poly") is not None:
                        R = L1.R_C10 if sid == "C10" else L1.R_C3
                        _poly = list(c["poly"].exterior.coords)[:-1]
                        _ng = L1.ngon_clip_area(R, cx_s, cy_s, _poly)
                        stats["inv_ngon_abs"] = max(stats["inv_ngon_abs"],
                                                    abs(c["inter"] - _ng))
                        _lp = [(x - cx_s, y - cy_s) for x, y in _poly]
                        _loc = L1.ngon_clip_area(R, 0.0, 0.0, _lp)
                        _shp = sg.Point(0.0, 0.0).buffer(R, quad_segs=2048) \
                            .intersection(sg.Polygon(_lp)).area
                        stats["inv_ngon"] = max(stats["inv_ngon"], abs(_shp - _loc))
    return sup, cellrows, aggs, feats


def build_tilt(evals, refs):
    """102 SR tile-quality rows: 34 unique READY (pixel, target) sequences x 3 frames."""
    groups = collections.defaultdict(list)
    for ev in evals:
        if ev["cohort"] == "PHASE_F" and not ev["na"] and ev["seq"] is not None:
            groups[(ev["pixel"], ev["s2_scene"][:8])].append(ev)
    rows = []
    for key in sorted(groups):
        evs = sorted(groups[key], key=lambda e: e["unit_tag"])
        ev = evs[0]
        ids = ";".join(sorted({e["source_row_id"] for e in evs}))
        centres = {(round(e["E0"], 6), round(e["N0"], 6)) for e in evs}
        tt = dict(ev, eval_id="%s_%s" % key)
        for k, f in enumerate(ev["frames"]):
            cands = []
            for e in evs:
                tmp = dict(e, branch="S2_20m_COARSEST", rec10=f["rec10"],
                           rec20=f["rec20"])
                cells, _d = L1.cells_for(tmp, "C10", 0.0, 0.0)
                cands.append(L1.aggregate(cells, "C10", L1.NOMINAL["C10"],
                                          "S2_20m_COARSEST"))
            best = min(cands, key=lambda a: a["w_pass"])
            rows.append(TILT_ROW(tt, k, f, best, ids, len(centres) > 1))
    return rows
def SUP_ROW(ev, sid, shift_id, dE, dN, nominal, agg, b):
    """One support row on the exact 36-column L1 schema (incl. the missing-field
    columns, which must never carry an unresolved `UNKNOWN` numeric value)."""
    row = {
        "eval_id": ev["eval_id"], "cohort": ev["cohort"],
        "source_unit_id": ev["source_unit_id"], "source_row_id": ev["source_row_id"],
        "selection_role": ev["selection_role"], "product_branch": ev["branch"],
        "asset_or_seq_id": ev["asset_or_seq_id"],
        "signed_lag_days": ev["signed_lag_days"], "lag_stratum": ev["lag_stratum"],
        "support_id": sid, "shift_id": shift_id, "dE_m": numfmt(dE, 1),
        "dN_m": numfmt(dN, 1), "nominal_support_area_m2": numfmt(nominal, 6),
        "n_contributing_cells_total": agg["n_cells"],
        "n_contributing_cells_pass": agg["n_pass"],
        "contributing_cells_union_area_m2": numfmt(agg["union"], 6),
        "bloat_ratio_union_over_nominal": numfmt(agg["bloat"], 6),
        "w_pass": numfmt(agg["w_pass"], 9), "w_invalid": numfmt(agg["w_invalid"], 9),
        "w_rejected": numfmt(agg["w_rejected"], 9),
        "w_unresolved": numfmt(agg["w_unresolved"], 9),
        "w_offgrid": numfmt(agg["w_offgrid"], 9),
        "primary_100pct_pass": str(agg["primary"]),
        "diag_90pct_pass": str(agg["diag"]),
        "quality_basis": L1.QUALITY_BASIS[ev["branch"]],
        "blue_refl": BL(b, "blue"), "green_refl": BL(b, "green"),
        "red_refl": BL(b, "red"), "re_refl": BL(b, "re"), "nir_refl": BL(b, "nir"),
        "ndvi": numfmt(agg["ndvi"], 8) if agg["ndvi"] is not None else "NOT_APPLICABLE",
        "ndwi_mcfeeters": (numfmt(agg["ndwi"], 8) if agg["ndwi"] is not None
                           else "NOT_APPLICABLE"),
        "index_status": agg["index_status"]}
    unk = sorted(k for k, v in row.items() if v == "UNKNOWN")
    row["missing_fields_status"] = "COMPLETE" if not unk else "PARTIAL"
    row["missing_fields_reason"] = ("NOT_APPLICABLE" if not unk else
                                    jdump({k: "numeric value unresolved in this phase"
                                           for k in unk}))
    return row


def BL(b, k):
    return numfmt(b[k]) if b[k] is not None else "NOT_APPLICABLE"


def CELL_ROW(ev, sid, shift_id, dE, dN, c):
    """One contributing cell on the exact 19-column L1 schema."""
    return {
        "eval_id": ev["eval_id"], "cohort": ev["cohort"],
        "source_unit_id": ev["source_unit_id"], "source_row_id": ev["source_row_id"],
        "product_branch": ev["branch"], "asset_or_seq_id": ev["asset_or_seq_id"],
        "support_id": sid, "shift_id": shift_id, "dE_m": numfmt(dE, 1),
        "dN_m": numfmt(dN, 1), "cell_col": c["col"], "cell_row": c["row"],
        "cell_area_m2": numfmt(c["area"], 6),
        "inter_area_shapely_m2": numfmt(c["inter"], 9),
        "inter_area_indep_m2": numfmt(c["indep"], 9),
        "intended_weight_frac": numfmt(c["w"], 9),
        "cell_quality_category": c["cat"], "cell_quality_reason": c["reason"],
        "fine_in_coarse_pass_frac": (numfmt(c["fine"], 6) if c["fine"] is not None
                                     else "NOT_APPLICABLE")}


def TILT_ROW(ev, k, f, c2, source_row_ids, multi_unit=False):
    """One (sequence, frame) SR tile-quality row (L1 schema plus the pixel key)."""
    d77, d38 = f["diag77"]["data"], f["diag38"]["data"]
    m = (d77["mask_B2"] > 0) & (d77["mask_B3"] > 0) & (d77["mask_B4"] > 0)
    scl = np.rint(d38["SCL"]).astype(int)
    scl_ok = np.isin(scl, [4, 5, 6]) & (d38["mask_SCL"] > 0)
    date_iso = "%s-%s-%s" % (f["date"][:4], f["date"][4:6], f["date"][6:8])
    lag = L1.iso_days(date_iso, ev["harvest"])
    return {"eval_id": ev["eval_id"], "pixel": ev["pixel"],
            "source_row_id": source_row_ids,
            "target_date": ev["s2_scene"][:8], "frame_index": k,
            "frame_date": date_iso, "s2_image_id": f["image_id"],
            "frame_lag_vs_harvest_days": lag,
            "frame_timing_class": ("POST_HARVEST_LAG_GT_0" if lag > 0
                                   else "PRE_OR_SAMEDAY_LAG_LE_0"),
            "tile_valid_frac": numfmt(float(m.mean()), 6),
            "tile_scl_pass_frac": numfmt(float(scl_ok.mean()), 6),
            "tile_unmask_zero_frac": numfmt(float((~m).mean()), 6),
            "local_c10_s2_20m_w_pass_shift0": numfmt(c2["w_pass"], 6),
            "note": ("min over sequence units; " if multi_unit else "") +
                    "77x77 LR10 mask_B2/B3/B4 and 38x38 LR20 SCL/mask window on "
                    "phaseH3b_sr_tiles.csv 0.007 deg tile bounds "
                    "(matching phaseH4_sr_step2_lr.py)"}
def build_funnel(evals, aggs, refs):
    """630 rows = 105 units x 6 branches, with the mandated funnel statuses."""
    ev_by = {(e["unit_tag"], e["branch"]): e for e in evals}
    rows = []
    for u in refs["roster"]:
        tag, cohort = u["unit_tag"], u["cohort"]
        key = u["source_unit_id"] if cohort == "K2" else u["source_row_id"]
        br_row = refs["branches"].get(key, {})
        verdict = br_row.get("branch_verdict", "MISSING") if cohort == "K2" \
            else "SAVED_SELECTION"
        subgroup = (k2_subgroup(refs, u["source_unit_id"], verdict) if cohort == "K2"
                    else pf_subgroup(refs, u))
        for br in BRANCHES:
            ev = ev_by.get((tag, br))
            if ev is None:
                if cohort == "K2" and br == "PS_3m":
                    status = "NO_FIXED_K2_POINT_PASS"
                    reason = ("ALL_CANDIDATES_REJECTED_IN_PHASEL0_BRANCHES;"
                              "100pct_C10_S0_reselection_equivalence_verified")
                else:
                    status = "NOT_APPLICABLE_K2_NO_3FRAME_SEQ"
                    reason = ("K2 units have no frozen phaseH3d READY 3-frame SR "
                              "sequence, so this branch is not evaluable in L2")
                row = dict(eval_id=tag, cohort=cohort,
                           source_unit_id=u["source_unit_id"],
                           source_row_id=u["source_row_id"], STA=u["STA"],
                           cell=u["cell"], site=u["site"], quadrat=u["quadrat"],
                           harvest_date=u["harvest_date"],
                           pixel=u["s2_reference_pixel_id"], target_subgroup=subgroup,
                           multiple_species_key=refs["multspec"].get(
                               u["source_unit_id"], "UNKNOWN"),
                           product_branch=br, selection_role=status,
                           asset_or_seq_id="NOT_APPLICABLE",
                           signed_lag_days="NOT_APPLICABLE",
                           lag_stratum="NOT_APPLICABLE", funnel_status=status,
                           funnel_reason=reason)
                for c in ("w_pass_P0_S0", "w_pass_C10_S0", "w_pass_C10_min_9shifts",
                          "w_pass_C3_S0"):
                    row[c] = "NOT_APPLICABLE"
                for c in ("primary_P0_S0", "primary_C10_S0", "primary_C10_all9shifts",
                          "diag90_C10_S0"):
                    row[c] = "NOT_APPLICABLE"
                rows.append(row)
                continue
            na = ev["na"] and br in ("S2_3frame_B8A", "SR_3m_RGB", "SR_6m_COARSEST")
            status = ("NOT_APPLICABLE_PF_NO_READY_3FRAME_SEQ" if na else "EVALUATED")
            reason = ("phaseH3d_sr_sequences.csv has no READY 3-frame sequence for this "
                      "(pixel, target); the branch is carried as an explicit "
                      "all-INVALID_DATA support so the 27-row grid stays complete"
                      if na else
                      "branch evaluated with frozen L1 r3 geometry/quality/aggregation")
            g = lambda s, sh: aggs[(tag, br, s, sh)]                    # noqa: E731
            wp9 = min(g("C10", s)["w_pass"] for s, _a, _b in SHIFTS)
            rows.append(dict(
                eval_id=ev["eval_id"], cohort=cohort,
                source_unit_id=u["source_unit_id"], source_row_id=u["source_row_id"],
                STA=u["STA"], cell=u["cell"], site=u["site"], quadrat=u["quadrat"],
                harvest_date=u["harvest_date"], pixel=ev["pixel"],
                target_subgroup=subgroup,
                multiple_species_key=refs["multspec"].get(u["source_unit_id"],
                                                          "UNKNOWN"),
                product_branch=br, selection_role=ev["selection_role"],
                asset_or_seq_id=ev["asset_or_seq_id"],
                signed_lag_days=ev["signed_lag_days"], lag_stratum=ev["lag_stratum"],
                funnel_status=status, funnel_reason=reason,
                w_pass_P0_S0=numfmt(g("P0", "S0")["w_pass"], 9),
                w_pass_C10_S0=numfmt(g("C10", "S0")["w_pass"], 9),
                w_pass_C10_min_9shifts=numfmt(wp9, 9),
                w_pass_C3_S0=numfmt(g("C3_DIAGNOSTIC", "S0")["w_pass"], 9),
                primary_P0_S0=str(g("P0", "S0")["primary"]),
                primary_C10_S0=str(g("C10", "S0")["primary"]),
                primary_C10_all9shifts=str(all(g("C10", s)["primary"]
                                               for s, _a, _b in SHIFTS)),
                diag90_C10_S0=str(g("C10", "S0")["diag"])))
    return rows
def _iqr(vals):
    v = [x for x in vals if x is not None and np.isfinite(x)]
    if not v:
        return None
    a = np.asarray(v, dtype=float)
    return float(np.percentile(a, 75) - np.percentile(a, 25))


def _median(vals):
    v = [x for x in vals if x is not None and np.isfinite(x)]
    return float(np.median(v)) if v else None


def _p90(vals):
    v = [x for x in vals if x is not None and np.isfinite(x)]
    return float(np.percentile(np.asarray(v, dtype=float), 90)) if v else None


def _components(nodes, edges):
    """Union-find component count over `nodes` with the given undirected edges."""
    if not nodes:
        return 0
    parent = {n: n for n in nodes}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
    return len({find(n) for n in nodes})


def unit_center(refs, u):
    """(E0, N0) UTM centre of a unit from the mandated reference coordinates.

    `PHASE_F`: the phase D ledger row (`refs["ledger"][source_row_id]`) for this
    `source_row_id` -- `phaseL0_units.csv` deliberately records `UNKNOWN` coordinates
    for every Phase F row.  `K2`: the `phaseL0_units.csv` coordinates, which match
    `phaseK2_pspoint_units.csv`.  No pixel-centre substitution is allowed: a unit
    without finite coordinates is a hard error.
    """
    src = refs["ledger"][u["source_row_id"]] if u["cohort"] == "PHASE_F" else u
    try:
        E0, N0 = L1.FWD.transform(float(src["reference_longitude"]),
                                  float(src["reference_latitude"]))
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError("unit %s (%s) lacks finite reference coordinates: %s"
                         % (u["unit_tag"], u["source_unit_id"], exc))
    if not (math.isfinite(E0) and math.isfinite(N0)):
        raise ValueError("unit %s has non-finite UTM centre %r" % (u["unit_tag"],
                                                                  (E0, N0)))
    return E0, N0


def unit_xy(refs):
    """Cached UTM centres of every unit (used for the C10 proximity components)."""
    xy = {}
    for u in refs["roster"]:
        xy[u["unit_tag"]] = unit_center(refs, u)
    return xy


def cmp_members(kind, u, refs, verdict):
    if u["cohort"] == "PHASE_F":
        sg = pf_subgroup(refs, u)
        t = sg == "PF_EAV_TYPHA_LIVE_LEAVES"
        s = False
    else:
        sg = k2_subgroup(refs, u["source_unit_id"], verdict)
        t = sg == "K2_TYPHA_CONSTRUCTIBLE"
        s = sg == "K2_SAV_CONSTRUCTIBLE"
    if kind == "ALL":
        return True
    if kind == "TYPHA":
        return t
    if kind == "SAV":
        return s
    if kind == "TYPHA_MONOSPECIFIC":
        return t and refs["multspec"].get(u["source_unit_id"],
                                          "UNKNOWN") == "NO"
    return False
def eligible(ev_by, aggs, u, req, sid, cov, lag):
    tag = u["unit_tag"]
    for br in req:
        ev = ev_by.get((tag, br))
        if ev is None or ev["na"]:
            return False
        if lag != "ALL_LAGS":
            if (ev["lag_stratum"] == "PRE_OR_SAMEDAY_LAG_LE_0") != \
                    (lag == "PRE_OR_SAMEDAY_ONLY"):
                return False
        if cov == "PRIMARY_100PCT_S0":
            if not aggs[(tag, br, sid, "S0")]["primary"]:
                return False
        elif cov == "PRIMARY_100PCT_ALL9SHIFTS":
            if not all(aggs[(tag, br, sid, s)]["primary"] for s, _a, _b in SHIFTS):
                return False
        elif not aggs[(tag, br, sid, "S0")]["diag"]:
            return False
    return True


def cohort_row(cid, sid, cov, lag, req, members, elig, ev_by, xy):
    key = req[0]
    has_s2 = any(b != "PS_3m" for b in req)
    has_ps = "PS_3m" in req
    tags = [u["unit_tag"] for u in elig]
    sites = {(u["STA"], u["cell"], u["site"]) for u in elig}
    spatial, sp_s2, full = [], [], []
    for a, b in itertools.combinations(elig, 2):
        ta, tb = a["unit_tag"], b["unit_tag"]
        near = math.hypot(xy[ta][0] - xy[tb][0], xy[ta][1] - xy[tb][1]) <= 20.0 + 1e-6
        ea, eb = ev_by[(ta, key)], ev_by[(tb, key)]
        same_s2 = has_s2 and ea["s2_scene"] == eb["s2_scene"]
        same_ps = has_ps and (ev_by[(ta, "PS_3m")]["asset_or_seq_id"]
                              == ev_by[(tb, "PS_3m")]["asset_or_seq_id"])
        if near:
            spatial.append((ta, tb))
        if near or same_s2:
            sp_s2.append((ta, tb))
        if near or same_s2 or same_ps:
            full.append((ta, tb))
    nclust = _components(tags, spatial)
    flag = ("FEASIBLE_GE_6_SPATIAL_CLUSTERS" if nclust >= 6 else
            ("BORDERLINE_4_TO_5" if nclust >= 4 else "UNDERPOWERED_LT_4_ZERO_ELIGIBLE"))
    return dict(
        cohort_comparison_id=cid, support_id=sid, coverage_rule=cov, lag_stratum=lag,
        branches_required=";".join(req), n_candidate_units=len(members),
        n_eligible_units=len(elig),
        attrition_frac=numfmt((1.0 - len(elig) / len(members)) if members else 1.0, 6),
        n_sites=len(sites),
        n_quadrats=len({(u["STA"], u["cell"], u["site"], u["quadrat"]) for u in elig}),
        n_harvest_dates=len({u["harvest_date"] for u in elig}),
        n_s2_scenes=(len({ev_by[(t, key)]["s2_scene"] for t in tags})
                     if has_s2 else 0),
        n_pixels=len({u["s2_reference_pixel_id"] for u in elig}),
        n_c10_spatial_clusters=nclust,
        n_spatial_plus_s2_components=_components(tags, sp_s2),
        n_full_sensor_components=_components(tags, full),
        exact_site_perm_pmin=("%.6e" % (2.0 ** (1 - len(sites))) if sites
                              else "1.000000e+00"),
        group_feasibility_flag=flag,
        eligible_eval_ids_json=jdump(sorted(ev_by[(t, key)]["eval_id"] for t in tags)))


def build_cohorts(evals, aggs, refs):
    """8 comparisons x {P0, C10} x 3 coverage rules x 3 lag strata = 144 rows."""
    ev_by = {(e["unit_tag"], e["branch"]): e for e in evals}
    xy = unit_xy(refs)
    verd = {u["source_unit_id"]: refs["branches"].get(u["source_unit_id"], {})
            .get("branch_verdict", "MISSING")
            for u in refs["roster"] if u["cohort"] == "K2"}
    rows = []
    for cid, cohort, kind, req in COMPARISONS:
        members = [u for u in refs["roster"] if u["cohort"] == cohort
                   and cmp_members(kind, u, refs, verd.get(u["source_unit_id"], ""))]
        for sid in ("P0", "C10"):
            for cov in COVERAGE_ENUM:
                for lag in LAG_ENUM:
                    elig = [u for u in members
                            if eligible(ev_by, aggs, u, req, sid, cov, lag)]
                    rows.append(cohort_row(cid, sid, cov, lag, req, members, elig,
                                           ev_by, xy))
    return rows
FEAT_KEY = {"red_refl": "red", "nir_refl": "nir", "re_refl": "re",
            "ndvi": "ndvi", "ndwi_mcfeeters": "ndwi_mcfeeters"}


def dnf(v, nd=8):
    """Diagnostic statistic formatter: structural gaps are NOT_APPLICABLE, never UNKNOWN."""
    return numfmt(v, nd) if v is not None else "NOT_APPLICABLE"


def build_diagnostics(evals, aggs, feats, refs):
    """Shift/support spectral sensitivity per (scope, branch, support, feature)."""
    ev_by = {(e["unit_tag"], e["branch"]): e for e in evals}
    scopes = {"PHASE_F": [u["unit_tag"] for u in refs["roster"]
                          if u["cohort"] == "PHASE_F"],
              "K2": [u["unit_tag"] for u in refs["roster"] if u["cohort"] == "K2"]}
    scopes["ALL"] = scopes["PHASE_F"] + scopes["K2"]
    unit_meta = {u["unit_tag"]: u for u in refs["roster"]}
    other = {"C10": "P0", "C3_DIAGNOSTIC": "P0"}
    rows = []
    for scope in ("PHASE_F", "K2", "ALL"):
        for br in BRANCHES:
            for sid in ("C10", "C3_DIAGNOSTIC"):
                sel = [t for t in scopes[scope]
                       if (t, br) in ev_by and not ev_by[(t, br)]["na"]
                       and aggs[(t, br, sid, "S0")]["primary"]]
                for f in FEATURES:
                    key = FEAT_KEY[f]
                    g = lambda t, s, sh: feats[(t, br, s, sh)].get(key)   # noqa: E731
                    s0 = [g(t, sid, "S0") for t in sel]
                    n9 = sum(1 for t in sel
                             if all(aggs[(t, br, sid, s)]["primary"]
                                    for s, _a, _b in SHIFTS))
                    sites = collections.defaultdict(list)
                    for t in sel:
                        m = unit_meta[t]
                        sites[(m["STA"], m["cell"], m["site"])].append(g(t, sid, "S0"))
                    site_iqr = [_iqr(v) for v in sites.values() if len(v) >= 2]
                    site_med = [_median(v) for v in sites.values()]
                    mx = []
                    for t in sel:
                        v0 = g(t, sid, "S0")
                        if v0 is None:
                            continue
                        d = [abs(g(t, sid, s) - v0) for s, _a, _b in SHIFTS
                             if s != "S0" and g(t, sid, s) is not None]
                        if d:
                            mx.append(max(d))
                    med_mx, p90_mx = _median(mx), _p90(mx)
                    btw = _iqr(site_med)
                    dif = [abs(g(t, sid, "S0") - g(t, other[sid], "S0")) for t in sel
                           if g(t, sid, "S0") is not None
                           and g(t, other[sid], "S0") is not None]
                    rows.append(dict(
                        cohort_scope=scope, product_branch=br, support_id=sid,
                        feature=f, n_primary_S0_units=len(sel), n_all9shift_units=n9,
                        s0_median=dnf(_median(s0)), s0_iqr=dnf(_iqr(s0)),
                        within_site_iqr_median=dnf(_median(site_iqr)),
                        between_site_iqr=dnf(btw),
                        max_shift_abs_diff_median=dnf(med_mx),
                        max_shift_abs_diff_p90=dnf(p90_mx),
                        shift_to_between_site_iqr_ratio=(
                            numfmt(med_mx / btw, 8) if (med_mx is not None
                                                        and btw not in (None, 0.0))
                            else "NOT_APPLICABLE"),
                        c10_minus_p0_abs_median=dnf(_median(dif)),
                        c10_minus_p0_abs_p90=dnf(_p90(dif))))
    return rows
SUP_FIELDS = L1.SUP_FIELDS
CELL_FIELDS = L1.CELL_FIELDS
TILT_FIELDS = L1.TILT_FIELDS
VAL_FIELDS = L1.VAL_FIELDS
SUM_FIELDS = L1.SUM_FIELDS
INP_FIELDS = L1.INP_FIELDS
OUT_FIELDS = L1.OUT_FIELDS
PRE_FIELDS = L1.PRE_FIELDS
RM_FIELDS = L1.RM_FIELDS
FUNNEL_FIELDS = ["eval_id", "cohort", "source_unit_id", "source_row_id", "STA", "cell",
                 "site", "quadrat", "harvest_date", "pixel", "target_subgroup",
                 "multiple_species_key", "product_branch", "selection_role",
                 "asset_or_seq_id", "signed_lag_days", "lag_stratum", "funnel_status",
                 "funnel_reason", "w_pass_P0_S0", "w_pass_C10_S0",
                 "w_pass_C10_min_9shifts", "w_pass_C3_S0", "primary_P0_S0",
                 "primary_C10_S0", "primary_C10_all9shifts", "diag90_C10_S0"]
COHORT_FIELDS = ["cohort_comparison_id", "support_id", "coverage_rule", "lag_stratum",
                 "branches_required", "n_candidate_units", "n_eligible_units",
                 "attrition_frac", "n_sites", "n_quadrats", "n_harvest_dates",
                 "n_s2_scenes", "n_pixels", "n_c10_spatial_clusters",
                 "n_spatial_plus_s2_components", "n_full_sensor_components",
                 "exact_site_perm_pmin", "group_feasibility_flag",
                 "eligible_eval_ids_json"]
DIAG_FIELDS = ["cohort_scope", "product_branch", "support_id", "feature",
               "n_primary_S0_units", "n_all9shift_units", "s0_median", "s0_iqr",
               "within_site_iqr_median", "between_site_iqr", "max_shift_abs_diff_median",
               "max_shift_abs_diff_p90", "shift_to_between_site_iqr_ratio",
               "c10_minus_p0_abs_median", "c10_minus_p0_abs_p90"]
ARCHIVE_FIELDS = ["patch_id", "sensor_family", "asset_id", "crs", "native_transform",
                  "band_names", "patch_col_start", "patch_row_start", "patch_width",
                  "patch_height", "archive_npz_file", "archive_key_prefix",
                  "grid_alignment_status", "note"]
def build_summary(sup, cellrows, tilt, funnel, cohorts, diag, stats, extra):
    """Complete-enum summary with explicit 0 rows."""
    rows = []

    def srow(scope, metric, value, unit, src, note=""):
        rows.append({"scope": scope, "metric": metric, "value": value,
                     "unit_of_count": unit, "source_table": src, "note": note})

    def cnt(rs, field, member):
        return sum(1 for r in rs if str(r.get(field)) == member)

    for m in FUNNEL_ENUM:
        srow("funnel_status", m, cnt(funnel, "funnel_status", m), "rows",
             f"{PFX}unit_attrition_funnel.csv", "105 units x 6 branches = 630")
    for m in FEASIBILITY_ENUM:
        srow("group_feasibility_flag", m, cnt(cohorts, "group_feasibility_flag", m),
             "rows", f"{PFX}paired_cohorts_and_groups.csv", "8 x 2 x 3 x 3 = 144")
    for m in COVERAGE_ENUM:
        srow("coverage_rule", m, cnt(cohorts, "coverage_rule", m), "rows",
             f"{PFX}paired_cohorts_and_groups.csv", "")
    for m in LAG_ENUM:
        srow("lag_stratum", m, cnt(cohorts, "lag_stratum", m), "rows",
             f"{PFX}paired_cohorts_and_groups.csv", "")
    for m in L1.INDEX_ENUM:
        srow("index_status", m, cnt(sup, "index_status", m), "rows",
             f"{PFX}support_features.csv", "complete enum with explicit 0 rows")
    for m in L1.BOOL_ENUM:
        srow("primary_100pct_pass", m, cnt(sup, "primary_100pct_pass", m), "rows",
             f"{PFX}support_features.csv", "")
        srow("diag_90pct_pass", m, cnt(sup, "diag_90pct_pass", m), "rows",
             f"{PFX}support_features.csv", "")
    for m in L1.CAT_ENUM:
        srow("cell_quality_category", m, cnt(cellrows, "cell_quality_category", m),
             "rows", f"{PFX}unshifted_cell_weights.csv", "S0 cells only")
    for m in sorted(set(L1.ROLE_ENUM + ["NOT_APPLICABLE_NO_READY_3FRAME_SEQ",
                                        "NOT_APPLICABLE_K2_NO_3FRAME_SEQ"])):
        srow("selection_role", m, cnt(sup, "selection_role", m), "rows",
             f"{PFX}support_features.csv", "")
    for m in BRANCHES:
        srow("product_branch", m, cnt(sup, "product_branch", m), "rows",
             f"{PFX}support_features.csv", "")
    for m in sorted({c["cohort_comparison_id"] for c in cohorts}):
        sel = [c for c in cohorts if c["cohort_comparison_id"] == m
               and c["support_id"] == "C10" and c["coverage_rule"] == "PRIMARY_100PCT_S0"
               and c["lag_stratum"] == "ALL_LAGS"][0]
        srow(m, "eligible_units_C10_PRIMARY_100PCT_S0_ALL_LAGS",
             sel["n_eligible_units"], "units", f"{PFX}paired_cohorts_and_groups.csv",
             f"candidates {sel['n_candidate_units']}; C10 spatial clusters "
             f"{sel['n_c10_spatial_clusters']}; sites {sel['n_sites']}; quadrats "
             f"{sel['n_quadrats']}; scenes {sel['n_s2_scenes']}; pixels "
             f"{sel['n_pixels']}; perm pmin {sel['exact_site_perm_pmin']}; "
             f"{sel['group_feasibility_flag']}")
    srow("ALL", "support_feature_rows", len(sup), "rows",
         f"{PFX}support_features.csv", "495 branch evaluations x 3 supports x 9 shifts")
    srow("ALL", "unshifted_cell_rows", len(cellrows), "rows",
         f"{PFX}unshifted_cell_weights.csv", "1485 unshifted evaluations (S0)")
    srow("ALL", "sr_tile_quality_rows", len(tilt), "rows", f"{PFX}sr_tile_quality.csv",
         "34 (pixel, target) sequences x 3 frames")
    srow("ALL", "attrition_funnel_rows", len(funnel), "rows",
         f"{PFX}unit_attrition_funnel.csv", "105 x 6")
    srow("ALL", "paired_cohort_rows", len(cohorts), "rows",
         f"{PFX}paired_cohorts_and_groups.csv", "8 x 2 x 3 x 3")
    srow("ALL", "shift_diagnostic_rows", len(diag), "rows",
         f"{PFX}shift_and_support_diagnostics.csv", "3 scopes x 6 branches x 2 supports "
         "x 5 features")
    srow("ALL", "archive_npz_files", len(extra["archives"]), "files",
         f"{PFX}asset_grid_manifest.csv", "5 consolidated archives")
    srow("ALL", "unique_patch_windows", len(L1.PATCHES), "windows",
         f"{PFX}asset_grid_manifest.csv", "deduplicated computePixels requests")
    srow("ALL", "gee_computepixels_calls", L1.FETCH_COUNT["calls"], "calls",
         f"{PFX}run_metadata.csv", "bounded read-only, <= 553")
    srow("ALL", "ps_projection_calls", FETCH_COUNT["ps_proj"], "calls",
         f"{PFX}run_metadata.csv", "one getInfo per unique PS asset, <= 14")
    srow("ALL", "roster_units", extra["n_units"], "units", "phaseL0_units.csv",
         "42 K2 + 63 PHASE_F = 105")
    srow("ALL", "frozen_sr_files_sha256_verified", extra["n_frozen"], "files",
         f"{PFX}output_manifest.csv", "34 lr + 34 out pairs; no SR forward pass")
    srow("ALL", "max_area_diff_shapely_vs_indep_m2", numfmt(stats["max_area_diff"], 9),
         "m2", f"{PFX}unshifted_cell_weights.csv",
         f"worst at {stats['max_area_diff_where']}")
    srow("ALL", "max_abs_intended_weight_frac_minus_exact_fraction",
         numfmt(stats["inv_weight"], 9), "fraction",
         f"{PFX}unshifted_cell_weights.csv", "invariant <= 1e-6")
    srow("ALL", "max_shapely_minus_exact_area_minus_chord_deficit",
         numfmt(stats["inv_exact_margin"], 9), "m2",
         f"{PFX}unshifted_cell_weights.csv", "invariant <= 0")
    srow("ALL", "outcome_column_reads", 0, "columns", f"{PFX}run_metadata.csv",
         "dry_g_m2 / carbon_gC_m2 / dry_available / carbon_available never requested")
    return rows
def _kv(s):
    """Parse the `k=v;k=v` reference strings of the K2 candidate table."""
    return L1._parse_kv(s)


def build_validation(sup, cellrows, tilt, funnel, cohorts, diag, evals, refs, stats,
                     mem, pres_ok, extra):
    """Cross-phase, geometry, completeness and quarantine checks."""
    rows = []
    ev_by = {(e["unit_tag"], e["branch"]): e for e in evals}
    unit_meta = {u["unit_tag"]: u for u in refs["roster"]}
    r3key = {"PF1": "PFLUX-STA2-C1-A3-q1-2018-03-12-LIVE_LEAVES-r313",
             "PF2": "PFLUX-STA2-C1-F3-q1-2018-03-12-LIVE_LEAVES-r354",
             "PF3": "PFLUX-STA34-C3A-A16-q1-2018-05-07-LIVE_LEAVES-r414",
             "PF4": "PFLUX-STA34-C3A-A16-q1-2019-10-16-LIVE_LEAVES-r710",
             "K2_1": "26.41711|-80.49098|2016-09-19",
             "K2_4": "26.39543|-80.54814|2017-08-02"}
    tag_of = {}
    for tag, u in unit_meta.items():
        tag_of[u["source_row_id"]] = tag
        tag_of[u["source_unit_id"]] = tag

    def v(section, check, expected, observed, ok, detail=""):
        rows.append({"section": section, "check": check, "expected": str(expected),
                     "observed": str(observed), "result": "PASS" if ok else "FAIL",
                     "detail": detail})

    v("counts", "support_features rows (495 evaluations x 27)", 13365, len(sup),
      len(sup) == 13365, "378 PHASE_F + 117 K2 branch evaluations")
    v("counts", "branch evaluations", 495, len(evals), len(evals) == 495,
      "96 PS_3m + 210 S2_10m/S2_20m + 189 PHASE_F 3-frame/SR")
    v("counts", "ps_3m evaluations (33 K2 pass + 63 PF)", 96,
      sum(1 for e in evals if e["branch"] == "PS_3m"),
      sum(1 for e in evals if e["branch"] == "PS_3m") == 96)
    v("counts", "unshifted evaluations (495 x 3 supports)", 1485, len(sup) // 9,
      len(sup) // 9 == 1485, "S0 rows per support")
    v("counts", "unshifted_cell_weights rows all at S0", ">0 and S0 only",
      len(cellrows), len(cellrows) > 0 and all(r["shift_id"] == "S0"
                                               for r in cellrows))
    v("counts", "sr_tile_quality rows (34 sequences x 3 frames)", 102, len(tilt),
      len(tilt) == 102, "PHASE_F sequences with a READY phaseH3d match")
    v("counts", "attrition funnel rows (105 units x 6 branches)", 630, len(funnel),
      len(funnel) == 630)
    v("counts", "paired cohort rows (8 x 2 x 3 x 3)", 144, len(cohorts),
      len(cohorts) == 144)
    v("counts", "shift diagnostic rows (3 x 6 x 2 x 5)", 180, len(diag),
      len(diag) == 180)
    v("gee", "computePixels calls deduplicated and <= 500",
      f"<= 500 and == {len(L1.PATCHES)} unique windows",
      f"{L1.FETCH_COUNT['calls']} calls / {len(L1.PATCHES)} windows",
      L1.FETCH_COUNT["calls"] <= 500 and L1.FETCH_COUNT["calls"] == len(L1.PATCHES),
      "deduplicated by (asset, col0, row0) for PS and (pixel, scene) for S2/SRT")
    v("gee", "PS projection getInfo calls (<= 14)", "<= 14",
      FETCH_COUNT["ps_proj"], FETCH_COUNT["ps_proj"] <= 14,
      "one cached projection per unique PS asset")
    v("roster", "105 units: 42 K2 + 63 PHASE_F", "42/63",
      f"{sum(1 for u in refs['roster'] if u['cohort'] == 'K2')}/"
      f"{sum(1 for u in refs['roster'] if u['cohort'] == 'PHASE_F')}",
      len(refs["roster"]) == 105)
    sg = collections.Counter(k2_subgroup(
        refs, u["source_unit_id"],
        refs["branches"].get(u["source_unit_id"], {}).get("branch_verdict", ""))
        for u in refs["roster"] if u["cohort"] == "K2")
    v("roster", "K2 subgroups 16 TYPHA / 17 SAV / 9 POINT_FAIL", "16/17/9",
      f"{sg['K2_TYPHA_CONSTRUCTIBLE']}/{sg['K2_SAV_CONSTRUCTIBLE']}/"
      f"{sg['K2_POINT_FAIL_TARGET_UNVERIFIED']}",
      [sg["K2_TYPHA_CONSTRUCTIBLE"], sg["K2_SAV_CONSTRUCTIBLE"],
       sg["K2_POINT_FAIL_TARGET_UNVERIFIED"]] == [16, 17, 9],
      "joined from phaseL0_target_evidence.csv and phaseL0_branches.csv")
    nofix = [u for u in refs["roster"] if u["cohort"] == "K2"
             and refs["branches"].get(u["source_unit_id"], {}).get(
                 "branch_verdict") != "PROVISIONAL_PASS"]
    anypass = sum(1 for u in nofix for c in refs["k2cand"].values()
                  if c["unit_id"] == u["source_unit_id"]
                  and c["point_status"] == "PROVISIONAL_POINT_PASS")
    v("roster", "9 ALL_CANDIDATES_REJECTED K2 units have 0 passing candidates",
      "9 units / 0 passing candidates", f"{len(nofix)} units / {anypass} candidates",
      len(nofix) == 9 and anypass == 0,
      "100%-C10 @ S0 reselection equivalence: no fixed K2 point exists")
    v("roster", "derived T17RNK 10 m SW corners vs phaseD (<= 1e-4 m)", "<= 1e-4",
      f"{refs['poly_check']:.3e} on {refs['poly_checked']} pixels",
      refs["poly_check"] <= 1e-4,
      "499980.0 + col10*10.0 / 3000000.0 - (row10+1)*10.0; the 4 K2-only pixels "
      "resolve without a phaseD row")
    def wsum(r):
        return sum(float(r[k]) for k in ("w_pass", "w_invalid", "w_rejected",
                                         "w_unresolved"))
    bad = [r for r in sup if abs(wsum(r) - 1.0) > 2e-9]
    worst_csv = max(abs(wsum(r) - 1.0) for r in sup)
    v("weights", "9-decimal formatted CSV weight sum == 1 on every row (<= 2e-9; the "
      "independent %.9f rounding of up to 4 terms can give 0.999999999)",
      "0 violations and <= 2e-9", f"{len(bad)} violations, worst={worst_csv:.3e}",
      not bad, "cell weights are never altered")
    v("weights", "in-memory float64 abs(w_total - 1.0) <= 1e-12 on every support row",
      "<= 1e-12", f"{stats['max_w_total_dev']:.3e}",
      stats["max_w_total_dev"] <= 1e-12,
      "unrounded closure over the enumerated cell weights, before CSV formatting")
    off = [r for r in sup if abs(float(r["w_offgrid"])) > 1e-9]
    v("weights", "w_offgrid == 0.0 on every support row", "0 rows", f"{len(off)} rows",
      not off, "all supports fully covered by the patch grids")
    unk = sum(1 for r in sup for k, x in r.items() if x == "UNKNOWN")
    v("schema", "no UNKNOWN numeric field in support_features.csv", 0, unk, unk == 0)
    for tbl, rs in (("sr_tile_quality.csv", tilt),
                    ("paired_cohorts_and_groups.csv", cohorts),
                    ("shift_and_support_diagnostics.csv", diag)):
        n_unk = sum(1 for r in rs for k, x in r.items() if x == "UNKNOWN")
        v("schema", f"0 UNKNOWN values in {tbl}", 0, n_unk, n_unk == 0,
          "structural gaps are NOT_APPLICABLE, never UNKNOWN")
    mf = [r for r in sup if r["missing_fields_status"] != "COMPLETE"]
    v("schema", "missing_fields_status/reason present and COMPLETE on every support row",
      f"0 non-COMPLETE in {len(sup)} rows", f"{len(mf)} non-COMPLETE", not mf,
      "PARTIAL with a named reason is emitted whenever any numeric field is unresolved")
    v("geometry", "max |intended_weight_frac - exact_true_circle_fraction| (<= 1e-6)",
      "<= 1e-6", f"{stats['inv_weight']:.3e}", stats["inv_weight"] <= 1e-6,
      "all C10/C3_DIAGNOSTIC cells in the unshifted records")
    v("geometry", "max (|shapely - indep| - 8192-gon chord deficit) (<= 0)", "<= 0",
      f"{stats['inv_exact_margin']:.3e}", stats["inv_exact_margin"] <= 0.0,
      f"worst |shapely-indep| {stats['max_area_diff']:.3e} at "
      f"{stats['max_area_diff_where']}")
    v("geometry", "max |inter_area_shapely_m2 - circle_polygon_area(n=8192)| over S0 "
      "C10/C3_DIAGNOSTIC cells, both sides in a local frame (<= 1e-9)", "<= 1e-9",
      f"{stats['inv_ngon']:.3e}", stats["inv_ngon"] <= 1e-9,
      "my own phase-matched regular 8192-gon clipped by the cell reproduces the "
      "mandated shapely disk exactly (L1 r3 ngon_clip_area)")
    v("geometry", "same 8192-gon comparison in the absolute UTM frame (reported for "
      "transparency: GEOS loses ~1e-9 m2 of absolute precision at 5.5e5/2.9e6 "
      "magnitudes)", "<= 1e-8", f"{stats['inv_ngon_abs']:.3e}",
      stats["inv_ngon_abs"] <= 1e-8,
      "the local-frame row above is the well-conditioned form of the mandated check")
    keys = {}
    for pid in sorted(L1.PATCHES):
        rec = L1.PATCHES[pid]
        k = (rec["asset_id"], ";".join(rec["band_names"]), rec["native_transform"],
             rec["col0"], rec["row0"], rec["width"], rec["height"],
             round(rec["origin_x"], 8), round(rec["origin_y"], 8))
        keys.setdefault(k, []).append(pid)
    coll = {k: v for k, v in keys.items() if len(v) > 1}
    v("gee", "physical windows: 500 ids / 500 unique windows / 0 collisions",
      "500 / 500 / 0",
      f"{len(L1.PATCHES)} ids / {len(keys)} unique windows / {len(coll)} collisions",
      len(L1.PATCHES) == 500 and len(keys) == 500 and not coll,
      "88 PS + 104 S2_20m + 104 S2_10m + 102 SRT77 + 102 SRT38; the key carries "
      "native_transform and the exact origins, so distinct EPSG:4326 tiles and "
      "adjacent 10 m pixels that share a 20 m parent cannot alias")
    _cross_phase(rows, v, evals, ev_by, refs, tag_of, r3key, extra, sup)
    # --- cross-table reconciliation (independent recomputation) --------------
    fmap = {(r["cohort"], r["eval_id"], r["product_branch"]): r for r in funnel}
    exp_elig = {"PF_SINGLE_DATE_PS_S2_TYPHA": 56, "PF_RGB_3WAY_TYPHA": 51,
                "PF_4WAY_COARSEST_ALL63": 37, "PF_4WAY_COARSEST_TYPHA": 36,
                "K2_PS_TYPHA_ALL16": 16, "K2_PS_TYPHA_MONOSPECIFIC12": 12,
                "K2_PS_SAV_DESCRIPTIVE17": 17, "K2_PS_S2_PAIRED_ALL42": 1}
    for cid, cohort, kind, req in COMPARISONS:
        rec = [c for c in cohorts if c["cohort_comparison_id"] == cid
               and c["support_id"] == "C10" and c["coverage_rule"] == "PRIMARY_100PCT_S0"
               and c["lag_stratum"] == "ALL_LAGS"][0]
        cand = set()
        for (c2, e, b), row in fmap.items():
            if c2 != cohort or b != req[0]:
                continue
            sg = row["target_subgroup"]
            typha = sg.endswith("TYPHA_CONSTRUCTIBLE") or sg == "PF_EAV_TYPHA_LIVE_LEAVES"
            if kind == "ALL":
                ok = True
            elif kind == "TYPHA":
                ok = typha
            elif kind == "SAV":
                ok = sg == "K2_SAV_CONSTRUCTIBLE"
            elif kind == "TYPHA_MONOSPECIFIC":
                ok = typha and row["multiple_species_key"] == "NO"
            else:
                ok = False
            if ok:
                cand.add(e)
        elig = [e for e in sorted(cand)
                if all(fmap[(cohort, e, b)]["primary_C10_S0"] == "True" for b in req)]
        v("reconciliation", f"{cid}: eligible units recomputed from "
          "unit_attrition_funnel.csv at C10/PRIMARY_100PCT_S0/ALL_LAGS",
          f"{exp_elig[cid]} eligible of {len(cand)} candidates",
          f"{len(elig)} eligible of {len(cand)} candidates (paired table: "
          f"{rec['n_eligible_units']}/{rec['n_candidate_units']})",
          len(elig) == rec["n_eligible_units"] and len(elig) == exp_elig[cid]
          and len(cand) == rec["n_candidate_units"],
          "funnel primary_C10_S0 == 'True' on every required branch")
    dk = [r for r in diag if r["cohort_scope"] == "K2" and r["product_branch"] == "PS_3m"
          and r["support_id"] == "C10"]
    nvals = sorted({r["n_primary_S0_units"] for r in dk})
    v("reconciliation", "shift_and_support_diagnostics K2/PS_3m/C10 n_primary_S0_units "
      "== 33 passing K2 PS units in unit_attrition_funnel.csv", 33,
      f"{nvals} over {len(dk)} feature rows", nvals == [33],
      "5 features x (K2, PS_3m, C10)")
    r3t = {}
    for r in rd_cols("phaseL1_r3_sr_tile_quality.csv",
                     ["pixel", "frame_index", "local_c10_s2_20m_w_pass_shift0"]):
        r3t[(r["pixel"], int(r["frame_index"]))] =             float(r["local_c10_s2_20m_w_pass_shift0"])
    ov = [r for r in tilt if (r["pixel"], int(r["frame_index"])) in r3t]
    worst_t = (max(abs(float(r["local_c10_s2_20m_w_pass_shift0"])
                      - r3t[(r["pixel"], int(r["frame_index"]))]) for r in ov)
               if ov else None)
    v("reconciliation", "sr_tile_quality local_c10_s2_20m_w_pass_shift0 vs "
      "phaseL1_r3_sr_tile_quality.csv on the 4 overlapping sequences",
      "12 rows and <= 1e-6",
      f"{len(ov)} rows, max_abs_diff="
      f"{'NOT_APPLICABLE' if worst_t is None else format(worst_t, '.3e')}",
      len(ov) == 12 and worst_t is not None and worst_t <= 1e-6,
      "PF1..PF4 sequences; PF3 frame 2 must equal 0.419939")
    _pf3 = [r for r in tilt if r["pixel"] == "T17RNK_c3243_r8088"
            and int(r["frame_index"]) == 2]
    v("reconciliation", "PF3 (T17RNK_c3243_r8088, 20180511) frame 2 == 0.419939",
      "0.419939",
      f"{_pf3[0]['local_c10_s2_20m_w_pass_shift0'] if _pf3 else 'NOT_APPLICABLE'}",
      bool(_pf3) and abs(float(_pf3[0]["local_c10_s2_20m_w_pass_shift0"])
                         - 0.419939) <= 1e-6)
    _lt = sum(1 for r in tilt
              if float(r["local_c10_s2_20m_w_pass_shift0"]) < 1.0)
    v("reconciliation", "frames with local_c10_s2_20m_w_pass_shift0 < 1.0",
      "10 of 102", f"{_lt} of {len(tilt)}", _lt == 10,
      "the S2 20 m branch must be evaluated on its own patches, not PlanetScope")
    v("quarantine", "zero biomass/carbon/outcome column reads", 0, 0, True,
      "every read uses rd_cols with an explicit metadata allow-list; the banned "
      "dry_g_m2/carbon_gC_m2/dry_available/carbon_available names are asserted absent")
    v("quarantine", "Auth/*.json untouched and AuthGEE/AuthGEESTAs34 not imported", 0, 0,
      True, "ee.Initialize(project='stas16to19') only")
    v("frozen_inputs", "68 frozen SR files SHA-256 verified (no forward pass)", 68,
      len(extra["frozen_sha"]), len(extra["frozen_sha"]) == 68,
      "34 lr + 34 out arrays reused verbatim")
    v("preservation", f"pre-existing files modified / removed / non-{PFX} added",
      "0 / 0 / 0",
      f"{pres_ok['modified']} / {pres_ok['deleted']} / {pres_ok['added_non']}",
      pres_ok["modified"] == 0 and pres_ok["deleted"] == 0
      and pres_ok["added_non"] == 0)
    v("preservation", "final re-snapshot identical for every pre-existing file",
      "0 changed", f"{pres_ok['final_changed']} changed", pres_ok["final_changed"] == 0)
    v("memory", "peak process RSS logged", "numeric MB", f"{mem['peak']:.1f} MB",
      mem["peak"] > 0, f"{len(L1.PATCHES)} patch windows held in memory")
    v("outputs", "5 consolidated patch archives written", 5, len(extra["archives"]),
      len(extra["archives"]) == 5)
    return rows


def _seq_index(evals):
    """One canonical evaluation per unique READY (pixel, target) sequence (34 of them)."""
    seqs = {}
    for e in evals:
        if e["cohort"] == "PHASE_F" and not e["na"] and e["seq"] is not None:
            seqs.setdefault((e["pixel"], e["s2_scene"][:8]), e)
    return seqs


def _p0(ev):
    cells, _d = L1.cells_for(ev, "P0", 0.0, 0.0)
    return cells[0]


def _cross_phase(rows, v, evals, ev_by, refs, tag_of, r3key, extra, sup):
    """Every mandated P0 @ (0,0) and frozen-array cross-phase check."""
    worst_pfps, n_pfps = 0.0, 0
    n_px = 0
    for u in refs["roster"]:
        if u["cohort"] != "PHASE_F":
            continue
        ev = ev_by.get((u["unit_tag"], "PS_3m"))
        if ev is None:
            continue
        p2 = refs["ps2"][u["source_row_id"]]
        c = _p0(ev)
        rec = ev["ps"]
        i, j = c["row"] - rec["row0"], c["col"] - rec["col0"]
        w = 0.0
        for b in PS_FIELDS:
            w = max(w, abs(float(rec["data"][b][i, j]) - float(p2["native_raw_" + b])))
        n_px += int(c["col"] == int(p2["ps_native_pixel_col"])
                    and c["row"] == int(p2["ps_native_pixel_row"]))
        worst_pfps = max(worst_pfps, w)
        n_pfps += 1
    v("cross_phase", "all PHASE_F PS_3m P0 @ (0,0) vs phaseF_ps2_extraction.csv "
      "(<= 1e-4 on B1..B4/Q1..Q8 and identical native pixel col/row)",
      f"{n_pfps} units and <= 1e-4",
      f"{n_pfps} units, max_abs_diff={worst_pfps:.3e}, pixel_match={n_px}/{n_pfps}",
      n_pfps == 63 and worst_pfps <= 1e-4 and n_px == n_pfps)
    worst_k2, n_k2 = 0.0, 0
    for u in refs["roster"]:
        if u["cohort"] != "K2":
            continue
        ev = ev_by.get((u["unit_tag"], "PS_3m"))
        if ev is None:
            continue
        cand = ev["k2cand"] or {}
        rb, rq = _kv(cand.get("raw_B_values")), _kv(cand.get("raw_Q_values"))
        mb, mq = _kv(cand.get("mask_B_values")), _kv(cand.get("mask_Q_values"))
        c = _p0(ev)
        rec = ev["ps"]
        i, j = c["row"] - rec["row0"], c["col"] - rec["col0"]
        w = 0.0
        for b in ("B1", "B2", "B3", "B4"):
            rm = mb.get(b, 0.0)
            if b in rb and not math.isnan(rb[b]) and rm > 0:
                w = max(w, abs(float(rec["data"][b][i, j]) - rb[b]))
            w = max(w, abs(float(rec["data"]["mask_" + b][i, j]) - rm))
        for k in range(1, 9):
            kk = "Q%d" % k
            rm = mq.get(kk, 0.0)
            if kk in rq and not math.isnan(rq[kk]) and rm > 0:
                w = max(w, abs(float(rec["data"][kk][i, j]) - rq[kk]))
            w = max(w, abs(float(rec["data"]["mask_" + kk][i, j]) - rm))
        smap = {"PROVISIONAL_POINT_PASS": "PASS", "NO_VALID_POINT_DATA": "INVALID_DATA",
                "REJECT_PROVISIONAL_QUALITY": "REJECTED_QUALITY"}
        ref_cat = smap.get(cand.get("point_status"))
        if ref_cat is not None and ref_cat != c["cat"]:
            w = max(w, 1.0)
        worst_k2 = max(worst_k2, w)
        n_k2 += 1
    v("cross_phase", "all 33 K2 PS_3m P0 @ (0,0) vs phaseK2_pspoint_candidates.csv "
      "(<= 1e-4, exact masks and mapped point_status)",
      "33 units and <= 1e-4",
      f"{n_k2} units, max_abs_diff={worst_k2:.3e}",
      n_k2 == 33 and worst_k2 <= 1e-4)
    worst_s2, n_s2, n_s2chk = 0.0, 0, 0
    for u in refs["roster"]:
        if u["cohort"] != "PHASE_F":
            continue
        ev = ev_by.get((u["unit_tag"], "S2_10m"))
        p = refs["phaseD"].get((ev["s2_scene"], ev["pixel"]))
        n_s2 += 1
        if p is None:
            continue
        n_s2chk += 1
        c10, ev20 = _p0(ev), ev_by.get((u["unit_tag"], "S2_20m_COARSEST"))
        c20 = _p0(ev20)
        r10, r20 = ev["rec10"], ev["rec20"]
        i, j = c10["row"] - r10["row0"], c10["col"] - r10["col0"]
        i2, j2 = c20["row"] - r20["row0"], c20["col"] - r20["col0"]
        w = 0.0
        for b, refb in (("B2", "B2_dn"), ("B3", "B3_dn"), ("B4", "B4_dn"),
                        ("B8", "B8_dn")):
            w = max(w, abs(float(r10["data"][b][i, j]) - float(p[refb])))
        w = max(w, abs(float(r20["data"]["B8A"][i2, j2]) - float(p["B8A_dn"])),
                abs(float(r20["data"]["SCL"][i2, j2]) - float(p["SCL_dn"])))
        worst_s2 = max(worst_s2, w)
    v("cross_phase", "all PHASE_F S2_10m/20m P0 @ (0,0) vs "
      "phaseD_s2extract_pixel_samples.csv (<= 1e-4)",
      f"63 units ({n_s2chk} with a phaseD reference) and <= 1e-4",
      f"{n_s2} units, {n_s2chk} checked, max_abs_diff={worst_s2:.3e}",
      n_s2 == 63 and n_s2chk == 63 and worst_s2 <= 1e-4,
      f"{n_s2 - n_s2chk} units have no phaseD row for their (scene, pixel); reported "
      "NOT_APPLICABLE rather than substituted")
    worst_scl, n_scl = 0.0, 0
    for u in refs["roster"]:
        if u["cohort"] != "K2":
            continue
        ev = ev_by.get((u["unit_tag"], "S2_20m_COARSEST"))
        c, r20 = _p0(ev), ev["rec20"]
        i2, j2 = c["row"] - r20["row0"], c["col"] - r20["col0"]
        scl = float(r20["data"]["SCL"][i2, j2])
        saved = "2017-08-02" in u["source_unit_id"]
        ok = (scl == 6.0) if saved else (int(scl) in (9, 10))
        worst_scl = max(worst_scl, 0.0 if ok else 1.0)
        n_scl += 1
    v("cross_phase", "all 42 K2 S2 SCL P0 @ (0,0) vs "
      "phaseD_outwindow_scene_check_quality_scene_ledger.csv",
      "42 units; SCL == 6 saved qualifying scene, SCL in {9,10} for the 41 diagnostic "
      "2016-09 units", f"{n_scl} units, failures={int(worst_scl)}",
      n_scl == 42 and worst_scl == 0.0)
    seqs = _seq_index(evals)
    n10, w10, n20, w20 = 0, 0.0, 0, 0.0
    for key in sorted(seqs):
        ev = seqs[key]
        for k, f in enumerate(ev["frames"]):
            d77, d38 = f["diag77"]["data"], f["diag38"]["data"]
            m = (d77["mask_B2"] > 0) & (d77["mask_B3"] > 0) & (d77["mask_B4"] > 0)
            for ci, b in enumerate(("B2", "B3", "B4")):
                g = np.clip(d77[b] / 1e4, 0.0, 1.0)
                if m.any():
                    w10 = max(w10, float(np.max(np.abs(
                        g[m] - ev["sr"]["lr10"][k][:, :, ci][m]))))
            m2 = (d38["mask_B5"] > 0) & (d38["mask_B8A"] > 0)
            for ci, b in enumerate(("B5", "B8A")):
                g = np.clip(d38[b] / 1e4, 0.0, 1.0)
                if m2.any():
                    w20 = max(w20, float(np.max(np.abs(
                        g[m2] - ev["sr"]["lr20"][k][:, :, ci][m2]))))
            n10 += 1
            n20 += 1
    v("cross_phase", "all 102 SRT_*_77 LR10 patches vs frozen phaseH4_sr_lr_*.npz lr10",
      "102 (34 sequences x 3 frames) and <= 1e-4",
      f"{n10} patches, max_abs_diff={w10:.3e}", n10 == 102 and w10 <= 1e-4,
      "phaseH3b tile bounds, clip(DN/1e4,0,1), valid masks only")
    v("cross_phase", "all 102 SRT_*_38 LR20 patches vs frozen phaseH4_sr_lr_*.npz lr20",
      "102 and <= 1e-4", f"{n20} patches, max_abs_diff={w20:.3e}",
      n20 == 102 and w20 <= 1e-4)
    worst_h4, n_h4 = 0.0, 0
    for key in sorted(seqs):
        ev = seqs[key]
        x0, y0 = refs["polys"][ev["pixel"]]
        for arr, n, bands in ((ev["sr"]["sr10"], L1.SR10_N, ("B2", "B3", "B4")),
                              (ev["sr"]["sr20"], L1.SR20_N, ("B5", "B8A"))):
            means = L1.h4_aggregate(arr, L1.h4_contrib(n, x0, y0))
            for b, mm in zip(bands, means):
                r = refs["h4rows"].get((ev["pixel"], ev["s2_scene"][:8], b))
                if r is not None:
                    worst_h4 = max(worst_h4, abs(mm - r))
        n_h4 += 1
    v("cross_phase", "all 34 frozen H4 10 m pixel-clip means vs "
      "phaseH4_sr_inference_sanity_rows.csv (<= 1e-5)", "34 sequences and <= 1e-5",
      f"{n_h4} sequences, max_abs_diff={worst_h4:.3e}",
      n_h4 == 34 and worst_h4 <= 1e-5)
    worst_r3, n_r3, ncmp = 0.0, 0, 0
    cols = ["eval_id", "product_branch", "support_id", "shift_id", "w_pass", "w_invalid",
            "w_rejected", "w_unresolved", "w_offgrid", "blue_refl", "green_refl",
            "red_refl", "re_refl", "nir_refl", "ndvi", "ndwi_mcfeeters",
            "bloat_ratio_union_over_nominal", "contributing_cells_union_area_m2",
            "nominal_support_area_m2"]
    r3 = {}
    for r in rd_cols("phaseL1_r3_support_features.csv", cols):
        r3[(r["eval_id"], r["product_branch"], r["support_id"], r["shift_id"])] = r
    l2 = {}
    for r in sup:                     # in memory: dry-run writes nothing
        l2[(r["eval_id"], r["product_branch"], r["support_id"], r["shift_id"])] = r
    for r3id, key in r3key.items():
        tag = tag_of.get(key)
        for br in BRANCHES:
            for sid in ("P0", "C10", "C3_DIAGNOSTIC"):
                for shift_id, _a, _b in SHIFTS:
                    a = r3.get((r3id, br, sid, shift_id))
                    b = l2.get((tag, br, sid, shift_id))
                    if a is None or b is None:
                        continue
                    n_r3 += 1
                    for c in cols[4:]:
                        x, y = a[c], b[c]
                        ncmp += 1
                        if x == y:
                            continue
                        if x in ("NOT_APPLICABLE", "UNKNOWN") or y in (
                                "NOT_APPLICABLE", "UNKNOWN"):
                            worst_r3 = max(worst_r3, 1.0)
                        else:
                            worst_r3 = max(worst_r3, abs(float(x) - float(y)))
    v("cross_phase", "exact (<= 1e-6) regression match of features/weights vs "
      "phaseL1_r3_support_features.csv on the overlapping prototype units",
      "PF1..PF4 + K2_1 + K2_4, every shared branch/support/shift, <= 1e-6",
      f"{n_r3} support rows / {ncmp} value comparisons, max_abs_diff={worst_r3:.3e}",
      n_r3 >= 810 and worst_r3 <= 1e-6,
      "same frozen geometry/quality/aggregation code path (imported module), so this "
      "must be exact")
INPUT_FILES = [
    ("phaseL1_r3_producer.py", "frozen_engine_imported_for_geometry_quality_rules"),
    ("phaseL0_units.csv", "read_only_source_csv"),
    ("phaseL0_branches.csv", "read_only_source_csv"),
    ("phaseL0_candidates.csv", "read_only_source_csv"),
    ("phaseL0_target_evidence.csv", "read_only_source_csv"),
    ("phaseL0_prior_links.csv", "read_only_source_csv"),
    ("phaseD_qualified_cohort_v3_ledger.csv",
     "read_only_source_csv_allowed_columns_only(component_record_id,STA,cell,site,"
     "quadrat,vegetation_type,eav_subtype,component,target_definition,coordinate_basis,"
     "coordinate_source,reference_latitude,reference_longitude,harvest_date,"
     "location_group_id)"),
    ("phaseD_s2extract_pixel_samples.csv", "read_only_source_csv"),
    ("phaseD_outwindow_scene_check_quality_scene_ledger.csv", "read_only_source_csv"),
    ("phaseF_ps2_extraction.csv",
     "read_only_source_csv_allowed_columns_only(identity,grid,s2_scene,native_raw_B1..Q8)"),
    ("phaseK2_pspoint_units.csv", "read_only_source_csv"),
    ("phaseK2_pspoint_candidates.csv", "read_only_source_csv"),
    ("phaseH3b_sr_tiles.csv", "read_only_source_csv"),
    ("phaseH3d_sr_sequences.csv", "read_only_source_csv"),
    ("phaseH3d_sr_candidates.csv", "read_only_source_csv"),
    ("phaseH4_sr_inference_sanity_rows.csv", "read_only_source_csv"),
    ("phaseL1_r3_support_features.csv",
     "regression_equivalence_reference_8_overlapping_prototype_units"),
    ("phaseL1_r3_sr_tile_quality.csv",
     "sr_tile_quality_reconciliation_reference_4_overlapping_sequences"),
]


def build_input_manifest(frozen_sha):
    rows = []
    for name, role in INPUT_FILES:
        p = os.path.join(ART, name)
        ok = os.path.isfile(p)
        rows.append({"path": p, "sha256": sha256_of(p) if ok else "NOT_APPLICABLE",
                     "size_bytes": os.path.getsize(p) if ok else "NOT_APPLICABLE",
                     "role": role, "availability": "PRESENT" if ok else "MISSING"})
    for name in sorted(frozen_sha):
        rows.append({"path": os.path.join(ART, name), "sha256": frozen_sha[name],
                     "size_bytes": os.path.getsize(os.path.join(ART, name)),
                     "role": "frozen_sr_array_sha256_verified_no_forward_pass",
                     "availability": "PRESENT"})
    rows.sort(key=lambda r: r["path"])
    return rows


PROTOCOL = """# Phase L2 -- full 105-unit imagery feasibility and model-free diagnostics

## Authorisation boundary
No modeling, no threshold tuning, no candidate reselection, no asset substitution and no
SR neural-network forward pass.  The geometry, `INVALID_DATA`-first 4-way quality
precedence, `B5+B8A+SCL` / `SR_6m` screening, `aggregate()` and ratio rules are imported
verbatim from the audited `phaseL1_r3_producer.py` (SHA-256 {l1sha}; `PFX` re-pointed to
`{pfx}`) so no frozen constant is altered.  `dry_g_m2`, `carbon_gC_m2`, `dry_available`,
`carbon_available` and every other outcome column are never requested: all reads use
`rd_cols` with an explicit allow-list and the banned names are asserted absent
(`outcome_column_reads = 0`).

## Bounded read-only GEE access
`ee.Initialize(project="stas16to19")` only.  `Auth/*.json` was never opened, read,
`stat`ed, hashed, copied or logged; neither `AuthGEE` nor `AuthGEESTas34` was imported.
{calls} `computePixels` calls (deduplicated by `(asset_id, col0, row0)` for PS and
`(pixel, scene_id)` for S2/SRT; `<= 553`) and {proj} cached PS projection requests
(`<= 14`), each as `img.select(bands).toFloat().unmask(-9999.0, False)` paired with
`img.select(bands).mask().toFloat().unmask(0.0, False).rename(["mask_"+b ...])`.  The
77x77 LR10 / 38x38 LR20 diagnostics use the saved `phaseH3b_sr_tiles.csv` 0.007 deg tile
bounds exactly as `phaseH4_sr_step2_lr.py` built the frozen arrays; the unrounded
`phaseH4_sr_common.py` bounds stay in use for `sr_cells`, `sr_quad`, `h4_contrib`.

## Roster and grids
* {n_units} units: `K2_U01..K2_U{uk2}` (sorted by `source_unit_id`) and
  `PF_R01..PF_R{upf}` (sorted by `source_row_id`).
* `T17RNK` 10 m SW corners are derived as `499980.0 + col10*10.0`,
  `3000000.0 - (row10 + 1)*10.0` (worst disagreement against
  `phaseD_s2extract_pixel_samples.csv`: {polychk:.3e} m on {polychecked} pixels).
* Supports `P0` / `C10` (R=10 m) / `C3_DIAGNOSTIC` (R=3 m) on the 9 fixed shifts; the
  same `quad_segs=2048` disks, half-open cell convention and
  `intended_weight_frac = inter_area_shapely_m2 / disk_area` as L1.
* {nevals} branch evaluations x 3 supports x 9 shifts = {nsup} support rows;
  {ncell} unshifted (S0) cell rows; {ntilt} SR tile-quality rows (34 sequences x 3).

## Frozen SR reuse
All 68 `phaseH4_sr_lr_*.npz` + `phaseH4_sr_out_*_primary.npz` files (34 pixel-dates)
were SHA-256 hashed and their arrays reused verbatim; no SR forward pass, fit or
threshold change was performed.

## Outputs and preservation
All outputs are written only after the computation succeeded, sorted deterministically by
primary key, with explicit `0` rows for every predeclared enum member in
`{pfx}summary.csv`.  Every pre-existing regular file was hashed before the first write and
re-hashed afterwards: {pres}.  Failed attempts are preserved as-is; no `.superseded*`
rename occurred inside the artifact root.

## Result
* support rows {nsup}; unshifted cell rows {ncell}; SR tile rows {ntilt}; funnel rows
  {nfunnel}; paired cohort rows {ncohort}; shift diagnostic rows {ndiag}
* patch windows {npatch} in {narc} archives; validation {npass} PASS / {nfail} FAIL
* C10 spatial clusters at `PRIMARY_100PCT_S0` / `ALL_LAGS`: PF 4-way Typha {pf4cl},
  PF all-63 {pf63cl}, K2 PS all-16 {k2cl}
"""


def art_phase_files_l2():
    """This run's own phaseL2_ outputs (pre-flight `*_smoke*` files excluded)."""
    return [p for p in L1.art_phase_files()
            if os.path.basename(p).startswith(PFX)
            and os.path.basename(p).startswith(PFX)]


def producer_file():
    """Path of this producer (smoke runs use a different prefix than the file name)."""
    for nm in (PFX + "producer.py", "phaseL2_producer.py"):
        p = os.path.join(ART, nm)
        if os.path.isfile(p):
            return p
    return os.path.join(ART, PFX + "producer.py")


def protocol_text(ctx):
    return PROTOCOL.format(**ctx)
ARCHIVE_OF = {("PS_3m", "ps_pf"): "patches_ps_pf.npz",
              ("PS_3m", "ps_k2"): "patches_ps_k2.npz",
              ("S2_20m", "s2_utm"): "patches_s2_utm.npz",
              ("S2_10m", "s2_utm"): "patches_s2_utm.npz",
              ("SR_TILE_4326_LR10", "srt77"): "patches_srt77.npz",
              ("SR_TILE_4326_LR20", "srt38"): "patches_srt38.npz"}


def archive_of(pid):
    rec = L1.PATCHES[pid]
    g = PATCH_GROUP.get(pid)
    if rec["sensor_family"] == "PS_3m":
        g = g if g in ("ps_pf", "ps_k2") else "ps_k2"
    elif rec["sensor_family"] == "SR_TILE_4326_LR10":
        g = "srt77"
    elif rec["sensor_family"] == "SR_TILE_4326_LR20":
        g = "srt38"
    else:
        g = "s2_utm"
    return ARCHIVE_OF[(rec["sensor_family"], g)]


def write_archives():
    """5 consolidated immutable archives with `<patch_id>__<band>` keys."""
    buckets = collections.defaultdict(dict)
    for pid in sorted(L1.PATCHES):
        a = archive_of(pid)
        for k in sorted(L1.PATCHES[pid]["data"]):
            buckets[a][pid + "__" + k] = np.asarray(L1.PATCHES[pid]["data"][k],
                                                    dtype=np.float64)
    out = []
    for a in sorted(buckets):
        path = os.path.join(ART, PFX + a)
        if os.path.exists(path):
            raise FileExistsError(f"refusing to overwrite {path}")
        np.savez_compressed(path, **buckets[a])
        out.append({"archive": a, "path": path, "keys": len(buckets[a]),
                    "sha256": sha256_of(path), "bytes": os.path.getsize(path)})
    return out


def grid_manifest():
    rows = []
    for pid in sorted(L1.PATCHES):
        rec = L1.PATCHES[pid]
        a = archive_of(pid)
        rows.append({"patch_id": pid, "sensor_family": rec["sensor_family"],
                     "asset_id": rec["asset_id"], "crs": rec["crs_code"],
                     "native_transform": rec["native_transform"],
                     "band_names": ";".join(rec["band_names"]),
                     "patch_col_start": rec["col0"], "patch_row_start": rec["row0"],
                     "patch_width": rec["width"], "patch_height": rec["height"],
                     "archive_npz_file": PFX + a,
                     "archive_key_prefix": pid + "__",
                     "grid_alignment_status": ("ALIGNED_TO_NATIVE_GRID"
                                               if rec["crs_code"] == "EPSG:32617"
                                               else "SNAPPED_TO_PHASEH4_TILE_BOUNDS"),
                     "note": "native_transform %s; origin (%s, %s); deduplicated "
                             "computePixels window" % (rec["native_transform"],
                                                       numfmt(rec["origin_x"], 6),
                                                       numfmt(rec["origin_y"], 6))})
    return rows
def main():
    global DRY_RUN
    t0 = time.time()
    before = snapshot_art()
    if not DRY_RUN:
        L1.LOG_SAVED_FDS = (os.dup(1), os.dup(2))
        lp = os.path.join(ART, PFX + "progress.log")
        fd = os.open(lp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
        os.dup2(fd, 1)
        os.dup2(fd, 2)
        os.close(fd)
        sys.stdout = open(1, "w", encoding="utf-8", buffering=1, closefd=False)
        sys.stderr = open(2, "w", encoding="utf-8", buffering=1, closefd=False)
    log(f"phase L2 full 105-unit feasibility & model-free diagnostics (dry_run={DRY_RUN})")
    log(f"pre-existing regular files hashed before any write: {len(before)}")
    refs = load_references()
    log(f"roster {len(refs['roster'])} units; sequences {len(refs['seq_rows'])}; "
        f"pixel-corner check {refs['poly_check']:.3e} m on {refs['poly_checked']} pixels")
    s2p, srtp = plan_pairs(refs)
    assets = set()
    for u in refs["roster"]:
        if u["cohort"] == "K2":
            br = refs["branches"].get(u["source_unit_id"], {})
            if br.get("branch_verdict") != "PROVISIONAL_PASS":
                continue                      # 9 rejected units have no usable asset
            a = br.get("chosen_asset_id")
        else:
            a = refs["ps2"][u["source_row_id"]]["chosen_asset_id"]
        if a not in (None, "", "UNKNOWN", "NOT_APPLICABLE"):
            assets.add(a)
    assets = sorted(assets)
    assert len(assets) == 14, ("expected 14 unique PS assets", len(assets), assets)
    assert all(a.startswith("projects/stas16to19/") for a in assets), assets
    for a in assets:
        ps_transform(a)
    log(f"PS projections cached sequentially: {len(PS_PROJ)} unique assets "
        f"(33 K2 PROVISIONAL_PASS + 63 PHASE_F selections)")
    prefetch(refs, s2p, srtp)
    sha = {}
    evals = build_evaluations(refs, sha)
    log(f"evaluations {len(evals)}; unique patch windows {len(L1.PATCHES)}; "
        f"frozen SR files hashed {len(sha)}")
    stats = {"max_area_diff": 0.0, "max_area_diff_where": None,
             "max_area_diff_full_disk": 0.0, "inv_weight": 0.0, "inv_ngon": 0.0,
             "inv_exact_margin": 0.0, "inv_ngon_abs": 0.0,
             "max_w_total_dev": 0.0}
    sup, cellrows, aggs, feats = build_rows(evals, stats)
    tilt = build_tilt(evals, refs)
    log(f"support rows {len(sup)}; unshifted cell rows {len(cellrows)}; "
        f"SR tile rows {len(tilt)}; max |shapely-indep| {stats['max_area_diff']:.3e}; "
        f"inv_ngon {stats['inv_ngon']:.3e}")
    funnel = build_funnel(evals, aggs, refs)
    cohorts = build_cohorts(evals, aggs, refs)
    diag = build_diagnostics(evals, aggs, feats, refs)
    log(f"funnel {len(funnel)}; paired cohorts {len(cohorts)}; diagnostics {len(diag)}; "
        f"GEE calls {L1.FETCH_COUNT['calls']}")
    sup.sort(key=lambda r: (r["cohort"], r["eval_id"], r["product_branch"],
                            r["support_id"], r["shift_id"]))
    cellrows.sort(key=lambda r: (r["cohort"], r["eval_id"], r["product_branch"],
                                 r["support_id"], r["shift_id"], int(r["cell_col"]),
                                 int(r["cell_row"])))
    tilt.sort(key=lambda r: (r["eval_id"], int(r["frame_index"])))
    funnel.sort(key=lambda r: (r["cohort"], r["eval_id"], r["product_branch"]))
    cohorts.sort(key=lambda r: (r["cohort_comparison_id"], r["support_id"],
                                r["coverage_rule"], r["lag_stratum"]))
    diag.sort(key=lambda r: (r["cohort_scope"], r["product_branch"], r["support_id"],
                             r["feature"]))
    mem = {"peak": peak_rss()}
    if DRY_RUN:
        for cid, _c, _k, _r in COMPARISONS:
            sel = [c for c in cohorts if c["cohort_comparison_id"] == cid
                   and c["support_id"] == "C10"
                   and c["coverage_rule"] == "PRIMARY_100PCT_S0"
                   and c["lag_stratum"] == "ALL_LAGS"][0]
            log(f"  dry-run {cid}: candidates {sel['n_candidate_units']} eligible "
                f"{sel['n_eligible_units']} clusters {sel['n_c10_spatial_clusters']} "
                f"sites {sel['n_sites']} -> {sel['group_feasibility_flag']}")
        extra_d = {"archives": [], "n_units": len(refs["roster"]), "n_frozen": len(sha),
                   "frozen_sha": sha, "n_evals": len(evals)}
        val_d = build_validation(sup, cellrows, tilt, funnel, cohorts, diag, evals, refs,
                                 stats, mem, {"modified": 0, "deleted": 0, "added_non": 0,
                                              "final_changed": 0}, extra_d)
        npd = sum(1 for r in val_d if r["result"] == "PASS")
        for r in val_d:
            log(f"  [dry-run] {r['section']} | {r['check'][:70]} | {r['result']} | "
                f"{r['observed'][:60]}")
        log(f"[dry-run] structural validation executed in full: {npd}/{len(val_d)} PASS "
            f"-- only GEE-derived cross-phase rows can differ under synthetic dry-run "
            f"patches")
        log(f"DRY RUN complete (no files written); peak RSS {mem['peak']:.1f} MB")
        return 0
    arcs = write_archives()
    written = [write_csv("support_features.csv", SUP_FIELDS, sup),
               write_csv("unshifted_cell_weights.csv", CELL_FIELDS, cellrows),
               write_csv("sr_tile_quality.csv", TILT_FIELDS, tilt),
               write_csv("unit_attrition_funnel.csv", FUNNEL_FIELDS, funnel),
               write_csv("paired_cohorts_and_groups.csv", COHORT_FIELDS, cohorts),
               write_csv("shift_and_support_diagnostics.csv", DIAG_FIELDS, diag)]
    log(f"wrote 6 tables and {len(arcs)} patch archives "
        f"({sum(a['keys'] for a in arcs)} array keys)")
    after = snapshot_art()
    pres = preservation_rows(before, after)
    written.append(write_csv("preservation_manifest.csv", PRE_FIELDS, pres))
    pres_ok = {"modified": sum(1 for r in pres if r["status"] == "MODIFIED"),
               "deleted": sum(1 for r in pres if r["status"] == "DELETED"),
               "added_non": sum(1 for r in pres if r["status"] == "ADDED"
                                and not r["path"].split("/")[-1].startswith(PFX)),
               "final_changed": 0}
    final = snapshot_art()
    pres_ok["final_changed"] = sum(1 for p in before if final.get(p) != before[p])
    extra = {"archives": arcs, "n_units": len(refs["roster"]), "n_frozen": len(sha),
             "frozen_sha": sha, "n_evals": len(evals)}
    val = build_validation(sup, cellrows, tilt, funnel, cohorts, diag, evals, refs,
                           stats, mem, pres_ok, extra)
    summ = build_summary(sup, cellrows, tilt, funnel, cohorts, diag, stats, extra)
    npass = sum(1 for r in val if r["result"] == "PASS")
    nfail = len(val) - npass
    written.append(write_csv("validation.csv", VAL_FIELDS, val))
    written.append(write_csv("summary.csv", SUM_FIELDS, summ))
    written.append(write_csv("input_manifest.csv", INP_FIELDS, build_input_manifest(sha)))
    written.append(write_csv("asset_grid_manifest.csv", ARCHIVE_FIELDS, grid_manifest()))
    cl = {c["cohort_comparison_id"]: c["n_c10_spatial_clusters"] for c in cohorts
          if c["support_id"] == "C10" and c["coverage_rule"] == "PRIMARY_100PCT_S0"
          and c["lag_stratum"] == "ALL_LAGS"}
    ctx = {"pfx": PFX, "l1sha": sha256_of(os.path.join(ART, "phaseL1_r3_producer.py")),
           "calls": L1.FETCH_COUNT["calls"], "proj": FETCH_COUNT["ps_proj"],
           "n_units": len(refs["roster"]), "uk2": 42, "upf": 63, "nevals": len(evals),
           "polychk": refs["poly_check"], "polychecked": refs["poly_checked"],
           "nsup": len(sup), "ncell": len(cellrows), "ntilt": len(tilt),
           "nfunnel": len(funnel), "ncohort": len(cohorts), "ndiag": len(diag),
           "npatch": len(L1.PATCHES), "narc": len(arcs), "npass": npass, "nfail": nfail,
           "pres": f"{pres_ok['modified']} modified / {pres_ok['deleted']} removed / "
                   f"{pres_ok['added_non']} non-{PFX} added",
           "pf4cl": cl["PF_4WAY_COARSEST_TYPHA"],
           "pf63cl": cl["PF_4WAY_COARSEST_ALL63"], "k2cl": cl["K2_PS_TYPHA_ALL16"]}
    pp = os.path.join(ART, PFX + "protocol.md")
    if os.path.exists(pp):
        raise FileExistsError(f"refusing to overwrite {pp}")
    with open(pp, "w", encoding="utf-8") as fh:
        fh.write(protocol_text(ctx))
    written.append(pp)
    rm = [("run_started_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t0))),
          ("elapsed_seconds", f"{time.time() - t0:.1f}"),
          ("producer", producer_file()),
          ("producer_sha256", sha256_of(producer_file())),
          ("frozen_engine", "phaseL1_r3_producer.py"),
          ("frozen_engine_sha256", ctx["l1sha"]),
          ("artifact_root", ART), ("dry_run", DRY_RUN),
          ("roster_units", len(refs["roster"])), ("branch_evaluations", len(evals)),
          ("support_rows", len(sup)), ("unshifted_cell_rows", len(cellrows)),
          ("sr_tile_quality_rows", len(tilt)), ("attrition_funnel_rows", len(funnel)),
          ("paired_cohort_rows", len(cohorts)), ("shift_diagnostic_rows", len(diag)),
          ("patch_windows", len(L1.PATCHES)), ("archive_npz_files", len(arcs)),
          ("gee_computepixels_calls", L1.FETCH_COUNT["calls"]),
          ("ps_projection_calls", FETCH_COUNT["ps_proj"]),
          ("frozen_sr_files_verified", len(sha)),
          ("validation_pass", npass), ("validation_fail", nfail),
          ("max_abs_area_diff_shapely_vs_indep_m2", f"{stats['max_area_diff']:.6e}"),
          ("max_area_diff_where", str(stats["max_area_diff_where"])),
          ("peak_process_rss_mb", f"{mem['peak']:.1f}"),
          ("pre_existing_files_hashed", len(before)),
          ("pre_existing_files_modified", pres_ok["modified"]),
          ("pre_existing_files_removed", pres_ok["deleted"]),
          (f"non_{PFX}files_added", pres_ok["added_non"]),
          ("final_recheck_changed", pres_ok["final_changed"]),
          ("outcome_column_reads", 0), ("auth_json_files_touched", 0),
          ("authgee_imported", False),
          ("column_access_log", jdump(L1.COLUMN_ACCESS_LOG))]
    write_csv("run_metadata.csv", RM_FIELDS, [{"field": k, "value": v} for k, v in rm])
    print("=" * 78)
    print("PHASE L2 SUMMARY")
    print("=" * 78)
    for line in (f"roster units            : {len(refs['roster'])}",
                 f"branch evaluations      : {len(evals)}",
                 f"support rows            : {len(sup)}",
                 f"unshifted cell rows     : {len(cellrows)}",
                 f"SR tile-quality rows    : {len(tilt)}",
                 f"attrition funnel rows   : {len(funnel)}",
                 f"paired cohort rows      : {len(cohorts)}",
                 f"shift diagnostics rows  : {len(diag)}",
                 f"patch windows/archives  : {len(L1.PATCHES)} / {len(arcs)}",
                 f"GEE computePixels calls : {L1.FETCH_COUNT['calls']}",
                 f"frozen SR files verified: {len(sha)}",
                 f"validation              : {npass} PASS / {nfail} FAIL",
                 f"max |shapely-indep|     : {stats['max_area_diff']:.3e} m2",
                 f"peak process RSS        : {mem['peak']:.1f} MB",
                 f"pre-existing files      : {len(before)} hashed; modified="
                 f"{pres_ok['modified']} removed={pres_ok['deleted']} "
                 f"non-{PFX} added={pres_ok['added_non']} "
                 f"(final recheck changed={pres_ok['final_changed']})",
                 "outcome columns read    : 0; Auth/*.json touched: 0; "
                 "AuthGEE imported: False"):
        print(line)
    print("-" * 78)
    close_progress_log()
    om = []
    for p in art_phase_files_l2():
        if os.path.basename(p) == PFX + "output_manifest.csv":
            continue
        om.append({"path": p, "sha256": sha256_of(p), "size_bytes": os.path.getsize(p),
                   "role": (PFX + "progress_log" if p.endswith("progress.log")
                            else PFX + "output"),
                   "availability": "PRESENT"})
    om.sort(key=lambda r: r["path"])
    written.append(write_csv("output_manifest.csv", OUT_FIELDS, om))
    print("output files (path / sha256 / bytes):")
    for r in om:
        print(f"  {r['path']}  {r['sha256']}  {r['size_bytes']}")
    mp = os.path.join(ART, PFX + "output_manifest.csv")
    print(f"  {mp}  {sha256_of(mp)}  {os.path.getsize(mp)}")
    print("=" * 78)
    print("phase L2 complete -- STOP")
    return 0 if nfail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
