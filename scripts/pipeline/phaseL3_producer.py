#!/usr/bin/env python
"""Phase L3 -- prospective grouped experiment (100% offline, closed specification).

Authorized single execution under `PFX = "phaseL3_"`.  The `Before L3` gate lifts the
outcome quarantine for `dry_g_m2` / `carbon_gC_m2` in THIS script only.  No network,
no GEE, no `ee`/`AuthGEE`/`AuthGEESTAs34`/`phaseL1_r3_producer`/`phaseL2_r3_producer`
import, no torch, no SR forward pass.  All pre-existing artifact files are frozen and
re-hashed before and after the run.
"""
import sys

sys.dont_write_bytecode = True          # before any other import: no .pyc ever

import collections                      # noqa: E402
import csv                              # noqa: E402
import itertools                        # noqa: E402
import json                             # noqa: E402
import math                             # noqa: E402
import os                               # noqa: E402
import time                             # noqa: E402

import numpy as np                      # noqa: E402
import pyproj                           # noqa: E402

PFX = "phaseL3_"
ART = os.path.dirname(os.path.abspath(__file__))
DRY_RUN = "--dry-run" in sys.argv
OUTCOME_COLS = ("dry_g_m2", "carbon_gC_m2")     # authorized for L3 only


def log(msg):
    sys.stdout.write("%s %s\n" % (time.strftime("[%H:%M:%S]"), msg))
    sys.stdout.flush()


def numfmt(v, nd=6):
    if v is None:
        return "NOT_APPLICABLE"
    if isinstance(v, float) and (math.isnan(v) or math.isinf(v)):
        return "NOT_APPLICABLE"
    return ("%." + str(nd) + "f") % v


def jdump(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def _f(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def rd_cols(name, cols, outcome=False):
    """Read only the named columns (RFC-4180); outcome columns only where the closed
    L3 specification authorizes them."""
    for c in cols:
        if c in OUTCOME_COLS and not outcome:
            raise PermissionError("outcome column %s without authorization" % c)
    with open(os.path.join(ART, name), newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            yield {c: r.get(c, "") for c in cols}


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


def sha256_of(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def snapshot_art():
    out = {}
    for root, _d, files in os.walk(ART):
        for f in sorted(files):
            p = os.path.join(root, f)
            if os.path.islink(p) or not os.path.isfile(p):
                continue
            out[p] = (sha256_of(p), os.path.getsize(p))
    return out


def preservation_rows(before, after):
    rows = []
    for p in sorted(set(before) | set(after)):
        b, a = before.get(p), after.get(p)
        st = ("UNCHANGED" if b == a else "MODIFIED") if (b and a) else \
            ("DELETED" if b else "ADDED")
        rows.append({"path": p,
                     "sha256_before": b[0] if b else "NOT_APPLICABLE",
                     "size_before_bytes": b[1] if b else "NOT_APPLICABLE",
                     "sha256_after": a[0] if a else "NOT_APPLICABLE",
                     "size_after_bytes": a[1] if a else "NOT_APPLICABLE",
                     "status": st,
                     "scope_note": ("pre-existing regular file; symlinks excluded"
                                    if b else "created by this run")})
    return rows


def peak_rss():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


LOG_SAVED_FDS = None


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
TARGETS = ["TYPHA_LIVE_DRY_GM2", "TYPHA_LIVE_CARBON_GCM2"]
TARGET_COL = {"TYPHA_LIVE_DRY_GM2": "dry_g_m2",
              "TYPHA_LIVE_CARBON_GCM2": "carbon_gC_m2",
              "SAV_RECORDED_DRY_GM2": "dry_g_m2",
              "SAV_RECORDED_CARBON_GCM2": "carbon_gC_m2"}
SCALES = ["RAW_IDENTITY", "LOG1P_SMEARING"]
CVS = ["LOCO_C10_CLUSTER", "LOSO_SITE"]
ALPHAS = [0.01, 0.1, 1.0, 10.0, 100.0]
B5B = ["S2_20m_COARSEST", "S2_3frame_B8A", "SR_6m_COARSEST"]
FULL5 = ["blue_refl", "green_refl", "red_refl", "nir_refl", "re_refl", "ndvi",
         "ndwi_mcfeeters"]
RGB4 = ["blue_refl", "green_refl", "red_refl", "grvi"]
COMMON6 = ["blue_refl", "green_refl", "red_refl", "nir_refl", "ndvi",
           "ndwi_mcfeeters"]
EXPERIMENTS = {
    "E1_PF_4WAY_C10_PRIMARY": dict(cmp="PF_4WAY_COARSEST_TYPHA", support="C10",
                                   branches=["PS_3m", "S2_20m_COARSEST",
                                             "S2_3frame_B8A", "SR_6m_COARSEST"],
                                   cvs=["LOCO_C10_CLUSTER", "LOSO_SITE",
                                        "L2CO_SPATIAL_S2_STRESS"]),
    "E2_PF_4WAY_P0_INTERSECT36": dict(cmp="PF_4WAY_COARSEST_TYPHA", support="P0",
                                      branches=["PS_3m", "S2_20m_COARSEST",
                                                "S2_3frame_B8A", "SR_6m_COARSEST"],
                                      cvs=["LOCO_C10_CLUSTER", "LOSO_SITE"],
                                      intersect="E1_PF_4WAY_C10_PRIMARY"),
    "E3_PF_4WAY_P0_FULL56": dict(cmp="PF_4WAY_COARSEST_TYPHA", support="P0",
                                 branches=["PS_3m", "S2_20m_COARSEST", "S2_3frame_B8A",
                                           "SR_6m_COARSEST"],
                                 cvs=["LOCO_C10_CLUSTER", "LOSO_SITE"]),
    "E4_PF_RGB_3WAY_C10": dict(cmp="PF_RGB_3WAY_TYPHA", support="C10",
                               branches=["PS_3m", "S2_10m", "SR_3m_RGB"],
                               cvs=["LOCO_C10_CLUSTER", "LOSO_SITE"]),
    "E5_PF_SINGLEDATE_PSS2_C10": dict(cmp="PF_SINGLE_DATE_PS_S2_TYPHA", support="C10",
                                      branches=["PS_3m", "S2_10m", "S2_20m_COARSEST"],
                                      cvs=["LOCO_C10_CLUSTER", "LOSO_SITE"]),
}
BRANCH_PAIRS = {
    "E1_PF_4WAY_C10_PRIMARY": [("SR_6m_COARSEST", "S2_3frame_B8A"),
                               ("SR_6m_COARSEST", "S2_20m_COARSEST"),
                               ("S2_3frame_B8A", "S2_20m_COARSEST"),
                               ("PS_3m", "SR_6m_COARSEST"),
                               ("PS_3m", "S2_20m_COARSEST")],
    "E2_PF_4WAY_P0_INTERSECT36": [("SR_6m_COARSEST", "S2_3frame_B8A"),
                                  ("SR_6m_COARSEST", "S2_20m_COARSEST"),
                                  ("S2_3frame_B8A", "S2_20m_COARSEST"),
                                  ("PS_3m", "SR_6m_COARSEST"),
                                  ("PS_3m", "S2_20m_COARSEST")],
    "E3_PF_4WAY_P0_FULL56": [("SR_6m_COARSEST", "S2_3frame_B8A"),
                             ("SR_6m_COARSEST", "S2_20m_COARSEST"),
                             ("S2_3frame_B8A", "S2_20m_COARSEST"),
                             ("PS_3m", "SR_6m_COARSEST"), ("PS_3m", "S2_20m_COARSEST")],
    "E4_PF_RGB_3WAY_C10": [("SR_3m_RGB", "S2_10m"), ("PS_3m", "SR_3m_RGB"),
                           ("PS_3m", "S2_10m")],
    "E5_PF_SINGLEDATE_PSS2_C10": [("PS_3m", "S2_20m_COARSEST"), ("PS_3m", "S2_10m"),
                                  ("S2_10m", "S2_20m_COARSEST")]}
FEATURE_COLS = ["blue_refl", "green_refl", "red_refl", "re_refl", "nir_refl", "ndvi",
                "ndwi_mcfeeters"]
TGT_FIELDS = ["eval_id", "cohort", "source_unit_id", "source_row_id", "STA", "cell",
              "site", "quadrat", "harvest_date", "pixel", "target_subgroup",
              "multiple_species_key", "dry_g_m2", "carbon_gC_m2", "tc_pct",
              "tc_source_status", "target_status", "nontarget_live_dry_g_m2",
              "sav_chara_present", "sav_completeness_status", "sav_carbon_basis_status",
              "raw_mass_verification", "E0_utm_m", "N0_utm_m", "s2_scene_or_seq",
              "el_E1_pf4way_c10", "el_E2_pf4way_p0_36", "el_E3_pf4way_p0_56",
              "el_E4_pf_rgb3way_c10", "el_E5_pf_1date_c10", "el_shift28_all9",
              "el_k2_ps_typha", "el_k2_ps_sav", "fold_E1_loco_c10", "fold_E1_loso_site",
              "fold_E1_l2co", "fold_E3_loco_c10", "fold_E3_loso_site",
              "fold_E4_loco_c10", "fold_E4_loso_site", "fold_E5_loco_c10",
              "fold_E5_loso_site"]
def load_inputs():
    """Read the 11 named inputs; outcome columns only under the L3 authorization."""
    R = {}
    R["units"] = list(rd_cols("phaseL0_units.csv",
                              ["cohort", "source_unit_id", "source_row_id", "STA",
                               "cell", "site", "quadrat", "harvest_date",
                               "reference_latitude", "reference_longitude",
                               "s2_reference_pixel_id"]))
    R["ledger"] = {r["component_record_id"]: r for r in rd_cols(
        "phaseD_qualified_cohort_v3_ledger.csv",
        ["component_record_id", "STA", "cell", "site", "quadrat",
         "reference_latitude", "reference_longitude", "harvest_date", "dry_g_m2",
         "carbon_gC_m2"], outcome=True)}
    R["master"] = {r["pflux_row"]: r for r in rd_cols(
        "phaseA_master_groundtruth.csv",
        ["pflux_row", "STA", "CELL", "SITE", "dry_g_m2", "TC_pct", "carbon_gC_m2",
         "status_mass", "status_chem", "status_carbon", "raw_mass_verification"],
        outcome=True)}
    R["links"] = {}
    for r in rd_cols("phaseL0_component_links.csv",
                     ["cohort", "source_row_id", "master_pflux_row",
                      "raw_mass_verification"]):
        if r["cohort"] == "PHASE_F" and r["master_pflux_row"]:
            R["links"].setdefault(r["source_row_id"], r["master_pflux_row"])
    R["c1"] = {r["row_id"]: r for r in rd_cols(
        "phaseI_c_targets.csv",
        ["target", "row_id", "dry_g_m2", "tc_pct", "carbon_gC_m2", "tc_status",
         "ndvi"], outcome=True) if r["target"] == "C1"}
    R["k4f"] = list(rd_cols("phaseK4_targetaudit_target_feasibility.csv",
                            ["unit_id", "harvest_key", "target_definition",
                             "feasibility_outcome", "n_contributing_rows",
                             "multiple_species_key", "status_mass_values",
                             "status_chem_values", "status_carbon_values",
                             "raw_mass_verification_values",
                             "component_dry_g_m2_values",
                             "component_carbon_gC_m2_values"]))
    R["k4s"] = list(rd_cols("phaseK4_targetaudit_source_rows.csv",
                            ["unit_id", "harvest_key", "species_original", "pool",
                             "dry_g_m2_documented", "carbon_gC_m2_documented",
                             "status_mass", "status_chem", "status_carbon",
                             "raw_mass_verification"], outcome=True))
    R["k5"] = {r["harvest_key"]: r for r in rd_cols(
        "phaseK5_targetdefinitions_sav.csv",
        ["harvest_key", "recorded_dry_g_m2_sum", "recorded_carbon_gC_m2_sum",
         "chara_present", "community_completeness_supported",
         "organic_carbon_basis_supported"], outcome=True)}
    R["funnel"] = list(rd_cols("phaseL2_r3_unit_attrition_funnel.csv",
                               ["eval_id", "cohort", "source_unit_id", "source_row_id",
                                "STA", "cell", "site", "quadrat", "harvest_date",
                                "pixel", "target_subgroup", "multiple_species_key",
                                "product_branch", "primary_C10_S0",
                                "primary_C10_all9shifts"]))
    R["paired"] = list(rd_cols("phaseL2_r3_paired_cohorts_and_groups.csv",
                               ["cohort_comparison_id", "support_id", "coverage_rule",
                                "lag_stratum", "n_eligible_units", "n_sites",
                                "n_c10_spatial_clusters",
                                "n_spatial_plus_s2_components",
                                "eligible_eval_ids_json"]))
    R["sup"] = {}
    for r in rd_cols("phaseL2_r3_support_features.csv",
                     ["eval_id", "product_branch", "support_id", "shift_id",
                      "primary_100pct_pass"] + FEATURE_COLS):
        R["sup"][(r["eval_id"], r["product_branch"], r["support_id"],
                  r["shift_id"])] = r
    return R


def elig_set(R, cmp_id, support="C10", coverage="PRIMARY_100PCT_S0"):
    for r in R["paired"]:
        if (r["cohort_comparison_id"] == cmp_id and r["support_id"] == support
                and r["coverage_rule"] == coverage and r["lag_stratum"] == "ALL_LAGS"):
            return set(json.loads(r["eligible_eval_ids_json"])), int(r["n_eligible_units"])
    raise KeyError((cmp_id, support, coverage))


def _sum_k4(R, unit_id, field, species=None, pool=None):
    tot, n = 0.0, 0
    for r in R["k4s"]:
        if r["unit_id"] != unit_id:
            continue
        if species is not None and r["species_original"] != species:
            continue
        if pool is not None and r["pool"] != pool:
            continue
        v = _f(r[field])
        if v is not None:
            tot += v
            n += 1
    return tot, n
def cluster_folds(R, units, plus_s2=False):
    """Connected components of hypot(dE,dN)<=20+1e-6 (plus shared S2_20m scene if
    asked); labels CL01.. / L2C01.. sorted by the smallest member eval_id."""
    idx = {t: i for i, t in enumerate(sorted(units))}
    xy = {t: (float(R["E0"][t]), float(R["N0"][t])) for t in idx}
    par = {t: t for t in idx}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    def uni(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            par[rb] = ra

    ts = sorted(units)
    for i, a in enumerate(ts):
        for b in ts[i + 1:]:
            near = math.hypot(xy[a][0] - xy[b][0], xy[a][1] - xy[b][1]) <= 20.0 + 1e-6
            if near or (plus_s2 and R["scene"].get(a) == R["scene"].get(b)
                        and R["scene"].get(a) is not None):
                uni(a, b)
    groups = collections.defaultdict(list)
    for t in ts:
        groups[find(t)].append(t)
    out = {}
    pre = "L2C" if plus_s2 else "CL"
    for k, members in enumerate(sorted(groups.values(), key=lambda m: min(m)), 1):
        for t in members:
            out[t] = "%s%02d" % (pre, k)
    return out


def site_folds(R, units):
    u = R["unit_meta"]
    keys = sorted({(u[t]["STA"], u[t]["cell"], u[t]["site"]) for t in units})
    lab = {"|".join(k): "ST%02d" % (i + 1) for i, k in enumerate(keys)}
    return {t: lab["|".join((u[t]["STA"], u[t]["cell"], u[t]["site"]))]
            for t in units}, lab


def build_target_table(R):
    """105-row target, provenance and fold table (outcome-authorized)."""
    units = R["units"]
    k2 = sorted([u for u in units if u["cohort"] == "K2"],
                key=lambda u: u["source_unit_id"])
    pf = sorted([u for u in units if u["cohort"] == "PHASE_F"],
                key=lambda u: u["source_row_id"])
    assert len(k2) == 42 and len(pf) == 63, (len(k2), len(pf))
    R["unit_meta"] = {}
    R["scene"] = {}
    for r in rd_cols("phaseL2_r3_unit_attrition_funnel.csv",
                     ["eval_id", "product_branch", "asset_or_seq_id"]):
        if r["product_branch"] == "S2_20m_COARSEST":
            R["scene"].setdefault(r["eval_id"], r["asset_or_seq_id"])
    fut = {}
    for r in R["funnel"]:
        fut.setdefault(r["eval_id"], r)
    tr = pyproj.Transformer.from_crs("EPSG:4326", "EPSG:32617", always_xy=True)
    rows = []
    EL_COLS = ("el_E1_pf4way_c10", "el_E2_pf4way_p0_36", "el_E3_pf4way_p0_56",
               "el_E4_pf_rgb3way_c10", "el_E5_pf_1date_c10", "el_shift28_all9",
               "el_k2_ps_typha", "el_k2_ps_sav")
    # ---- PHASE_F -------------------------------------------------------------
    for i, u in enumerate(pf):
        tag, sid = "PF_R%02d" % (i + 1), u["source_row_id"]
        assert fut[tag]["source_row_id"] == sid, (tag, sid)
        led = R["ledger"][sid]
        mp = R["links"].get(sid)
        mas = R["master"].get(mp) if mp else None
        c1 = R["c1"].get(sid)
        assert mas is not None and c1 is not None, (tag, sid)
        dy, ca = _f(led["dry_g_m2"]), _f(led["carbon_gC_m2"])
        assert dy is not None and ca is not None, tag
        assert abs(dy - float(mas["dry_g_m2"])) <= 1e-6, (tag, "master dry")
        assert abs(ca - float(mas["carbon_gC_m2"])) <= 1e-6, (tag, "master carbon")
        assert abs(dy - float(c1["dry_g_m2"])) <= 1e-6, (tag, "phaseI dry")
        assert abs(ca - float(c1["carbon_gC_m2"])) <= 1e-6, (tag, "phaseI carbon")
        assert c1["tc_status"] == "TC_MEASURED", (tag, c1["tc_status"])
        assert (mas["status_mass"] == mas["status_chem"]
                == mas["status_carbon"] == "VERIFIED"), (
            tag, mas["status_mass"], mas["status_chem"], mas["status_carbon"])
        assert abs(float(mas["TC_pct"]) - float(c1["tc_pct"])) <= 1e-6, (
            tag, mas["TC_pct"], c1["tc_pct"])
        sg = fut[tag]["target_subgroup"]
        row = {k: "NOT_APPLICABLE" for k in TGT_FIELDS}
        for ec in EL_COLS:
            row[ec] = "False"
        E0, N0 = tr.transform(float(led["reference_longitude"]),
                              float(led["reference_latitude"]))
        row.update(eval_id=tag, cohort="PHASE_F", source_unit_id=u["source_unit_id"],
                   source_row_id=sid, STA=u["STA"], cell=u["cell"], site=u["site"],
                   quadrat=u["quadrat"], harvest_date=u["harvest_date"],
                   pixel=u["s2_reference_pixel_id"], target_subgroup=sg,
                   multiple_species_key=fut[tag].get("multiple_species_key", "UNKNOWN"),
                   dry_g_m2=numfmt(dy, 6), carbon_gC_m2=numfmt(ca, 6),
                   tc_pct=numfmt(_f(mas["TC_pct"]), 4),
                   tc_source_status=c1["tc_status"],
                   target_status=("INCLUDED_TYPHA_CANDIDATE"
                                  if sg == "PF_EAV_TYPHA_LIVE_LEAVES"
                                  else "EXCLUDED_NON_TYPHA_EAV"),
                   nontarget_live_dry_g_m2=("UNKNOWN"
                                            if sg == "PF_EAV_TYPHA_LIVE_LEAVES"
                                            else "NOT_APPLICABLE"),
                   raw_mass_verification=mas["raw_mass_verification"],
                   E0_utm_m=numfmt(E0, 4), N0_utm_m=numfmt(N0, 4),
                   s2_scene_or_seq=R["scene"].get(tag, "NOT_APPLICABLE"))
        R["unit_meta"][tag] = u
        R["E0"], R["N0"] = R.get("E0", {}), R.get("N0", {})
        R["E0"][tag], R["N0"][tag] = E0, N0
        rows.append(row)
    k4f = collections.defaultdict(list)
    for r in R["k4f"]:
        k4f[r["unit_id"]].append(r)
    for i, u in enumerate(k2):
        tag, uid = "K2_U%02d" % (i + 1), u["source_unit_id"]
        assert fut[tag]["source_unit_id"] == uid, (tag, uid)
        sg = fut[tag]["target_subgroup"]
        row = {k: "NOT_APPLICABLE" for k in TGT_FIELDS}
        for ec in EL_COLS:
            row[ec] = "False"
        E0, N0 = tr.transform(float(u["reference_longitude"]),
                              float(u["reference_latitude"]))
        row.update(eval_id=tag, cohort="K2", source_unit_id=uid,
                   source_row_id="NOT_APPLICABLE", STA=u["STA"], cell=u["cell"],
                   site=u["site"], quadrat=u["quadrat"],
                   harvest_date=u["harvest_date"], pixel=u["s2_reference_pixel_id"],
                   target_subgroup=sg,
                   multiple_species_key=fut[tag].get("multiple_species_key", "UNKNOWN"),
                   E0_utm_m=numfmt(E0, 4), N0_utm_m=numfmt(N0, 4),
                   s2_scene_or_seq=R["scene"].get(tag, "NOT_APPLICABLE"))
        R["unit_meta"][tag] = u
        R.setdefault("E0", {})[tag] = E0
        R.setdefault("N0", {})[tag] = N0
        if sg == "K2_TYPHA_CONSTRUCTIBLE":
            cand = [x for x in k4f.get(uid, [])
                    if x["target_definition"] == "TYPHA_LIVE_LEAF_DRY_AND_CARBON"
                    and x["feasibility_outcome"] == "DOCUMENTED_CONSTRUCTIBLE"]
            assert len(cand) == 1 and cand[0]["n_contributing_rows"] == "1", tag
            f = cand[0]
            for k in ("status_mass_values", "status_chem_values",
                      "status_carbon_values"):
                assert f[k] == "VERIFIED", (tag, k, f[k])
            dy, _a = _sum_k4(R, uid, "dry_g_m2_documented", "Typha domingensis",
                             "LIVE_AG")
            ca, _b = _sum_k4(R, uid, "carbon_gC_m2_documented", "Typha domingensis",
                             "LIVE_AG")
            nt, nsp = 0.0, set()
            for r in R["k4s"]:
                if r["unit_id"] == uid and r["pool"] == "LIVE_AG":
                    nsp.add(r["species_original"])
                    if r["species_original"] != "Typha domingensis":
                        v = _f(r["dry_g_m2_documented"])
                        if v is not None:
                            nt += v
            assert (nt == 0.0) if len(nsp) == 1 else (nt > 0.0), (tag, nt, nsp)
            row.update(target_status="K2_TYPHA_DESCRIPTIVE_TRANSFER",
                       dry_g_m2=numfmt(dy, 6), carbon_gC_m2=numfmt(ca, 6),
                       tc_pct=numfmt(100.0 * ca / dy, 4),
                       tc_source_status="K4_DOCUMENTED_CONSTRUCTIBLE",
                       nontarget_live_dry_g_m2=numfmt(nt, 6),
                       raw_mass_verification=f["raw_mass_verification_values"])
        elif sg == "K2_SAV_CONSTRUCTIBLE":
            cand = [x for x in k4f.get(uid, [])
                    if x["target_definition"] == "ABOVEGROUND_SAV_DRY_AND_CARBON"]
            assert len(cand) == 1, tag
            kk = R["k5"].get(cand[0]["harvest_key"])
            assert kk is not None, tag
            row.update(target_status="K2_SAV_DESCRIPTIVE_ONLY",
                       dry_g_m2=numfmt(_f(kk["recorded_dry_g_m2_sum"]), 6),
                       carbon_gC_m2=numfmt(_f(kk["recorded_carbon_gC_m2_sum"]), 6),
                       tc_source_status="K5_SAV_DOCUMENTED",
                       sav_chara_present=kk["chara_present"],
                       sav_completeness_status=kk["community_completeness_supported"],
                       sav_carbon_basis_status=kk["organic_carbon_basis_supported"])
        else:
            row.update(target_status="EXCLUDED_NO_FIXED_K2_POINT_PASS",
                       dry_g_m2="UNKNOWN", carbon_gC_m2="UNKNOWN",
                       tc_pct="UNKNOWN", tc_source_status="UNKNOWN",
                       nontarget_live_dry_g_m2="UNKNOWN",
                       raw_mass_verification="UNKNOWN")
        rows.append(row)
    rows.sort(key=lambda r: r["eval_id"])
    bytag = {r["eval_id"]: r for r in rows}
    elcol = {"E1_PF_4WAY_C10_PRIMARY": "el_E1_pf4way_c10",
             "E2_PF_4WAY_P0_INTERSECT36": "el_E2_pf4way_p0_36",
             "E3_PF_4WAY_P0_FULL56": "el_E3_pf4way_p0_56",
             "E4_PF_RGB_3WAY_C10": "el_E4_pf_rgb3way_c10",
             "E5_PF_SINGLEDATE_PSS2_C10": "el_E5_pf_1date_c10"}
    fcol = {"E1_PF_4WAY_C10_PRIMARY": ("fold_E1_loco_c10", "fold_E1_loso_site",
                                       "fold_E1_l2co"),
            "E3_PF_4WAY_P0_FULL56": ("fold_E3_loco_c10", "fold_E3_loso_site", None),
            "E4_PF_RGB_3WAY_C10": ("fold_E4_loco_c10", "fold_E4_loso_site", None),
            "E5_PF_SINGLEDATE_PSS2_C10": ("fold_E5_loco_c10", "fold_E5_loso_site", None)}
    for exp, cfg in EXPERIMENTS.items():
        u_e, n_e = elig_set(R, cfg["cmp"], cfg["support"])
        if cfg.get("intersect"):
            b = EXPERIMENTS[cfg["intersect"]]
            u_b, _n = elig_set(R, b["cmp"], b["support"])
            u_e &= u_b
        cfg["_units"] = sorted(u_e)
        cfg["_n"] = len(cfg["_units"])
        assert (cfg["_n"] == n_e) or cfg.get("intersect"), (exp, cfg["_n"], n_e)
        clf = cluster_folds(R, cfg["_units"])
        stf, _lab = site_folds(R, cfg["_units"])
        cfg["_folds"] = {"LOCO_C10_CLUSTER": clf, "LOSO_SITE": stf}
        if "L2CO_SPATIAL_S2_STRESS" in cfg["cvs"]:
            cfg["_folds"]["L2CO_SPATIAL_S2_STRESS"] = cluster_folds(R, cfg["_units"],
                                                                    plus_s2=True)
        cfg["_nclusters"] = len(set(clf.values()))
        cfg["_nsites"] = len(set(stf.values()))
        for t in cfg["_units"]:
            bytag[t][elcol[exp]] = "True"
        if exp in fcol:
            a, b2, c3 = fcol[exp]
            for t in cfg["_units"]:
                bytag[t][a] = clf[t]
                bytag[t][b2] = stf[t]
                if c3:
                    bytag[t][c3] = cfg["_folds"]["L2CO_SPATIAL_S2_STRESS"][t]
    R["_bytag"] = bytag
    sh28_u, sh28_n = elig_set(R, "PF_4WAY_COARSEST_TYPHA", "C10",
                              "PRIMARY_100PCT_ALL9SHIFTS")
    by_eb = {(r["eval_id"], r["product_branch"]): r for r in R["funnel"]}
    br4 = EXPERIMENTS["E1_PF_4WAY_C10_PRIMARY"]["branches"]
    sh28_f = {t for t in EXPERIMENTS["E1_PF_4WAY_C10_PRIMARY"]["_units"]
              if all(by_eb[(t, b)]["primary_C10_all9shifts"] == "True" for b in br4)}
    assert sh28_u == sh28_f and len(sh28_u) == sh28_n == 28, (
        len(sh28_u), len(sh28_f), sh28_n)
    R["shift28"] = sorted(sh28_u)
    for t in R["shift28"]:
        bytag[t]["el_shift28_all9"] = "True"
    for t in sorted(elig_set(R, "K2_PS_TYPHA_ALL16", "C10")[0]):
        bytag[t]["el_k2_ps_typha"] = "True"
    for t in sorted(elig_set(R, "K2_PS_SAV_DESCRIPTIVE17", "C10")[0]):
        bytag[t]["el_k2_ps_sav"] = "True"
    return rows
def get_y(R, tag, target_id):
    v = R["_bytag"][tag][TARGET_COL[target_id]]
    return None if v in ("UNKNOWN", "", "NOT_APPLICABLE") else _f(v)


def get_x(R, tag, branch, support, shift="S0", req_cols=None):
    r = R["sup"].get((tag, branch, support, shift))
    if r is None or r["primary_100pct_pass"] != "True":
        return None
    need = list(COMMON6 if req_cols is None else req_cols)
    raw_cols = set(need)
    need_grvi = "grvi" in raw_cols
    if need_grvi:
        raw_cols.discard("grvi")
        raw_cols.update(("green_refl", "red_refl"))
    x = {}
    for c in sorted(raw_cols):
        v = _f(r.get(c))
        if v is None:
            return None
        x[c] = v
    if need_grvi:
        g, rr = x["green_refl"], x["red_refl"]
        if abs(g + rr) < 1e-6:
            return None
        x["grvi"] = (g - rr) / (g + rr)
    return x


def ridge_solve(Z, z, alpha):
    """Closed form (Z'Z + alpha I) beta = Z'(z - mean(z)); intercept = mean(z)."""
    zc = float(np.mean(z))
    A = Z.T @ Z + alpha * np.eye(Z.shape[1])
    b = Z.T @ (z - zc)
    return np.linalg.solve(A, b), zc, A, b


def fit_predict(Ztr, ztr, Zte, inner_groups, model):
    """Fit inside one outer training fold; return (zhat_tr, zhat_te, info)."""
    mu = Ztr.mean(axis=0)
    sd = np.maximum(Ztr.std(axis=0), 1e-12)
    Zs, Zt = (Ztr - mu) / sd, (Zte - mu) / sd
    if model == "M0_FOLD_MEAN":
        zc = float(ztr.mean())
        return (np.full(Ztr.shape[0], zc), np.full(Zte.shape[0], zc),
                {"alpha": None, "coefs": None, "intercept": zc,
                 "mu": mu, "sd": sd, "kkt": 0.0})
    alpha = 0.0 if model == "M1_OLS_INDEX" else None
    if alpha is None:
        gs = sorted(set(inner_groups))
        assert len(gs) >= 2, gs
        inner_splits = []
        for g in gs:
            m = np.array([q == g for q in inner_groups], dtype=bool)
            Z_in_tr, Z_in_va = Ztr[~m], Ztr[m]
            mu_i = Z_in_tr.mean(axis=0)
            sd_i = np.maximum(Z_in_tr.std(axis=0), 1e-12)
            inner_splits.append(((Z_in_tr - mu_i) / sd_i, ztr[~m],
                                 (Z_in_va - mu_i) / sd_i, ztr[m]))
        best = None
        for a in ALPHAS:
            err, n = 0.0, 0
            for Zsi, ztri, Zvi, zvai in inner_splits:
                cf, zc_i, _A, _b = ridge_solve(Zsi, ztri, a)
                err += float(np.sum((zvai - (Zvi @ cf + zc_i)) ** 2))
                n += int(len(zvai))
            key = (err / max(n, 1), -a)          # ties -> larger alpha
            if best is None or key < best[0]:
                best = (key, a)
        alpha = best[1]
    cf, zc, A, b = ridge_solve(Zs, ztr, alpha)
    return (Zs @ cf + zc, Zt @ cf + zc,
            {"alpha": alpha, "coefs": cf, "intercept": zc, "mu": mu, "sd": sd,
             "kkt": float(np.max(np.abs(A @ cf - b)))})


def apply_scale(ztr, zhat_tr, zte, scale):
    """RAW_IDENTITY (unclipped) or LOG1P_SMEARING with Duan smearing and 5x capping."""
    if scale == "RAW_IDENTITY":
        return zte.copy(), {"smear": None, "capped": 0, "cap": None}
    S = float(np.mean(np.exp(ztr - zhat_tr)))
    cap = float(np.max(ztr)) + math.log(5.0)
    ncap = int(np.sum(zte > cap))
    y = np.maximum(0.0, S * np.exp(np.minimum(zte, cap)) - 1.0)
    return y, {"smear": S, "capped": ncap, "cap": cap}


def run_config(R, exp, target_id, cv, branch, model, scale, shift="S0", units=None,
               feats=None, foldlab=None, innerlab=None, predictors=None,
               eval_shift=None):
    """One out-of-fold run: fold models + predictions (all tuning inside train folds)."""
    cfg = EXPERIMENTS[exp]
    units = cfg["_units"] if units is None else units
    fl = cfg["_folds"][cv] if foldlab is None else foldlab
    inner = (innerlab if innerlab is not None else
             (cfg["_folds"]["LOSO_SITE"] if cv == "LOSO_SITE"
              else cfg["_folds"]["LOCO_C10_CLUSTER"]))
    cols = (list(predictors) if predictors is not None
            else (["ndvi"] if model == "M1_OLS_INDEX" else list(COMMON6)))
    X, XE, Y = {}, {}, {}
    for t in units:
        y = get_y(R, t, target_id)
        x = (feats.get(t) if feats is not None else
             get_x(R, t, branch, cfg["support"], shift, req_cols=cols))
        xe = (x if eval_shift is None else
              get_x(R, t, branch, cfg["support"], eval_shift, req_cols=cols))
        if y is None or x is None or xe is None:
            continue
        X[t], XE[t], Y[t] = x, xe, y
    kept = sorted(X)
    preds, mrows = [], []
    for fold in sorted({fl[t] for t in kept}):
        te = [t for t in kept if fl[t] == fold]
        tr = [t for t in kept if fl[t] != fold]
        if len(tr) < 2 or not te:
            continue
        Ztr = np.array([[X[t][c] for c in cols] for t in tr], dtype=float)
        Zte = np.array([[XE[t][c] for c in cols] for t in te], dtype=float)
        ytr = np.array([Y[t] for t in tr], dtype=float)
        yte = np.array([Y[t] for t in te], dtype=float)
        ztr = np.log1p(ytr) if scale == "LOG1P_SMEARING" else ytr.copy()
        ig = [inner[t] for t in tr]
        zhat_tr, zhat_te, info = fit_predict(Ztr, ztr, Zte, ig, model)
        yhat, sc = apply_scale(ztr, zhat_tr, zhat_te, scale)
        n_neg = int(np.sum(yhat < 0.0)) if scale == "RAW_IDENTITY" else 0
        mrows.append(dict(
            experiment_id=exp, target_id=target_id, cv_scheme=cv,
            support_id=cfg["support"], product_branch=branch, model_id=model,
            response_scale=scale, fold_id=fold, n_train_fold=len(tr),
            n_test_fold=len(te), predictor_names_json=jdump(cols),
            alpha_selected=("NOT_APPLICABLE" if info["alpha"] is None
                            else numfmt(info["alpha"], 4)),
            duan_smearing=("NOT_APPLICABLE" if sc["smear"] is None
                           else numfmt(sc["smear"], 8)),
            intercept_z=numfmt(info["intercept"], 10),
            coefs_std_json=(jdump([round(float(c), 10) for c in info["coefs"]])
                            if info["coefs"] is not None else "NOT_APPLICABLE"),
            scaler_mean_json=jdump([round(float(c), 10) for c in info["mu"]]),
            scaler_std_json=jdump([round(float(c), 12) for c in info["sd"]]),
            n_negative_preds_fold=n_neg, n_extrap_capped_fold=sc["capped"],
            kkt_max_abs_residual=numfmt(info.get("kkt"), 12)))
        for i, t in enumerate(te):
            zo = (math.log1p(float(yte[i])) if scale == "LOG1P_SMEARING"
                  else float(yte[i]))
            preds.append(dict(
                experiment_id=exp, target_id=target_id, cv_scheme=cv,
                support_id=cfg["support"], product_branch=branch, model_id=model,
                response_scale=scale, eval_id=t, fold_id=fold, n_train_fold=len(tr),
                y_obs=numfmt(float(yte[i]), 8), y_pred=numfmt(float(yhat[i]), 8),
                residual=numfmt(float(yhat[i] - yte[i]), 8),
                sq_error=numfmt(float((yhat[i] - yte[i]) ** 2), 10),
                abs_error=numfmt(float(abs(yhat[i] - yte[i])), 8),
                z_obs=numfmt(zo, 8), z_pred=numfmt(float(zhat_te[i]), 8),
                alpha_selected=("NOT_APPLICABLE" if info["alpha"] is None
                                else numfmt(info["alpha"], 4)),
                duan_smearing=("NOT_APPLICABLE" if sc["smear"] is None
                               else numfmt(sc["smear"], 8)),
                extrap_capped=str(bool(sc["cap"] is not None
                                       and zhat_te[i] > sc["cap"])),
                _y=float(yte[i]), _p=float(yhat[i]), _fold=fold))
    return preds, mrows, kept
def perm_p(delta):
    """Exact two-sided 2^G sign-flip p-value on group mean deltas (None if G>20)."""
    keys = sorted(delta)
    G = len(keys)
    if G > 20 or G < 1:
        return None, G
    obs = abs(sum(delta[k] for k in keys) / G)
    hit, tot = 0, 1 << G
    for mask in range(tot):
        s = 0.0
        for i, k in enumerate(keys):
            s += -delta[k] if (mask >> i) & 1 else delta[k]
        if abs(s / G) >= obs - 1e-12:
            hit += 1
    return hit / tot, G


def metrics_of(preds, m0map):
    """Pooled / group-equal out-of-fold metrics and the exact 2^G tests vs M0."""
    ys = np.array([p["_y"] for p in preds], dtype=float)
    ps = np.array([p["_p"] for p in preds], dtype=float)
    base = np.array([m0map[p["eval_id"]] for p in preds], dtype=float)
    gs = collections.defaultdict(list)
    for i, p in enumerate(preds):
        gs[p["_fold"]].append(i)
    n = len(preds)
    rmse = math.sqrt(float(np.mean((ys - ps) ** 2)))
    mae = float(np.mean(np.abs(ys - ps)))
    sse0 = float(np.sum((ys - base) ** 2))
    dm = {k: float(np.mean((ys[i] - ps[i]) ** 2) - np.mean((ys[i] - base[i]) ** 2))
          for k, i in gs.items()}
    da = {k: float(np.mean(np.abs(ys[i] - ps[i]))
                   - np.mean(np.abs(ys[i] - base[i]))) for k, i in gs.items()}
    pm, G = perm_p(dm)
    pa, _ = perm_p(da)
    return dict(n_units=n, n_groups=G, rmse_pooled=rmse, mae_pooled=mae,
                bias_pooled=float(np.mean(ps - ys)),
                rel_rmse_pct=(None if abs(float(np.mean(ys))) < 1e-15
                              else 100.0 * rmse / float(np.mean(ys))),
                r2_oof_vs_fold_mean=(None if sse0 <= 1e-15
                                     else 1.0 - float(np.sum((ys - ps) ** 2)) / sse0),
                rmse_group_equal=float(np.mean([math.sqrt(float(np.mean((ys[i] - ps[i])
                                                                     ** 2)))
                                                for i in gs.values()])),
                mae_group_equal=float(np.mean([float(np.mean(np.abs(ys[i] - ps[i])))
                                               for i in gs.values()])),
                n_negative_preds=int(np.sum(ps < 0.0)),
                n_extrap_capped=sum(1 for p in preds
                                    if p["extrap_capped"] == "True"),
                p_mse=pm, p_mae=pa, dm=dm, da=da,
                y={p["eval_id"]: float(p["_y"]) for p in preds},
                pr={p["eval_id"]: float(p["_p"]) for p in preds},
                fold={p["eval_id"]: p["_fold"] for p in preds},
                ids=[p["eval_id"] for p in preds])


def models_for(exp, branch):
    if exp == "E4_PF_RGB_3WAY_C10":
        return [("M0_FOLD_MEAN", ["blue_refl", "green_refl", "red_refl"]),
                ("M1_OLS_INDEX", ["grvi"]),
                ("M2_RIDGE_RGB4", RGB4)]
    out = [("M0_FOLD_MEAN", COMMON6), ("M1_OLS_INDEX", ["ndvi"]),
           ("M2_RIDGE_COMMON4B", COMMON6)]
    if branch in B5B:
        out.append(("M2_RIDGE_FULL5B", FULL5))
    return out
PUB_PRED = ["experiment_id", "target_id", "cv_scheme", "support_id", "product_branch",
            "model_id", "response_scale", "eval_id", "fold_id", "n_train_fold", "y_obs",
            "y_pred", "residual", "sq_error", "abs_error", "z_obs", "z_pred",
            "alpha_selected", "duan_smearing", "extrap_capped"]
MODEL_FIELDS = ["experiment_id", "target_id", "cv_scheme", "support_id", "product_branch",
                "model_id", "response_scale", "fold_id", "n_train_fold", "n_test_fold",
                "predictor_names_json", "alpha_selected", "duan_smearing", "intercept_z",
                "coefs_std_json", "scaler_mean_json", "scaler_std_json",
                "n_negative_preds_fold", "n_extrap_capped_fold", "kkt_max_abs_residual"]
OOF_FIELDS = ["experiment_id", "target_id", "cv_scheme", "support_id", "product_branch",
              "model_id", "response_scale", "n_units", "n_groups", "inferential_status",
              "rmse_pooled", "rel_rmse_pct", "mae_pooled", "bias_pooled",
              "r2_oof_vs_fold_mean", "rmse_group_equal", "mae_group_equal",
              "n_negative_preds", "n_extrap_capped", "p_exact_vs_m0_mse",
              "p_exact_vs_m0_mae"]
COMP_FIELDS = ["comparison_kind", "experiment_id", "support_id_A", "support_id_B",
               "target_id", "cv_scheme", "branch_A", "branch_B", "model_id",
               "response_scale", "n_units", "n_groups", "inferential_status",
               "rmse_A_pooled", "rmse_B_pooled", "delta_rmse_pooled", "mae_A_pooled",
               "mae_B_pooled", "delta_mae_pooled", "mean_group_delta_mse",
               "mean_group_delta_mae", "n_groups_A_beats_B_mse",
               "n_groups_A_beats_B_mae", "p_exact_group_mse", "p_exact_group_mae"]


def _inf(model, G):
    if model == "M0_FOLD_MEAN":
        return "NOT_APPLICABLE_M0_FOLD_MEAN"
    return "EXACT_2POW_G_RANDOMIZATION" if G >= 6 else "NOT_APPLICABLE_LT_6_GROUPS"


def run_all(R, kkt):
    """All locked out-of-fold configurations -> predictions, fold models, metrics."""
    preds_rows, model_rows, oof_rows, score = [], [], [], {}
    for exp, cfg in EXPERIMENTS.items():
        for tid in TARGETS:
            for cv in cfg["cvs"]:
                for br in cfg["branches"]:
                    m0map = None
                    for model, predictors in models_for(exp, br):
                        scales = (["RAW_IDENTITY"] if model == "M0_FOLD_MEAN"
                                  else SCALES)
                        for scale in scales:
                            p, m, kept = run_config(R, exp, tid, cv, br, model,
                                                    scale, predictors=predictors)
                            assert len(kept) == cfg["_n"], (
                                exp, tid, cv, br, model, scale, len(kept), cfg["_n"])
                            if not p:
                                continue
                            if model == "M0_FOLD_MEAN":
                                m0map = {q["eval_id"]: q["_p"] for q in p}
                            for q in p:
                                preds_rows.append({k: q[k] for k in PUB_PRED})
                            for r in m:
                                kkt.append(_f(r["kkt_max_abs_residual"]) or 0.0)
                                model_rows.append({k: r[k] for k in MODEL_FIELDS})
                            if m0map is None:
                                continue
                            mt = metrics_of(p, m0map)
                            inf = _inf(model, mt["n_groups"])
                            score[(exp, tid, cv, br, model, scale)] = dict(
                                mt, exp=exp, tid=tid, cv=cv, br=br, model=model,
                                scale=scale, inf=inf, kept=kept,
                                support=cfg["support"])
                            oof_rows.append(dict(
                                experiment_id=exp, target_id=tid, cv_scheme=cv,
                                support_id=cfg["support"], product_branch=br,
                                model_id=model, response_scale=scale,
                                n_units=mt["n_units"], n_groups=mt["n_groups"],
                                inferential_status=inf,
                                rmse_pooled=numfmt(mt["rmse_pooled"], 8),
                                rel_rmse_pct=numfmt(mt["rel_rmse_pct"], 6),
                                mae_pooled=numfmt(mt["mae_pooled"], 8),
                                bias_pooled=numfmt(mt["bias_pooled"], 8),
                                r2_oof_vs_fold_mean=numfmt(mt["r2_oof_vs_fold_mean"], 8),
                                rmse_group_equal=numfmt(mt["rmse_group_equal"], 8),
                                mae_group_equal=numfmt(mt["mae_group_equal"], 8),
                                n_negative_preds=mt["n_negative_preds"],
                                n_extrap_capped=mt["n_extrap_capped"],
                                p_exact_vs_m0_mse=("NOT_APPLICABLE"
                                                   if inf != "EXACT_2POW_G_RANDOMIZATION"
                                                   or mt["p_mse"] is None
                                                   else "%.8f" % mt["p_mse"]),
                                p_exact_vs_m0_mae=("NOT_APPLICABLE"
                                                   if inf != "EXACT_2POW_G_RANDOMIZATION"
                                                   or mt["p_mae"] is None
                                                   else "%.8f" % mt["p_mae"])))
    return preds_rows, model_rows, oof_rows, score
def _pair_row(kind, eA, eB, sA, sB, tid, cv, brA, brB, model, scale, score):
    A = score.get((eA, tid, cv, brA, model, scale))
    B = score.get((eB, tid, cv, brB, model, scale))
    if A is None or B is None:
        return None
    common = sorted(set(A["ids"]) & set(B["ids"]))
    if not common:
        return None
    ya = np.array([A["y"][t] for t in common])
    pa = np.array([A["pr"][t] for t in common])
    pb = np.array([B["pr"][t] for t in common])
    rA = math.sqrt(float(np.mean((ya - pa) ** 2)))
    rB = math.sqrt(float(np.mean((ya - pb) ** 2)))
    mA = float(np.mean(np.abs(ya - pa)))
    mB = float(np.mean(np.abs(ya - pb)))
    dm, da, nbm, nba = {}, {}, 0, 0
    for g in sorted({A["fold"][t] for t in common}):
        us = [t for t in common if A["fold"][t] == g]
        yy = np.array([A["y"][t] for t in us])
        pA = np.array([A["pr"][t] for t in us])
        pB = np.array([B["pr"][t] for t in us])
        gA, gB = float(np.mean((yy - pA) ** 2)), float(np.mean((yy - pB) ** 2))
        aA, aB = float(np.mean(np.abs(yy - pA))), float(np.mean(np.abs(yy - pB)))
        dm[g], da[g] = gA - gB, aA - aB
        nbm += int(gA < gB)
        nba += int(aA < aB)
    G = len(dm)
    inf = _inf(model, G)
    pm = perm_p(dm)[0] if G >= 6 else None
    pa2 = perm_p(da)[0] if G >= 6 else None
    return dict(comparison_kind=kind, experiment_id=eA, support_id_A=sA, support_id_B=sB,
                target_id=tid, cv_scheme=cv, branch_A=brA, branch_B=brB, model_id=model,
                response_scale=scale, n_units=len(common), n_groups=G,
                inferential_status=inf, rmse_A_pooled=numfmt(rA, 8),
                rmse_B_pooled=numfmt(rB, 8), delta_rmse_pooled=numfmt(rA - rB, 8),
                mae_A_pooled=numfmt(mA, 8), mae_B_pooled=numfmt(mB, 8),
                delta_mae_pooled=numfmt(mA - mB, 8),
                mean_group_delta_mse=numfmt(float(np.mean(list(dm.values()))), 8),
                mean_group_delta_mae=numfmt(float(np.mean(list(da.values()))), 8),
                n_groups_A_beats_B_mse=nbm, n_groups_A_beats_B_mae=nba,
                p_exact_group_mse=("NOT_APPLICABLE" if pm is None else "%.8f" % pm),
                p_exact_group_mae=("NOT_APPLICABLE" if pa2 is None else "%.8f" % pa2))


def build_comparisons(score, R):
    rows = []
    for exp, pairs in BRANCH_PAIRS.items():
        cfg = EXPERIMENTS[exp]
        for tid in TARGETS:
            for cv in cfg["cvs"]:
                for brA, brB in pairs:
                    for model, _pr in models_for(exp, brA):
                        for scale in (["RAW_IDENTITY"] if model == "M0_FOLD_MEAN"
                                      else SCALES):
                            r = _pair_row("BRANCH_PAIR_WITHIN_EXPERIMENT", exp, exp,
                                          cfg["support"], cfg["support"], tid, cv,
                                          brA, brB, model, scale, score)
                            if r:
                                rows.append(r)
    for br in EXPERIMENTS["E1_PF_4WAY_C10_PRIMARY"]["branches"]:
        for tid in TARGETS:
            for cv in ("LOCO_C10_CLUSTER", "LOSO_SITE"):
                for model, _pr in models_for("E1_PF_4WAY_C10_PRIMARY", br):
                    for scale in (["RAW_IDENTITY"] if model == "M0_FOLD_MEAN"
                                  else SCALES):
                        r = _pair_row("SUPPORT_C10_VS_P0_SAME36",
                                      "E1_PF_4WAY_C10_PRIMARY",
                                      "E2_PF_4WAY_P0_INTERSECT36", "C10", "P0", tid,
                                      cv, br, br, model, scale, score)
                        if r:
                            rows.append(r)
    return rows
SHIFTS9 = ["S0", "S_E3", "S_W3", "S_N10", "S_S10", "S_E10", "S_W10", "S_N3", "S_S3"]
SHIFT_FIELDS = ["perturbation_mode", "target_id", "cv_scheme", "support_id",
                "product_branch", "model_id", "response_scale", "n_units", "n_groups",
                "rmse_S0", "rmse_min_9shifts", "rmse_median_9shifts", "rmse_max_9shifts",
                "rmse_range_9shifts", "mae_S0", "mae_min_9shifts", "mae_median_9shifts",
                "mae_max_9shifts", "mae_range_9shifts", "unit_max_abs_pred_swing_median",
                "unit_max_abs_pred_swing_p90"]
K2_FIELDS = ["analysis_kind", "train_scope", "eval_subset", "support_id",
             "product_branch", "target_id", "model_id", "response_scale", "n_train_units",
             "n_eval_units", "n_eval_sites", "n_eval_clusters", "inferential_status",
             "target_median", "target_iqr", "target_min", "target_max", "ndvi_median",
             "ndvi_iqr", "spearman_rho_ndvi", "nontarget_live_dry_median",
             "eval_rmse_pooled", "eval_mae_pooled", "eval_bias_pooled",
             "eval_r2_vs_train_mean", "n_negative_preds", "n_extrap_capped",
             "caveat_flag"]


def _rg(v):
    return numfmt(v, 8) if v is not None else "NOT_APPLICABLE"


def run_shift(R, kkt):
    """28 all-9-shift units: held-out perturbation vs whole-workflow refit."""
    exp = "E1_PF_4WAY_C10_PRIMARY"
    cfg = EXPERIMENTS[exp]
    units = R["shift28"]
    fl28 = {"LOCO_C10_CLUSTER": cluster_folds(R, units),
            "LOSO_SITE": site_folds(R, units)[0]}
    assert len(units) == 28, len(units)
    assert len(set(fl28["LOCO_C10_CLUSTER"].values())) == 7
    assert len(set(fl28["LOSO_SITE"].values())) == 6
    rows = []
    for mode in ("HELD_OUT_PERTURBATION", "WHOLE_WORKFLOW_REFIT"):
        for tid in TARGETS:
            for cv in ("LOCO_C10_CLUSTER", "LOSO_SITE"):
                for br in cfg["branches"]:
                    for model in ("M1_OLS_INDEX", "M2_RIDGE_COMMON4B"):
                        preds_arg = (["ndvi"] if model == "M1_OLS_INDEX"
                                     else COMMON6)
                        for scale in SCALES:
                            per = {}
                            for sh in SHIFTS9:
                                tsh = "S0" if mode == "HELD_OUT_PERTURBATION" else sh
                                p, m, kept = run_config(
                                    R, exp, tid, cv, br, model, scale,
                                    shift=tsh, eval_shift=sh, units=units,
                                    foldlab=fl28[cv], innerlab=fl28[cv],
                                    predictors=preds_arg)
                                assert len(kept) == 28, (mode, tid, cv, br, model, sh)
                                for r_ in m:
                                    kkt.append(_f(r_["kkt_max_abs_residual"]) or 0.0)
                                if not p:
                                    continue
                                ys = np.array([q["_y"] for q in p])
                                ps = np.array([q["_p"] for q in p])
                                per[sh] = (math.sqrt(float(np.mean((ys - ps) ** 2))),
                                           float(np.mean(np.abs(ys - ps))),
                                           {q["eval_id"]: q["_p"] for q in p})
                            assert per.get("S0") is not None and len(per["S0"][2]) == 28, (
                                mode, tid, cv, br, model, scale)
                            rs = [per[s][0] for s in SHIFTS9 if s in per]
                            ms = [per[s][1] for s in SHIFTS9 if s in per]
                            assert len(rs) == 9 and len(ms) == 9, (len(rs), len(ms))
                            sw = []
                            for t in sorted(per["S0"][2]):
                                d = [abs(per[s][2][t] - per["S0"][2][t])
                                     for s in SHIFTS9[1:]
                                     if s in per and t in per[s][2]]
                                if d:
                                    sw.append(max(d))
                            rows.append(dict(
                                perturbation_mode=mode, target_id=tid, cv_scheme=cv,
                                support_id=cfg["support"], product_branch=br,
                                model_id=model, response_scale=scale,
                                n_units=len(per["S0"][2]),
                                n_groups=len(set(fl28[cv].values())),
                                rmse_S0=_rg(per["S0"][0]), rmse_min_9shifts=_rg(min(rs)),
                                rmse_median_9shifts=_rg(float(np.median(rs))),
                                rmse_max_9shifts=_rg(max(rs)),
                                rmse_range_9shifts=_rg(max(rs) - min(rs)),
                                mae_S0=_rg(per["S0"][1]), mae_min_9shifts=_rg(min(ms)),
                                mae_median_9shifts=_rg(float(np.median(ms))),
                                mae_max_9shifts=_rg(max(ms)),
                                mae_range_9shifts=_rg(max(ms) - min(ms)),
                                unit_max_abs_pred_swing_median=_rg(
                                    float(np.median(sw)) if sw else None),
                                unit_max_abs_pred_swing_p90=_rg(
                                    float(np.percentile(sw, 90)) if sw else None)))
    return rows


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


def _spearman(a, b):
    if len(a) < 3 or len(a) != len(b):
        return None
    ra = _rankdata(a)
    rb = _rankdata(b)
    ra = ra - ra.mean()
    rb = rb - rb.mean()
    d = math.sqrt(float((ra ** 2).sum()) * float((rb ** 2).sum()))
    return None if d < 1e-15 else float((ra * rb).sum() / d)


def transfer_fit(R, train, ev, tid, sup, model, scale, ing):
    cols = ["ndvi"] if model == "M1_OLS_INDEX" else COMMON6
    X, Y, XE, YE = {}, {}, {}, {}
    for t in train:
        y, x = get_y(R, t, tid), get_x(R, t, "PS_3m", sup, req_cols=cols)
        if y is not None and x is not None:
            X[t], Y[t] = x, y
    for t in ev:
        y, x = get_y(R, t, tid), get_x(R, t, "PS_3m", sup, req_cols=cols)
        if y is not None and x is not None:
            XE[t], YE[t] = x, y
    assert len(X) == len(train) and len(XE) == len(ev), (
        len(X), len(train), len(XE), len(ev), tid, sup, model)
    if len(X) < 3 or not XE:
        return None
    tr, te = sorted(X), sorted(XE)
    Ztr = np.array([[X[t][c] for c in cols] for t in tr], dtype=float)
    Zte = np.array([[XE[t][c] for c in cols] for t in te], dtype=float)
    ytr = np.array([Y[t] for t in tr], dtype=float)
    yte = np.array([YE[t] for t in te], dtype=float)
    ztr = np.log1p(ytr) if scale == "LOG1P_SMEARING" else ytr.copy()
    ig = [ing.get(t, "G1") for t in tr]
    zhtr, zhte, info = fit_predict(Ztr, ztr, Zte, ig, model)
    yhat, sc = apply_scale(ztr, zhtr, zhte, scale)
    return dict(y=yte, p=yhat, train_mean=float(np.mean(ytr)), info=info, sc=sc,
                ids=te, n_train=len(tr))


def _k2_descriptive(R, name, tags, cav, rows, tids):
    meta = R["_bytag"]
    ns = len({(R["unit_meta"][t]["STA"], R["unit_meta"][t]["cell"],
               R["unit_meta"][t]["site"]) for t in tags})
    ncl = len(set(cluster_folds(R, tags).values())) if tags else 0
    for sup in ("C10", "P0"):
        for tid in tids:
            vals = [v for v in (get_y(R, t, tid) for t in tags) if v is not None]
            nd, vv = [], []
            for t in tags:
                x = get_x(R, t, "PS_3m", sup, req_cols=["ndvi"])
                y = get_y(R, t, tid)
                if x and y is not None:
                    nd.append(x["ndvi"])
                    vv.append(y)
            assert len(vals) == len(tags) and len(vv) == len(tags), (
                name, sup, tid, len(vals), len(vv), len(tags))
            nt = [v for v in (_f(meta[t]["nontarget_live_dry_g_m2"]) for t in tags)
                  if v is not None]
            rows.append(dict(
                analysis_kind="K2_DESCRIPTIVE", train_scope="NONE_DESCRIPTIVE",
                eval_subset=name, support_id=sup, product_branch="PS_3m",
                target_id=tid, model_id="NOT_APPLICABLE",
                response_scale="NOT_APPLICABLE", n_train_units=0,
                n_eval_units=len(tags), n_eval_sites=ns, n_eval_clusters=ncl,
                inferential_status="DESCRIPTIVE_UNDERPOWERED_LT_6_SITES",
                target_median=_rg(float(np.median(vals)) if vals else None),
                target_iqr=_rg(float(np.percentile(vals, 75) - np.percentile(vals, 25))
                               if len(vals) > 1 else None),
                target_min=_rg(min(vals) if vals else None),
                target_max=_rg(max(vals) if vals else None),
                ndvi_median=_rg(float(np.median(nd)) if nd else None),
                ndvi_iqr=_rg(float(np.percentile(nd, 75) - np.percentile(nd, 25))
                             if len(nd) > 1 else None),
                spearman_rho_ndvi=_rg(_spearman(nd, vv)),
                nontarget_live_dry_median=_rg(float(np.median(nt)) if nt else None),
                eval_rmse_pooled="NOT_APPLICABLE", eval_mae_pooled="NOT_APPLICABLE",
                eval_bias_pooled="NOT_APPLICABLE",
                eval_r2_vs_train_mean="NOT_APPLICABLE",
                n_negative_preds="NOT_APPLICABLE", n_extrap_capped="NOT_APPLICABLE",
                caveat_flag=cav + (";U_COMPLETE_U_CHEM_CAVEAT"
                                   if "SAV" in name else "")))


def run_k2(R, kkt):
    rows = []
    ty16 = sorted(elig_set(R, "K2_PS_TYPHA_ALL16", "C10")[0])
    sav17 = sorted(elig_set(R, "K2_PS_SAV_DESCRIPTIVE17", "C10")[0])
    mono = [t for t in ty16 if R["_bytag"][t]["multiple_species_key"] == "NO"]
    mixed = [t for t in ty16 if R["_bytag"][t]["multiple_species_key"] != "NO"]
    assert len(ty16) == 16 and len(mono) == 12 and len(mixed) == 4 and len(sav17) == 17
    ty_tids = ("TYPHA_LIVE_DRY_GM2", "TYPHA_LIVE_CARBON_GCM2")
    sav_tids = ("SAV_RECORDED_DRY_GM2", "SAV_RECORDED_CARBON_GCM2")
    _k2_descriptive(R, "K2_PS_TYPHA_ALL16", ty16,
                    "K2_TYPHA_DESCRIPTIVE_TRANSFER", rows, ty_tids)
    _k2_descriptive(R, "K2_PS_TYPHA_MONOSPECIFIC12", mono,
                    "K2_TYPHA_DESCRIPTIVE_TRANSFER", rows, ty_tids)
    _k2_descriptive(R, "K2_PS_TYPHA_MIXED4", mixed,
                    "K2_TYPHA_DESCRIPTIVE_TRANSFER", rows, ty_tids)
    _k2_descriptive(R, "K2_PS_SAV_DESCRIPTIVE17", sav17,
                    "K2_SAV_DESCRIPTIVE_ONLY", rows, sav_tids)
    pf60 = sorted(r["eval_id"] for r in R["_bytag"].values()
                  if r["cohort"] == "PHASE_F"
                  and r["target_subgroup"] == "PF_EAV_TYPHA_LIVE_LEAVES")
    sta34 = [t for t in pf60 if R["unit_meta"][t]["STA"] == "STA34"]
    assert len(pf60) == 60 and len(sta34) == 47, (len(pf60), len(sta34))
    for tname, train in (("TRAIN_PF_ALL60_TYPHA", pf60),
                         ("TRAIN_PF_STA34_DISJOINT47", sta34)):
        ing = cluster_folds(R, train)
        for ename, ev in (("EVAL_K2_ALL16", ty16), ("EVAL_K2_MONO12", mono),
                          ("EVAL_K2_MIXED4", mixed)):
            ns = len({(R["unit_meta"][t]["STA"], R["unit_meta"][t]["cell"],
                       R["unit_meta"][t]["site"]) for t in ev})
            ncl = len(set(cluster_folds(R, ev).values())) if ev else 0
            for sup in ("C10", "P0"):
                for tid in TARGETS:
                    for model in ("M0_FOLD_MEAN", "M1_OLS_INDEX", "M2_RIDGE_COMMON4B"):
                        for scale in (["RAW_IDENTITY"] if model == "M0_FOLD_MEAN"
                                      else SCALES):
                            o = transfer_fit(R, train, ev, tid, sup, model, scale, ing)
                            if o is None:
                                continue
                            kkt.append(o["info"].get("kkt") or 0.0)
                            ys, ps = o["y"], o["p"]
                            err = ys - ps
                            sse = float(np.sum(err ** 2))
                            sse0 = float(np.sum((ys - o["train_mean"]) ** 2))
                            rows.append(dict(
                                analysis_kind="CROSS_YEAR_PS3M_TRANSFER",
                                train_scope=tname, eval_subset=ename, support_id=sup,
                                product_branch="PS_3m", target_id=tid, model_id=model,
                                response_scale=scale, n_train_units=o["n_train"],
                                n_eval_units=len(o["ids"]), n_eval_sites=ns,
                                n_eval_clusters=ncl, target_median="NOT_APPLICABLE",
                                target_iqr="NOT_APPLICABLE", target_min="NOT_APPLICABLE",
                                target_max="NOT_APPLICABLE", ndvi_median="NOT_APPLICABLE",
                                ndvi_iqr="NOT_APPLICABLE",
                                spearman_rho_ndvi="NOT_APPLICABLE",
                                nontarget_live_dry_median="NOT_APPLICABLE",
                                inferential_status=("DESCRIPTIVE_TEMPORAL_TRANSFER_"
                                                    "3_K2_SITES"),
                                eval_rmse_pooled=_rg(math.sqrt(float(np.mean(err ** 2)))),
                                eval_mae_pooled=_rg(float(np.mean(np.abs(err)))),
                                eval_bias_pooled=_rg(float(np.mean(ps - ys))),
                                eval_r2_vs_train_mean=("NOT_APPLICABLE" if sse0 <= 1e-15
                                                       else _rg(1.0 - sse / sse0)),
                                n_negative_preds=int(np.sum(ps < 0.0)),
                                n_extrap_capped=o["sc"]["capped"],
                                caveat_flag="CROSS_YEAR_3_K2_SITES_ZERO_SHOT_NO_K2_FIT"))
    return rows
INPUT_SPECS = [
    ("phaseL0_units.csv", "105-unit roster and K2 reference coordinates"),
    ("phaseL0_component_links.csv", "PHASE_F source_row_id to master pflux_row links"),
    ("phaseA_master_groundtruth.csv",
     "Authoritative dry/carbon/TC_pct/status master table"),
    ("phaseD_qualified_cohort_v3_ledger.csv",
     "PHASE_F biomass/carbon and reference coordinates"),
    ("phaseI_c_targets.csv", "PHASE_F C1 target reconciliation and tc_status"),
    ("phaseK4_targetaudit_target_feasibility.csv",
     "K2 Typha/SAV constructibility verdicts and provenance"),
    ("phaseK4_targetaudit_source_rows.csv",
     "K2 source rows for Typha and nontarget live dry biomass"),
    ("phaseK5_targetdefinitions_sav.csv",
     "K2 recorded SAV sums and U-COMPLETE/U-CHEM caveats"),
    ("phaseL2_r3_unit_attrition_funnel.csv",
     "105-unit branch attrition, subgroups, and 9-shift eligibility"),
    ("phaseL2_r3_paired_cohorts_and_groups.csv",
     "Frozen blind-to-outcome paired cohorts and candidate group counts"),
    ("phaseL2_r3_support_features.csv",
     "Frozen L1/L2 support-aggregated reflectances and indices"),
]

SUMMARY_FIELDS = ["scope", "metric", "value", "unit_of_count", "source_table", "note"]
VAL_FIELDS = ["section", "check", "expected", "observed", "result", "detail"]
IN_MAN_FIELDS = ["path", "sha256", "size_bytes", "role", "availability"]
OUT_MAN_FIELDS = ["path", "sha256", "size_bytes", "row_count", "role"]
PRES_FIELDS = ["path", "sha256_before", "size_before_bytes", "sha256_after",
               "size_after_bytes", "status", "scope_note"]
META_FIELDS = ["parameter", "value"]

ENUM_TARGET_STATUS = [
    "INCLUDED_TYPHA_CANDIDATE",
    "EXCLUDED_NON_TYPHA_EAV",
    "K2_TYPHA_DESCRIPTIVE_TRANSFER",
    "K2_SAV_DESCRIPTIVE_ONLY",
    "EXCLUDED_NO_FIXED_K2_POINT_PASS",
]
ENUM_TARGET_SUBGROUP = [
    "PF_EAV_TYPHA_LIVE_LEAVES",
    "PF_EAV_OTHER_LIVE_LEAVES",
    "K2_TYPHA_CONSTRUCTIBLE",
    "K2_SAV_CONSTRUCTIBLE",
    "K2_POINT_FAIL_TARGET_UNVERIFIED",
]
ENUM_COHORT = ["PHASE_F", "K2"]
ENUM_INF_STATUS = [
    "EXACT_2POW_G_RANDOMIZATION",
    "NOT_APPLICABLE_M0_FOLD_MEAN",
    "NOT_APPLICABLE_LT_6_GROUPS",
    "DESCRIPTIVE_UNDERPOWERED_LT_6_SITES",
    "DESCRIPTIVE_TEMPORAL_TRANSFER_3_K2_SITES",
]
ENUM_EXPERIMENTS = [
    "E1_PF_4WAY_C10_PRIMARY",
    "E2_PF_4WAY_P0_INTERSECT36",
    "E3_PF_4WAY_P0_FULL56",
    "E4_PF_RGB_3WAY_C10",
    "E5_PF_SINGLEDATE_PSS2_C10",
]
ENUM_MODELS = [
    "M0_FOLD_MEAN",
    "M1_OLS_INDEX",
    "M2_RIDGE_COMMON4B",
    "M2_RIDGE_FULL5B",
    "M2_RIDGE_RGB4",
    "NOT_APPLICABLE",
]
ENUM_SCALES = ["RAW_IDENTITY", "LOG1P_SMEARING", "NOT_APPLICABLE"]
EL_COLS = [
    "el_E1_pf4way_c10", "el_E2_pf4way_p0_36", "el_E3_pf4way_p0_56",
    "el_E4_pf_rgb3way_c10", "el_E5_pf_1date_c10", "el_shift28_all9",
    "el_k2_ps_typha", "el_k2_ps_sav",
]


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


def sort_tables(tgt_rows, preds_rows, model_rows, oof_rows, comp_rows,
                shift_rows, k2_rows):
    tgt_rows.sort(key=lambda r: r["eval_id"])
    preds_rows.sort(key=lambda r: (
        r["experiment_id"], r["target_id"], r["cv_scheme"], r["product_branch"],
        r["model_id"], r["response_scale"], r["eval_id"]))
    model_rows.sort(key=lambda r: (
        r["experiment_id"], r["target_id"], r["cv_scheme"], r["product_branch"],
        r["model_id"], r["response_scale"], r["fold_id"]))
    oof_rows.sort(key=lambda r: (
        r["experiment_id"], r["target_id"], r["cv_scheme"], r["support_id"],
        r["product_branch"], r["model_id"], r["response_scale"]))
    comp_rows.sort(key=lambda r: (
        r["comparison_kind"], r["experiment_id"], r["support_id_A"],
        r["support_id_B"], r["target_id"], r["cv_scheme"], r["branch_A"],
        r["branch_B"], r["model_id"], r["response_scale"]))
    shift_rows.sort(key=lambda r: (
        r["perturbation_mode"], r["target_id"], r["cv_scheme"], r["support_id"],
        r["product_branch"], r["model_id"], r["response_scale"]))
    k2_rows.sort(key=lambda r: (
        r["analysis_kind"], r["train_scope"], r["eval_subset"], r["support_id"],
        r["product_branch"], r["target_id"], r["model_id"], r["response_scale"]))


def _enum_counts(rows, col, enum_vals, scope, unit_of_count, src_table, note):
    cnt = collections.Counter(r[col] for r in rows)
    extra = sorted(set(cnt) - set(enum_vals))
    assert not extra, (scope, col, extra)
    return [dict(scope=scope, metric=v, value=str(cnt.get(v, 0)),
                 unit_of_count=unit_of_count, source_table=src_table, note=note)
            for v in enum_vals]


def build_summary(tgt_rows, preds_rows, model_rows, oof_rows, comp_rows,
                  shift_rows, k2_rows, kkt):
    rows = []
    rows.extend(_enum_counts(
        tgt_rows, "target_status", ENUM_TARGET_STATUS, "target_status",
        "units", PFX + "target_and_fold_table.csv",
        "105-unit target status distribution across full predeclared enum"))
    rows.extend(_enum_counts(
        tgt_rows, "target_subgroup", ENUM_TARGET_SUBGROUP, "target_subgroup",
        "units", PFX + "target_and_fold_table.csv",
        "105-unit L2 subgroup distribution across full predeclared enum"))
    rows.extend(_enum_counts(
        tgt_rows, "cohort", ENUM_COHORT, "cohort",
        "units", PFX + "target_and_fold_table.csv",
        "105-unit cohort distribution"))
    for ec in EL_COLS:
        n_el = sum(1 for r in tgt_rows if r[ec] == "True")
        rows.append(dict(scope="eligibility_flag_true", metric=ec, value=str(n_el),
                         unit_of_count="units",
                         source_table=PFX + "target_and_fold_table.csv",
                         note="Count of rows with eligibility flag True"))
    for tbl_name, tbl_rows, uoc in (
        (PFX + "oof_metrics.csv", oof_rows, "configs"),
        (PFX + "paired_comparisons.csv", comp_rows, "comparisons"),
        (PFX + "k2_descriptive_and_transfer.csv", k2_rows, "analyses"),
    ):
        rows.extend(_enum_counts(
            tbl_rows, "inferential_status", ENUM_INF_STATUS,
            "inferential_status:" + tbl_name, uoc, tbl_name,
            "Full predeclared inferential_status enum with explicit zero rows"))
    rows.extend(_enum_counts(
        oof_rows, "experiment_id", ENUM_EXPERIMENTS,
        "experiment_id:oof_metrics", "configs", PFX + "oof_metrics.csv",
        "Full predeclared experiment_id enum in oof_metrics"))
    rows.extend(_enum_counts(
        model_rows, "experiment_id", ENUM_EXPERIMENTS,
        "experiment_id:fold_models", "fold_fits", PFX + "fold_models.csv",
        "Full predeclared experiment_id enum in fold_models"))
    rows.extend(_enum_counts(
        oof_rows, "model_id", ENUM_MODELS,
        "model_id:oof_metrics", "configs", PFX + "oof_metrics.csv",
        "Full predeclared model_id enum in oof_metrics"))
    rows.extend(_enum_counts(
        k2_rows, "model_id", ENUM_MODELS,
        "model_id:k2_descriptive_and_transfer", "analyses",
        PFX + "k2_descriptive_and_transfer.csv",
        "Full predeclared model_id enum in k2_descriptive_and_transfer"))
    rows.extend(_enum_counts(
        oof_rows, "response_scale", ENUM_SCALES,
        "response_scale:oof_metrics", "configs", PFX + "oof_metrics.csv",
        "Full predeclared response_scale enum in oof_metrics"))
    rows.extend(_enum_counts(
        k2_rows, "response_scale", ENUM_SCALES,
        "response_scale:k2_descriptive_and_transfer", "analyses",
        PFX + "k2_descriptive_and_transfer.csv",
        "Full predeclared response_scale enum in k2_descriptive_and_transfer"))
    for name, lst in (
        ("target_and_fold_table", tgt_rows),
        ("fold_predictions", preds_rows),
        ("fold_models", model_rows),
        ("oof_metrics", oof_rows),
        ("paired_comparisons", comp_rows),
        ("shift_sensitivity", shift_rows),
        ("k2_descriptive_and_transfer", k2_rows),
    ):
        rows.append(dict(scope="table_row_counts", metric=PFX + name + ".csv",
                         value=str(len(lst)), unit_of_count="rows",
                         source_table=PFX + name + ".csv",
                         note="Total saved CSV rows"))
    worst_kkt = max(kkt) if kkt else 0.0
    rows.append(dict(scope="numerical_diagnostics", metric="worst_kkt_max_abs_residual",
                     value="%.12e" % worst_kkt, unit_of_count="max_abs_residual",
                     source_table=PFX + "fold_models.csv",
                     note="Maximum KKT residual across all fold_models and K2 transfer fits"))
    rows.append(dict(scope="numerical_diagnostics", metric="n_kkt_fits_checked",
                     value=str(len(kkt)), unit_of_count="fits",
                     source_table=PFX + "fold_models.csv",
                     note="Total closed-form Ridge/OLS/M0 fits verified"))
    rows.append(dict(scope="numerical_diagnostics", metric="total_negative_preds_oof",
                     value=str(sum(int(r["n_negative_preds"]) for r in oof_rows)),
                     unit_of_count="predictions", source_table=PFX + "oof_metrics.csv",
                     note="Sum of unclipped negative predictions across oof_metrics"))
    rows.append(dict(scope="numerical_diagnostics", metric="total_extrap_capped_oof",
                     value=str(sum(int(r["n_extrap_capped"]) for r in oof_rows)),
                     unit_of_count="predictions", source_table=PFX + "oof_metrics.csv",
                     note="Sum of capped LOG1P_SMEARING predictions across oof_metrics"))
    hl_exps = {"E1_PF_4WAY_C10_PRIMARY", "E4_PF_RGB_3WAY_C10",
               "E5_PF_SINGLEDATE_PSS2_C10"}
    hl_cvs = {"LOCO_C10_CLUSTER", "LOSO_SITE"}
    for r in oof_rows:
        if (r["experiment_id"] in hl_exps and r["cv_scheme"] in hl_cvs
                and r["target_id"] == "TYPHA_LIVE_DRY_GM2"):
            tag = "%s|%s|%s|%s|%s" % (
                r["experiment_id"], r["cv_scheme"], r["product_branch"],
                r["model_id"], r["response_scale"])
            rows.append(dict(
                scope="highlight_dry_rmse_pooled", metric=tag,
                value=r["rmse_pooled"], unit_of_count="g_m2",
                source_table=PFX + "oof_metrics.csv",
                note="n=%s G=%s p_mse=%s" % (
                    r["n_units"], r["n_groups"], r["p_exact_vs_m0_mse"])))
            rows.append(dict(
                scope="highlight_dry_r2_oof", metric=tag,
                value=r["r2_oof_vs_fold_mean"], unit_of_count="ratio",
                source_table=PFX + "oof_metrics.csv",
                note="mae=%s bias=%s p_mae=%s" % (
                    r["mae_pooled"], r["bias_pooled"], r["p_exact_vs_m0_mae"])))
    return rows


def _vrow(sec, chk, exp, obs, ok, detail):
    return dict(section=sec, check=chk, expected=str(exp), observed=str(obs),
                result=("PASS" if ok else "FAIL"), detail=str(detail))


def _independent_inner_ridge_check(R, exp, tid, cv, br, scale):
    """Independently recompute leak-free nested RidgeCV from raw R inputs."""
    cfg = EXPERIMENTS[exp]
    units = cfg["_units"]
    fl = cfg["_folds"][cv]
    inner = cfg["_folds"]["LOSO_SITE"] if cv == "LOSO_SITE" else cfg["_folds"]["LOCO_C10_CLUSTER"]
    cols = list(COMMON6)
    max_coef_diff, max_pred_diff, max_kkt = 0.0, 0.0, 0.0
    checked_folds = 0
    recs = {}
    for fold in sorted(set(fl.values())):
        te = [t for t in units if fl[t] == fold]
        tr = [t for t in units if fl[t] != fold]
        Ztr = np.array([[get_x(R, t, br, cfg["support"], "S0", cols)[c] for c in cols]
                        for t in tr], dtype=float)
        Zte = np.array([[get_x(R, t, br, cfg["support"], "S0", cols)[c] for c in cols]
                        for t in te], dtype=float)
        ytr = np.array([get_y(R, t, tid) for t in tr], dtype=float)
        ztr = np.log1p(ytr) if scale == "LOG1P_SMEARING" else ytr.copy()
        ig = [inner[t] for t in tr]
        best_score, best_a = None, None
        for a in ALPHAS:
            sse, n_va = 0.0, 0
            for g in sorted(set(ig)):
                m = np.array([q == g for q in ig], dtype=bool)
                X_in_tr, X_in_va = Ztr[~m], Ztr[m]
                mu_i = X_in_tr.mean(axis=0)
                sd_i = np.maximum(X_in_tr.std(axis=0), 1e-12)
                Xs_tr = (X_in_tr - mu_i) / sd_i
                Xs_va = (X_in_va - mu_i) / sd_i
                z_in_tr, z_in_va = ztr[~m], ztr[m]
                zc_i = float(np.mean(z_in_tr))
                beta_i = np.linalg.solve(
                    Xs_tr.T @ Xs_tr + a * np.eye(len(cols)),
                    Xs_tr.T @ (z_in_tr - zc_i))
                sse += float(np.sum((z_in_va - (Xs_va @ beta_i + zc_i)) ** 2))
                n_va += int(len(z_in_va))
            key = (sse / n_va, -a)
            if best_score is None or key < best_score:
                best_score, best_a = key, a
        mu = Ztr.mean(axis=0)
        sd = np.maximum(Ztr.std(axis=0), 1e-12)
        Zs = (Ztr - mu) / sd
        Zt = (Zte - mu) / sd
        zc = float(np.mean(ztr))
        A = Zs.T @ Zs + best_a * np.eye(len(cols))
        b = Zs.T @ (ztr - zc)
        beta = np.linalg.solve(A, b)
        kkt_r = float(np.max(np.abs(A @ beta - b)))
        max_kkt = max(max_kkt, kkt_r)
        zhat_tr = Zs @ beta + zc
        zhat_te = Zt @ beta + zc
        if scale == "LOG1P_SMEARING":
            S = float(np.mean(np.exp(ztr - zhat_tr)))
            cap = float(np.max(ztr)) + math.log(5.0)
            yhat = np.maximum(0.0, S * np.exp(np.minimum(zhat_te, cap)) - 1.0)
        else:
            S = None
            yhat = zhat_te
        recs[fold] = (best_a, zc, beta, mu, sd, S, te, yhat)
        checked_folds += 1
    return recs, max_kkt, checked_folds


def build_validation(R, tgt_rows, preds_rows, model_rows, oof_rows, comp_rows,
                     shift_rows, k2_rows, sum_rows, kkt, before_snap,
                     pycache_before, dry_run):
    V = []
    # 1. Target & provenance reconciliation
    n_tot = len(tgt_rows)
    n_pf = sum(1 for r in tgt_rows if r["cohort"] == "PHASE_F")
    n_k2 = sum(1 for r in tgt_rows if r["cohort"] == "K2")
    V.append(_vrow("target_provenance", "105_unit_cohort_split", "105 (63 PF + 42 K2)",
                   "%d (%d PF + %d K2)" % (n_tot, n_pf, n_k2),
                   n_tot == 105 and n_pf == 63 and n_k2 == 42,
                   "Exact 105-unit reconciliation"))
    pf_ty = [r for r in tgt_rows if r["target_status"] == "INCLUDED_TYPHA_CANDIDATE"]
    pf_nt = [r for r in tgt_rows if r["target_status"] == "EXCLUDED_NON_TYPHA_EAV"]
    k2_ty = [r for r in tgt_rows if r["target_status"] == "K2_TYPHA_DESCRIPTIVE_TRANSFER"]
    k2_sv = [r for r in tgt_rows if r["target_status"] == "K2_SAV_DESCRIPTIVE_ONLY"]
    k2_ex = [r for r in tgt_rows if r["target_status"] == "EXCLUDED_NO_FIXED_K2_POINT_PASS"]
    ok_st = (len(pf_ty) == 60 and len(pf_nt) == 3 and len(k2_ty) == 16
             and len(k2_sv) == 17 and len(k2_ex) == 9)
    V.append(_vrow("target_provenance", "target_status_counts", "60/3/16/17/9",
                   "%d/%d/%d/%d/%d" % (len(pf_ty), len(pf_nt), len(k2_ty),
                                       len(k2_sv), len(k2_ex)),
                   ok_st, "PF Typha/other and K2 Typha/SAV/excluded counts"))
    pf_sta34 = sum(1 for r in pf_ty if r["STA"] == "STA34")
    pf_sta2 = sum(1 for r in pf_ty if r["STA"] == "STA2")
    pf_tc_ok = all(r["tc_source_status"] == "TC_MEASURED"
                   and r["tc_pct"] not in ("UNKNOWN", "NOT_APPLICABLE")
                   for r in tgt_rows if r["cohort"] == "PHASE_F")
    V.append(_vrow("target_provenance", "pf_sta_and_tc_measured",
                   "47 STA34 + 13 STA2; 63 TC_MEASURED",
                   "%d STA34 + %d STA2; all63=%s" % (pf_sta34, pf_sta2, pf_tc_ok),
                   pf_sta34 == 47 and pf_sta2 == 13 and pf_tc_ok,
                   "100% TC_MEASURED on all 63 PHASE_F rows"))
    k2_mix = [r for r in k2_ty if r["multiple_species_key"] != "NO"]
    k2_mix_nt = [r for r in k2_mix if float(r["nontarget_live_dry_g_m2"]) > 0.0]
    k2_mon = [r for r in k2_ty if r["multiple_species_key"] == "NO"]
    k2_mon_zero = all(float(r["nontarget_live_dry_g_m2"]) == 0.0 for r in k2_mon)
    k2_sv_cav = (
        all(r["sav_completeness_status"] == "NO__U_COMPLETE_UNSUPPORTED"
            and ((r["sav_chara_present"] == "YES"
                  and r["sav_carbon_basis_status"] == "NO__CHARA_TC_VS_TOC_UNRESOLVED")
                 or (r["sav_chara_present"] == "NO"
                     and r["sav_carbon_basis_status"] == "NOT_FLAGGED__NO_CAVEAT_RECORDED"))
            for r in k2_sv)
        and any(r["sav_chara_present"] == "YES" for r in k2_sv)
    )
    k2_ex_unk = all(r[c] == "UNKNOWN" for r in k2_ex for c in (
        "dry_g_m2", "carbon_gC_m2", "tc_pct", "tc_source_status",
        "nontarget_live_dry_g_m2", "raw_mass_verification"))
    V.append(_vrow("target_provenance", "k2_mixed_mono_sav_excluded",
                   "4 mixed (3 LIVE_AG nt>0); 12 mono (all nt==0); 17 SAV caveats; 9 UNKNOWN",
                   "mix=%d(nt>0:%d) mono=%d(all0=%s) sav_cav=%s ex_unk=%s" % (
                       len(k2_mix), len(k2_mix_nt), len(k2_mon), k2_mon_zero,
                       k2_sv_cav, k2_ex_unk),
                   (len(k2_mix) == 4 and len(k2_mix_nt) == 3 and len(k2_mon) == 12
                    and k2_mon_zero and k2_sv_cav and k2_ex_unk),
                   "K2 Typha mixed/mono partition, SAV caveats, and 9 excluded UNKNOWN"))
    el_ok = all(r[ec] in ("True", "False") for r in tgt_rows for ec in EL_COLS)
    V.append(_vrow("target_provenance", "el_columns_strict_boolean", "all True/False",
                   el_ok, el_ok, "All 8 eligibility columns initialized False/True cleanly"))
    # Reconcile L2 paired_cohorts_and_groups cluster/site counts
    paired_map = {(r["cohort_comparison_id"], r["support_id"], r["coverage_rule"]): r
                  for r in R["paired"] if r["lag_stratum"] == "ALL_LAGS"}
    l2_ok, l2_dets = True, []
    for exp in ENUM_EXPERIMENTS:
        cfg = EXPERIMENTS[exp]
        pr = paired_map[(cfg["cmp"], cfg["support"], "PRIMARY_100PCT_S0")]
        if not cfg.get("intersect"):
            if cfg["_n"] != int(pr["n_eligible_units"]):
                l2_ok = False
            if cfg["_nclusters"] != int(pr["n_c10_spatial_clusters"]):
                l2_ok = False
            if cfg["_nsites"] != int(pr["n_sites"]):
                l2_ok = False
            if "L2CO_SPATIAL_S2_STRESS" in cfg["cvs"]:
                nl2 = len(set(cfg["_folds"]["L2CO_SPATIAL_S2_STRESS"].values()))
                if nl2 != int(pr["n_spatial_plus_s2_components"]):
                    l2_ok = False
        l2_dets.append("%s:%d/%d/%d" % (
            exp[:2], cfg["_n"], cfg["_nclusters"], cfg["_nsites"]))
    V.append(_vrow("target_provenance", "l2_cluster_site_reconciliation",
                   "E1:36/8/7 E2:36/8/7 E3:56/10/8 E4:51/9/8 E5:56/9/8",
                   " ".join(l2_dets), l2_ok,
                   "Exact match against phaseL2_r3_paired_cohorts_and_groups.csv"))

    # 2. Exact experiment, branch, fold, shift, K2 counts
    e1, e2 = EXPERIMENTS["E1_PF_4WAY_C10_PRIMARY"], EXPERIMENTS["E2_PF_4WAY_P0_INTERSECT36"]
    e2_id = (e1["_units"] == e2["_units"]
             and e1["_folds"]["LOCO_C10_CLUSTER"] == e2["_folds"]["LOCO_C10_CLUSTER"]
             and e1["_folds"]["LOSO_SITE"] == e2["_folds"]["LOSO_SITE"])
    V.append(_vrow("counts_and_folds", "E1_E2_identical_36_and_folds", True, e2_id, e2_id,
                   "E2 uses exact same 36 units and LOCO/LOSO fold maps as E1"))
    oof_e4_rgb = [r for r in oof_rows if r["experiment_id"] == "E4_PF_RGB_3WAY_C10"
                  and r["product_branch"] == "SR_3m_RGB"]
    sr_rgb_51 = len(oof_e4_rgb) == 20 and all(int(r["n_units"]) == 51 for r in oof_e4_rgb)
    V.append(_vrow("counts_and_folds", "E4_SR_3m_RGB_retains_51",
                   "20 rows all n_units=51",
                   "%d rows min_n=%s" % (len(oof_e4_rgb),
                                         min(int(r["n_units"]) for r in oof_e4_rgb)),
                   sr_rgb_51, "SR_3m_RGB retains all 51 units across M0/M1/M2_RIDGE_RGB4"))
    counts_ok = (len(oof_rows) == 492 and len(comp_rows) == 658
                 and len(shift_rows) == 128 and len(k2_rows) == 136)
    V.append(_vrow("counts_and_folds", "analytical_table_row_counts",
                   "oof=492 comp=658 shift=128 k2=136",
                   "oof=%d comp=%d shift=%d k2=%d" % (
                       len(oof_rows), len(comp_rows), len(shift_rows), len(k2_rows)),
                   counts_ok, "Exact row counts across analytical tables"))
    sh_ok = (len(shift_rows) == 128
             and all(int(r["n_units"]) == 28 and int(r["n_groups"]) in (6, 7)
                     for r in shift_rows))
    V.append(_vrow("counts_and_folds", "shift28_all_rows_28_units",
                   "128 rows, n_units=28, n_groups in {6,7}", sh_ok, sh_ok,
                   "shift28 has 7 clusters (LOCO) and 6 sites (LOSO)"))
    k2_desc = [r for r in k2_rows if r["analysis_kind"] == "K2_DESCRIPTIVE"]
    k2_xfer = [r for r in k2_rows if r["analysis_kind"] == "CROSS_YEAR_PS3M_TRANSFER"]
    k2_nt = sorted({int(r["n_train_units"]) for r in k2_xfer})
    k2_ok = len(k2_desc) == 16 and len(k2_xfer) == 120 and k2_nt == [47, 60]
    V.append(_vrow("counts_and_folds", "k2_descriptive_and_transfer_counts",
                   "desc=16 xfer=120 train_n=[47, 60]",
                   "desc=%d xfer=%d train_n=%s" % (len(k2_desc), len(k2_xfer), k2_nt),
                   k2_ok, "16 descriptive (Typha+SAV) + 120 cross-year transfer rows"))

    # 3. Zero train/test leakage & exact fold partitioning
    pred_grp = collections.defaultdict(list)
    for r in preds_rows:
        pred_grp[(r["experiment_id"], r["target_id"], r["cv_scheme"],
                  r["product_branch"], r["model_id"], r["response_scale"])].append(r)
    mod_grp = collections.defaultdict(list)
    for r in model_rows:
        mod_grp[(r["experiment_id"], r["target_id"], r["cv_scheme"],
                 r["product_branch"], r["model_id"], r["response_scale"])].append(r)
    leak_ok, part_ok = True, True
    for k, plist in pred_grp.items():
        exp, _tid, cv, _br, _md, _sc = k
        cfg = EXPERIMENTS[exp]
        expected_u = set(cfg["_units"])
        got_u = [r["eval_id"] for r in plist]
        if len(got_u) != len(expected_u) or set(got_u) != expected_u:
            leak_ok = False
        fl = cfg["_folds"][cv]
        fold_counts = collections.Counter()
        for r in plist:
            if r["fold_id"] != fl[r["eval_id"]]:
                leak_ok = False
            fold_counts[r["fold_id"]] += 1
        mlist = mod_grp.get(k, [])
        if len(mlist) != len(fold_counts):
            part_ok = False
        tot_te = 0
        for mr in mlist:
            ntr, nte = int(mr["n_train_fold"]), int(mr["n_test_fold"])
            tot_te += nte
            if ntr + nte != cfg["_n"] or nte != fold_counts[mr["fold_id"]]:
                part_ok = False
        if tot_te != cfg["_n"]:
            part_ok = False
    V.append(_vrow("leakage_and_partitions", "zero_leakage_exact_fold_partitions",
                   "492 configs disjoint & complete",
                   "configs=%d leak_ok=%s part_ok=%s" % (
                       len(pred_grp), leak_ok, part_ok),
                   leak_ok and part_ok and len(pred_grp) == 492,
                   "Every outer fold partitions units disjointly with train+test=n_units"))

    # 4. KKT residuals & independent leak-free inner-CV Ridge recomputation
    worst_kkt = max(kkt) if kkt else 0.0
    V.append(_vrow("numerical_verification", "kkt_max_abs_residual_all_fits",
                   "<= 1.0e-10", "%.3e (%d fits)" % (worst_kkt, len(kkt)),
                   worst_kkt <= 1e-10 and len(kkt) > 0,
                   "Closed-form Ridge/OLS normal equation KKT residual"))
    indep_max_diff, indep_max_kkt, indep_folds = 0.0, 0.0, 0
    mod_by_key = {(r["experiment_id"], r["target_id"], r["cv_scheme"],
                   r["product_branch"], r["model_id"], r["response_scale"],
                   r["fold_id"]): r for r in model_rows}
    pred_by_key = {(r["experiment_id"], r["target_id"], r["cv_scheme"],
                    r["product_branch"], r["model_id"], r["response_scale"],
                    r["eval_id"]): r for r in preds_rows}
    for sc in ("RAW_IDENTITY", "LOG1P_SMEARING"):
        recs, mk, cf = _independent_inner_ridge_check(
            R, "E1_PF_4WAY_C10_PRIMARY", "TYPHA_LIVE_DRY_GM2",
            "LOCO_C10_CLUSTER", "S2_20m_COARSEST", sc)
        indep_max_kkt = max(indep_max_kkt, mk)
        indep_folds += cf
        for fld, (ba, zc, beta, mu, sd, smear, te, yhat) in recs.items():
            mr = mod_by_key[("E1_PF_4WAY_C10_PRIMARY", "TYPHA_LIVE_DRY_GM2",
                             "LOCO_C10_CLUSTER", "S2_20m_COARSEST",
                             "M2_RIDGE_COMMON4B", sc, fld)]
            assert abs(float(mr["alpha_selected"]) - ba) <= 1e-12
            indep_max_diff = max(indep_max_diff, abs(float(mr["intercept_z"]) - zc))
            c_saved = np.array(json.loads(mr["coefs_std_json"]), dtype=float)
            indep_max_diff = max(indep_max_diff, float(np.max(np.abs(c_saved - beta))))
            m_saved = np.array(json.loads(mr["scaler_mean_json"]), dtype=float)
            s_saved = np.array(json.loads(mr["scaler_std_json"]), dtype=float)
            indep_max_diff = max(indep_max_diff, float(np.max(np.abs(m_saved - mu))))
            indep_max_diff = max(indep_max_diff, float(np.max(np.abs(s_saved - sd))))
            if smear is not None:
                indep_max_diff = max(indep_max_diff,
                                     abs(float(mr["duan_smearing"]) - smear))
            for idx_u, t in enumerate(te):
                pr = pred_by_key[("E1_PF_4WAY_C10_PRIMARY", "TYPHA_LIVE_DRY_GM2",
                                  "LOCO_C10_CLUSTER", "S2_20m_COARSEST",
                                  "M2_RIDGE_COMMON4B", sc, t)]
                indep_max_diff = max(indep_max_diff,
                                     abs(float(pr["y_pred"]) - float(yhat[idx_u])))
    V.append(_vrow("numerical_verification", "independent_nested_ridgecv_recompute",
                   "<= 1.0e-7 across 16 folds",
                   "max_diff=%.3e kkt=%.3e folds=%d" % (
                       indep_max_diff, indep_max_kkt, indep_folds),
                   indep_max_diff <= 1e-7 and indep_max_kkt <= 1e-10 and indep_folds == 16,
                   "Leak-free inner-fold standardization, alpha*, beta, smearing, y_pred"))

    # 5. Independent brute-force perm_p & tied Spearman checks
    p7, g7 = perm_p({f"g{i}": -float(i + 1) for i in range(7)})
    p8, g8 = perm_p({f"g{i}": -float(i + 1) for i in range(8)})
    ptie, gtie = perm_p({f"g{i}": -1.0 for i in range(6)})
    psym, gsym = perm_p({"a": 1.0, "b": -1.0, "c": 2.0, "d": -2.0, "e": 3.0, "f": -3.0})
    syn_perm_ok = (g7 == 7 and abs(p7 - 2.0 / 128.0) <= 1e-15
                   and g8 == 8 and abs(p8 - 2.0 / 256.0) <= 1e-15
                   and gtie == 6 and abs(ptie - 2.0 / 64.0) <= 1e-15
                   and gsym == 6 and abs(psym - 1.0) <= 1e-15)
    V.append(_vrow("numerical_verification", "synthetic_exact_perm_p",
                   "2/128, 2/256, 2/64, 1.0",
                   "%.6f, %.6f, %.6f, %.6f" % (p7, p8, ptie, psym),
                   syn_perm_ok, "Exact 2^G sign-flip test on synthetic vectors"))
    # Recompute observed perm_p from saved fold_predictions
    oof_map = {(r["experiment_id"], r["target_id"], r["cv_scheme"], r["support_id"],
                r["product_branch"], r["model_id"], r["response_scale"]): r
               for r in oof_rows}
    obs_perm_diff = 0.0
    for exp_c, sup_c, br_c, md_c, sc_c in (
        ("E1_PF_4WAY_C10_PRIMARY", "C10", "SR_6m_COARSEST",
         "M2_RIDGE_COMMON4B", "LOG1P_SMEARING"),
        ("E4_PF_RGB_3WAY_C10", "C10", "SR_3m_RGB",
         "M2_RIDGE_RGB4", "RAW_IDENTITY"),
    ):
        p_m = pred_grp[(exp_c, "TYPHA_LIVE_DRY_GM2", "LOCO_C10_CLUSTER",
                        br_c, md_c, sc_c)]
        p_0 = pred_grp[(exp_c, "TYPHA_LIVE_DRY_GM2", "LOCO_C10_CLUSTER",
                        br_c, "M0_FOLD_MEAN", "RAW_IDENTITY")]
        m0_u = {r["eval_id"]: float(r["y_pred"]) for r in p_0}
        by_f = collections.defaultdict(list)
        for r in p_m:
            by_f[r["fold_id"]].append((float(r["y_obs"]), float(r["y_pred"]),
                                        m0_u[r["eval_id"]]))
        dm_chk = {f: float(np.mean([(y - p) ** 2 - (y - b) ** 2 for y, p, b in vs]))
                  for f, vs in by_f.items()}
        da_chk = {f: float(np.mean([abs(y - p) - abs(y - b) for y, p, b in vs]))
                  for f, vs in by_f.items()}
        pm_c, _ = perm_p(dm_chk)
        pa_c, _ = perm_p(da_chk)
        oo = oof_map[(exp_c, "TYPHA_LIVE_DRY_GM2", "LOCO_C10_CLUSTER",
                      sup_c, br_c, md_c, sc_c)]
        obs_perm_diff = max(obs_perm_diff,
                            abs(pm_c - float(oo["p_exact_vs_m0_mse"])),
                            abs(pa_c - float(oo["p_exact_vs_m0_mae"])))
    # Also check one paired comparison from saved fold_predictions
    comp_map = {(r["comparison_kind"], r["experiment_id"], r["support_id_A"],
                 r["support_id_B"], r["target_id"], r["cv_scheme"],
                 r["branch_A"], r["branch_B"], r["model_id"], r["response_scale"]): r
                for r in comp_rows}
    pA_l = pred_grp[("E1_PF_4WAY_C10_PRIMARY", "TYPHA_LIVE_DRY_GM2", "LOSO_SITE",
                     "SR_6m_COARSEST", "M2_RIDGE_COMMON4B", "RAW_IDENTITY")]
    pB_l = pred_grp[("E2_PF_4WAY_P0_INTERSECT36", "TYPHA_LIVE_DRY_GM2", "LOSO_SITE",
                     "SR_6m_COARSEST", "M2_RIDGE_COMMON4B", "RAW_IDENTITY")]
    pB_u = {r["eval_id"]: float(r["y_pred"]) for r in pB_l}
    by_f2 = collections.defaultdict(list)
    for r in pA_l:
        by_f2[r["fold_id"]].append((float(r["y_obs"]), float(r["y_pred"]),
                                     pB_u[r["eval_id"]]))
    dm2 = {f: float(np.mean([(y - a) ** 2 - (y - b) ** 2 for y, a, b in vs]))
           for f, vs in by_f2.items()}
    da2 = {f: float(np.mean([abs(y - a) - abs(y - b) for y, a, b in vs]))
           for f, vs in by_f2.items()}
    cm_r = comp_map[("SUPPORT_C10_VS_P0_SAME36", "E1_PF_4WAY_C10_PRIMARY", "C10", "P0",
                     "TYPHA_LIVE_DRY_GM2", "LOSO_SITE", "SR_6m_COARSEST",
                     "SR_6m_COARSEST", "M2_RIDGE_COMMON4B", "RAW_IDENTITY")]
    obs_perm_diff = max(obs_perm_diff,
                        abs(perm_p(dm2)[0] - float(cm_r["p_exact_group_mse"])),
                        abs(perm_p(da2)[0] - float(cm_r["p_exact_group_mae"])))
    V.append(_vrow("numerical_verification", "observed_perm_p_from_fold_predictions",
                   "<= 1.0e-8", "%.3e" % obs_perm_diff, obs_perm_diff <= 1e-8,
                   "Recomputed exact 2^G MSE & MAE p-values from saved predictions"))
    rho_tied = _spearman([1.0, 2.0, 2.0, 4.0], [10.0, 20.0, 30.0, 40.0])
    rho_ref = math.sqrt(0.9)
    rho_ok = rho_tied is not None and abs(rho_tied - rho_ref) <= 1e-12
    V.append(_vrow("numerical_verification", "spearman_tied_average_ranks",
                   "%.12f" % rho_ref, "%.12f" % (rho_tied or 0.0), rho_ok,
                   "Pure-numpy average-rank tie handling vs exact sqrt(0.9)"))

    # 6. Zero UNKNOWN / blank / NaN / Inf tokens in analytical tables & summary
    bad_tokens = {"UNKNOWN", "", "None", "nan", "NaN", "inf", "-inf", "Inf"}
    bad_hits = []
    for tname, trows in (
        ("fold_predictions", preds_rows), ("fold_models", model_rows),
        ("oof_metrics", oof_rows), ("paired_comparisons", comp_rows),
        ("shift_sensitivity", shift_rows),
        ("k2_descriptive_and_transfer", k2_rows), ("summary", sum_rows),
    ):
        for r in trows:
            for ck, cv_ in r.items():
                if str(cv_) in bad_tokens:
                    bad_hits.append((tname, ck, cv_))
    V.append(_vrow("schema_hygiene", "zero_unknown_or_blank_in_analytical_tables",
                   0, len(bad_hits), len(bad_hits) == 0,
                   "Checked all 7 analytical + summary tables for UNKNOWN/blank/NaN"))

    # 7. Immutability & offline quarantine
    forbidden = ("ee", "AuthGEE", "AuthGEESTAs34", "torch",
                 "phaseL1_r3_producer", "phaseL2_r3_producer")
    loaded_forbidden = [m for m in forbidden if m in sys.modules]
    quar_ok = sys.dont_write_bytecode is True and not loaded_forbidden
    V.append(_vrow("quarantine_and_immutability", "offline_module_and_bytecode_quarantine",
                   "dont_write_bytecode=True; forbidden=[]",
                   "dont_write_bytecode=%s; forbidden=%s" % (
                       sys.dont_write_bytecode, loaded_forbidden),
                   quar_ok, "Zero GEE/Auth/torch/L1/L2 imports; zero bytecode writes"))
    cur_snap = snapshot_art()
    pres = preservation_rows(before_snap, cur_snap)
    n_mod = sum(1 for r in pres if r["status"] == "MODIFIED")
    n_del = sum(1 for r in pres if r["status"] == "DELETED")
    n_unch = sum(1 for r in pres if r["status"] == "UNCHANGED")
    bad_add = [r["path"] for r in pres if r["status"] == "ADDED"
               and not os.path.basename(r["path"]).startswith(PFX)]
    pycache_now = len([f for f in os.listdir(os.path.join(ART, "__pycache__"))
                       if os.path.isfile(os.path.join(ART, "__pycache__", f))])
    if dry_run:
        snap_ok = (cur_snap == before_snap and n_unch == len(before_snap)
                   and pycache_now == pycache_before)
        V.append(_vrow("quarantine_and_immutability", "dry_run_zero_disk_writes",
                       "unchanged=%d added=0 pycache=%d" % (
                           len(before_snap), pycache_before),
                       "unchanged=%d mod=%d del=%d added=%d pycache=%d" % (
                           n_unch, n_mod, n_del, len(cur_snap) - len(before_snap),
                           pycache_now),
                       snap_ok, "Dry-run modified zero files on disk"))
    else:
        snap_ok = (n_unch == len(before_snap) and n_mod == 0 and n_del == 0
                   and len(bad_add) == 0 and pycache_now == pycache_before)
        V.append(_vrow("quarantine_and_immutability", "preexisting_files_preserved",
                       "unchanged=%d mod=0 del=0 bad_add=0 pycache=%d" % (
                           len(before_snap), pycache_before),
                       "unchanged=%d mod=%d del=%d bad_add=%d pycache=%d" % (
                           n_unch, n_mod, n_del, len(bad_add), pycache_now),
                       snap_ok, "All pre-run files untouched; zero .pyc added"))
    return V


def build_protocol_md(utc_start, producer_sha):
    return "\n".join([
        "# Phase L3 Protocol: Prospective Grouped Experiment (Closed Specification)",
        "",
        "- **Prefix:** `%s`" % PFX,
        "- **UTC Started:** `%s`" % utc_start,
        "- **Producer Script:** `%sproducer.py` (SHA-256 `%s`)" % (PFX, producer_sha),
        "- **Python:** `%s` (`dont_write_bytecode=%s`)" % (
            sys.executable, sys.dont_write_bytecode),
        "- **Packages:** `numpy=%s`, `pyproj=%s`" % (np.__version__, pyproj.__version__),
        "- **Offline & Quarantine Guarantees:** `gee_calls=0`, `auth_json_files_touched=0`, "
        "`authgee_imported=False`, `torch_imported=False`, `sr_forward_passes=0`.",
        "- **Outcome Authorization:** `Before L3` gate lifts outcome quarantine for "
        "`dry_g_m2` and `carbon_gC_m2` strictly inside this closed specification.",
        "- **Locked Experiments:** `E1_PF_4WAY_C10_PRIMARY` (`36`), "
        "`E2_PF_4WAY_P0_INTERSECT36` (`36`), `E3_PF_4WAY_P0_FULL56` (`56`), "
        "`E4_PF_RGB_3WAY_C10` (`51`), `E5_PF_SINGLEDATE_PSS2_C10` (`56`), "
        "`shift28` (`28`), `K2` descriptive (`16` Typha + `17` SAV) & zero-shot "
        "`PS_3m` transfer (`60` / `47` PF Typha -> `16` / `12` / `4` K2 Typha).",
        "- **Models & Tuning:** `M0_FOLD_MEAN`, `M1_OLS_INDEX`, `M2_RIDGE_COMMON4B`, "
        "`M2_RIDGE_FULL5B`, `M2_RIDGE_RGB4` across `RAW_IDENTITY` and `LOG1P_SMEARING`; "
        "leak-free inner-CV standardization `(mu_i, sd_i)` per inner group, outer "
        "closed-form Ridge `(Z'Z + alpha I)^-1 Z'(z - z_bar)`, exact 2^G sign-flip "
        "randomization when `G >= 6`.",
        "",
    ])


def main():
    t0 = time.time()
    utc_start = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    before_snap = snapshot_art()
    pycache_dir = os.path.join(ART, "__pycache__")
    pycache_before = len([f for f in os.listdir(pycache_dir)
                          if os.path.isfile(os.path.join(ART, "__pycache__", f))])
    producer_path = os.path.abspath(__file__)
    producer_sha = before_snap[producer_path][0]

    input_manifest = []
    for fn, role in sorted(INPUT_SPECS):
        p = os.path.join(ART, fn)
        ok = os.path.isfile(p)
        input_manifest.append(dict(
            path=p, sha256=(sha256_of(p) if ok else "MISSING"),
            size_bytes=(os.path.getsize(p) if ok else 0),
            role=role, availability=("AVAILABLE" if ok else "MISSING")))
        if not ok:
            raise FileNotFoundError(p)

    log_path = os.path.join(ART, PFX + "progress.log")
    if not DRY_RUN:
        for fn in (
            "target_and_fold_table.csv", "fold_predictions.csv", "fold_models.csv",
            "oof_metrics.csv", "paired_comparisons.csv", "shift_sensitivity.csv",
            "k2_descriptive_and_transfer.csv", "summary.csv", "validation.csv",
            "input_manifest.csv", "preservation_manifest.csv", "run_metadata.csv",
            "output_manifest.csv", "protocol.md", "progress.log",
        ):
            fp = os.path.join(ART, PFX + fn)
            if os.path.exists(fp):
                raise FileExistsError("refusing to overwrite %s" % fp)
        open_progress_log(log_path)

    val_rows = []
    try:
        log("Phase L3 starting (%s) pre_files=%d pycache=%d" % (
            "DRY_RUN" if DRY_RUN else "FULL_RUN", len(before_snap), pycache_before))
        R = load_inputs()
        log("Loaded 11 inputs: units=%d k4f=%d k4s=%d sup=%d" % (
            len(R["units"]), len(R["k4f"]), len(R["k4s"]), len(R["sup"])))
        tgt_rows = build_target_table(R)
        log("Built target_and_fold_table (%d rows); shift28=%d" % (
            len(tgt_rows), len(R["shift28"])))
        kkt = []
        preds_rows, model_rows, oof_rows, score = run_all(R, kkt)
        log("Completed run_all: preds=%d models=%d oof=%d" % (
            len(preds_rows), len(model_rows), len(oof_rows)))
        comp_rows = build_comparisons(score, R)
        log("Completed build_comparisons: rows=%d" % len(comp_rows))
        shift_rows = run_shift(R, kkt)
        log("Completed run_shift: rows=%d" % len(shift_rows))
        k2_rows = run_k2(R, kkt)
        log("Completed run_k2: rows=%d" % len(k2_rows))
        sort_tables(tgt_rows, preds_rows, model_rows, oof_rows, comp_rows,
                    shift_rows, k2_rows)
        sum_rows = build_summary(tgt_rows, preds_rows, model_rows, oof_rows,
                                 comp_rows, shift_rows, k2_rows, kkt)
        log("Completed sort_tables & build_summary: summary_rows=%d max_kkt=%.3e" % (
            len(sum_rows), max(kkt) if kkt else 0.0))

        if not DRY_RUN:
            proto_path = os.path.join(ART, PFX + "protocol.md")
            with open(proto_path, "w", encoding="utf-8") as fh:
                fh.write(build_protocol_md(utc_start, producer_sha))
            write_csv("input_manifest.csv", IN_MAN_FIELDS, input_manifest)
            write_csv("target_and_fold_table.csv", TGT_FIELDS, tgt_rows)
            write_csv("fold_predictions.csv", PUB_PRED, preds_rows)
            write_csv("fold_models.csv", MODEL_FIELDS, model_rows)
            write_csv("oof_metrics.csv", OOF_FIELDS, oof_rows)
            write_csv("paired_comparisons.csv", COMP_FIELDS, comp_rows)
            write_csv("shift_sensitivity.csv", SHIFT_FIELDS, shift_rows)
            write_csv("k2_descriptive_and_transfer.csv", K2_FIELDS, k2_rows)
            write_csv("summary.csv", SUMMARY_FIELDS, sum_rows)
            log("Wrote protocol, input_manifest, 7 analytical tables, and summary")
    finally:
        if not DRY_RUN:
            close_progress_log()

    val_rows = build_validation(
        R, tgt_rows, preds_rows, model_rows, oof_rows, comp_rows,
        shift_rows, k2_rows, sum_rows, kkt, before_snap, pycache_before, DRY_RUN)
    n_pass = sum(1 for r in val_rows if r["result"] == "PASS")
    n_fail = sum(1 for r in val_rows if r["result"] != "PASS")
    utc_end = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    elapsed = time.time() - t0

    if DRY_RUN:
        sys.stdout.write(
            "DRY_RUN PASS=%d FAIL=%d total=%d elapsed=%.2fs peak_rss=%.1fMB\n" % (
                n_pass, n_fail, len(val_rows), elapsed, peak_rss()))
        for r in val_rows:
            if r["result"] != "PASS":
                sys.stdout.write("  FAIL %s/%s: obs=%s | %s\n" % (
                    r["section"], r["check"], r["observed"], r["detail"]))
        sys.exit(1 if n_fail else 0)

    write_csv("validation.csv", VAL_FIELDS, val_rows)
    pres_snap = snapshot_art()
    pres_rows = preservation_rows(before_snap, pres_snap)
    n_unch = sum(1 for r in pres_rows if r["status"] == "UNCHANGED")
    n_mod = sum(1 for r in pres_rows if r["status"] == "MODIFIED")
    n_del = sum(1 for r in pres_rows if r["status"] == "DELETED")
    meta_rows = [
        ("prefix", PFX),
        ("utc_started", utc_start),
        ("utc_finished", utc_end),
        ("elapsed_seconds", "%.3f" % elapsed),
        ("peak_rss_mb", "%.2f" % peak_rss()),
        ("python_executable", sys.executable),
        ("python_version", sys.version.split()[0]),
        ("dont_write_bytecode", str(sys.dont_write_bytecode)),
        ("numpy_version", np.__version__),
        ("pyproj_version", pyproj.__version__),
        ("producer_script", producer_path),
        ("producer_sha256", producer_sha),
        ("gee_calls", "0"),
        ("auth_json_files_touched", "0"),
        ("authgee_imported", "False"),
        ("torch_imported", "False"),
        ("sr_forward_passes", "0"),
        ("outcome_columns_authorized", ";".join(OUTCOME_COLS)),
        ("n_inputs", str(len(input_manifest))),
        ("n_preexisting_files", str(len(before_snap))),
        ("n_preexisting_unchanged", str(n_unch)),
        ("n_preexisting_modified", str(n_mod)),
        ("n_preexisting_deleted", str(n_del)),
        ("pycache_count_before", str(pycache_before)),
        ("pycache_count_after", str(len([
            f for f in os.listdir(pycache_dir)
            if os.path.isfile(os.path.join(pycache_dir, f))]))),
        ("validation_pass", str(n_pass)),
        ("validation_fail", str(n_fail)),
        ("validation_total", str(len(val_rows))),
    ]
    write_csv("run_metadata.csv", META_FIELDS,
              [{"parameter": k, "value": v} for k, v in meta_rows])

    # Snapshot including validation.csv and run_metadata.csv for preservation_manifest
    pres_snap2 = snapshot_art()
    pres_rows2 = preservation_rows(before_snap, pres_snap2)
    write_csv("preservation_manifest.csv", PRES_FIELDS, pres_rows2)

    other_outputs = [
        ("target_and_fold_table.csv", len(tgt_rows),
         "105-unit target, provenance, eligibility, and fold table"),
        ("fold_predictions.csv", len(preds_rows),
         "Out-of-fold predictions across E1..E5"),
        ("fold_models.csv", len(model_rows),
         "Per-fold Ridge/OLS/M0 fitted parameters, scalers, and KKT"),
        ("oof_metrics.csv", len(oof_rows),
         "Pooled/group-equal OOF metrics and exact 2^G p-values"),
        ("paired_comparisons.csv", len(comp_rows),
         "Within-experiment branch pairs and C10 vs P0 same-36 comparisons"),
        ("shift_sensitivity.csv", len(shift_rows),
         "28-unit 9-shift held-out perturbation vs whole-workflow refit"),
        ("k2_descriptive_and_transfer.csv", len(k2_rows),
         "K2 Typha/SAV descriptive summaries and zero-shot PF->K2 transfer"),
        ("summary.csv", len(sum_rows),
         "Full-enum summary counts and primary OOF metric highlights"),
        ("validation.csv", len(val_rows),
         "Automated schema, leakage, KKT, perm_p, and immutability checks"),
        ("input_manifest.csv", len(input_manifest),
         "SHA-256 and byte sizes of 11 named L3 input CSVs"),
        ("preservation_manifest.csv", len(pres_rows2),
         "Before/after SHA-256 preservation manifest for pre-run files"),
        ("run_metadata.csv", len(meta_rows),
         "Execution provenance, offline quarantine flags, and validation counts"),
        ("protocol.md", "NOT_APPLICABLE", "Phase L3 closed specification summary"),
        ("progress.log", "NOT_APPLICABLE", "Closed stdout/stderr progress log"),
    ]
    out_man_rows = []
    for fn, rc, role in sorted(other_outputs):
        fp = os.path.join(ART, PFX + fn)
        out_man_rows.append(dict(
            path=fp, sha256=sha256_of(fp), size_bytes=os.path.getsize(fp),
            row_count=str(rc), role=role))
    assert len(out_man_rows) == 14, len(out_man_rows)
    write_csv("output_manifest.csv", OUT_MAN_FIELDS, out_man_rows)

    final_snap = snapshot_art()
    added_files = sorted(set(final_snap) - set(before_snap))
    assert len(added_files) == 15, len(added_files)
    assert all(os.path.basename(p).startswith(PFX) for p in added_files)
    assert all(final_snap[p] == before_snap[p] for p in before_snap)
    pycache_after = len([f for f in os.listdir(pycache_dir)
                         if os.path.isfile(os.path.join(pycache_dir, f))])
    assert pycache_after == pycache_before == 12, (pycache_after, pycache_before)

    sys.stdout.write(
        "PHASE L3 COMPLETE: PASS=%d FAIL=%d total=%d | pre_unchanged=%d/%d | "
        "added=%d | pycache=%d | elapsed=%.2fs\n" % (
            n_pass, n_fail, len(val_rows), n_unch, len(before_snap),
            len(added_files), pycache_after, elapsed))
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()

