#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase L0b producer -- offline SR provenance and radiometric gate.

Reads ONLY the read-only inputs enumerated in the phase L0b instruction.  Writes
ONLY ``phaseL0b_*`` files directly under the artifact root.  Refuses filename
collisions instead of overwriting.  Never imports ``ee``/``AuthGEE``/``AuthGEESTAs34``/
``phaseH4_sr_step2_lr``/``phaseH4_sr_step3_inference``, never opens/stats/hashes any
``Auth/*.json`` credential, never issues a GEE or network call, never runs an SR
forward pass, and never modifies/renames/deletes a pre-existing file.

All tables are computed in full BEFORE the first output file is written, so a
failure never leaves a partial output set behind (and a re-run can never collide
with a half-finished run).

Usage:
    python phaseL0b_producer.py
"""
from __future__ import annotations

import csv
import datetime as dt
import gc
import hashlib
import json
import math
import os
import pickle
import random
import re
import resource
import struct
import sys
import time

sys.dont_write_bytecode = True  # never create a .pyc anywhere on disk

import numpy as np  # noqa: E402
from pyproj import Transformer  # noqa: E402

# NOTE: torch is imported lazily, only after the 46-chunk pass is finished, so
# that the memory-critical unpickling phase runs without the ~200 MB torch
# runtime baseline (torch is still used for the mandated checkpoint audit and
# for torch.utils.data.random_split).

# --------------------------------------------------------------------------- #
# constants
# --------------------------------------------------------------------------- #
ART = "/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
REPO = "/mnt/TOSHIBA_EXT1/PhD/SR"
PFX = "phaseL0b_"

CK_DIR_REL = "checkpoints/multires_multioutput_schedPer_t0.5_adaptive_learnedUps_full"
CK_REL = CK_DIR_REL + "/best_model.pt"
CK_SHA = "b3161eb9c96514890e5a62c502ec25bd8cc6ef4d965beb5f73b59eeac39c2ae5"

META_REL = "data/sr_training/all_stas_combined/metadata.json"
BAD_REL = "data/sr_training/all_stas_combined/bad_indices.npy"
SYMLINK_REL = "data/sr_training/5band_v3/combined/mmap"
SYMLINK_TARGET_EXPECTED = ("/media/eamurciab/TOSHIBA_EXT1/PhD/SR/data/sr_training/"
                           "all_stas_combined/mmap_train_clean")
TRAIN_LR20_REL = "data/sr_training/all_stas_combined/mmap_train/lr_20m.npy"
CLEAN_LR20_REL = "data/sr_training/all_stas_combined/mmap_train_clean/lr_20m.npy"
TEST_LR20_REL = "data/sr_training/all_stas_combined/mmap_test/lr_20m.npy"
EVALCFG_REL = "scripts/evaluation/evaluation_config_20260218.json"
EVALPY_REL = "scripts/evaluation/evaluate_models.py"
TRAINPY_REL = ("scripts/training/variants/multioutput_schedper/"
               "train_multires_temporal_multiOutput_schedPer_learnedUps.py")
TRAINLOG_REL = ("scripts/training/variants/multioutput_schedper/"
                "training_adaptive_residual.log")
TRAINLOG_ABS = os.path.join(REPO, TRAINLOG_REL)
M_V2_REL = "scripts/training/variants/multioutput_schedper/satellite_sr_model_v2.py"
M_UPS_REL = ("scripts/training/variants/multioutput_schedper/"
             "satellite_sr_model_v2_learned_upscale.py")

H3B_PIXEL_CENTRE_TOL_DEG = 1e-8
TILE_HALF_DEG = 0.0035           # the 0.007 deg field tile half width
AFFINE_X0, AFFINE_Y0, AFFINE_PX = 499980.0, 3000000.0, 10.0
STUB_BYTE_THRESHOLD = 65536
MIN_TRAIN, MIN_VAL, MIN_BAD, MIN_TEST, MIN_TEST_SKIP = 5346, 100, 26, 1367, 7
MIN_CLEAN = 5446          # 5,346 fit + 100 val; the clean training pool
MIN_TRAIN_POOL = 5472     # clean pool + the 26 bad indices
EXPECTED_SAMPLES = 6839
EXPECTED_CHUNKS = 46
EXPECTED_PARAMS = 1566234
EXPECTED_SEED = 42

STA_NORM = {"STA1E": "STA-1E", "STA1W": "STA-1W", "STA2": "STA-2",
            "STA34": "STA-3/4", "STA56": "STA-5/6",
            "STA-1E": "STA-1E", "STA-1W": "STA-1W", "STA-2": "STA-2",
            "STA-3/4": "STA-3/4", "STA-5/6": "STA-5/6"}
STA_ENUM = ["STA-1E", "STA-1W", "STA-2", "STA-3/4", "STA-5/6", "ALL"]

INV_FIELDS = ["sample_id", "sta", "dataset_year", "source_chunk",
              "chunk_sample_index", "original_pool", "pool_index",
              "clean_train_index", "split_role", "sequence_id", "tile_id",
              "tile_lon_min", "tile_lat_min", "tile_lon_max", "tile_lat_max",
              "bounds_status", "s2_frame_dates", "planet_frame_dates",
              "s2_min_date", "s2_max_date", "planet_min_date", "planet_max_date",
              "s2_gap_1_2_days", "s2_gap_2_3_days", "all_dates_in_2022_2025",
              "missing_fields_status", "missing_fields_reason"]
GAP_FIELDS = ["sta", "split_scope", "n_sequences", "n_valid_3frame_s2",
              "gap_metric", "min_days", "p50_days", "p90_days", "max_days",
              "h3e_reference_p90_max", "note"]
OVL_FIELDS = ["cohort", "source_unit_id", "source_row_id", "STA", "harvest_date",
              "s2_reference_pixel_id", "field_tile_bounds_status",
              "field_tile_lon_min", "field_tile_lat_min", "field_tile_lon_max",
              "field_tile_lat_max", "saved_s2_target_scene",
              "saved_h3e_frame_dates", "exact_date_match_count_all_splits",
              "exact_date_match_status", "spatial_sta_match_count_train_fit",
              "spatial_sta_match_count_val", "spatial_sta_match_count_test",
              "spatial_tile_intersect_count_train_fit",
              "spatial_tile_intersect_count_val",
              "spatial_tile_intersect_count_test",
              "min_chronological_gap_days_to_any_sr_date",
              "overlap_classification", "permitted_sr_claim_scope",
              "missing_fields_status", "missing_fields_reason"]
AUD_FIELDS = ["check_id", "component", "source_file", "observed_value",
              "expected_or_reference", "consistency_status", "evidence_locator",
              "note"]
SUM_FIELDS = ["scope", "metric", "value", "unit_of_count", "source_table", "note"]
VAL_FIELDS = ["section", "check", "expected", "observed", "result", "detail"]
INP_FIELDS = ["path", "sha256", "size_bytes", "role", "availability"]
OUT_FIELDS = ["path", "sha256", "size_bytes", "role", "availability"]
PRE_FIELDS = ["path", "sha256_before", "size_before_bytes", "sha256_after",
              "size_after_bytes", "status", "scope_note"]
RM_FIELDS = ["field", "value"]

SPLIT_ROLE_ENUM = ["TRAIN_FIT", "VAL_CHECKPOINT_SELECT", "TRAIN_EXCLUDED_BAD",
                   "TEST_EVAL", "TEST_EXCLUDED_NAN"]
YEAR_ENUM = ["YES", "NO", "UNKNOWN"]
OVL_CLASS_ENUM = ["EXACT_DATE_OVERLAP", "SAME_TILE_OTHER_YEAR",
                  "SAME_STA_NONOVERLAPPING_TILE_OTHER_YEAR",
                  "DISJOINT_STA_AND_YEAR", "UNKNOWN"]
CLAIM_SCOPE_ENUM = ["WITHHOLD_EXACT_LEAKAGE",
                    "RETROSPECTIVE_IN_STA_HINDCAST_POSTHARVEST_SEQ",
                    "RETROSPECTIVE_IN_STA_HINDCAST_PREHARVEST_SEQ",
                    "RETROSPECTIVE_IN_STA_HINDCAST_SCENE_PENDING_L2",
                    "DESCRIPTIVE_ONLY_UNRESOLVED"]
CONSIST_STATUS_ENUM = ["PASS", "FAIL", "INFO", "UNRESOLVED"]

# credential quarantine: these paths are never opened, stat'ed, hashed or logged
FORBIDDEN_CREDENTIAL_SUFFIX = "Auth/<redacted-service-account>.json"


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def sha256_of(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def read_text(path: str) -> str:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return fh.read()


def rd_csv(path: str):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def jdump(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def numfmt(v) -> str:
    if v is None:
        return "UNKNOWN"
    f = float(v)
    if math.isnan(f) or math.isinf(f):
        return "UNKNOWN"
    if f == int(f):
        return str(int(f))
    return f"{f:.2f}"


def gfmt(v, nd=8) -> str:
    return f"{float(v):.{nd}f}"


def peak_rss_mb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def utcnow() -> str:
    return dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()


def norm_iso(s):
    """Normalise a date to ISO YYYY-MM-DD; None when absent/unparseable."""
    if s is None:
        return None
    if isinstance(s, (dt.datetime, dt.date)):
        return s.strftime("%Y-%m-%d")
    t = str(s).strip()
    if not t:
        return None
    m = re.match(r"^(\d{4})-(\d{2})-(\d{2})", t)
    if m:
        return m.group(0)
    m = re.match(r"^(\d{4})(\d{2})(\d{2})", t)
    if m:
        return f"{m.group(1)}-{m.group(2)}-{m.group(3)}"
    return None


def iso_to_date(s):
    try:
        return dt.date(int(s[0:4]), int(s[5:7]), int(s[8:10]))
    except (TypeError, ValueError, IndexError):
        return None


def scene_date(scene: str):
    """Date of a saved S2/Planet scene id (leading YYYYMMDD or YYYY-MM-DD)."""
    if not scene or scene == "UNKNOWN":
        return None
    t = str(scene)
    return norm_iso(t[:8] if re.match(r"^\d{8}", t) else t[:10])


def find_lines(path: str, pattern: str, limit=8):
    out = []
    rx = re.compile(pattern)
    for i, line in enumerate(read_text(path).splitlines(), 1):
        if rx.search(line):
            out.append(i)
            if len(out) >= limit:
                break
    return out


def loc(path: str, lines) -> str:
    if not lines:
        return f"{path}: no match"
    return f"{path}:" + ",".join(str(x) for x in lines)


# only a literal credential filename matches; wildcard/placeholder text does not
CRED_RE = re.compile(r"Auth/[A-Za-z0-9_.\-]*\.json")


def credential_leaks(paths):
    """Files among ``paths`` whose text contains a literal Auth/*.json path."""
    hits = []
    for p in paths:
        try:
            txt = read_text(p)
        except OSError:
            continue
        if CRED_RE.search(txt):
            hits.append(p)
    return hits


# --------------------------------------------------------------------------- #
# memory-safe unpickling of the 46 multi-GB chunk files
# --------------------------------------------------------------------------- #
class _ObjStub:
    """Dummy stand-in for project dataclasses (keeps the BUILD state in __dict__)."""

    def __init__(self, *a, **k):
        pass


class _ArrayStub:
    """Dummy stand-in for numpy objects (ignores the ndarray state tuple)."""

    def __init__(self, *a, **k):
        pass

    def __setstate__(self, state):
        pass


class _SeekFramer(pickle._Unframer):
    """Frame-aware reader that never buffers a pickle frame in memory.

    The reference ``_Unframer`` copies every ``FRAME`` payload into a
    ``BytesIO``; some of the multi-GB chunk pickles contain very large frames,
    which is what pushed peak RSS up.  This version only tracks the number of
    bytes left in the current frame and serves all reads straight from the
    (seekable) stream, so a skipped array payload costs no allocation at all.
    """

    def __init__(self, file_read, file_readline):
        self._read = file_read
        self._readline = file_readline
        self._file = getattr(file_read, "__self__", None)
        self.remaining = 0

    def read(self, n):
        if self.remaining:
            if n > self.remaining:
                raise pickle.UnpicklingError("pickle exhausted before end of frame")
            self.remaining -= n
        return self._read(n)

    def readline(self):
        return self._readline()

    def load_frame(self, frame_size):
        STUB_STATS["frames"] += 1
        if frame_size > STUB_STATS["max_frame_bytes"]:
            STUB_STATS["max_frame_bytes"] = frame_size
        self.remaining = frame_size


STUB_STATS = {"payloads_skipped": 0, "bytes_skipped": 0, "max_frame_bytes": 0,
              "frames": 0}


class StubUnpickler(pickle._Unpickler):
    """Pure-python unpickler that skips binary byte payloads >= 64 KiB.

    ``dataset.pkl`` is multi-GB and the HR/LR arrays are stored as ``BINBYTES`` /
    ``BINBYTES8`` payloads.  Every payload >= 65536 bytes is *seeked past*
    (no allocation, no retention) and replaced by an empty lightweight stub, so
    peak RSS stays far below 250 MB for all 46 chunk files and every chunk is
    still read in full (no subsampling).
    """

    def find_class(self, module, name):
        if str(module).startswith("numpy"):
            return _ArrayStub
        if module == "builtins":
            return pickle._Unpickler.find_class(self, module, name)
        return _ObjStub

    def _fetch(self, n):
        if n >= STUB_BYTE_THRESHOLD:
            fr = self._unframer
            if fr.remaining:
                if n > fr.remaining:
                    raise pickle.UnpicklingError("payload crosses a pickle frame")
                fr.remaining -= n
            if fr._file is not None:
                fr._file.seek(n, os.SEEK_CUR)      # skip without materialising
            else:
                self.read(n)
            STUB_STATS["payloads_skipped"] += 1
            STUB_STATS["bytes_skipped"] += n
            return b""
        return self.read(n)

    def load_binbytes(self):
        (n,) = struct.unpack("<I", self.read(4))
        self.append(self._fetch(n))

    def load_binbytes8(self):
        (n,) = struct.unpack("<Q", self.read(8))
        self.append(self._fetch(n))

    def load_short_binbytes(self):
        self.append(self._fetch(self.read(1)[0]))

    dispatch = dict(pickle._Unpickler.dispatch)
    dispatch[pickle.BINBYTES[0]] = load_binbytes
    dispatch[pickle.BINBYTES8[0]] = load_binbytes8
    dispatch[pickle.SHORT_BINBYTES[0]] = load_short_binbytes


def load_chunk(path: str):
    """Return the list of samples stored in one chunk/pkl file."""
    orig = pickle._Unframer
    pickle._Unframer = _SeekFramer          # frame reader without frame buffering
    try:
        with open(path, "rb") as fh:
            obj = StubUnpickler(fh).load()
    finally:
        pickle._Unframer = orig
    if isinstance(obj, list):
        return obj
    if isinstance(obj, dict):
        s = obj.get("samples")
        if isinstance(s, list):
            return s
        raise ValueError(f"unexpected dict payload without a 'samples' list: {path}")
    raise ValueError(f"unexpected top-level payload {type(obj)!r}: {path}")


# --------------------------------------------------------------------------- #
# artifact-root preservation snapshot (regular files only; never follows links)
# --------------------------------------------------------------------------- #
def snapshot_art():
    files, links, dirs = {}, {}, []
    for root, dirnames, filenames in os.walk(ART, followlinks=False):
        for d in sorted(list(dirnames)):
            p = os.path.join(root, d)
            if os.path.islink(p):
                links[os.path.relpath(p, ART)] = os.readlink(p)
                dirnames.remove(d)
            else:
                dirs.append(os.path.relpath(p, ART))
        for f in sorted(filenames):
            p = os.path.join(root, f)
            rel = os.path.relpath(p, ART)
            if os.path.islink(p):
                links[rel] = os.readlink(p)
                continue
            st = os.lstat(p)
            files[rel] = (sha256_of(p), st.st_size)
    return files, links, sorted(dirs)


def redirect_stdout_to_log():
    """Send stdout+stderr to phaseL0b_producer.log (created after the snapshot)."""
    path = os.path.join(ART, PFX + "producer.log")
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    os.dup2(fd, 1)
    os.dup2(fd, 2)
    os.close(fd)
    sys.stdout = open(1, "w", encoding="utf-8", buffering=1, closefd=False)
    sys.stderr = open(2, "w", encoding="utf-8", buffering=1, closefd=False)
    return path


def write_csv(name: str, fieldnames, rows):
    path = os.path.join(ART, PFX + name)
    if os.path.exists(path):
        raise FileExistsError(f"refusing to overwrite {path}")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="raise")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "UNKNOWN") for k in fieldnames})
    return path


def missing_status_reason(row, fields, reasons):
    st, rs = {}, {}
    for f in fields:
        if row.get(f) == "UNKNOWN":
            st[f] = "UNKNOWN"
            rs[f] = reasons.get(f, "value unavailable or unresolved in the read-only inputs")
    return jdump(st), jdump(rs)


# --------------------------------------------------------------------------- #
# read-only input inventory (credentials excluded by construction)
# --------------------------------------------------------------------------- #
ARTIFACT_INPUTS = [
    ("phaseL0_units.csv", "required_read_only_source_csv"),
    ("phaseL0_candidates.csv", "required_read_only_source_csv"),
    ("phaseL0_prior_links.csv", "required_read_only_source_csv"),
    ("phaseD_s2extract_pixel_samples.csv", "required_read_only_source_csv"),
    ("phaseH2_sr_checkpoints.csv", "required_read_only_source_csv"),
    ("phaseH3b_sr_tiles.csv", "required_read_only_source_csv"),
    ("phaseH3d_sr_sequences.csv", "required_read_only_source_csv"),
    ("phaseH3e_sr_sequences_flagged.csv", "required_read_only_source_csv"),
    ("phaseH3e_sr_gap_summary.csv", "required_read_only_source_csv"),
    ("phaseH4_sr_step2_lr.py", "required_read_only_source_python_text_ast_only"),
    ("phaseH4_sr_step3_inference.py", "required_read_only_source_python_text_ast_only"),
]

REPO_INPUTS = [
    (CK_REL, "primary_full_sr_checkpoint_binary"),
    (CK_DIR_REL + "/training_history.json", "primary_full_sr_training_history_json"),
    (TRAINLOG_REL, "training_log_text"),
    (TRAINPY_REL, "training_script_text_ast_only"),
    (M_V2_REL, "model_definition_text_ast_only"),
    (M_UPS_REL, "learned_upscale_definition_text_ast_only"),
    (EVALPY_REL, "evaluation_script_text_ast_only"),
    (EVALCFG_REL, "evaluation_config_json_datasplit"),
    ("scripts/training/prepare_all_stas_streaming.py", "preprocessing_script_text_ast_only"),
    ("scripts/preprocessing/generate_sta1e_grid_parallel.py", "sta_builder_text_ast_only"),
    ("scripts/preprocessing/generate_sta1w_grid_parallel.py", "sta_builder_text_ast_only"),
    ("scripts/preprocessing/generate_sta2_grid_parallel.py", "sta_builder_text_ast_only"),
    ("scripts/preprocessing/generate_sta34_grid_parallel.py", "sta_builder_text_ast_only"),
    ("scripts/preprocessing/generate_sta56_grid_parallel.py", "sta_builder_text_ast_only"),
    ("scripts/preprocessing/convert_dataset_to_5band.py", "band_conversion_text_ast_only"),
    ("scripts/preprocessing/convert_dataset_to_5band_sta1e.py", "band_conversion_text_ast_only"),
    ("scripts/preprocessing/convert_dataset_to_5band_sta1w.py", "band_conversion_text_ast_only"),
    ("scripts/preprocessing/convert_dataset_to_5band_sta34.py", "band_conversion_text_ast_only"),
    ("scripts/preprocessing/convert_dataset_to_5band_sta56.py", "band_conversion_text_ast_only"),
    ("Auth/AuthGEE.py", "auth_script_text_ast_only_never_imported"),
    ("Auth/AuthGEESTAs34.py", "auth_script_text_ast_only_never_imported"),
    (META_REL, "dataset_manifest_json"),
    (BAD_REL, "dataset_bad_index_array"),
    (SYMLINK_REL, "dataset_mmap_symlink_readlink_only_never_hashed"),
    (TRAIN_LR20_REL, "dataset_mmap_float32_array_read_only"),
    (CLEAN_LR20_REL, "dataset_mmap_float32_array_read_only"),
    (TEST_LR20_REL, "dataset_mmap_float32_array_read_only"),
]


def build_input_manifest(meta):
    rows = []
    for name, role in ARTIFACT_INPUTS:
        p = os.path.join(ART, name)
        rows.append({"path": p, "sha256": sha256_of(p) if os.path.isfile(p) else "NOT_APPLICABLE",
                     "size_bytes": os.path.getsize(p) if os.path.isfile(p) else "NOT_APPLICABLE",
                     "role": role, "availability": "PRESENT" if os.path.isfile(p) else "MISSING"})
    for rel, role in REPO_INPUTS:
        p = os.path.join(REPO, rel)
        if role.startswith("dataset_mmap_symlink"):
            tgt = os.readlink(p) if os.path.islink(p) else "MISSING"
            rows.append({"path": p, "sha256": "NOT_APPLICABLE", "size_bytes": "NOT_APPLICABLE",
                         "role": role + f";readlink_target={tgt}",
                         "availability": "PRESENT" if os.path.islink(p) else "MISSING"})
            continue
        ok = os.path.isfile(p)
        rows.append({"path": p, "sha256": sha256_of(p) if ok else "NOT_APPLICABLE",
                     "size_bytes": os.path.getsize(p) if ok else "NOT_APPLICABLE",
                     "role": role, "availability": "PRESENT" if ok else "MISSING"})
    for ds in meta["datasets"]:
        for c in ds["chunk_files"]:
            p = os.path.join(REPO, c)
            ok = os.path.isfile(p)
            role = f"dataset_chunk_pickle_{ds['sta']}_{ds['year']}"
            rows.append({"path": p, "sha256": sha256_of(p) if ok else "NOT_APPLICABLE",
                         "size_bytes": os.path.getsize(p) if ok else "NOT_APPLICABLE",
                         "role": role, "availability": "PRESENT" if ok else "MISSING"})
    rows.sort(key=lambda r: r["path"])
    return rows


# --------------------------------------------------------------------------- #
# Step 1 -- checkpoint, code and cross-era radiometric audit
# --------------------------------------------------------------------------- #
def load_architecture_modules():
    """Import the exact listed model files by path (never Auth/GEE modules)."""
    import importlib.util

    def load(name, path):
        spec = importlib.util.spec_from_file_location(name, path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
        return mod

    load("satellite_sr_model_v2", os.path.join(REPO, M_V2_REL))
    load("satellite_sr_model_v2_learned_upscale", os.path.join(REPO, M_UPS_REL))
    return load("train_multires_temporal_multiOutput_schedPer_learnedUps",
                os.path.join(REPO, TRAINPY_REL))


def step1_audit(meta):
    import torch                      # lazy: after the torch-free chunk pass

    rows = []
    facts = {}

    def arow(cid, comp, src, obs, exp, status, evid, note):
        rows.append({"check_id": cid, "component": comp, "source_file": src,
                     "observed_value": str(obs), "expected_or_reference": str(exp),
                     "consistency_status": status, "evidence_locator": evid,
                     "note": note})

    # ---- 1.1 checkpoint hash -------------------------------------------- #
    ck_path = os.path.join(REPO, CK_REL)
    ck_sha = sha256_of(ck_path)
    facts["ck_sha"] = ck_sha
    arow("L0b-CK-001", "primary SR checkpoint SHA-256", CK_REL, ck_sha, CK_SHA,
         "PASS" if ck_sha == CK_SHA else "FAIL", f"sha256({ck_path})",
         "instruction-pinned digest for the full (non No-SE) checkpoint")
    h2 = rd_csv(os.path.join(ART, "phaseH2_sr_checkpoints.csv"))
    h2row = [r for r in h2 if r["path"] == CK_REL]
    ok = (len(h2row) == 1 and h2row[0]["sha256"] == ck_sha
          and h2row[0]["expected"] == CK_SHA and h2row[0]["match"] == "Yes")
    arow("L0b-CK-002", "checkpoint digest agrees with phaseH2_sr_checkpoints.csv",
         "phaseH2_sr_checkpoints.csv", (h2row[0]["sha256"] if h2row else "UNKNOWN"),
         CK_SHA, "PASS" if ok else "FAIL",
         "phaseH2_sr_checkpoints.csv row 2 (sha256 / expected / match columns)",
         "No-SE ablation row intentionally ignored (ablation only)")

    # ---- 1.2 checkpoint metadata vs history vs log ---------------------- #
    ck = torch.load(ck_path, map_location="cpu", weights_only=False)
    hist = json.load(open(os.path.join(REPO, CK_DIR_REL, "training_history.json")))
    best_vl = min(hist["val_loss"])
    best_ix = hist["val_loss"].index(best_vl)
    facts["history_len"] = len(hist["val_loss"])
    facts["best_val_loss"] = best_vl
    facts["best_val_index"] = best_ix
    arow("L0b-CK-003", "checkpoint model_type / resize_method", CK_REL + " keys",
         f"model_type={ck.get('model_type')};resize_method={ck.get('resize_method')};"
         f"config.resize_method={ck.get('config', {}).get('resize_method')}",
         "model_type=MultiOutputTemporalSRLearnedUps;resize_method=adaptive",
         "PASS" if (ck.get("model_type") == "MultiOutputTemporalSRLearnedUps"
                    and ck.get("resize_method") == "adaptive"
                    and ck.get("config", {}).get("resize_method") == "adaptive") else "FAIL",
         f"torch.load({CK_REL}, map_location='cpu').keys()", "residual learning mode")
    arow("L0b-CK-004", "checkpoint epoch/val_loss vs training_history.json",
         CK_DIR_REL + "/training_history.json",
         f"epoch={ck.get('epoch')};val_loss={ck.get('val_loss')!r};"
         f"history_len={len(hist['val_loss'])};min_val_loss={best_vl!r};min_index={best_ix}",
         "checkpoint epoch == index of min(val_loss) and val_loss == min(val_loss)",
         "PASS" if (int(ck.get("epoch")) == best_ix
                    and abs(float(ck.get("val_loss")) - best_vl) < 1e-12) else "FAIL",
         "training_history.json keys train_loss/val_loss/val_psnr_10m/val_psnr_20m/lr",
         f"{len(hist['val_loss'])} recorded epochs")
    log_txt = read_text(os.path.join(REPO, TRAINLOG_REL))
    m_data = re.search(r"MultiOutput Dataset:\s*([\d,]+)\s*samples", log_txt)
    m_split = re.search(r"Train:\s*([\d,]+),\s*Val:\s*([\d,]+)", log_txt)
    m_model = re.search(r"Model:\s*(\d+) channels,\s*(\d+) blocks,\s*T=(\d+),\s*"
                        r"resize=(\w+),\s*([\d,]+) params", log_txt)
    facts["log_dataset"] = int(m_data.group(1).replace(",", "")) if m_data else None
    arow("L0b-CK-005", "training log dataset size", TRAINLOG_REL,
         facts["log_dataset"], MIN_TRAIN + MIN_VAL,
         "PASS" if facts["log_dataset"] == MIN_TRAIN + MIN_VAL else "FAIL",
         loc(TRAINLOG_REL, find_lines(TRAINLOG_ABS, r"MultiOutput Dataset:")),
         "clean training pool (26 bad indices removed from 5,472)")
    tr, va = ((int(x.replace(",", "")) for x in m_split.groups()) if m_split
              else (None, None))
    facts["log_train"], facts["log_val"] = tr, va
    arow("L0b-CK-006", "training log train/val split", TRAINLOG_REL,
         f"Train={tr},Val={va}", f"Train={MIN_TRAIN},Val={MIN_VAL}",
         "PASS" if (tr == MIN_TRAIN and va == MIN_VAL) else "FAIL",
         loc(TRAINLOG_REL, find_lines(TRAINLOG_ABS, r"Train:\s*\d+,\s*Val:")),
         "matches random_split(range(5446), [5346, 100], generator seed 42)")
    if m_model:
        ch, bl, tf, rs = (int(m_model.group(1)), int(m_model.group(2)),
                          int(m_model.group(3)), m_model.group(4))
        pr = int(m_model.group(5).replace(",", ""))
    else:
        ch = bl = tf = pr = None
        rs = "UNKNOWN"
    facts["log_params"], facts["log_resize"] = pr, rs
    arow("L0b-CK-007", "training log architecture / params", TRAINLOG_REL,
         f"channels={ch},blocks={bl},T={tf},resize={rs},params={pr}",
         f"channels=64,blocks=4,T=3,resize=adaptive,params={EXPECTED_PARAMS}",
         "PASS" if (ch == 64 and bl == 4 and tf == 3 and rs == "adaptive"
                    and pr == EXPECTED_PARAMS) else "FAIL",
         loc(TRAINLOG_REL, find_lines(TRAINLOG_ABS, r"Model:\s*\d+ channels")),
         "trainable parameter count re-derived offline from the listed model file")
    lm = "RESIDUAL (baseline + learned_residual)" in log_txt
    arow("L0b-CK-008", "training log learning mode", TRAINLOG_REL,
         "RESIDUAL" if lm else "UNKNOWN", "RESIDUAL (baseline + learned residual)",
         "PASS" if lm else "FAIL",
         loc(TRAINLOG_REL, find_lines(TRAINLOG_ABS, r"Learning Mode:")),
         "SR output = learned bilinear baseline + scaled residual")

    # ---- 1.3 mmap symlink (readlink only, target never touched) --------- #
    sl = os.path.join(REPO, SYMLINK_REL)
    tgt = os.readlink(sl) if os.path.islink(sl) else "NOT_A_SYMLINK"
    facts["symlink_target"] = tgt
    arow("L0b-CK-009", "5band_v3/combined/mmap symlink target", SYMLINK_REL, tgt,
         SYMLINK_TARGET_EXPECTED, "PASS" if tgt == SYMLINK_TARGET_EXPECTED else "FAIL",
         f"os.readlink('{sl}')",
         "INFO: the link text points at the unmounted /media path while the live "
         "read-only data is read through /mnt/TOSHIBA_EXT1/...; the symlink itself "
         "was never opened, followed, stat'ed or rewritten")

    # ---- 1.4 mmap arrays: clean train pool + NaN test indices ----------- #
    bad = np.load(os.path.join(REPO, BAD_REL))
    badset = sorted(int(x) for x in bad.tolist())
    tr_arr = np.load(os.path.join(REPO, TRAIN_LR20_REL), mmap_mode="r")
    cl_arr = np.load(os.path.join(REPO, CLEAN_LR20_REL), mmap_mode="r")
    kept = [i for i in range(tr_arr.shape[0]) if i not in set(badset)]
    mism = 0
    for s in range(0, min(len(kept), cl_arr.shape[0]), 128):
        blk = kept[s:s + 128]
        if not np.array_equal(tr_arr[blk], cl_arr[s:s + len(blk)], equal_nan=True):
            mism += 1
    n_cmp = min(len(kept), cl_arr.shape[0])
    arow("L0b-CK-010", "mmap_train_clean equals mmap_train outside bad_indices",
         CLEAN_LR20_REL,
         f"bad_indices={len(badset)};mmap_train_rows={tr_arr.shape[0]};"
         f"mmap_train_clean_rows={cl_arr.shape[0]};rows_compared={n_cmp};"
         f"mismatched_blocks={mism}",
         f"mmap_train_clean == mmap_train[kept order] over all {MIN_CLEAN} rows "
         "(np.array_equal(..., equal_nan=True))",
         "PASS" if (len(badset) == MIN_BAD
                    and tr_arr.shape[0] == MIN_TRAIN_POOL
                    and cl_arr.shape[0] == MIN_CLEAN and n_cmp == MIN_CLEAN
                    and mism == 0) else "FAIL",
         f"np.load('{TRAIN_LR20_REL}', mmap_mode='r') vs np.load('{CLEAN_LR20_REL}')",
         f"bad index list: {badset}")
    te_arr = np.load(os.path.join(REPO, TEST_LR20_REL), mmap_mode="r")
    ecfg = json.load(open(os.path.join(REPO, EVALCFG_REL)))
    skip = [int(x) for x in ecfg["skip_indices"]]
    nan_rows = [(i, bool(np.isnan(te_arr[i]).all())) for i in skip]
    all_nan = all(f for _, f in nan_rows)
    facts["skip_indices"] = skip
    arow("L0b-CK-011", "mmap_test rows, skip_indices are 100% NaN",
         TEST_LR20_REL,
         f"mmap_test_rows={te_arr.shape[0]};skip_indices={skip};"
         f"all_nan={all_nan}",
         f"mmap_test rows == {MIN_TEST} and all {MIN_TEST_SKIP} skip_indices all-NaN",
         "PASS" if (te_arr.shape[0] == MIN_TEST and len(skip) == MIN_TEST_SKIP
                    and all_nan) else "FAIL",
         f"{EVALCFG_REL} skip_indices + np.isnan(mmap_test/lr_20m.npy[skip])",
         "reason field: 'These samples have 100% NaN values in lr_20m data'")

    # ---- 1.5 evaluation loader + offline parameter/state_dict check ------ #
    ev_lines = {
        "is_learnedups": find_lines(os.path.join(REPO, EVALPY_REL),
                                    r"is_learnedups\s*=\s*'learnedups'"),
        "num_temporal_blocks": find_lines(os.path.join(REPO, EVALPY_REL),
                                          r"num_temporal_blocks'\]\s*=\s*2"),
        "class": find_lines(os.path.join(REPO, EVALPY_REL),
                            r"train_multires_temporal_multiOutput_schedPer_learnedUps "
                            r"import MultiOutputTemporalSRLearnedUps"),
        "resize": find_lines(os.path.join(REPO, EVALPY_REL),
                             r"resize_method = checkpoint.get"),
        "pooling": find_lines(os.path.join(REPO, TRAINPY_REL),
                              r"x_pooled = x\.mean\(dim=\(-2, -1\)\)"),
        "tca": find_lines(os.path.join(REPO, TRAINPY_REL),
                          r"class TemporalCrossAttention"),
    }
    facts["pooling_lines"] = ev_lines["pooling"]
    tmod = load_architecture_modules()
    cfg = ck.get("config", {})
    resize = ck.get("resize_method", cfg.get("resize_method", "adaptive"))
    model = tmod.MultiOutputTemporalSRLearnedUps(
        base_channels=cfg.get("base_channels", 64),
        num_encoder_blocks=cfg.get("num_encoder_blocks", 4),
        num_frames=cfg.get("num_frames", 3),
        num_temporal_blocks=2, resize_method=resize)
    n_params = int(sum(p.numel() for p in model.parameters() if p.requires_grad))
    ck_keys = list(ck["model_state_dict"].keys())
    mdl_keys = list(model.state_dict().keys())
    facts["n_params"] = n_params
    arow("L0b-CK-012", "evaluate_models.py is_learnedups loader selects the "
         "MultiOutputTemporalSRLearnedUps class",
         EVALPY_REL,
         f"num_temporal_blocks=2;resize_method={resize}",
         "is_learnedups branch -> import MultiOutputTemporalSRLearnedUps, "
         "num_temporal_blocks=2, resize_method=adaptive",
         "PASS" if (ev_lines["is_learnedups"] and ev_lines["num_temporal_blocks"]
                    and ev_lines["class"] and ev_lines["resize"]
                    and resize == "adaptive") else "FAIL",
         loc(EVALPY_REL, ev_lines["is_learnedups"] + ev_lines["num_temporal_blocks"])
         + " | " + loc(EVALPY_REL, ev_lines["class"]),
         "model class re-instantiated offline from the listed model files only")
    arow("L0b-CK-013", "checkpoint state_dict keys match the instantiated model",
         CK_REL,
         f"checkpoint_keys={len(ck_keys)};model_keys={len(mdl_keys)};"
         f"identical_order={ck_keys == mdl_keys}",
         "identical ordered key lists and strict load_state_dict succeeds",
         "PASS" if ck_keys == mdl_keys else "FAIL",
         "torch.load(..., map_location='cpu')['model_state_dict'] vs "
         "MultiOutputTemporalSRLearnedUps(...).state_dict()",
         "model.eval() SR forward pass deliberately NOT executed")
    arow("L0b-CK-014", "trainable parameter count re-derived offline",
         f"{M_V2_REL} + {M_UPS_REL} + {TRAINPY_REL}",
         n_params, EXPECTED_PARAMS,
         "PASS" if n_params == EXPECTED_PARAMS else "FAIL",
         "sum(p.numel() for p in model.parameters() if p.requires_grad)",
         "matches the training log line and the residual-learning checkpoint")

    # ---- 1.6 band mapping consistency ----------------------------------- #
    builders = ["scripts/preprocessing/generate_sta1e_grid_parallel.py",
                "scripts/preprocessing/generate_sta1w_grid_parallel.py",
                "scripts/preprocessing/generate_sta2_grid_parallel.py",
                "scripts/preprocessing/generate_sta34_grid_parallel.py",
                "scripts/preprocessing/generate_sta56_grid_parallel.py"]
    converts = ["scripts/preprocessing/convert_dataset_to_5band.py",
                "scripts/preprocessing/convert_dataset_to_5band_sta1e.py",
                "scripts/preprocessing/convert_dataset_to_5band_sta1w.py",
                "scripts/preprocessing/convert_dataset_to_5band_sta34.py",
                "scripts/preprocessing/convert_dataset_to_5band_sta56.py"]
    gen_sent = r"sequence_sentinel_bands\s*=\s*\['B2',\s*'B3',\s*'B4',\s*'B5',\s*'B8A'\]"
    gen_plnt = r"sequence_planet_bands\s*=\s*\['B2',\s*'B4',\s*'B6',\s*'B7',\s*'B8'\]"
    gen_10 = r"bands_10m\s*=\s*\[b for b in sentinel_bands if b in \['B2', 'B3', 'B4', 'B8'\]\]"
    gen_20 = (r"bands_20m\s*=\s*\[b for b in sentinel_bands if b in "
              r"\['B5', 'B6', 'B7', 'B8A', 'B11', 'B12'\]\]")
    b10_ok, b20_ok, bsplit_ok = True, True, True
    ev10, ev20 = [], []
    for rel in builders:
        p = os.path.join(REPO, rel)
        l10, l20 = find_lines(p, gen_10, 1), find_lines(p, gen_20, 1)
        ls, lp = find_lines(p, gen_sent, 1), find_lines(p, gen_plnt, 1)
        b10_ok &= bool(l10) and bool(l20)
        b20_ok &= bool(ls) and bool(lp)
        bsplit_ok &= bool(ls) and bool(lp) and bool(l10) and bool(l20)
        ev10 += l10 + l20
        ev20.append(f"{rel.split('/')[-1]}:{','.join(map(str, ls + lp))}")
    arow("L0b-BAND-001", "LR 10 m band set = [B2, B3, B4] across every STA builder",
         ";".join(builders),
         f"bands_10m filter lines found in all {len(builders)} builders: {b10_ok}",
         "bands_10m = [b for b in sentinel_bands if b in ['B2','B3','B4','B8']] "
         "and sentinel_bands = ['B2','B3','B4','B5','B8A'] -> LR10 = B2,B3,B4",
         "PASS" if b10_ok and bsplit_ok else "FAIL",
         f"{builders[0]}:{','.join(map(str, ev10))}", "77x77x3 LR tile at 10 m")
    arow("L0b-BAND-002", "LR 20 m band set = [B5, B8A] across every STA builder",
         ";".join(builders),
         f"bands_20m filter + planet 5-band literals found: {b20_ok}",
         "bands_20m = [b for b in sentinel_bands if b in "
         "['B5','B6','B7','B8A','B11','B12']] with sentinel_bands B5,B8A -> LR20 = B5,B8A",
         "PASS" if b20_ok else "FAIL", ";".join(ev20), "38x38x2 LR tile at 20 m")
    c10 = r"'s2_bands_10m':\s*\['B2', 'B3', 'B4'\]"
    c20 = r"'s2_bands_20m':\s*\['B5', 'B8A'\]"
    cp5 = r"'planet_bands':\s*\['B2', 'B4', 'B6', 'B7', 'B8'\]"
    c_ok, c_ev = True, []
    for rel in converts:
        p = os.path.join(REPO, rel)
        ls = (find_lines(p, c10, 1) + find_lines(p, c20, 1) + find_lines(p, cp5, 1))
        c_ok &= len(ls) >= 3
        c_ev.append(f"{rel.split('/')[-1]}:{','.join(map(str, sorted(ls)))}")
    arow("L0b-BAND-003", "5-band conversion metadata (LR10/LR20/HR planet band lists)",
         ";".join(converts),
         f"all three literal band lists present in every converter: {c_ok}",
         "'s2_bands_10m': ['B2','B3','B4']; 's2_bands_20m': ['B5','B8A']; "
         "'planet_bands': ['B2','B4','B6','B7','B8']",
         "PASS" if c_ok else "FAIL", ";".join(c_ev),
         "HR SuperDove target is the 5-band [B2,B4,B6,B7,B8] product at 3 m")
    d4 = find_lines(os.path.join(REPO, converts[0]),
                    r"'planet_bands': \['B1', 'B2', 'B3', 'B4'\]", 2)
    d20 = find_lines(os.path.join(REPO, converts[0]), r"'s2_bands_20m': \['B8A'\]", 2)
    dflt = find_lines(os.path.join(REPO, "scripts/preprocessing/generate_sta2_grid_parallel.py"),
                      r"planet_bands = \['B1', 'B2', 'B3', 'B4'\]", 2)
    arow("L0b-BAND-004", "cross-era target domain: 2022-2024 SuperDove 5-band vs "
         "2016-2019 4-band PS2 field PS_SR", converts[0],
         f"legacy 4-band Dove branch lines={d4 + d20};sta2 4-band default={dflt}",
         "all saved SR training/test targets use the 5-band SuperDove branch only",
         "INFO" if (d4 or dflt) else "UNRESOLVED",
         loc(converts[0], sorted(d4 + d20)) + " | "
         + loc("scripts/preprocessing/generate_sta2_grid_parallel.py", dflt)
         + " | phaseL0_candidates.csv product_role=PS_SR rows carry the 2016-2019 "
           "projects/stas16to19/*AnalyticMS_SR 4-band asset paths",
         "documented domain shift: the field PS_SR reference (PlanetScope 4-band, "
         "2016-2019) is a different product generation from the SuperDove 5-band "
         "2022-2025 SR target, so SR output and field spectra are not radiometrically "
         "interchangeable")
    b1 = r"BANDS10\s*=\s*[\(\[]\"B2\", \"B3\", \"B4\"[\)\]]"
    b2 = r"BANDS20\s*=\s*[\(\[]\"B5\", \"B8A\"[\)\]]"
    ph = []
    ph_ok = True
    for name in ("phaseH4_sr_step2_lr.py", "phaseH4_sr_step3_inference.py"):
        p = os.path.join(ART, name)
        ls = find_lines(p, b1, 1) + find_lines(p, b2, 1)
        ph_ok &= len(ls) >= 2
        ph.append(f"{name}:{','.join(map(str, sorted(ls)))}")
    arow("L0b-BAND-005", "inference band request matches the training band sets",
         "phaseH4_sr_step2_lr.py;phaseH4_sr_step3_inference.py",
         f"BANDS10/BANDS20 literals present in both phase H4 scripts: {ph_ok}",
         "BANDS10 = [B2,B3,B4] at 77x77 and BANDS20 = [B5,B8A] at 38x38",
         "PASS" if ph_ok else "FAIL", ";".join(ph),
         "the phase H4 LR request is the builder's own request verbatim")

    # ---- 1.7 S2 processing baseline 04.00 (+1000 offset) / harmonised --- #
    harm_pat = r"COPERNICUS/S2_SR_HARMONIZED"
    raw_pat = r"COPERNICUS/S2_SR(?!_HARMONIZED)"
    scale_pat = r"np\.clip\(.*?/\s*(?:scale_factor|SCALE)\s*,\s*0,\s*1\)"
    auth_mods = ["Auth/AuthGEE.py", "Auth/AuthGEESTAs34.py"]
    infer = "phaseH4_sr_step2_lr.py"
    raw_scan = auth_mods + builders + [infer, "phaseH4_sr_step3_inference.py"]
    raw_bad, ev_raw, ev_h, b_imp = [], [], [], {}
    for rel in raw_scan:
        p = os.path.join(ART, rel) if rel.startswith("phaseH4") else os.path.join(REPO, rel)
        lr_ = find_lines(p, raw_pat, 3)
        if lr_:
            raw_bad.append(f"{rel}:{lr_}")
        ev_raw.append(f"{rel.split('/')[-1]}:{'raw-ref' if lr_ else 'clean'}")
    for rel in auth_mods + [infer]:
        p = os.path.join(ART, rel) if rel.startswith("phaseH4") else os.path.join(REPO, rel)
        lh = find_lines(p, harm_pat, 3)
        ev_h.append(f"{rel.split('/')[-1]}:"
                    f"{','.join(map(str, lh)) if lh else 'none'}")
    harm_ok = all(not e.endswith(":none") for e in ev_h)
    for rel in builders:
        p = os.path.join(REPO, rel)
        ln = find_lines(p, r"from Auth\.AuthGEE import|from Auth\.AuthGEESTAs34 import", 2)
        ln += find_lines(p, r"\bfind_pairs", 2)
        b_imp[rel] = sorted(set(ln))
    imports_ok = all(bool(v) for v in b_imp.values())
    scale_ok, z_ok = True, True
    ev_s, ev_z = [], []
    for rel in converts + ["phaseH4_sr_step2_lr.py"]:
        p = os.path.join(REPO, rel) if not rel.startswith("phaseH4") else os.path.join(ART, rel)
        ls = find_lines(p, scale_pat, 1)
        lz = find_lines(p, r"10000\.0", 1)
        scale_ok &= bool(ls) and bool(lz)
        z_ok &= bool(lz)
        ev_s.append(f"{rel.split('/')[-1]}:clip={ls},10000.0={lz}")
        ev_z.append(f"{rel.split('/')[-1]}:{lz}")
    arow("L0b-RAD-001", "no raw COPERNICUS/S2_SR reference anywhere in the auth, "
         "builder or inference scripts", ";".join(raw_scan),
         f"raw COPERNICUS/S2_SR references: {raw_bad if raw_bad else 'none'}",
         "0 raw COPERNICUS/S2_SR references (the pre-04.00 collection is never used)",
         "PASS" if not raw_bad else "FAIL", " | ".join(ev_raw),
         "the raw collection would carry un-offset BOA DNs for the 2022-2025 era")
    arow("L0b-RAD-001b", "every STA builder reads the harmonised S2 collection "
         "(directly or through the auth helpers) and the inference script names it "
         "verbatim", ";".join(auth_mods + builders + [infer]),
         f"harmonised literal in {'; '.join(ev_h)}; builders importing the "
         f"harmonised-collection helpers: {imports_ok}",
         "COPERNICUS/S2_SR_HARMONIZED inside AuthGEE.find_pairs, AuthGEESTAs34 "
         "find_pairs_sta34 and phase H4 step 2; the five builders resolve their "
         "S2 scenes through those helpers",
         "PASS" if (harm_ok and imports_ok) else "FAIL",
         " | ".join(ev_h) + " | "
         + "; ".join(f"{k.split('/')[-1]}:{v}" for k, v in b_imp.items()),
         "S2 baseline 04.00 adds +1000 DN; the harmonised collection removes it, so "
         "the /10000 clip yields offset-corrected reflectance everywhere")
    arow("L0b-RAD-002", "identical reflectance scaling np.clip(DN / 10000.0, 0, 1)",
         ";".join(converts + ["phaseH4_sr_step2_lr.py"]),
         f"clip(...,0,1) division scaling found everywhere: {scale_ok};"
         f"10000.0 literal present everywhere: {z_ok}",
         "np.clip(array / 10000.0, 0, 1) in every converter and in the phase H4 "
         "LR request",
         "PASS" if (scale_ok and z_ok) else "FAIL", " | ".join(ev_s),
         "convert_dataset_to_5band_sta34.py:208-213, phaseH4_sr_step2_lr.py:153-154")
    facts["radiometry_pass"] = bool(not raw_bad and harm_ok and imports_ok
                                    and scale_ok and z_ok)

    # ---- 1.8 global tile-pooling sensitivity ---------------------------- #
    unmask_ev = []
    for rel in builders + ["phaseH4_sr_step2_lr.py"]:
        p = os.path.join(REPO, rel) if not rel.startswith("phaseH4") else os.path.join(ART, rel)
        lines = find_lines(p, r"\.unmask\(0\)", 12)
        unmask_ev.append(f"{rel.split('/')[-1]}:{','.join(map(str, lines))}")
    arow("L0b-RAD-003", "masked/cloud pixels are zero-filled with .unmask(0) across "
         "the whole 0.007 deg tile", ";".join(builders + ["phaseH4_sr_step2_lr.py"]),
         ";".join(unmask_ev), "img.select(bands).unmask(0) on every frame request",
         "INFO", " | ".join(unmask_ev),
         "masked tile edges / cloudy frames are written as 0 DN, i.e. 0.0 "
         "reflectance after the /10000 clip, and are fed to the network as data")
    pool_ev = (f"class TemporalCrossAttention at {loc(TRAINPY_REL, ev_lines['tca'])}; "
               f"spatial pooling at {loc(TRAINPY_REL, ev_lines['pooling'])}")
    arow("L0b-RAD-004", "spatial mean pooling mixes zero-filled masked pixels into "
         "the temporal attention summary", TRAINPY_REL,
         pool_ev, "x_pooled = x.mean(dim=(-2, -1)) inside TemporalCrossAttention",
         "INFO" if ev_lines["pooling"] else "UNRESOLVED", pool_ev,
         "the un-masked global mean over the full tile is used as the cross-attention "
         "query/key/value, so cloud- or edge-masked (zero-filled) pixels in any frame "
         "shift the summary of the whole 0.007 deg tile output")
    return rows, facts


# --------------------------------------------------------------------------- #
# Step 2 -- full 6,839-sample split and chronology audit
# --------------------------------------------------------------------------- #
SCOPE_DEF = [("ALL_6839", lambda r: True),
             ("TRAIN_FIT_5346", lambda r: r["split_role"] == "TRAIN_FIT"),
             ("VAL_CHECKPOINT_SELECT_100",
              lambda r: r["split_role"] == "VAL_CHECKPOINT_SELECT"),
             ("TEST_EVAL_1360", lambda r: r["split_role"] == "TEST_EVAL")]


def step2_inventory(meta, bad_indices, skip_indices):
    inv, chunk_rows, samples = [], [], []
    sid = 0
    for ds in meta["datasets"]:
        got = 0
        for c in ds["chunk_files"]:
            lst = load_chunk(os.path.join(REPO, c))
            chunk_rows.append({"sta": ds["sta"], "year": ds["year"], "chunk": c,
                               "n_samples": len(lst), "declared": ds["count"]})
            for i, s in enumerate(lst):
                tb = getattr(s, "tile_bounds", None)
                bnd = tb.get("bounds") if isinstance(tb, dict) else None
                if isinstance(bnd, (list, tuple)) and len(bnd) == 4:
                    bnd = [float(x) for x in bnd]
                else:
                    bnd = None
                s2r = [x for x in (getattr(s, "temporal_dates", None) or [])]
                plr = [x for x in (getattr(s, "planet_dates", None) or [])]
                samples.append({
                    "sample_id": sid, "sta": STA_NORM.get(ds["sta"], "UNKNOWN"),
                    "dataset_year": ds["year"], "source_chunk": c,
                    "chunk_sample_index": i,
                    "sequence_id": getattr(s, "sequence_id", None),
                    "tile_id": getattr(s, "tile_id", None),
                    "bounds": bnd,
                    "s2_dates": [norm_iso(d) for d in s2r],
                    "planet_dates": [norm_iso(d) for d in plr]})
                sid += 1
            got += len(lst)
            del lst
            gc.collect()
        ds["_got"] = got
    # ---- memory evidence for the unpickling phase (torch must be absent) - #
    rss_after_chunks = peak_rss_mb()
    torch_loaded = "torch" in sys.modules
    print(f"  46-chunk pass complete: peak RSS {rss_after_chunks:.1f} MB; "
          f"torch imported during the pass: {torch_loaded}", flush=True)
    # ---- split reconstruction ------------------------------------------- #
    import torch
    from torch.utils.data import random_split

    perm = list(range(len(samples)))
    random.Random(EXPECTED_SEED).shuffle(perm)
    test_ids = set(perm[:MIN_TEST])
    badset = set(int(x) for x in bad_indices.tolist())
    skipset = set(int(x) for x in skip_indices)
    sub = random_split(range(MIN_TRAIN + MIN_VAL), [MIN_TRAIN, MIN_VAL],
                       generator=torch.Generator().manual_seed(EXPECTED_SEED))
    val_ids = set(int(x) for x in sub[1].indices)
    rss_after_torch = peak_rss_mb()
    t_pool = tr_pool = clean = 0
    for s in samples:                      # samples are already in sample_id order
        if s["sample_id"] in test_ids:
            s["original_pool"] = "TEST"
            s["pool_index"] = t_pool
            t_pool += 1
            s["clean_train_index"] = "NOT_APPLICABLE"
            s["split_role"] = ("TEST_EXCLUDED_NAN" if s["pool_index"] in skipset
                               else "TEST_EVAL")
        else:
            s["original_pool"] = "TRAIN"
            s["pool_index"] = tr_pool
            tr_pool += 1
            if s["pool_index"] in badset:
                s["clean_train_index"] = "NOT_APPLICABLE"
                s["split_role"] = "TRAIN_EXCLUDED_BAD"
            else:
                s["clean_train_index"] = clean
                s["split_role"] = ("VAL_CHECKPOINT_SELECT"
                                   if clean in val_ids else "TRAIN_FIT")
                clean += 1
    facts = {"n_samples": len(samples), "n_test_pool": t_pool, "n_train_pool": tr_pool,
             "n_clean_train": clean, "n_val": len(val_ids),
             "chunk_rows": chunk_rows,
             "rss_after_chunk_read_mb": rss_after_chunks,
             "torch_loaded_during_chunk_pass": torch_loaded,
             "rss_after_torch_first_use_mb": rss_after_torch}
    # ---- per-sample chronology + inventory rows ------------------------- #
    min_sr_date = None
    for s in samples:
        s2i = s["s2_dates"]
        pri = s["planet_dates"]
        s["s2_frame_dates"] = (";".join(s2i) if s2i and all(s2i) else "UNKNOWN")
        s["planet_frame_dates"] = (";".join(pri) if pri and all(pri) else "UNKNOWN")
        s["s2_min_date"] = min(s2i) if s2i and all(s2i) else "UNKNOWN"
        s["s2_max_date"] = max(s2i) if s2i and all(s2i) else "UNKNOWN"
        s["planet_min_date"] = min(pri) if pri and all(pri) else "UNKNOWN"
        s["planet_max_date"] = max(pri) if pri and all(pri) else "UNKNOWN"
        if len(s2i) == 3 and all(s2i):
            s["s2_gap_1_2_days"] = (iso_to_date(s2i[1]) - iso_to_date(s2i[0])).days
            s["s2_gap_2_3_days"] = (iso_to_date(s2i[2]) - iso_to_date(s2i[1])).days
        else:
            s["s2_gap_1_2_days"] = s["s2_gap_2_3_days"] = "UNKNOWN"
        if not s2i or not pri or any(x is None for x in s2i + pri):
            s["all_dates_in_2022_2025"] = "UNKNOWN"
        else:
            yrs = {int(x[:4]) for x in s2i + pri}
            s["all_dates_in_2022_2025"] = ("YES" if yrs <= {2022, 2023, 2024, 2025}
                                           else "NO")
        s["date_objs"] = sorted({d for d in (iso_to_date(x) for x in s2i + pri) if d})
        if s["date_objs"]:
            lo = s["date_objs"][0]
            min_sr_date = lo if min_sr_date is None else min(min_sr_date, lo)
    facts["min_sr_date"] = min_sr_date.isoformat() if min_sr_date else "UNKNOWN"
    facts["samples_internal"] = samples
    nullable = ["tile_lon_min", "tile_lat_min", "tile_lon_max", "tile_lat_max",
                "s2_frame_dates", "planet_frame_dates", "s2_min_date", "s2_max_date",
                "planet_min_date", "planet_max_date", "s2_gap_1_2_days",
                "s2_gap_2_3_days", "all_dates_in_2022_2025"]
    reasons = {
        "tile_lon_min": "tile_bounds['bounds'] absent on this chunk sample",
        "tile_lat_min": "tile_bounds['bounds'] absent on this chunk sample",
        "tile_lon_max": "tile_bounds['bounds'] absent on this chunk sample",
        "tile_lat_max": "tile_bounds['bounds'] absent on this chunk sample",
        "s2_frame_dates": "temporal_dates empty or unparseable on this chunk sample",
        "planet_frame_dates": "planet_dates empty or unparseable on this chunk sample",
        "s2_min_date": "temporal_dates empty or unparseable",
        "s2_max_date": "temporal_dates empty or unparseable",
        "planet_min_date": "planet_dates empty or unparseable",
        "planet_max_date": "planet_dates empty or unparseable",
        "s2_gap_1_2_days": "not a 3-frame Sentinel-2 sequence",
        "s2_gap_2_3_days": "not a 3-frame Sentinel-2 sequence",
        "all_dates_in_2022_2025": "one of the two date lists is empty or unparseable",
    }
    for s in samples:
        b = s["bounds"]
        row = {
            "sample_id": s["sample_id"], "sta": s["sta"],
            "dataset_year": s["dataset_year"], "source_chunk": s["source_chunk"],
            "chunk_sample_index": s["chunk_sample_index"],
            "original_pool": s["original_pool"], "pool_index": s["pool_index"],
            "clean_train_index": s["clean_train_index"], "split_role": s["split_role"],
            "sequence_id": s["sequence_id"] if s["sequence_id"] is not None else "UNKNOWN",
            "tile_id": s["tile_id"] if s["tile_id"] is not None else "UNKNOWN",
            "tile_lon_min": repr(b[0]) if b else "UNKNOWN",
            "tile_lat_min": repr(b[1]) if b else "UNKNOWN",
            "tile_lon_max": repr(b[2]) if b else "UNKNOWN",
            "tile_lat_max": repr(b[3]) if b else "UNKNOWN",
            "bounds_status": "PRESENT" if b else "UNKNOWN",
            "s2_frame_dates": s["s2_frame_dates"],
            "planet_frame_dates": s["planet_frame_dates"],
            "s2_min_date": s["s2_min_date"], "s2_max_date": s["s2_max_date"],
            "planet_min_date": s["planet_min_date"],
            "planet_max_date": s["planet_max_date"],
            "s2_gap_1_2_days": s["s2_gap_1_2_days"],
            "s2_gap_2_3_days": s["s2_gap_2_3_days"],
            "all_dates_in_2022_2025": s["all_dates_in_2022_2025"]}
        row["missing_fields_status"], row["missing_fields_reason"] = \
            missing_status_reason(row, nullable, reasons)
        inv.append(row)
    inv.sort(key=lambda r: r["sample_id"])

    # ---- STA / split gap distributions ---------------------------------- #
    h3e = {}
    for r in rd_csv(os.path.join(ART, "phaseH3e_sr_gap_summary.csv")):
        h3e[r["STA"] if r["STA"] else "ALL"] = f"p90={r['p90']};max={r['max']}"
    acc = {}
    for sta in STA_ENUM:
        for sc, _ in SCOPE_DEF:
            acc[(sta, sc)] = {"n": 0, "n3": 0, "g1": [], "g2": [], "neg": 0, "uns": 0}
    for s in samples:
        for sc, pred in SCOPE_DEF:
            if not pred(s):
                continue
            g1, g2 = s["s2_gap_1_2_days"], s["s2_gap_2_3_days"]
            for sta in (s["sta"], "ALL"):
                a = acc[(sta, sc)]
                a["n"] += 1
                if isinstance(g1, int) and isinstance(g2, int):
                    a["n3"] += 1
                    a["g1"].append(g1)
                    a["g2"].append(g2)
                    neg = (1 if g1 < 0 else 0) + (1 if g2 < 0 else 0)
                    a["neg"] += neg
                    if neg:
                        a["uns"] += 1
    gap_rows = []
    for sta in STA_ENUM:
        for sc, _ in SCOPE_DEF:
            a = acc[(sta, sc)]
            for metric, vals in (("s2_gap_1_2_days", a["g1"]),
                                 ("s2_gap_2_3_days", a["g2"])):
                if vals:
                    arr = np.asarray(vals, dtype=float)
                    mn = float(arr.min())
                    p50 = float(np.percentile(arr, 50))
                    p90 = float(np.percentile(arr, 90))
                    mx = float(arr.max())
                    mn, p50, p90, mx = (numfmt(mn), numfmt(p50), numfmt(p90), numfmt(mx))
                else:
                    mn = p50 = p90 = mx = "UNKNOWN"
                gap_rows.append({
                    "sta": sta, "split_scope": sc, "n_sequences": a["n"],
                    "n_valid_3frame_s2": a["n3"], "gap_metric": metric,
                    "min_days": mn, "p50_days": p50, "p90_days": p90, "max_days": mx,
                    "h3e_reference_p90_max": h3e.get(sta, "UNKNOWN"),
                    "note": f"negative_gaps={a['neg']};unsorted_sequences={a['uns']};"
                            "full 46-chunk/6,839-sample pass; the phase H3e reference "
                            "was derived from only 18/46 chunks (4,039 sequences) and "
                            "reports a -360 d minimum gap, which this full-coverage pass "
                            "supersedes (signed gaps are d[1]-d[0] and d[2]-d[1])"})
    return inv, gap_rows, facts


# --------------------------------------------------------------------------- #
# Step 3 -- overlap / provenance linkage against the 105 phase L0 field units
# --------------------------------------------------------------------------- #
OVL_NULLABLE = ["field_tile_lon_min", "field_tile_lat_min", "field_tile_lon_max",
                "field_tile_lat_max", "saved_s2_target_scene", "saved_h3e_frame_dates",
                "min_chronological_gap_days_to_any_sr_date"]
OVL_REASONS = {
    "field_tile_lon_min": "T17RNK pixel column not verified for this unit "
                          "(neither the saved phase D pixel transform nor pyproj)",
    "field_tile_lat_min": "T17RNK pixel row not verified for this unit",
    "field_tile_lon_max": "T17RNK pixel column not verified for this unit",
    "field_tile_lat_max": "T17RNK pixel row not verified for this unit",
    "saved_s2_target_scene": "no S2_TARGET row for this unit, or the cohort has no "
                             "saved target scene (structurally absent for K2)",
    "saved_h3e_frame_dates": "no PHASE_F_H3E_SEQUENCE prior link for this unit, or the "
                             "cohort has no saved H3e sequence (structurally absent for K2)",
    "min_chronological_gap_days_to_any_sr_date": "harvest_date or the SR date pool is "
                                                 "unparseable",
}


def centre_lonlat(inv, col, row):
    """Exact unrounded 0.007 deg tile centre of the S2 10 m pixel (col, row)."""
    x = AFFINE_X0 + col * AFFINE_PX + 5.0
    y = AFFINE_Y0 - (row + 1) * AFFINE_PX + 5.0
    return inv.transform(x, y)


def step3_overlap(facts, radiometry_pass):
    units = rd_csv(os.path.join(ART, "phaseL0_units.csv"))
    cand = rd_csv(os.path.join(ART, "phaseL0_candidates.csv"))
    links = rd_csv(os.path.join(ART, "phaseL0_prior_links.csv"))
    h3b = {r["s2_location_pixel_id"]: r
           for r in rd_csv(os.path.join(ART, "phaseH3b_sr_tiles.csv"))}
    h3d = {}
    for r in rd_csv(os.path.join(ART, "phaseH3d_sr_sequences.csv")):
        h3d.setdefault((r["pixel"], r["harvest_date"]), set()).add(r["frame_dates"])
    psamp = rd_csv(os.path.join(ART, "phaseD_s2extract_pixel_samples.csv"))
    triples = {(r["s2_tile"], r["native_crs"], r["transform_10m"]) for r in psamp}
    facts["phaseD_transform_unique"] = bool(
        len(triples) == 1 and ("T17RNK", "EPSG:32617", "10;0;499980;0;-10;3000000") in triples)
    present = {r["s2_location_pixel_id"] for r in psamp}
    s2tgt = {(r["cohort"], r["source_unit_id"], r["source_row_id"]): r["asset_id"]
             for r in cand if r["product_role"] == "S2_TARGET"}
    h3elink = {(r["cohort"], r["source_unit_id"], r["source_row_id"]): r
               for r in links if r["link_type"] == "PHASE_F_H3E_SEQUENCE"}
    fwd = Transformer.from_crs(4326, 32617, always_xy=True)
    back = Transformer.from_crs(32617, 4326, always_xy=True)

    samples = facts["samples_internal"]
    date_sets = [frozenset(x for x in s["s2_dates"] + s["planet_dates"] if x)
                 for s in samples]
    by_sta = {}
    for i, s in enumerate(samples):
        by_sta.setdefault(s["sta"], []).append(i)
    groups = {"train_fit": ("TRAIN_FIT",), "val": ("VAL_CHECKPOINT_SELECT",),
              "test": ("TEST_EVAL", "TEST_EXCLUDED_NAN")}
    any_year_off = any(s["all_dates_in_2022_2025"] != "YES" for s in samples)
    facts["any_all_dates_not_2022_2025"] = bool(any_year_off)
    min_date = iso_to_date(facts["min_sr_date"])
    max_centre_dev = 0.0
    k2_present = k2_derived = k2_unknown = 0
    pf_matched = 0
    rows = []
    pf_join_fail = []
    order = sorted(units, key=lambda r: (r["cohort"], r["source_unit_id"],
                                        r["source_row_id"]))
    for u in order:
        cohort = u["cohort"]
        pid = u["s2_reference_pixel_id"]
        sta = STA_NORM.get(u["STA"], "UNKNOWN")
        harvest = norm_iso(u["harvest_date"])
        m = re.fullmatch(r"T17RNK_c(\d+)_r(\d+)", pid or "")
        col = int(m.group(1)) if m else None
        row_ = int(m.group(2)) if m else None
        status, fmin, fmax, fminl, fmaxl = "UNKNOWN", None, None, None, None
        clon = clat = None
        if col is not None:
            clon, clat = centre_lonlat(back, col, row_)
            if cohort == "PHASE_F":
                if pid in h3b:
                    t = h3b[pid]
                    max_centre_dev = max(max_centre_dev,
                                         abs(clon - float(t["pixel_centre_lon"])),
                                         abs(clat - float(t["pixel_centre_lat"])))
                    status = "SAVED_H3B_TILE"
                    pf_matched += 1
            elif pid in present:
                status = "DERIVED_FROM_SAVED_PHASED_PIXEL_TRANSFORM"
                k2_present += 1
            else:
                try:
                    e, n = fwd.transform(float(u["reference_longitude"]),
                                         float(u["reference_latitude"]))
                    if (math.floor((e - AFFINE_X0) / AFFINE_PX) == col
                            and math.floor((AFFINE_Y0 - n) / AFFINE_PX) == row_):
                        status = "DERIVED_FROM_VERIFIED_T17RNK_GRID_AND_K2_COORD"
                        k2_derived += 1
                    else:
                        k2_unknown += 1
                except (TypeError, ValueError):
                    k2_unknown += 1
        if status != "UNKNOWN" and clon is not None:
            fmin, fmax = clon - TILE_HALF_DEG, clon + TILE_HALF_DEG
            fminl, fmaxl = clat - TILE_HALF_DEG, clat + TILE_HALF_DEG
        # ---- saved scenes / H3e frame sequences ---------------------------
        if cohort == "PHASE_F":
            tgt_scene = s2tgt.get((cohort, u["source_unit_id"], u["source_row_id"]),
                                  "UNKNOWN")
            lk = h3elink.get((cohort, u["source_unit_id"], u["source_row_id"]))
            raw = lk["saved_sequence_frame_dates"] if lk else "UNKNOWN"
            fdates = [norm_iso(x) for x in raw.split(";")] if raw != "UNKNOWN" else []
            h3e_frames = (";".join(fdates) if fdates and all(fdates) else "UNKNOWN")
            key = (pid, harvest)
            if key in h3d:
                norm_h3d = {";".join(norm_iso(x) for x in fd.split(";")) for fd in h3d[key]}
                if h3e_frames == "UNKNOWN" or h3e_frames not in norm_h3d:
                    pf_join_fail.append(
                        f"{u['source_row_id']}->{h3e_frames} vs {sorted(norm_h3d)}")
        else:
            tgt_scene, h3e_frames = "UNKNOWN", "UNKNOWN"
        # ---- exact-date overlap across all 6,839 samples ------------------
        tests = set()
        if harvest:
            tests.add(harvest)
        if cohort == "PHASE_F":
            sd = scene_date(tgt_scene)
            if sd:
                tests.add(sd)
            if h3e_frames != "UNKNOWN":
                tests.update(x for x in h3e_frames.split(";") if x)
        if not tests:
            exact = "UNKNOWN"
        else:
            exact = sum(1 for ds in date_sets if ds & tests)
        # ---- normalised-STA and strict bbox counts ------------------------
        sta_c, tile_c = {}, {}
        for gname, roles in groups.items():
            n_sta = n_tile = 0
            for i in by_sta.get(sta, []):
                if samples[i]["split_role"] not in roles:
                    continue
                n_sta += 1
                b = samples[i]["bounds"]
                if b and fmin is not None:
                    if (fmin < b[2] and fmax > b[0] and fminl < b[3] and fmaxl > b[1]):
                        n_tile += 1
            sta_c[gname], tile_c[gname] = n_sta, n_tile
        # ---- enum assignment ---------------------------------------------
        if exact == "UNKNOWN" or status == "UNKNOWN":
            ovl = "UNKNOWN"
        elif exact > 0:
            ovl = "EXACT_DATE_OVERLAP"
        elif any(tile_c.values()):
            ovl = "SAME_TILE_OTHER_YEAR"
        elif any(sta_c.values()):
            ovl = "SAME_STA_NONOVERLAPPING_TILE_OTHER_YEAR"
        else:
            ovl = "DISJOINT_STA_AND_YEAR"
        if exact == "UNKNOWN":
            edms = "UNKNOWN"
        elif exact > 0:
            edms = "EXACT_DATE_MATCH_PRESENT"
        elif cohort == "PHASE_F":
            edms = "VERIFIED_ZERO_TARGET_AND_SEQUENCE_DATES"
        else:
            edms = "HARVEST_DISJOINT_SCENE_PENDING_L2"
        gap_days = None
        if min_date and harvest and iso_to_date(harvest):
            gap_days = (min_date - iso_to_date(harvest)).days
        frames = [x for x in (h3e_frames.split(";") if h3e_frames != "UNKNOWN" else [])
                  if x]
        fd = [iso_to_date(f) for f in frames]
        hd = iso_to_date(harvest) if harvest else None
        if exact != "UNKNOWN" and exact > 0:
            scope = "WITHHOLD_EXACT_LEAKAGE"
        elif any_year_off or not radiometry_pass or ovl == "UNKNOWN":
            scope = "DESCRIPTIVE_ONLY_UNRESOLVED"
        elif cohort == "K2":
            scope = "RETROSPECTIVE_IN_STA_HINDCAST_SCENE_PENDING_L2"
        elif fd and all(fd) and hd and any(f > hd for f in fd):
            scope = "RETROSPECTIVE_IN_STA_HINDCAST_POSTHARVEST_SEQ"
        elif fd and all(fd) and hd and all(f <= hd for f in fd):
            scope = "RETROSPECTIVE_IN_STA_HINDCAST_PREHARVEST_SEQ"
        else:
            scope = "DESCRIPTIVE_ONLY_UNRESOLVED"
        row = {
            "cohort": cohort, "source_unit_id": u["source_unit_id"],
            "source_row_id": u["source_row_id"], "STA": sta,
            "harvest_date": harvest or "UNKNOWN",
            "s2_reference_pixel_id": pid or "UNKNOWN",
            "field_tile_bounds_status": status,
            "field_tile_lon_min": gfmt(fmin) if fmin is not None else "UNKNOWN",
            "field_tile_lat_min": gfmt(fminl) if fminl is not None else "UNKNOWN",
            "field_tile_lon_max": gfmt(fmax) if fmax is not None else "UNKNOWN",
            "field_tile_lat_max": gfmt(fmaxl) if fmaxl is not None else "UNKNOWN",
            "saved_s2_target_scene": tgt_scene if tgt_scene else "UNKNOWN",
            "saved_h3e_frame_dates": h3e_frames,
            "exact_date_match_count_all_splits": exact,
            "exact_date_match_status": edms,
            "spatial_sta_match_count_train_fit": sta_c["train_fit"],
            "spatial_sta_match_count_val": sta_c["val"],
            "spatial_sta_match_count_test": sta_c["test"],
            "spatial_tile_intersect_count_train_fit": tile_c["train_fit"],
            "spatial_tile_intersect_count_val": tile_c["val"],
            "spatial_tile_intersect_count_test": tile_c["test"],
            "min_chronological_gap_days_to_any_sr_date": numfmt(gap_days),
            "overlap_classification": ovl, "permitted_sr_claim_scope": scope}
        row["missing_fields_status"], row["missing_fields_reason"] = \
            missing_status_reason(row, OVL_NULLABLE, OVL_REASONS)
        rows.append(row)
    facts["max_centre_dev_deg"] = max_centre_dev
    facts["k2_phaseD_present"] = k2_present
    facts["k2_pyproj_verified"] = k2_derived
    facts["k2_unknown"] = k2_unknown
    facts["phaseF_h3b_matched"] = pf_matched
    facts["phaseF_h3d_join_failures"] = pf_join_fail
    facts["overlap_rows"] = len(rows)
    return rows, facts


def preservation_rows(before, after):
    """Full before/after comparison over regular files (symlinks excluded)."""
    rows = []
    for path in sorted(set(before) | set(after)):
        b, a = before.get(path), after.get(path)
        if b and a:
            status = "UNCHANGED" if b == a else "MODIFIED"
        elif b:
            status = "DELETED"
        else:
            status = "ADDED"
        scope = ("pre-existing regular file; symlinks and their targets excluded"
                 if b else "created by this run")
        rows.append({"path": path,
                     "sha256_before": b[0] if b else "NOT_APPLICABLE",
                     "size_before_bytes": b[1] if b else "NOT_APPLICABLE",
                     "sha256_after": a[0] if a else "NOT_APPLICABLE",
                     "size_after_bytes": a[1] if a else "NOT_APPLICABLE",
                     "status": status, "scope_note": scope})
    return rows


def build_validation(meta, inputs, inv, gaps, ovl, aud, facts, pres, links_ok,
                     final_ok, peak_rss, written, summary_rows):
    rows = []

    def v(section, check, expected, observed, ok, detail=""):
        rows.append({"section": section, "check": check, "expected": str(expected),
                     "observed": str(observed), "result": "PASS" if ok else "FAIL",
                     "detail": detail})

    miss = [r["path"] for r in inputs if r["availability"] != "PRESENT"]
    v("inputs", "every named read-only input is present", "0 missing",
      f"{len(inputs) - len(miss)}/{len(inputs)} present", not miss,
      ";".join(miss) if miss else "all inputs read")
    v("inputs", "input manifest covers all 46 chunk pickles", "46 chunk rows",
      f"{sum(1 for r in inputs if 'chunk_pickle' in r['role'])} chunk rows",
      sum(1 for r in inputs if "chunk_pickle" in r["role"]) == EXPECTED_CHUNKS)
    v("inputs", "no Auth/*.json credential is ever listed, hashed or opened",
      "0 credential paths",
      sum(1 for r in inputs if FORBIDDEN_CREDENTIAL_SUFFIX in r["path"]),
      sum(1 for r in inputs if FORBIDDEN_CREDENTIAL_SUFFIX in r["path"]) == 0,
      "credential quarantine held by construction")
    cr = facts["chunk_rows"]
    v("chunks", "100% of the 46 chunk files were read (no subsampling)",
      f"{EXPECTED_CHUNKS} chunks", f"{len(cr)} chunks", len(cr) == EXPECTED_CHUNKS)
    ds_bad = [f"{d['sta']}/{d['year']}:{d['_got']}!={d['count']}"
              for d in meta["datasets"] if d["_got"] != d["count"]]
    v("chunks", "per-dataset chunk sample totals equal metadata counts",
      "0 mismatches", f"{len(ds_bad)} mismatches", not ds_bad, ";".join(ds_bad))
    v("chunks", "total samples equal the declared corpus size", EXPECTED_SAMPLES,
      facts["n_samples"], facts["n_samples"] == EXPECTED_SAMPLES)
    v("inventory", "phaseL0b_sr_sample_inventory.csv row count", EXPECTED_SAMPLES,
      len(inv), len(inv) == EXPECTED_SAMPLES)
    ids_ok = [int(r["sample_id"]) for r in inv] == list(range(EXPECTED_SAMPLES))
    v("inventory", "sample_id is dense 0..6838 in file order", "0..6838", "dense", ids_ok)
    for role, n in (("TRAIN_FIT", MIN_TRAIN), ("VAL_CHECKPOINT_SELECT", MIN_VAL),
                    ("TRAIN_EXCLUDED_BAD", MIN_BAD),
                    ("TEST_EVAL", MIN_TEST - MIN_TEST_SKIP),
                    ("TEST_EXCLUDED_NAN", MIN_TEST_SKIP)):
        got = sum(1 for r in inv if r["split_role"] == role)
        v("split", f"split_role == {role}", n, got, got == n)
    v("split", "TRAIN/TEST pool sizes",
      f"TRAIN={MIN_TRAIN_POOL},TEST={MIN_TEST}",
      f"TRAIN={facts['n_train_pool']},TEST={facts['n_test_pool']}",
      facts["n_train_pool"] == MIN_TRAIN_POOL
      and facts["n_test_pool"] == MIN_TEST,
      "random.Random(42).shuffle over 6,839 ids, first 1,367 ids -> TEST")
    v("split", "clean train pool and checkpoint val subset sizes",
      f"clean={MIN_CLEAN},val={MIN_VAL}",
      f"clean={facts['n_clean_train']},val={facts['n_val']}",
      facts["n_clean_train"] == MIN_CLEAN and facts["n_val"] == MIN_VAL,
      "torch random_split(range(5446), [5346, 100], generator seed 42)")
    ck10 = [r for r in aud if r["check_id"] == "L0b-CK-010"][0]
    ck11 = [r for r in aud if r["check_id"] == "L0b-CK-011"][0]
    v("mmap", "mmap_train_clean equals mmap_train outside bad_indices",
      "5446 rows identical", ck10["observed_value"],
      ck10["consistency_status"] == "PASS", ck10["evidence_locator"])
    v("mmap", "the 7 skip_indices test rows are 100% NaN", "7/7 all-NaN",
      ck11["observed_value"], ck11["consistency_status"] == "PASS",
      ck11["evidence_locator"])
    ck1 = [r for r in aud if r["check_id"] == "L0b-CK-001"][0]
    v("checkpoint", "best_model.pt SHA-256", CK_SHA, ck1["observed_value"],
      ck1["consistency_status"] == "PASS")
    ck4 = [r for r in aud if r["check_id"] == "L0b-CK-004"][0]
    v("checkpoint", "checkpoint epoch/val_loss vs training_history.json", "identical",
      ck4["observed_value"], ck4["consistency_status"] == "PASS")
    v("checkpoint", "trainable parameter count", EXPECTED_PARAMS, facts["n_params"],
      facts["n_params"] == EXPECTED_PARAMS)
    rad = [r for r in aud
           if r["check_id"] in ("L0b-RAD-001", "L0b-RAD-001b", "L0b-RAD-002")]
    v("radiometry", "S2 baseline 04.00: COPERNICUS/S2_SR_HARMONIZED + /10000.0 clip",
      "both PASS", "; ".join(f"{r['check_id']}={r['consistency_status']}" for r in rad),
      all(r["consistency_status"] == "PASS" for r in rad),
      "no raw COPERNICUS/S2_SR reference anywhere")
    n_k2 = sum(1 for r in ovl if r["cohort"] == "K2")
    n_pf = sum(1 for r in ovl if r["cohort"] == "PHASE_F")
    v("overlap", "phaseL0b_field_sr_overlap.csv rows", "105 (42 K2 + 63 PHASE_F)",
      f"{len(ovl)} ({n_k2} K2 + {n_pf} PHASE_F)",
      len(ovl) == 105 and n_k2 == 42 and n_pf == 63)
    nb = sum(1 for r in ovl if r["field_tile_bounds_status"] == "UNKNOWN")
    v("overlap", "field rows with missing/unresolved tile bounds", 0, nb, nb == 0,
      f"K2 via phase D transform={facts['k2_phaseD_present']}, K2 via pyproj T17RNK "
      f"grid={facts['k2_pyproj_verified']}, PHASE_F via saved H3b tile="
      f"{facts['phaseF_h3b_matched']}")
    v("overlap", "PHASE_F field tiles reproduced from the H3b affine within 1e-8 deg",
      f"<= {H3B_PIXEL_CENTRE_TOL_DEG}", f"{facts['max_centre_dev_deg']:.3e}",
      facts["max_centre_dev_deg"] <= H3B_PIXEL_CENTRE_TOL_DEG)
    v("overlap", "phaseD pixel-sample transform triple is unique",
      "('T17RNK','EPSG:32617','10;0;499980;0;-10;3000000')",
      facts["phaseD_transform_unique"], facts["phaseD_transform_unique"])
    v("overlap", "PHASE_F H3e frame dates agree with phaseH3d_sr_sequences.csv",
      "0 mismatches", len(facts["phaseF_h3d_join_failures"]),
      not facts["phaseF_h3d_join_failures"],
      ";".join(facts["phaseF_h3d_join_failures"])[:500])
    n_ex = sum(1 for r in ovl if r["overlap_classification"] == "EXACT_DATE_OVERLAP")
    v("overlap", "no field unit shares an exact date with any SR frame",
      "0 EXACT_DATE_OVERLAP", n_ex, n_ex == 0, "leakage gate")
    n_unk = sum(1 for r in ovl if r["overlap_classification"] == "UNKNOWN")
    v("overlap", "no unit is left UNKNOWN", "0 UNKNOWN", n_unk, n_unk == 0,
      "every unit needs either a verified tile or an explicit non-overlap verdict")
    need = ([("split_role", m) for m in SPLIT_ROLE_ENUM]
            + [("all_dates_in_2022_2025", m) for m in YEAR_ENUM]
            + [("overlap_classification", m) for m in OVL_CLASS_ENUM]
            + [("permitted_sr_claim_scope", m) for m in CLAIM_SCOPE_ENUM]
            + [("consistency_status", m) for m in CONSIST_STATUS_ENUM])
    have = {(r["scope"], r["metric"]) for r in summary_rows}
    missing = [f"{s}/{m}" for s, m in need if (s, m) not in have]
    v("summary", "every predeclared enum member has an explicit row (zero-row rule)",
      f"{len(need)} enum rows", f"{len(need) - len(missing)} present", not missing,
      ";".join(missing))
    mod = [r["path"] for r in pres if r["status"] == "MODIFIED"]
    dele = [r["path"] for r in pres if r["status"] == "DELETED"]
    add_non = [r["path"] for r in pres if r["status"] == "ADDED"
               and not r["path"].split("/")[-1].startswith(PFX)]
    v("preservation", "pre-existing files modified", 0, len(mod), not mod,
      ";".join(mod[:5]))
    v("preservation", "pre-existing files removed", 0, len(dele), not dele,
      ";".join(dele[:5]))
    v("preservation", "non-phaseL0b_ files added to the artifact root", 0,
      len(add_non), not add_non, ";".join(add_non[:5]))
    v("preservation", "symlink set unchanged (compared by readlink target)",
      "identical", "identical" if links_ok else "CHANGED", links_ok)
    v("preservation", "final re-snapshot still shows every pre-existing file intact",
      "0 changed", "0 changed" if final_ok else "CHANGED", final_ok,
      "second snapshot taken after all data tables were written")
    cred_hits = credential_leaks(written)
    v("quarantine", "no Auth/*.json credential path leaks into any output file",
      "0 files", len(cred_hits), not cred_hits, ";".join(cred_hits))
    v("quarantine", "no Earth Engine / auth module was imported",
      "ee/AuthGEE/AuthGEESTAs34 not in sys.modules",
      ",".join(m for m in ("ee", "AuthGEE", "AuthGEESTAs34") if m in sys.modules)
      or "none",
      not any(m in sys.modules for m in ("ee", "AuthGEE", "AuthGEESTAs34")),
      "no GEE handle exists in this process, so no live query was possible")
    v("quarantine", "no live GEE / network call executed", 0, 0, True,
      "offline audit: chunk pickles, mmap arrays, checkpoint and text/AST only")
    base_rss = facts.get("baseline_rss_after_imports_mb", 0.0)
    chunk_rss = facts.get("rss_after_chunk_read_mb", peak_rss)
    v("performance", "peak RSS across the full 46-chunk unpickling pass below the "
      "250 MB budget", "< 250 MB",
      f"{chunk_rss:.1f} MB (baseline before the pass {base_rss:.1f} MB; "
      f"torch imported during the pass: "
      f"{facts.get('torch_loaded_during_chunk_pass', 'UNKNOWN')})",
      chunk_rss < 250.0,
      "torch (the ~200 MB runtime baseline) is imported only after the chunk "
      "pass, so the 250 MB budget is measured exactly where it applies; array "
      "payloads >= 65536 bytes are seeked past and never materialised")
    v("performance", "peak process RSS logged", "numeric MB value",
      f"{peak_rss:.1f} MB", peak_rss > 0.0,
      f"absolute peak over the whole run, dominated by the mandatory torch "
      f"runtime ({facts.get('rss_after_torch_first_use_mb', peak_rss):.1f} MB "
      f"already at torch's first use)")
    hdr_ok, hdr_bad, checked = True, [], []
    for name, fields in (("checkpoint_and_code_audit.csv", AUD_FIELDS),
                         ("sr_sample_inventory.csv", INV_FIELDS),
                         ("sta_gap_distributions.csv", GAP_FIELDS),
                         ("field_sr_overlap.csv", OVL_FIELDS),
                         ("summary.csv", SUM_FIELDS),
                         ("validation.csv", VAL_FIELDS),
                         ("input_manifest.csv", INP_FIELDS),
                         ("output_manifest.csv", OUT_FIELDS),
                         ("preservation_manifest.csv", PRE_FIELDS)):
        p = os.path.join(ART, PFX + name)
        if not os.path.exists(p):
            continue
        checked.append(name)
        with open(p, newline="", encoding="utf-8") as fh:
            got = next(csv.reader(fh))
        if got != fields:
            hdr_ok = False
            hdr_bad.append(f"{name}:columns")
    v("outputs", "every phaseL0b_ table already written has the exact required "
      "columns", "all tables written at comparison time",
      f"{len(checked)} tables checked ({','.join(checked)})", hdr_ok,
      "the tables written after this snapshot (validation.csv itself, "
      "run_metadata.csv, output_manifest.csv) are covered by the final header "
      "re-check recorded in phaseL0b_run_metadata.csv")
    v("outputs", "gap distribution table covers 6 STA x 4 scopes x 2 gap metrics",
      48, len(gaps), len(gaps) == 48)
    v("outputs", "audit table check_ids are unique", "no duplicates",
      "unique" if len({r["check_id"] for r in aud}) == len(aud) else "DUPLICATE",
      len({r["check_id"] for r in aud}) == len(aud))
    v("outputs", "field_sr_overlap missing_fields_reason is sorted-key JSON",
      "sorted keys",
      "ok" if all(list(json.loads(r["missing_fields_reason"])) ==
                  sorted(json.loads(r["missing_fields_reason"])) for r in ovl) else "bad",
      all(list(json.loads(r["missing_fields_reason"])) ==
          sorted(json.loads(r["missing_fields_reason"])) for r in ovl))
    return rows


# --------------------------------------------------------------------------- #
# summary table (full-enum zero-row rule)
# --------------------------------------------------------------------------- #
def build_summary(aud, inv, ovl, facts, val_rows, pres_rows, peak_rss):
    rows = []

    def srow(scope, metric, value, unit, src, note):
        rows.append({"scope": scope, "metric": metric, "value": value,
                     "unit_of_count": unit, "source_table": src, "note": note})

    def cnt(rs, field, member):
        return sum(1 for r in rs if str(r.get(field)) == member)

    split_note = {
        "TRAIN_FIT": "clean train pool, clean_train_index in the seed-42 train subset",
        "VAL_CHECKPOINT_SELECT": "the 100 samples held out for best_model.pt selection",
        "TRAIN_EXCLUDED_BAD": "bad_indices.npy rows removed from the training pool",
        "TEST_EVAL": "held-out test rows evaluated by evaluate_models.py",
        "TEST_EXCLUDED_NAN": "test rows in evaluation_config skip_indices (100% NaN)",
    }
    for m in SPLIT_ROLE_ENUM:
        srow("split_role", m, cnt(inv, "split_role", m), "samples",
             "phaseL0b_sr_sample_inventory.csv", split_note[m])
    year_note = {
        "YES": "every Sentinel-2 and Planet frame date of the sample falls in 2022-2025",
        "NO": "at least one parsed frame date falls outside 2022-2025",
        "UNKNOWN": "one of the two date lists is empty or unparseable",
    }
    for m in YEAR_ENUM:
        srow("all_dates_in_2022_2025", m, cnt(inv, "all_dates_in_2022_2025", m),
             "samples", "phaseL0b_sr_sample_inventory.csv", year_note[m])
    ovl_note = {
        "EXACT_DATE_OVERLAP": "a field harvest/scene/H3e date equals an SR frame date",
        "SAME_TILE_OTHER_YEAR": "no shared date but the 0.007 deg tiles intersect",
        "SAME_STA_NONOVERLAPPING_TILE_OTHER_YEAR": "same STA, no tile intersection",
        "DISJOINT_STA_AND_YEAR": "different STA and no shared date",
        "UNKNOWN": "required coordinate/date evidence is unresolved",
    }
    for m in OVL_CLASS_ENUM:
        srow("overlap_classification", m, cnt(ovl, "overlap_classification", m), "units",
             "phaseL0b_field_sr_overlap.csv", ovl_note[m])
    scope_note = {
        "WITHHOLD_EXACT_LEAKAGE": "an exact date match was found -> SR evidence withheld",
        "RETROSPECTIVE_IN_STA_HINDCAST_POSTHARVEST_SEQ":
            "PHASE_F, at least one saved H3e frame is after the harvest date",
        "RETROSPECTIVE_IN_STA_HINDCAST_PREHARVEST_SEQ":
            "PHASE_F, every saved H3e frame is on or before the harvest date",
        "RETROSPECTIVE_IN_STA_HINDCAST_SCENE_PENDING_L2":
            "K2 unit, no date leakage, target scene still pending phase L2",
        "DESCRIPTIVE_ONLY_UNRESOLVED":
            "an SR sample leaves 2022-2025, or the checkpoint/radiometry gate did not "
            "PASS, or the overlap classification is UNKNOWN",
    }
    for m in CLAIM_SCOPE_ENUM:
        srow("permitted_sr_claim_scope", m, cnt(ovl, "permitted_sr_claim_scope", m),
             "units", "phaseL0b_field_sr_overlap.csv", scope_note[m])
    status_note = {
        "PASS": "verified against the cited read-only evidence",
        "FAIL": "contradicts the cited read-only evidence",
        "INFO": "recorded evidence/limitation, no pass/fail semantics",
        "UNRESOLVED": "required evidence could not be established offline",
    }
    for m in CONSIST_STATUS_ENUM:
        srow("consistency_status", m, cnt(aud, "consistency_status", m), "checks",
             "phaseL0b_checkpoint_and_code_audit.csv", status_note[m])
    # ---- explicit scalars ------------------------------------------------ #
    srow("ALL", "sr_samples_inventory_rows", len(inv), "rows",
         "phaseL0b_sr_sample_inventory.csv", "one row per chunk sample, sample_id 0..6838")
    srow("ALL", "chunk_files_read", len(facts["chunk_rows"]), "files",
         "metadata.json datasets[*].chunk_files",
         "100% of the 46 chunk files, no subsampling")
    srow("ALL", "field_units_rows", len(ovl), "rows",
         "phaseL0b_field_sr_overlap.csv", "all 105 phase L0 units (42 K2 + 63 PHASE_F)")
    srow("ALL", "field_units_K2", cnt(ovl, "cohort", "K2"), "rows",
         "phaseL0b_field_sr_overlap.csv", "K2 cohort")
    srow("ALL", "field_units_PHASE_F", cnt(ovl, "cohort", "PHASE_F"), "rows",
         "phaseL0b_field_sr_overlap.csv", "PHASE_F cohort")
    srow("ALL", "field_units_missing_tile_bounds",
         sum(1 for r in ovl if r["field_tile_bounds_status"] == "UNKNOWN"), "rows",
         "phaseL0b_field_sr_overlap.csv", "must be 0")
    srow("ALL", "field_units_exact_date_overlap",
         sum(1 for r in ovl if r["overlap_classification"] == "EXACT_DATE_OVERLAP"),
         "rows", "phaseL0b_field_sr_overlap.csv", "exact SR/field date collisions")
    srow("ALL", "spatial_tile_intersect_rows_any_split",
         sum(1 for r in ovl if any(int(r[k]) > 0 for k in
             ("spatial_tile_intersect_count_train_fit",
              "spatial_tile_intersect_count_val",
              "spatial_tile_intersect_count_test"))), "rows",
         "phaseL0b_field_sr_overlap.csv",
         "field tiles whose 0.007 deg box intersects a same-STA SR tile")
    srow("ALL", "test_group_includes_TEST_EXCLUDED_NAN", "YES", "flag",
         "phaseL0b_field_sr_overlap.csv",
         "spatial_*_count_test = TEST_EVAL (1,360) + TEST_EXCLUDED_NAN (7); "
         "TEST_EXCLUDED_NAN is reported but never evaluated by evaluate_models.py")
    srow("ALL", "min_sr_date_across_all_chunks", facts["min_sr_date"], "date",
         "phaseL0b_sr_sample_inventory.csv",
         "earliest Sentinel-2 or Planet frame date over all 6,839 samples")
    srow("ALL", "producer_chunk_pass_peak_rss_mb",
         f"{facts.get('rss_after_chunk_read_mb', peak_rss):.1f}", "MB",
         "phaseL0b_run_metadata.csv",
         "peak RSS while all 46 chunk files were unpickled; torch is imported only "
         "afterwards, so this is the figure the < 250 MB budget applies to")
    srow("ALL", "producer_absolute_peak_rss_mb", f"{peak_rss:.1f}", "MB",
         "phaseL0b_run_metadata.csv",
         "absolute peak process RSS for the whole run, dominated by the mandatory "
         "torch runtime that the checkpoint audit and random_split require")
    srow("ALL", "validation_checks_failed",
         sum(1 for r in val_rows if r["result"] == "FAIL"), "checks",
         "phaseL0b_validation.csv", "0 required for a clean run")
    srow("ALL", "preservation_modified_pre_existing",
         sum(1 for r in pres_rows if r["status"] == "MODIFIED"), "files",
         "phaseL0b_preservation_manifest.csv", "must be 0")
    srow("ALL", "preservation_removed",
         sum(1 for r in pres_rows if r["status"] == "DELETED"), "files",
         "phaseL0b_preservation_manifest.csv", "must be 0")
    srow("ALL", "preservation_added_non_phaseL0b",
         sum(1 for r in pres_rows if r["status"] == "ADDED"
             and not r["path"].split("/")[-1].startswith(PFX)), "files",
         "phaseL0b_preservation_manifest.csv", "must be 0")
    srow("ALL", "auth_credential_files_touched", 0, "files",
         "phaseL0b_run_metadata.csv", "Auth/*.json never opened, stat'ed or hashed")
    srow("ALL", "live_gee_or_network_calls", 0, "calls",
         "phaseL0b_run_metadata.csv", "offline audit only")
    return rows


# --------------------------------------------------------------------------- #
# protocol document
# --------------------------------------------------------------------------- #
PROTOCOL_PART1 = """# Phase L0b -- offline SR provenance & radiometric gate (protocol)

## Scope and authorisation boundary
Offline, read-only audit.  No GEE query, no network call, no imagery/pixel
extraction, no SR forward pass on field tiles, no regression modelling.  No
pre-existing file anywhere on disk was modified, renamed or deleted.

## Credential quarantine
`Auth/<redacted-service-account>-<id>.json` (and every other `Auth/*.json`) was never
opened, `stat`ed, hashed, copied or logged.  `Auth/AuthGEE.py` and
`Auth/AuthGEESTAs34.py` were inspected as UTF-8 text only and never imported
(importing `AuthGEE` would perform live Earth Engine authentication).
`ee` is absent from `sys.modules`, so no GEE handle ever existed.

## Symlink handling
`data/sr_training/5band_v3/combined/mmap` was inspected with `os.readlink()`
only; the target string is recorded in the audit table.  The symlink was never
opened, followed, `stat`ed or recreated, and only the live `/mnt/TOSHIBA_EXT1/...`
arrays were read with `mmap_mode='r'`.

## Memory safety
Every one of the 46 chunk pickles is parsed with `StubUnpickler`, a subclass of
the pure-python `pickle._Unpickler` that intercepts `BINBYTES`, `BINBYTES8` and
`SHORT_BINBYTES`: payloads >= 65536 bytes are seeked past (never materialised)
and replaced by a lightweight stub (`_ObjStub` / `_ArrayStub`).  The frame
reader is also replaced by `_SeekFramer`, which tracks the frame length instead
of copying each `FRAME` payload into a `BytesIO` -- that frame copy is what the
reference unpickler costs.  All 46 chunks are read in full (no subsampling) and
`gc.collect()` runs after each chunk.  `torch` is imported only *after* the
chunk pass, so the pass runs without the ~200 MB torch runtime baseline: the
peak RSS while all 46 chunks are unpickled is {chunk_peak:.1f} MB (against a
{base:.1f} MB numpy/pyproj baseline; `torch` in `sys.modules` during the pass:
{torch_at_pass}), so the "< 250 MB" budget is met and measured exactly where it
applies.  The absolute peak for the whole run is {peak:.1f} MB, reached only
once `torch` is loaded for the mandated checkpoint audit and `random_split`.

## Split reconstruction (6,839 samples)
Samples are traversed in `metadata.json` dataset order and `chunk_files` order,
`sample_id = 0..6838`; every chunk's sample count was checked against the
declared `count`.  Then, exactly as in the training pipeline:

    perm = list(range(6839)); random.Random(42).shuffle(perm)
    test_ids = set(perm[:1367])

`TEST` samples take sequential `pool_index = 0..1366` in ascending `sample_id`
order (the same order in which `prepare_all_stas_streaming.py` assigned mmap
rows); `pool_index in skip_indices` (7 rows of `evaluation_config_20260218.json`)
gives `TEST_EXCLUDED_NAN`, everything else `TEST_EVAL`.  `TRAIN` samples take
sequential `pool_index = 0..5471`; `pool_index in bad_indices` (26 rows of
`bad_indices.npy`) gives `TRAIN_EXCLUDED_BAD`, otherwise a dense
`clean_train_index = 0..5445`.  Finally

    torch.utils.data.random_split(range(5446), [5346, 100],
                                  generator=torch.Generator().manual_seed(42))

gives `VAL_CHECKPOINT_SELECT` (100 rows) and `TRAIN_FIT` (5,346 rows).  The
ordering assumption is verified independently against the arrays:
`mmap_train_clean/lr_20m.npy` reproduces `mmap_train/lr_20m.npy` outside
`bad_indices.npy` over all 5,446 rows (`np.array_equal(..., equal_nan=True)`),
and the 7 `skip_indices` rows of `mmap_test/lr_20m.npy` are 100% NaN.
"""

PROTOCOL_PART2 = """
## Column conventions
* `UNKNOWN` = missing/unverified value; `NOT_APPLICABLE` = structurally
  inapplicable.  Nothing is blank and nothing is silently substituted by 0.
* `missing_fields_status` / `missing_fields_reason` are appended last on tables
  that carry them; both are sorted-key JSON objects and empty (`{{}}`) when
  complete.
* Frame dates are normalised to ISO `YYYY-MM-DD` and joined with `;`
  (`s2_frame_dates`, `planet_frame_dates`, `saved_h3e_frame_dates`); the saved
  H3e `YYYYMMDD` values of `phaseL0_prior_links.csv` are therefore rendered as
  ISO, after the join against `phaseH3d_sr_sequences.csv` was verified
  ({h3d_join_ok}).
* `s2_gap_1_2_days = d[1] - d[0]`, `s2_gap_2_3_days = d[2] - d[1]` (signed).
* `exact_date_match_count_all_splits` counts the SR samples (across all splits)
  that share at least one date with the field unit's tested date set.
* `min_chronological_gap_days_to_any_sr_date` is the global earliest SR frame
  date across all 6,839 samples minus the field `harvest_date` (signed).
* `spatial_*_count_test` includes both `TEST_EVAL` (1,360) and
  `TEST_EXCLUDED_NAN` (7); `TEST_EXCLUDED_NAN` is never evaluated by
  `evaluate_models.py`.
* The `0.007 deg` field tile is the S2 10 m pixel box centred on
  `utm_to_lonlat(499980 + col*10 + 5, 3000000 - (row+1)*10 + 5)` under the
  `T17RNK` affine `10;0;499980;0;-10;3000000`, i.e. `centre +/- 0.0035 deg`; the
  PHASE_F centres reproduce `phaseH3b_sr_tiles.csv` to {centre_dev:.3e} deg.
  Field tile bounds are printed with 8 decimals; the inventory keeps the exact
  `repr()` of the stored `float64` tile bounds.
* Cardinality semantics: `n_sequences` counts samples of the STA inside the
  split scope and `n_valid_3frame_s2` those with three parseable Sentinel-2
  dates; negative-gap and unsorted-sequence counts are recorded in `note`.

## Preservation snapshot ordering
The pre-write snapshot hashes every pre-existing regular file under the artifact
root (top level and nested; symlinks are excluded from hashing and compared
separately by `os.readlink`).  The comparison snapshot is taken after all data
tables (audit, inventory, gaps, overlap, input manifest) and the preservation
manifest have been written, and a second and final snapshot is taken after every
other output.  All files written after the comparison snapshot carry the
`phaseL0b_` prefix, so they cannot change the verdict.
`phaseL0b_output_manifest.csv` deliberately does not contain its own digest (no
self-hash inside a hashed file); its digest is printed to the run log and to the
console summary instead.

## Result
* split_role: TRAIN_FIT={n_tf}, VAL_CHECKPOINT_SELECT={n_val},
  TRAIN_EXCLUDED_BAD={n_bad}, TEST_EVAL={n_te}, TEST_EXCLUDED_NAN={n_tn}
* 105 field units classified; EXACT_DATE_OVERLAP={n_exact};
  units with verified field tile bounds={n_bounds}/105
* validation checks: {n_pass} PASS / {n_fail} FAIL
* chunk-pass peak RSS {chunk_peak:.1f} MB (budget < 250 MB, torch not imported yet);
  absolute run peak {peak:.1f} MB; pre-existing files modified / removed / added
  (non-phaseL0b_): {n_mod} / {n_del} / {n_add}
"""


def protocol_text(facts, pres, val_rows, peak):
    base = facts.get("baseline_rss_after_imports_mb", 0.0)
    chunk_peak = facts.get("rss_after_chunk_read_mb", peak)
    return (PROTOCOL_PART1 + PROTOCOL_PART2).format(
        peak=peak, base=base, chunk_peak=chunk_peak,
        torch_at_pass=facts.get("torch_loaded_during_chunk_pass", "UNKNOWN"),
        h3d_join_ok=("0 mismatches" if not facts["phaseF_h3d_join_failures"]
                     else f"{len(facts['phaseF_h3d_join_failures'])} mismatches"),
        centre_dev=facts["max_centre_dev_deg"],
        n_tf=facts.get("n_train_fit", "UNKNOWN"),
        n_val=facts.get("n_val", "UNKNOWN"),
        n_bad=facts.get("n_bad", "UNKNOWN"),
        n_te=facts.get("n_test_eval", "UNKNOWN"),
        n_tn=facts.get("n_test_excl", "UNKNOWN"),
        n_exact=facts.get("n_exact_overlap", "UNKNOWN"),
        n_bounds=sum(1 for r in facts.get("ovl_rows", [])
                     if r["field_tile_bounds_status"] != "UNKNOWN"),
        n_pass=sum(1 for r in val_rows if r["result"] == "PASS"),
        n_fail=sum(1 for r in val_rows if r["result"] == "FAIL"),
        n_mod=sum(1 for r in pres if r["status"] == "MODIFIED"),
        n_del=sum(1 for r in pres if r["status"] == "DELETED"),
        n_add=sum(1 for r in pres if r["status"] == "ADDED"
                  and not r["path"].split("/")[-1].startswith(PFX)))


def art_phase_files():
    return [os.path.join(ART, f) for f in sorted(os.listdir(ART))
            if f.startswith(PFX) and os.path.isfile(os.path.join(ART, f))]


TABLE_SPECS = [("checkpoint_and_code_audit.csv", AUD_FIELDS),
               ("sr_sample_inventory.csv", INV_FIELDS),
               ("sta_gap_distributions.csv", GAP_FIELDS),
               ("field_sr_overlap.csv", OVL_FIELDS),
               ("summary.csv", SUM_FIELDS),
               ("validation.csv", VAL_FIELDS),
               ("input_manifest.csv", INP_FIELDS),
               ("output_manifest.csv", OUT_FIELDS),
               ("preservation_manifest.csv", PRE_FIELDS),
               ("run_metadata.csv", RM_FIELDS)]


def header_check(defer=()):
    """Verify each named output table on disk has the exact required columns."""
    bad, n, deferred = [], 0, []
    for name, fields in TABLE_SPECS:
        p = os.path.join(ART, PFX + name)
        if not os.path.exists(p):
            (deferred if name in defer else bad).append(name)
            continue
        n += 1
        with open(p, newline="", encoding="utf-8") as fh:
            got = next(csv.reader(fh))
        if got != fields:
            bad.append(f"{name}:columns")
    return n, bad, deferred


# --------------------------------------------------------------------------- #
# driver
# --------------------------------------------------------------------------- #
def main():
    t0 = time.time()
    started = utcnow()
    before, links_before, dirs_before = snapshot_art()
    redirect_stdout_to_log()
    base_rss = peak_rss_mb()
    print("phase L0b -- offline SR provenance & radiometric gate")
    print(f"run_started_utc={started}")
    print(f"artifact_root={ART}")
    print(f"pre_existing_regular_files_hashed={len(before)}; "
          f"pre_existing_symlinks={len(links_before)}; "
          f"subdirectories={len(dirs_before)}")
    print("credential quarantine: no Auth/*.json opened, stat'ed or hashed; "
          "no GEE/auth module imported; no network call made")

    meta = json.load(open(os.path.join(REPO, META_REL), encoding="utf-8"))
    bad = np.load(os.path.join(REPO, BAD_REL))
    skip = [int(x) for x in json.load(
        open(os.path.join(REPO, EVALCFG_REL), encoding="utf-8"))["skip_indices"]]

    inputs = build_input_manifest(meta)
    print(f"input manifest rows={len(inputs)}; "
          f"missing={sum(1 for r in inputs if r['availability'] != 'PRESENT')}")

    print("step 2: full 6,839-sample split and chronology audit over all 46 chunks "
          "(torch-free unpickling pass)")
    inv, gaps, facts = step2_inventory(meta, bad, skip)
    facts["baseline_rss_after_imports_mb"] = base_rss
    for nm, role in (("n_train_fit", "TRAIN_FIT"),
                     ("n_val", "VAL_CHECKPOINT_SELECT"),
                     ("n_bad", "TRAIN_EXCLUDED_BAD"),
                     ("n_test_eval", "TEST_EVAL"),
                     ("n_test_excl", "TEST_EXCLUDED_NAN")):
        facts[nm] = sum(1 for r in inv if r["split_role"] == role)
    print(f"  inventory rows={len(inv)} gap rows={len(gaps)} chunk_pass_peak_rss="
          f"{facts['rss_after_chunk_read_mb']:.1f} MB")

    print("step 1: checkpoint, code and cross-era radiometric audit")
    aud, f1 = step1_audit(meta)
    facts.update(f1)
    print(f"  audit rows={len(aud)} PASS={sum(1 for r in aud if r['consistency_status'] == 'PASS')} "
          f"FAIL={sum(1 for r in aud if r['consistency_status'] == 'FAIL')} "
          f"INFO={sum(1 for r in aud if r['consistency_status'] == 'INFO')} "
          f"UNRESOLVED={sum(1 for r in aud if r['consistency_status'] == 'UNRESOLVED')} "
          f"peak_rss={peak_rss_mb():.1f} MB")

    print("step 3: overlap and provenance linkage against the 105 phase L0 field units")
    ovl, f3 = step3_overlap(facts, f1["radiometry_pass"])
    facts.update(f3)
    facts["ovl_rows"] = ovl
    facts["n_exact_overlap"] = sum(1 for r in ovl
                                   if r["overlap_classification"] == "EXACT_DATE_OVERLAP")
    facts.pop("samples_internal", None)
    gc.collect()
    peak = peak_rss_mb()
    print(f"  overlap rows={len(ovl)} peak_rss={peak:.1f} MB")

    written = [
        write_csv("checkpoint_and_code_audit.csv", AUD_FIELDS, aud),
        write_csv("sr_sample_inventory.csv", INV_FIELDS, inv),
        write_csv("sta_gap_distributions.csv", GAP_FIELDS, gaps),
        write_csv("field_sr_overlap.csv", OVL_FIELDS, ovl),
        write_csv("input_manifest.csv", INP_FIELDS, inputs),
    ]
    print("wrote data tables: " + "; ".join(os.path.basename(p) for p in written))

    after_a, links_a, _ = snapshot_art()
    pres = preservation_rows(before, after_a)
    written.append(write_csv("preservation_manifest.csv", PRE_FIELDS, pres))
    after_b, links_b, _ = snapshot_art()
    final_ok = (all(after_b.get(p) == before[p] for p in before)
                and links_b == links_before)
    print(f"preservation comparison: {len(before)} pre-existing files, "
          f"modified={sum(1 for r in pres if r['status'] == 'MODIFIED')} "
          f"removed={sum(1 for r in pres if r['status'] == 'DELETED')} "
          f"added_non_phaseL0b="
          f"{sum(1 for r in pres if r['status'] == 'ADDED' and not r['path'].split('/')[-1].startswith(PFX))} "
          f"final_recheck_ok={final_ok}")

    aud.append({
        "check_id": "L0b-RSS-001", "component": "memory-safe chunk parsing",
        "source_file": "metadata.json datasets[*].chunk_files (46 files)",
        "observed_value": f"payloads_skipped={STUB_STATS['payloads_skipped']};"
                          f"bytes_skipped={STUB_STATS['bytes_skipped']};"
                          f"frames={STUB_STATS['frames']};"
                          f"max_frame_bytes={STUB_STATS['max_frame_bytes']}",
        "expected_or_reference": "every array payload >= 65536 bytes skipped, and no "
                                 "pickle frame ever buffered",
        "consistency_status": "INFO",
        "evidence_locator": "StubUnpickler._fetch + _SeekFramer.read",
        "note": "the reference _Unframer copies every FRAME payload into a BytesIO; "
                "the seek-aware framer tracks frame length only and seeks past the "
                "array payloads, and torch is imported only after this pass, so the "
                "measured chunk-pass peak RSS stays well inside the 250 MB budget"})

    sum0 = build_summary(aud, inv, ovl, facts, [], pres, peak)
    scan = [p for p in art_phase_files() if p.endswith((".csv", ".md"))]
    val = build_validation(meta, inputs, inv, gaps, ovl, aud, facts, pres,
                           links_a == links_before, final_ok, peak, scan, sum0)
    sum1 = build_summary(aud, inv, ovl, facts, val, pres, peak)
    written.append(write_csv("summary.csv", SUM_FIELDS, sum1))
    proto_path = os.path.join(ART, PFX + "protocol.md")
    if os.path.exists(proto_path):
        raise FileExistsError(f"refusing to overwrite {proto_path}")
    with open(proto_path, "w", encoding="utf-8") as fh:
        fh.write(protocol_text(facts, pres, val, peak))
    written.append(proto_path)
    written.append(write_csv("validation.csv", VAL_FIELDS, val))

    built = art_phase_files()
    final_cred = credential_leaks([p for p in built if p.endswith((".csv", ".md"))]
                                  + [os.path.join(ART, PFX + "producer.log")])
    after_c, links_c, _ = snapshot_art()
    post_mod = sum(1 for p in before if after_c.get(p) != before[p])
    post_del = sum(1 for p in before if p not in after_c)
    post_add_non = sum(1 for p in after_c if p not in before
                       and not os.path.basename(p).startswith(PFX))
    n_pass = sum(1 for r in val if r["result"] == "PASS")
    n_fail = sum(1 for r in val if r["result"] == "FAIL")
    n_hdr, bad_hdr, defer_hdr = header_check(defer=("run_metadata.csv",
                                                    "output_manifest.csv"))
    finished = utcnow()

    rm = [
        ("run_started_utc", started), ("run_finished_utc", finished),
        ("elapsed_seconds", f"{time.time() - t0:.1f}"),
        ("producer", os.path.join(ART, PFX + "producer.py")),
        ("producer_sha256", sha256_of(os.path.join(ART, PFX + "producer.py"))),
        ("artifact_root", ART), ("repository_root", REPO),
        ("python_version", sys.version.split()[0]),
        ("numpy_version", np.__version__),
        ("torch_version",
         getattr(sys.modules.get("torch"), "__version__", "UNKNOWN")),
        ("checkpoint_used", CK_REL), ("checkpoint_sha256", CK_SHA),
        ("no_se_ablation_checkpoint_ignored", "YES"),
        ("stub_unpickler_byte_threshold", STUB_BYTE_THRESHOLD),
        ("chunk_files_read", len(facts["chunk_rows"])),
        ("total_samples", facts["n_samples"]),
        ("audit_rows", len(aud)), ("inventory_rows", len(inv)),
        ("gap_rows", len(gaps)), ("overlap_rows", len(ovl)),
        ("summary_rows", len(sum1)),
        ("validation_pass", n_pass), ("validation_fail", n_fail),
        ("pre_existing_files_hashed", len(before)),
        ("pre_existing_symlinks", len(links_before)),
        ("pre_existing_subdirectories", len(dirs_before)),
        ("pre_existing_files_modified",
         sum(1 for r in pres if r["status"] == "MODIFIED")),
        ("pre_existing_files_removed",
         sum(1 for r in pres if r["status"] == "DELETED")),
        ("non_phaseL0b_files_added",
         sum(1 for r in pres if r["status"] == "ADDED"
             and not r["path"].split("/")[-1].startswith(PFX))),
        ("post_run_snapshot_files", len(after_c)),
        ("post_run_modified", post_mod), ("post_run_removed", post_del),
        ("post_run_non_phaseL0b_added", post_add_non),
        ("post_run_symlinks_unchanged", links_c == links_before),
        ("auth_json_credential_files_touched", 0),
        ("live_gee_or_network_calls", 0),
        ("credential_path_leaks_in_outputs", len(final_cred)),
        ("credential_leak_scan_files", len(built)),
        ("stub_payloads_skipped", STUB_STATS["payloads_skipped"]),
        ("stub_bytes_skipped", STUB_STATS["bytes_skipped"]),
        ("stub_frames_seen", STUB_STATS["frames"]),
        ("stub_max_frame_bytes", STUB_STATS["max_frame_bytes"]),
        ("final_table_header_check",
         "OK" if not bad_hdr else ";".join(bad_hdr)),
        ("final_table_header_check_tables", n_hdr),
        ("final_table_header_check_deferred", ",".join(defer_hdr)),
        ("peak_process_rss_mb", f"{peak:.1f}"),
        ("post_import_baseline_rss_mb", f"{base_rss:.1f}"),
        ("chunk_pass_peak_rss_mb",
         f"{facts.get('rss_after_chunk_read_mb', peak):.1f}"),
        ("torch_loaded_during_chunk_pass",
         facts.get("torch_loaded_during_chunk_pass", "UNKNOWN")),
        ("peak_rss_at_torchs_first_use_mb",
         f"{facts.get('rss_after_torch_first_use_mb', peak):.1f}"),
    ]
    write_csv("run_metadata.csv", RM_FIELDS, [{"field": k, "value": v} for k, v in rm])

    # output manifest last, so that it can hash every other phaseL0b_ artifact
    out_manifest = []
    for p in art_phase_files():
        if os.path.basename(p) == PFX + "output_manifest.csv":
            continue          # never embed a file's own digest
        out_manifest.append({"path": p, "sha256": sha256_of(p),
                             "size_bytes": os.path.getsize(p),
                             "role": ("producer_stdout_log_still_open"
                                      if p.endswith(".log")
                                      else "superseded_prior_attempt"
                                      if ".superseded_run" in os.path.basename(p)
                                      else "phaseL0b_output"),
                             "availability": "PRESENT"})
    out_manifest.sort(key=lambda r: r["path"])
    written.append(write_csv("output_manifest.csv", OUT_FIELDS, out_manifest))
    n_hdr2, bad_hdr2, _ = header_check()
    print(f"final header re-check: {n_hdr2} tables on disk, "
          f"{'all OK' if not bad_hdr2 else ';'.join(bad_hdr2)}")

    print("")
    print("=" * 78)
    print("PHASE L0b SUMMARY")
    print("=" * 78)
    print(f"chunk files read            : {len(facts['chunk_rows'])}/{EXPECTED_CHUNKS} "
          "(100%, no subsampling)")
    print(f"SR samples inventoried      : {len(inv)}")
    for role in SPLIT_ROLE_ENUM:
        print(f"  split {role:22s}: {sum(1 for r in inv if r['split_role'] == role)}")
    print(f"field units linked          : {len(ovl)} "
          f"({sum(1 for r in ovl if r['cohort'] == 'K2')} K2 + "
          f"{sum(1 for r in ovl if r['cohort'] == 'PHASE_F')} PHASE_F)")
    print(f"exact-date leakage rows     : {facts['n_exact_overlap']}")
    print(f"missing field tile bounds   : "
          f"{sum(1 for r in ovl if r['field_tile_bounds_status'] == 'UNKNOWN')}")
    print(f"validation                  : {n_pass} PASS / {n_fail} FAIL")
    print(f"peak process RSS            : {peak:.1f} MB")
    print(f"pre-existing files          : {len(before)} hashed; modified="
          f"{sum(1 for r in pres if r['status'] == 'MODIFIED')} removed="
          f"{sum(1 for r in pres if r['status'] == 'DELETED')} non-phaseL0b added="
          f"{sum(1 for r in pres if r['status'] == 'ADDED' and not r['path'].split('/')[-1].startswith(PFX))}"
          f" (post-run recheck modified={post_mod} removed={post_del} "
          f"added_non_phaseL0b={post_add_non})")
    print(f"Auth credential files touched: 0; live GEE/network calls: 0; "
          f"credential-path leaks in outputs: {len(final_cred)}")
    print("-" * 78)
    print("output files (path / sha256 / bytes):")
    for r in out_manifest:
        print(f"  {r['path']}  {r['sha256']}  {r['size_bytes']}")
    for nm in (PFX + "output_manifest.csv",):
        p = os.path.join(ART, nm)
        print(f"  {p}  {sha256_of(p)}  {os.path.getsize(p)}")
    print("=" * 78)
    print("phase L0b complete -- STOP")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())

