#!/usr/bin/env python3
"""One-shot, offline Phase L0 metadata inventory producer."""

import csv
import hashlib
import json
import os
import platform
import stat
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path


ARTIFACT_ROOT = Path(
    "/home/eamurciab/.copilot/session-state/"
    "5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
)
STAGE = Path(__file__).resolve().parent
SCRIPT_NAME = "phaseL0_producer.py"
PROTOCOL_NAME = "phaseL0_protocol.md"
INPUTS = [
    "phaseK_toa_v2_units_input.csv",
    "phaseK2_pspoint_units.csv",
    "phaseK2_pspoint_candidates.csv",
    "phaseD_outwindow_scene_check_component_links.csv",
    "phaseA_master_groundtruth.csv",
    "phaseK4_targetaudit_target_feasibility.csv",
    "phaseF_ps2_extraction.csv",
    "phaseH3e_sr_sequences_flagged.csv",
]
OUTPUT_NAMES = [
    "phaseL0_units.csv",
    "phaseL0_component_links.csv",
    "phaseL0_target_evidence.csv",
    "phaseL0_branches.csv",
    "phaseL0_candidates.csv",
    "phaseL0_prior_links.csv",
    "phaseL0_summary.csv",
    "phaseL0_validation.csv",
    "phaseL0_input_manifest.csv",
    "phaseL0_run_metadata.csv",
    PROTOCOL_NAME,
    SCRIPT_NAME,
    "phaseL0_preservation_manifest.csv",
    "phaseL0_output_manifest.csv",
]

SOURCE_COLUMNS = {
    INPUTS[0]: [
        "unit_id", "harvest_date", "STA", "CELL", "SITE", "quadrat",
        "reference_latitude", "reference_longitude", "coordinate_basis",
        "reference_position_status", "s2_cell_id", "field_target_eligibility",
    ],
    INPUTS[1]: [
        "unit_id", "collection_role", "n_candidates", "unit_branch_verdict",
        "chosen_asset_id", "chosen_signed_lag_days",
    ],
    INPUTS[2]: [
        "unit_id", "collection_role", "asset_id", "acquired",
        "signed_lag_days", "point_status", "selected",
    ],
    INPUTS[3]: [
        "component_record_id", "harvest_key", "unit_id", "source_row_ids",
        "component",
    ],
    INPUTS[4]: [
        "pflux_row", "SPECIES", "COMPONENT", "status_mass", "status_carbon",
        "raw_mass_verification", "status_component_complete",
    ],
    INPUTS[5]: [
        "harvest_key", "unit_id", "target_definition",
        "feasibility_outcome", "multiple_species_key",
    ],
    INPUTS[6]: [
        "unit_id", "row_id", "STA", "cell", "site", "quadrat",
        "harvest_date", "s2_location_pixel_id", "status", "chosen_asset_id",
        "chosen_product_type", "chosen_acquired", "chosen_signed_lag_days",
        "s2_scene", "s2_signed_lag_days",
    ],
    INPUTS[7]: [
        "pixel", "STA", "harvest_date", "s2_scene", "verdict", "frame_dates",
    ],
}

UNIT_COLS = [
    "cohort", "source_unit_id", "source_row_id", "STA", "cell", "site",
    "quadrat", "harvest_date", "reference_latitude", "reference_longitude",
    "coordinate_basis", "coordinate_status", "s2_reference_pixel_id",
    "source_file", "source_record_key",
]
COMPONENT_COLS = [
    "cohort", "source_unit_id", "source_row_id", "harvest_key",
    "component_record_id", "source_row_ids_raw", "master_pflux_row", "species",
    "component", "mass_status", "carbon_status", "raw_mass_verification",
    "component_complete_status", "join_status", "source_file",
    "source_record_key",
]
TARGET_COLS = [
    "cohort", "source_unit_id", "source_row_id", "harvest_key",
    "target_definition", "source_verdict", "multiple_species_key",
    "target_evidence_status", "source_file", "source_record_key",
]
BRANCH_COLS = [
    "cohort", "source_unit_id", "source_row_id", "product_role",
    "source_role_raw", "candidate_count", "branch_verdict", "chosen_asset_id",
    "chosen_signed_lag_days", "source_file", "source_record_key",
]
CANDIDATE_COLS = [
    "cohort", "source_unit_id", "source_row_id", "product_role",
    "source_role_raw", "asset_id", "acquired", "signed_lag_days",
    "point_status", "selected", "branch_verdict", "selection_status",
    "inventory_completeness", "source_file", "source_record_key",
]
PRIOR_COLS = [
    "cohort", "source_unit_id", "source_row_id", "link_type",
    "linked_cohort", "linked_source_unit_id", "linked_source_row_id",
    "match_basis", "evidence_status", "source_sta", "linked_sta",
    "source_date", "linked_date", "source_scene", "linked_scene",
    "agreeing_fields", "saved_sequence_frame_dates", "saved_sequence_verdict",
    "source_file", "source_record_key",
]
MISSING_COLS = ["missing_fields_status", "missing_fields_reason"]

UNKNOWN = "UNKNOWN"
NOT_APPLICABLE = "NOT_APPLICABLE"
SENTINELS = {UNKNOWN, NOT_APPLICABLE, ""}


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def json_compact(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), sort_keys=True)


def record_key(name, row_number):
    return f"{name}:row={row_number}"


def source_file(name):
    return name


def regular_snapshot(root):
    """Hash regular files recursively without following symlinks."""
    snapshot = {}
    for current, dirs, files in os.walk(root, topdown=True, followlinks=False):
        current_path = Path(current)
        dirs[:] = [
            d for d in dirs
            if not (current_path / d).is_symlink()
        ]
        for name in files:
            path = current_path / name
            try:
                mode = path.lstat().st_mode
            except FileNotFoundError:
                continue
            if stat.S_ISREG(mode):
                rel = path.relative_to(root).as_posix()
                flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
                try:
                    fd = os.open(path, flags)
                except FileNotFoundError:
                    continue
                try:
                    opened = os.fstat(fd)
                    if not stat.S_ISREG(opened.st_mode):
                        continue
                    digest = hashlib.sha256()
                    with os.fdopen(fd, "rb", closefd=False) as stream:
                        for block in iter(lambda: stream.read(1024 * 1024), b""):
                            digest.update(block)
                    snapshot[rel] = {
                        "sha256": digest.hexdigest(),
                        "size": opened.st_size,
                    }
                finally:
                    os.close(fd)
    return snapshot


def load_selected(name):
    """Parse only the explicitly authorized columns from each source row."""
    path = ARTIFACT_ROOT / name
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        header = next(reader)
        positions = {field: header.index(field) for field in SOURCE_COLUMNS[name]}
        output = []
        for physical_row, values in enumerate(reader, start=2):
            output.append({
                **{field: values[pos] if pos < len(values) else "" for field, pos in positions.items()},
                "_row_number": physical_row,
                "_record_key": record_key(name, physical_row),
                "_source_name": name,
            })
    return output


def write_csv(name, columns, rows):
    path = ARTIFACT_ROOT / name
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, dialect="excel", lineterminator="\r\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([row.get(column, "") for column in columns])


def write_bytes_exclusive(name, content):
    with (ARTIFACT_ROOT / name).open("xb") as stream:
        stream.write(content)


def norm(value, source, field, reason=None):
    text = "" if value is None else str(value)
    if text == "":
        return UNKNOWN, reason or f"{source}: source field {field} is blank or unavailable"
    if text == UNKNOWN:
        return UNKNOWN, reason or f"{source}: source field {field} is explicitly UNKNOWN"
    return text, None


def make_row(columns, values, missing=None):
    row = {column: values.get(column, "") for column in columns}
    reasons = dict(missing or {})
    source_context = row.get("source_file") or row.get("source_record_key") or "named source"
    for column in columns:
        if row[column] is None or row[column] == "":
            row[column] = UNKNOWN
            reasons.setdefault(
                column,
                f"{source_context}: source field {column} is unavailable or the exact source join is unresolved",
            )
        else:
            row[column] = str(row[column])
        if row[column] == UNKNOWN:
            reasons.setdefault(
                column,
                f"{source_context}: source field {column} is unavailable or the exact source join is unresolved",
            )
    row["missing_fields_status"] = json_compact(
        {field: "UNKNOWN" for field in sorted(reasons)}
    ) if reasons else "{}"
    row["missing_fields_reason"] = json_compact(
        {field: reasons[field] for field in sorted(reasons)}
    ) if reasons else "{}"
    return row


def is_known(value):
    return value not in SENTINELS


def values_key(row, fields):
    values = tuple(row.get(field, "") for field in fields)
    return values if all(is_known(value) for value in values) else None


def output_locator(*records):
    return (
        json_compact([source_file(r["_source_name"]) for r in records]),
        json_compact([r["_record_key"] for r in records]),
    )


def product_role(raw):
    return {"SR": "PS_SR", "TOA": "PS_TOA"}.get(raw, UNKNOWN)


def distinct_nonempty(values):
    return sorted({v for v in values if is_known(v)})


def create_units(k2, phase_f):
    rows = []
    for r in k2:
        missing = {}
        values = {
            "cohort": "K2",
            "source_unit_id": r["unit_id"],
            "source_row_id": NOT_APPLICABLE,
            "STA": r["STA"],
            "cell": r["CELL"],
            "site": r["SITE"],
            "quadrat": r["quadrat"],
            "harvest_date": r["harvest_date"],
            "reference_latitude": r["reference_latitude"],
            "reference_longitude": r["reference_longitude"],
            "coordinate_basis": r["coordinate_basis"],
            "coordinate_status": r["reference_position_status"],
            "s2_reference_pixel_id": r["s2_cell_id"],
            "source_file": source_file(r["_source_name"]),
            "source_record_key": r["_record_key"],
        }
        for field in UNIT_COLS:
            if values.get(field) == "":
                missing[field] = f"{r['_source_name']}: required source field for {field} is blank"
        rows.append(make_row(UNIT_COLS, values, missing))
    for r in phase_f:
        missing = {}
        values = {
            "cohort": "PHASE_F",
            "source_unit_id": r["unit_id"],
            "source_row_id": r["row_id"],
            "STA": r["STA"],
            "cell": r["cell"],
            "site": r["site"],
            "quadrat": r["quadrat"],
            "harvest_date": r["harvest_date"],
            "reference_latitude": UNKNOWN,
            "reference_longitude": UNKNOWN,
            "coordinate_basis": UNKNOWN,
            "coordinate_status": UNKNOWN,
            "s2_reference_pixel_id": r["s2_location_pixel_id"],
            "source_file": source_file(r["_source_name"]),
            "source_record_key": r["_record_key"],
        }
        for field in (
            "reference_latitude", "reference_longitude", "coordinate_basis",
            "coordinate_status",
        ):
            missing[field] = (
                f"{r['_source_name']}: field {field} is not documented in Phase F; "
                "coordinates are not derived from unit_id"
            )
        for field in UNIT_COLS:
            if values.get(field) == "":
                missing.setdefault(
                    field,
                    f"{r['_source_name']}: required source field for {field} is blank",
                )
        rows.append(make_row(UNIT_COLS, values, missing))
    return sorted(rows, key=lambda x: (x["cohort"], x["source_record_key"]))


def create_component_links(k2, phase_f, phase_d, master):
    rows = []
    k2_ids = {r["unit_id"] for r in k2}
    master_by_id = defaultdict(list)
    for row in master:
        master_by_id[row["pflux_row"]].append(row)

    def emit(cohort, unit_id, source_row_id, drow, mrow, status, extra_reason=None):
        sources = [r for r in (drow, mrow) if r is not None]
        if cohort == "PHASE_F":
            sources = [r for r in (f_by_row.get(source_row_id), drow, mrow) if r is not None]
        source_files, record_keys = output_locator(*sources) if sources else ("[]", "[]")
        missing = {}
        source_name = drow["_source_name"] if drow else (
            f_by_row[source_row_id]["_source_name"] if cohort == "PHASE_F" else INPUTS[3]
        )
        values = {
            "cohort": cohort,
            "source_unit_id": unit_id,
            "source_row_id": source_row_id,
            "harvest_key": drow["harvest_key"] if drow else UNKNOWN,
            "component_record_id": drow["component_record_id"] if drow else UNKNOWN,
            "source_row_ids_raw": drow["source_row_ids"] if drow else UNKNOWN,
            "master_pflux_row": mrow["pflux_row"] if mrow else UNKNOWN,
            "species": mrow["SPECIES"] if mrow else UNKNOWN,
            "component": mrow["COMPONENT"] if mrow else (drow["component"] if drow else UNKNOWN),
            "mass_status": mrow["status_mass"] if mrow else UNKNOWN,
            "carbon_status": mrow["status_carbon"] if mrow else UNKNOWN,
            "raw_mass_verification": mrow["raw_mass_verification"] if mrow else UNKNOWN,
            "component_complete_status": mrow["status_component_complete"] if mrow else UNKNOWN,
            "join_status": status,
            "source_file": source_files,
            "source_record_key": record_keys,
        }
        if drow is None:
            reason = extra_reason or f"{INPUTS[3]}: no exact component_record_id match"
            for f in ("harvest_key", "component_record_id", "source_row_ids_raw", "component"):
                missing[f] = reason
        else:
            for f, source_field in (
                ("harvest_key", "harvest_key"),
                ("component_record_id", "component_record_id"),
                ("source_row_ids_raw", "source_row_ids"),
                ("component", "component"),
            ):
                if values[f] == "":
                    missing[f] = f"{drow['_source_name']}: source field {source_field} is blank"
        if mrow is None:
            reason = extra_reason or (
                f"{INPUTS[4]}: no exact pflux_row match for "
                f"{INPUTS[3]}.source_row_ids"
            )
            for f in (
                "master_pflux_row", "species", "mass_status", "carbon_status",
                "raw_mass_verification", "component_complete_status",
            ):
                missing[f] = reason
            if drow is None:
                missing["component"] = reason
        else:
            for f, source_field in (
                ("master_pflux_row", "pflux_row"), ("species", "SPECIES"),
                ("component", "COMPONENT"), ("mass_status", "status_mass"),
                ("carbon_status", "status_carbon"),
                ("raw_mass_verification", "raw_mass_verification"),
                ("component_complete_status", "status_component_complete"),
            ):
                if values[f] == "":
                    missing[f] = f"{mrow['_source_name']}: source field {source_field} is blank"
        if status.startswith("UNRESOLVED"):
            missing["join_status"] = (
                extra_reason or f"{INPUTS[3]} and {INPUTS[4]}: exact source join unresolved"
            )
        rows.append(make_row(COMPONENT_COLS, values, missing))

    f_by_row = {r["row_id"]: r for r in phase_f}
    for drow in phase_d:
        if drow["unit_id"] not in k2_ids:
            continue
        matches = master_by_id.get(drow["source_row_ids"], []) if is_known(drow["source_row_ids"]) else []
        if matches:
            status = "EXACT_SOURCE_ROW_MATCH" if len(matches) == 1 else "UNRESOLVED_AMBIGUOUS_MASTER_MATCH"
            for mrow in matches:
                emit("K2", drow["unit_id"], NOT_APPLICABLE, drow, mrow, status)
        else:
            emit("K2", drow["unit_id"], NOT_APPLICABLE, drow, None, "UNRESOLVED_NO_EXACT_MASTER_MATCH")

    d_by_id = defaultdict(list)
    for drow in phase_d:
        d_by_id[drow["component_record_id"]].append(drow)
    for frow in phase_f:
        dmatches = d_by_id.get(frow["row_id"], [])
        if not dmatches:
            emit(
                "PHASE_F", frow["unit_id"], frow["row_id"], None, None,
                "UNRESOLVED_NO_EXACT_COMPONENT_RECORD_ID_MATCH",
                f"{INPUTS[3]}: no exact component_record_id match for {INPUTS[6]}.row_id",
            )
            continue
        for drow in dmatches:
            mmatches = master_by_id.get(drow["source_row_ids"], []) if is_known(drow["source_row_ids"]) else []
            if mmatches:
                status = (
                    "PROVISIONAL_EXACT_ID_LINK"
                    if len(dmatches) == 1 and len(mmatches) == 1
                    else "UNRESOLVED_AMBIGUOUS_EXACT_ID_LINK"
                )
                for mrow in mmatches:
                    emit("PHASE_F", frow["unit_id"], frow["row_id"], drow, mrow, status)
            else:
                emit(
                    "PHASE_F", frow["unit_id"], frow["row_id"], drow, None,
                    "UNRESOLVED_NO_EXACT_MASTER_MATCH",
                    f"{INPUTS[4]}: no exact pflux_row match for "
                    f"{INPUTS[3]}.source_row_ids",
                )
    return sorted(rows, key=lambda x: (
        x["cohort"], x["source_unit_id"], x["source_row_id"],
        x["component_record_id"], x["master_pflux_row"], x["source_record_key"],
    ))


def create_targets(k2, phase_f, k4, phase_d):
    rows = []
    k2_by_id = {r["unit_id"]: r for r in k2}
    k2_ids = set(k2_by_id)
    k4_rows_by_id = defaultdict(list)
    for r in k4:
        if r["unit_id"] in k2_ids:
            k4_rows_by_id[r["unit_id"]].append(r)
    for r in k4:
        if r["unit_id"] not in k2_ids:
            continue
        missing = {}
        values = {
            "cohort": "K2",
            "source_unit_id": r["unit_id"],
            "source_row_id": NOT_APPLICABLE,
            "harvest_key": r["harvest_key"],
            "target_definition": r["target_definition"],
            "source_verdict": r["feasibility_outcome"],
            "multiple_species_key": r["multiple_species_key"],
            "target_evidence_status": "SAVED_K4_EVIDENCE",
            "source_file": source_file(r["_source_name"]),
            "source_record_key": r["_record_key"],
        }
        for field in TARGET_COLS:
            if values.get(field) == "":
                missing[field] = f"{r['_source_name']}: source field for {field} is blank"
        rows.append(make_row(TARGET_COLS, values, missing))

    d_by_unit = defaultdict(list)
    d_by_component_id = defaultdict(list)
    for r in phase_d:
        if r["unit_id"] in k2_ids:
            d_by_unit[r["unit_id"]].append(r)
        d_by_component_id[r["component_record_id"]].append(r)

    def placeholder(cohort, unit_id, row_id, dmatches, source_name, source_key):
        harvest_keys = distinct_nonempty([r["harvest_key"] for r in dmatches])
        if len(harvest_keys) == 1:
            harvest_key = harvest_keys[0]
            key_reason = None
        else:
            harvest_key = UNKNOWN
            key_reason = (
                f"{INPUTS[3]}: placeholder harvest_key has "
                f"{'no' if not harvest_keys else 'multiple'} distinct nonempty keys "
                "across the exact unit_id/component_record_id matches"
            )
        files = [source_name]
        keys = [source_key]
        for dr in dmatches:
            if dr["_source_name"] not in files:
                files.append(dr["_source_name"])
            keys.append(dr["_record_key"])
        missing = {
            "target_definition": (
                f"{INPUTS[5]}: no applicable K4 target row; target definition is unavailable"
            ),
            "source_verdict": (
                f"{INPUTS[5]}: no applicable K4 target verdict; absence is not ineligibility"
            ),
            "multiple_species_key": (
                f"{INPUTS[5]}: no applicable K4 multiple_species_key evidence"
            ),
            "target_evidence_status": (
                f"{INPUTS[5]}: no applicable K4 target evidence is recorded"
            ),
        }
        if key_reason:
            missing["harvest_key"] = key_reason
        values = {
            "cohort": cohort,
            "source_unit_id": unit_id,
            "source_row_id": row_id,
            "harvest_key": harvest_key,
            "target_definition": UNKNOWN,
            "source_verdict": UNKNOWN,
            "multiple_species_key": UNKNOWN,
            "target_evidence_status": UNKNOWN,
            "source_file": json_compact(files),
            "source_record_key": json_compact(keys),
        }
        rows.append(make_row(TARGET_COLS, values, missing))

    for r in k2:
        if r["unit_id"] not in k4_rows_by_id:
            placeholder(
                "K2", r["unit_id"], NOT_APPLICABLE, d_by_unit.get(r["unit_id"], []),
                r["_source_name"], r["_record_key"],
            )
    for r in phase_f:
        placeholder(
            "PHASE_F", r["unit_id"], r["row_id"],
            d_by_component_id.get(r["row_id"], []), r["_source_name"], r["_record_key"],
        )
    return sorted(rows, key=lambda x: (
        x["cohort"], x["source_unit_id"], x["source_row_id"],
        x["target_definition"], x["source_record_key"],
    ))


def create_branches(k2_units, k2_candidates):
    candidates_by_branch = Counter(
        (r["unit_id"], r["collection_role"]) for r in k2_candidates
    )
    rows = []
    for r in k2_units:
        missing = {}
        role = product_role(r["collection_role"])
        if role == UNKNOWN:
            missing["product_role"] = f"{r['_source_name']}: unknown collection_role"
        values = {
            "cohort": "K2",
            "source_unit_id": r["unit_id"],
            "source_row_id": NOT_APPLICABLE,
            "product_role": role,
            "source_role_raw": r["collection_role"],
            "candidate_count": str(candidates_by_branch[(r["unit_id"], r["collection_role"])]),
            "branch_verdict": r["unit_branch_verdict"],
            "chosen_asset_id": r["chosen_asset_id"],
            "chosen_signed_lag_days": r["chosen_signed_lag_days"],
            "source_file": source_file(r["_source_name"]),
            "source_record_key": r["_record_key"],
        }
        for field in ("branch_verdict", "chosen_asset_id", "chosen_signed_lag_days"):
            if values[field] == "":
                missing[field] = f"{r['_source_name']}: source field for {field} is blank"
        rows.append(make_row(BRANCH_COLS, values, missing))
    return sorted(rows, key=lambda x: (
        x["cohort"], x["source_unit_id"], x["product_role"], x["source_record_key"],
    ))


def create_candidates(k2_candidates, k2_units, phase_f):
    units_by_branch = defaultdict(list)
    for r in k2_units:
        units_by_branch[(r["unit_id"], r["collection_role"])].append(r)
    rows = []
    for r in k2_candidates:
        matches = units_by_branch.get((r["unit_id"], r["collection_role"]), [])
        for branch in matches or [None]:
            missing = {}
            branch_verdict = branch["unit_branch_verdict"] if branch else UNKNOWN
            if branch is None:
                missing["branch_verdict"] = (
                    f"{INPUTS[1]}: missing exact (unit_id, collection_role) branch join"
                )
            elif len(matches) > 1:
                branch_verdict = UNKNOWN
                missing["branch_verdict"] = (
                    f"{INPUTS[1]}: ambiguous exact (unit_id, collection_role) branch join"
                )
            role = product_role(r["collection_role"])
            if role == UNKNOWN:
                missing["product_role"] = f"{r['_source_name']}: unknown collection_role"
            selected = r["selected"]
            selection_status = (
                "SAVED_SELECTION" if selected == "YES"
                else "NOT_SELECTED" if selected == "NO"
                else UNKNOWN
            )
            if selection_status == UNKNOWN:
                missing["selection_status"] = f"{r['_source_name']}: selected field is unavailable"
            files, keys = output_locator(*(x for x in (r, branch) if x))
            values = {
                "cohort": "K2",
                "source_unit_id": r["unit_id"],
                "source_row_id": NOT_APPLICABLE,
                "product_role": role,
                "source_role_raw": r["collection_role"],
                "asset_id": r["asset_id"],
                "acquired": r["acquired"],
                "signed_lag_days": r["signed_lag_days"],
                "point_status": r["point_status"],
                "selected": selected,
                "branch_verdict": branch_verdict,
                "selection_status": selection_status,
                "inventory_completeness": "SAVED_SCREEN_ONLY",
                "source_file": files,
                "source_record_key": keys,
            }
            for field in ("asset_id", "acquired", "signed_lag_days", "point_status", "selected"):
                if values[field] == "":
                    missing[field] = f"{r['_source_name']}: source field for {field} is blank"
            rows.append(make_row(CANDIDATE_COLS, values, missing))

    for r in phase_f:
        # Phase F's row provides two saved identifiers, not a neighborhood verdict.
        product = product_role(r["chosen_product_type"])
        for role, raw, asset, acquired, lag, ident_field in (
            (
                product, r["chosen_product_type"], r["chosen_asset_id"],
                r["chosen_acquired"], r["chosen_signed_lag_days"], "chosen_asset_id",
            ),
            (
                "S2_TARGET", NOT_APPLICABLE, r["s2_scene"], UNKNOWN,
                r["s2_signed_lag_days"], "s2_scene",
            ),
        ):
            missing = {
                "point_status": (
                    f"{r['_source_name']}: Phase F does not record a K2 point_status"
                ),
                "branch_verdict": (
                    f"{r['_source_name']}: Phase F has no K2 neighborhood/branch verdict"
                ),
                "inventory_completeness": (
                    f"{r['_source_name']}: archive inventory completeness is not recorded"
                ),
            }
            if not is_known(asset):
                selected, selection_status = UNKNOWN, UNKNOWN
                missing["selected"] = (
                    f"{r['_source_name']}: {ident_field} is absent; no selection is inferred"
                )
                missing["selection_status"] = (
                    f"{r['_source_name']}: {ident_field} is absent; no selection is inferred"
                )
            else:
                selected, selection_status = "YES", "SAVED_SELECTION"
            if role == UNKNOWN:
                missing["product_role"] = (
                    f"{r['_source_name']}: chosen_product_type is blank or unmapped"
                )
            if role == "S2_TARGET":
                missing["acquired"] = (
                    f"{r['_source_name']}: acquired date is not separately recorded for the saved S2 target"
                )
            values = {
                "cohort": "PHASE_F",
                "source_unit_id": r["unit_id"],
                "source_row_id": r["row_id"],
                "product_role": role,
                "source_role_raw": raw,
                "asset_id": asset,
                "acquired": acquired,
                "signed_lag_days": lag,
                "point_status": UNKNOWN,
                "selected": selected,
                "branch_verdict": UNKNOWN,
                "selection_status": selection_status,
                "inventory_completeness": UNKNOWN,
                "source_file": source_file(r["_source_name"]),
                "source_record_key": r["_record_key"],
            }
            for field in ("asset_id", "signed_lag_days"):
                if values[field] == "":
                    missing[field] = f"{r['_source_name']}: source field for {field} is blank"
            rows.append(make_row(CANDIDATE_COLS, values, missing))
    return sorted(rows, key=lambda x: (
        x["cohort"], x["source_unit_id"], x["product_role"],
        x["source_record_key"],
    ))


def create_prior_links(k2, phase_f, h3e, unit_rows):
    rows = []
    unit_by_record = {
        (r["cohort"], r["source_record_key"]): r for r in unit_rows
    }

    def unit_view(r, cohort):
        out = dict(r)
        out["_cohort"] = cohort
        out["_row_sort"] = r["_row_number"]
        out["_unit_id"] = r["unit_id"]
        out["_source_row_id"] = NOT_APPLICABLE if cohort == "K2" else r["row_id"]
        out["_cell"] = r["CELL"] if cohort == "K2" else r["cell"]
        out["_pixel"] = r["s2_cell_id"] if cohort == "K2" else r["s2_location_pixel_id"]
        out["_scene"] = UNKNOWN if cohort == "K2" else (r["s2_scene"] or UNKNOWN)
        out["_date"] = r["harvest_date"]
        out["_key"] = r["_record_key"]
        out["_file"] = r["_source_name"]
        return out

    k2v = [unit_view(r, "K2") for r in k2]
    fv = [unit_view(r, "PHASE_F") for r in phase_f]

    def add(source, linked, link_type, basis, evidence, agreeing, linked_cohort=None,
            linked_unit_id=None, linked_row_id=None, linked_scene=None,
            frame_dates=UNKNOWN, sequence_verdict=UNKNOWN, files_override=None,
            keys_override=None, missing_extra=None):
        files = files_override or [source["_file"], linked["_file"]]
        keys = keys_override or [source["_key"], linked["_key"]]
        missing = dict(missing_extra or {})
        values = {
            "cohort": source["_cohort"],
            "source_unit_id": source["_unit_id"],
            "source_row_id": source["_source_row_id"],
            "link_type": link_type,
            "linked_cohort": linked_cohort or linked["_cohort"],
            "linked_source_unit_id": linked_unit_id if linked_unit_id is not None else linked["_unit_id"],
            "linked_source_row_id": linked_row_id if linked_row_id is not None else linked["_source_row_id"],
            "match_basis": basis,
            "evidence_status": evidence,
            "source_sta": source.get("STA", UNKNOWN) or UNKNOWN,
            "linked_sta": linked.get("STA", UNKNOWN) or UNKNOWN,
            "source_date": source["_date"] or UNKNOWN,
            "linked_date": linked["_date"] or UNKNOWN,
            "source_scene": source["_scene"] or UNKNOWN,
            "linked_scene": linked_scene if linked_scene is not None else linked["_scene"],
            "agreeing_fields": json_compact(sorted(set(agreeing))),
            "saved_sequence_frame_dates": frame_dates,
            "saved_sequence_verdict": sequence_verdict,
            "source_file": json_compact(files),
            "source_record_key": json_compact(keys),
        }
        if evidence == UNKNOWN:
            missing["evidence_status"] = (
                f"{source['_file']} and {linked['_file']}: required match/readiness evidence is missing or ambiguous"
            )
        for field in PRIOR_COLS:
            if values.get(field) == "":
                missing.setdefault(
                    field,
                    f"{source['_file']} and {linked['_file']}: source metadata for {field} is unavailable",
                )
        rows.append(make_row(PRIOR_COLS, values, missing))

    # Cross-cohort exact harvest key.
    exact_fields = ["STA", "_cell", "site", "_date"]
    k_index = defaultdict(list)
    f_index = defaultdict(list)
    for r in k2v:
        key = (r["STA"], r["_cell"], r["SITE"], r["_date"])
        if all(is_known(v) for v in key):
            k_index[key].append(r)
    for r in fv:
        key = (r["STA"], r["_cell"], r["site"], r["_date"])
        if all(is_known(v) for v in key):
            f_index[key].append(r)
    for key in sorted(set(k_index) & set(f_index)):
        for a in k_index[key]:
            for b in f_index[key]:
                add(
                    a, b, "CROSS_EXACT_HARVEST",
                    "exact (STA, cell, site, quadrat, harvest_date)",
                    "SAVED_METADATA_MATCH",
                    ["STA", "cell", "site", "quadrat", "harvest_date"],
                )

    # Cross-cohort same site/quadrat on distinct known dates.
    base_k = defaultdict(list)
    base_f = defaultdict(list)
    for r in k2v:
        key = (r["STA"], r["_cell"], r["SITE"], r["quadrat"])
        if all(is_known(v) for v in key) and is_known(r["_date"]):
            base_k[key].append(r)
    for r in fv:
        key = (r["STA"], r["_cell"], r["site"], r["quadrat"])
        if all(is_known(v) for v in key) and is_known(r["_date"]):
            base_f[key].append(r)
    for key in sorted(set(base_k) & set(base_f)):
        for a in base_k[key]:
            for b in base_f[key]:
                if a["_date"] != b["_date"]:
                    agreeing = ["STA", "cell", "site", "quadrat"]
                    if is_known(a["_scene"]) and a["_scene"] == b["_scene"]:
                        agreeing.append("s2_scene")
                    add(
                        a, b, "CROSS_SITE_QUADRAT_DIFF_DATE",
                        "exact (STA, cell, site, quadrat); distinct known harvest_date",
                        "SAVED_METADATA_MATCH", agreeing,
                    )

    # Cross-cohort exact shared pixel; no scene/date identity is implied.
    pix_k = defaultdict(list)
    pix_f = defaultdict(list)
    for r in k2v:
        key = (r["STA"], r["_pixel"])
        if all(is_known(v) for v in key):
            pix_k[key].append(r)
    for r in fv:
        key = (r["STA"], r["_pixel"])
        if all(is_known(v) for v in key):
            pix_f[key].append(r)
    for key in sorted(set(pix_k) & set(pix_f)):
        for a in pix_k[key]:
            for b in pix_f[key]:
                agreeing = ["STA", "s2_reference_pixel_id"]
                if is_known(a["_date"]) and a["_date"] == b["_date"]:
                    agreeing.append("harvest_date")
                if is_known(b["_scene"]) and is_known(a["_scene"]) and a["_scene"] == b["_scene"]:
                    agreeing.append("s2_scene")
                add(
                    a, b, "CROSS_S2_PIXEL",
                    "exact (STA, s2_reference_pixel_id); no scene/date match implied",
                    "SAVED_METADATA_MATCH", agreeing,
                )

    # One explicit unknown-coordinate-basis record per Phase F row.
    for r in fv:
        missing_link = {
            **r,
            "_cohort": UNKNOWN,
            "_unit_id": UNKNOWN,
            "_source_row_id": UNKNOWN,
            "STA": UNKNOWN,
            "_date": UNKNOWN,
            "_scene": UNKNOWN,
            "_file": r["_file"],
            "_key": UNKNOWN,
        }
        add(
            r, missing_link, "COORD_BASIS_UNKNOWN",
            "Phase F coordinates are not documented; no ID parsing or Cartesian match",
            UNKNOWN, [], linked_cohort=UNKNOWN, linked_unit_id=UNKNOWN,
            linked_row_id=UNKNOWN, linked_scene=UNKNOWN,
            # Linked metadata remains unknown; this row records no coordinate-based match.
            files_override=[r["_file"]], keys_override=[r["_key"]],
            missing_extra={
                "linked_cohort": f"{r['_file']}: no coordinate-based linked record is established",
                "linked_source_unit_id": f"{r['_file']}: no coordinate-based linked unit is established",
                "linked_source_row_id": f"{r['_file']}: no coordinate-based linked row is established",
                "linked_sta": f"{r['_file']}: no coordinate-based linked STA is established",
                "linked_date": f"{r['_file']}: no coordinate-based linked date is established",
                "linked_scene": f"{r['_file']}: no coordinate-based linked scene is established",
            },
        )

    # Exact Phase F to saved H3e sequence evidence.
    h_index = defaultdict(list)
    for h in h3e:
        key = (h["STA"], h["harvest_date"], h["pixel"], h["s2_scene"])
        if all(is_known(v) for v in key):
            h_index[key].append(h)
    for r in fv:
        key = (r["STA"], r["_date"], r["_pixel"], r["s2_scene"])
        matches = h_index.get(key, []) if all(is_known(v) for v in key) else []
        if not matches:
            missing_link = {
                **r,
                "_cohort": "H3E",
                "_unit_id": NOT_APPLICABLE,
                "_source_row_id": UNKNOWN,
                "_date": UNKNOWN,
                "_scene": UNKNOWN,
                "_file": INPUTS[7],
                "_key": UNKNOWN,
            }
            add(
                r, missing_link, "PHASE_F_H3E_SEQUENCE",
                "exact (STA, harvest_date, s2_location_pixel_id, s2_scene)",
                UNKNOWN, [], linked_cohort="H3E", linked_unit_id=NOT_APPLICABLE,
                linked_row_id=UNKNOWN, linked_scene=UNKNOWN,
                frame_dates=UNKNOWN, sequence_verdict=UNKNOWN,
                files_override=[r["_file"], INPUTS[7]],
                keys_override=[r["_key"]],
                missing_extra={
                    "linked_source_row_id": f"{INPUTS[7]}: no exact H3e source row match",
                    "linked_date": f"{INPUTS[7]}: no exact H3e harvest_date match",
                    "linked_sta": f"{INPUTS[7]}: no exact H3e STA match",
                    "linked_scene": f"{INPUTS[7]}: no exact H3e scene match",
                    "saved_sequence_frame_dates": f"{INPUTS[7]}: no exact H3e frame_dates evidence",
                    "saved_sequence_verdict": f"{INPUTS[7]}: no exact H3e verdict evidence",
                },
            )
        else:
            for h in matches:
                h_view = {
                    **r, "_file": h["_source_name"], "_key": h["_record_key"],
                    "_date": h["harvest_date"], "_scene": h["s2_scene"],
                    "_cohort": "H3E", "_unit_id": NOT_APPLICABLE,
                    "_source_row_id": str(h["_row_number"]),
                }
                add(
                    r, h_view, "PHASE_F_H3E_SEQUENCE",
                    "exact (STA, harvest_date, s2_location_pixel_id, s2_scene)",
                    "SAVED_HISTORICAL_SEQUENCE_MATCH" if len(matches) == 1 else UNKNOWN,
                    ["STA", "harvest_date", "s2_location_pixel_id", "s2_scene"],
                    linked_cohort="H3E", linked_unit_id=NOT_APPLICABLE,
                    linked_row_id=str(h["_row_number"]), linked_scene=h["s2_scene"],
                    frame_dates=h["frame_dates"] or UNKNOWN,
                    sequence_verdict=h["verdict"] or UNKNOWN,
                    files_override=[r["_file"], h["_source_name"]],
                    keys_override=[r["_key"], h["_record_key"]],
                    missing_extra=(
                        {
                            "evidence_status": (
                                f"{INPUTS[7]}: multiple exact H3e source rows make the evidence ambiguous"
                            )
                        } if len(matches) != 1 else {}
                    ),
                )

    # K2 cannot inherit H3e readiness from shared/cross-date pixels.
    for r in k2v:
        missing_link = {
            **r,
            "_cohort": "H3E",
            "_unit_id": UNKNOWN,
            "_source_row_id": UNKNOWN,
            "STA": UNKNOWN,
            "_date": UNKNOWN,
            "_scene": UNKNOWN,
            "_file": INPUTS[7],
            "_key": UNKNOWN,
        }
        add(
            r, missing_link, "K2_H3E_READINESS_UNKNOWN",
            "L0 does not establish current K2 SR readiness",
            UNKNOWN, [], linked_cohort="H3E", linked_unit_id=UNKNOWN,
            linked_row_id=UNKNOWN, linked_scene=UNKNOWN,
            files_override=[r["_file"]], keys_override=[r["_key"]],
            missing_extra={
                "linked_source_unit_id": f"{INPUTS[7]}: H3e readiness is not linked to this K2 unit",
                "linked_source_row_id": f"{INPUTS[7]}: cross-date pixel records do not establish readiness",
                "linked_sta": f"{INPUTS[7]}: no unit-specific H3e readiness record exists",
                "linked_date": f"{INPUTS[7]}: no unit-specific H3e readiness date exists",
                "linked_scene": f"{INPUTS[7]}: no unit-specific H3e readiness scene exists",
                "saved_sequence_frame_dates": f"{INPUTS[7]}: readiness evidence is not established for K2",
                "saved_sequence_verdict": f"{INPUTS[7]}: readiness evidence is not established for K2",
            },
        )

    # Within-cohort site/quadrat pairs on distinct dates, ordered by source row.
    for cohort, group in (("K2", k2v), ("PHASE_F", fv)):
        by_base = defaultdict(list)
        for r in group:
            base = (r["STA"], r["_cell"], r.get("SITE", r.get("site")), r["quadrat"])
            if all(is_known(v) for v in base) and is_known(r["_date"]):
                by_base[base].append(r)
        for base, members in by_base.items():
            members = sorted(members, key=lambda x: (x["_row_sort"], x["_key"]))
            for i, a in enumerate(members):
                for b in members[i + 1:]:
                    if a["_date"] == b["_date"]:
                        continue
                    add(
                        a, b, "WITHIN_SITE_QUADRAT_DIFF_DATE",
                        "same (STA, cell, site, quadrat); distinct known harvest_date",
                        "SAVED_METADATA_MATCH", ["STA", "cell", "site", "quadrat"],
                    )
    return sorted(rows, key=lambda x: (
        x["link_type"], x["source_record_key"], x["linked_source_row_id"],
        x["linked_source_unit_id"],
    ))


def make_summary(units, components, targets, branches, candidates, prior):
    rows = []

    def metric(scope, name, value, unit, table, note):
        rows.append({
            "scope": scope, "metric": name, "value": str(value),
            "unit_of_count": unit, "source_table": table, "note": note,
        })

    tables = {
        "units": units, "component_links": components, "target_evidence": targets,
        "branches": branches, "candidates": candidates, "prior_links": prior,
    }
    for name, records in tables.items():
        metric("ALL", f"{name}_records", len(records), "records",
               f"phaseL0_{name}.csv", "Count of saved L0 rows")
        metric("ALL", f"{name}_rows_with_unknown_fields",
               sum(any(v == UNKNOWN for k, v in r.items() if k not in MISSING_COLS) for r in records),
               "records", f"phaseL0_{name}.csv", "Rows containing at least one literal UNKNOWN")
    for cohort in ("K2", "PHASE_F"):
        cohort_units = [r for r in units if r["cohort"] == cohort]
        metric(cohort, "source_units", len(cohort_units), "source units",
               "phaseL0_units.csv", "Unit records retained at source grain")
        keys = {
            r["harvest_key"] for r in components
            if r["cohort"] == cohort and is_known(r["harvest_key"])
        }
        metric(cohort, "distinct_known_harvest_keys", len(keys), "harvest keys",
               "phaseL0_component_links.csv", "Distinct known exact source harvest_key values")
        coord = sum(
            is_known(r["reference_latitude"]) and is_known(r["reference_longitude"])
            for r in cohort_units
        )
        metric(cohort, "units_with_known_coordinate_pair", coord, "source units",
               "phaseL0_units.csv", "Both reference coordinates known; no coordinate certification implied")
        pixels = {
            (r["STA"], r["s2_reference_pixel_id"], r["harvest_date"])
            for r in cohort_units
            if all(is_known(r[f]) for f in ("STA", "s2_reference_pixel_id", "harvest_date"))
        }
        metric(cohort, "distinct_known_pixel_dates", len(pixels), "pixel-dates",
               "phaseL0_units.csv", "Distinct (STA, pixel, harvest_date) records")
    for cohort in ("K2", "PHASE_F"):
        for role in sorted({r["product_role"] for r in candidates if r["cohort"] == cohort}):
            subset = [r for r in candidates if r["cohort"] == cohort and r["product_role"] == role]
            metric(cohort, f"candidate_records_{role}", len(subset), "candidate records",
                   "phaseL0_candidates.csv", "Saved candidate/selection rows; no collapsing by scene or coordinate")
    link_types = sorted({r["link_type"] for r in prior})
    for link_type in link_types:
        subset = [r for r in prior if r["link_type"] == link_type]
        metric("ALL", f"prior_links_{link_type}", len(subset), "link records/pairs",
               "phaseL0_prior_links.csv", "Rows are retained per declared link type")
        metric("ALL", f"prior_links_{link_type}_distinct_source_units",
               len({(r["cohort"], r["source_unit_id"]) for r in subset}),
               "source units", "phaseL0_prior_links.csv", "Distinct source cohort/unit pairs")
        if link_type == "PHASE_F_H3E_SEQUENCE":
            metric("ALL", "distinct_matched_h3e_records",
                   len({r["linked_source_row_id"] for r in subset if is_known(r["linked_source_row_id"])}),
                   "H3e records", "phaseL0_prior_links.csv",
                   "Distinct H3e source rows matched by saved exact keys")
    selected = [
        r for r in branches
        if is_known(r["chosen_asset_id"]) and is_known(r["chosen_signed_lag_days"])
    ]
    for role in ("PS_SR", "PS_TOA"):
        role_rows = [r for r in selected if r["product_role"] == role]
        for lag, count in sorted(Counter(r["chosen_signed_lag_days"] for r in role_rows).items()):
            metric("K2", f"selected_signed_lag_days_{role}_{lag}", count,
                   "selected branch records", "phaseL0_branches.csv",
                   "Saved selected K2 branch lag; signed lag retained verbatim")
        metric("K2", f"selected_signed_lag_records_{role}", len(role_rows),
               "selected branch records", "phaseL0_branches.csv",
               "Branches with both saved chosen asset and signed lag")
    return sorted(rows, key=lambda x: (x["scope"], x["metric"]))


def validation_row(section, check, expected, observed, result, detail):
    return {
        "section": section, "check": check, "expected": str(expected),
        "observed": str(observed), "result": result, "detail": detail,
    }


def inspect_written_csv(name, expected_columns, expected_rows):
    path = ARTIFACT_ROOT / name
    try:
        with path.open("r", encoding="utf-8", newline="") as stream:
            reader = csv.reader(stream)
            header = next(reader)
            count = sum(1 for _ in reader)
        okay = header == expected_columns and count == expected_rows
        detail = (
            f"header_match={header == expected_columns}; "
            f"row_count_match={count == expected_rows}"
        )
        return okay, count, detail
    except Exception as exc:
        return False, "ERROR", f"could not read back output: {type(exc).__name__}: {exc}"


def create_validation(sources, outputs, pre_snapshot, post_snapshot,
                      input_before, input_after, expected_new_names):
    rows = []

    def check(section, name, expected, observed, passed, detail):
        rows.append(validation_row(
            section, name, expected, observed, "PASS" if passed else "FAIL", detail
        ))

    k2, k2_units, k2_cands, phase_d, master, k4, phase_f, h3e = sources
    units, components, targets, branches, candidates, prior = outputs
    check("counts", "K2 roster rows", 42, len(k2), len(k2) == 42,
          f"Source {INPUTS[0]}; source rows retained one per roster row")
    check("counts", "K2 distinct unit IDs", 42, len({r['unit_id'] for r in k2}),
          len({r['unit_id'] for r in k2}) == 42, "Exact source unit_id uniqueness")
    branch_counts = Counter(r["collection_role"] for r in k2_units)
    check("counts", "K2 product branches", "42 SR + 42 TOA",
          f"{branch_counts.get('SR', 0)} SR + {branch_counts.get('TOA', 0)} TOA",
          len(k2_units) == 84 and branch_counts == Counter({"SR": 42, "TOA": 42}),
          "Exact K2 (unit_id, collection_role) branch grain")
    check("counts", "K2 candidate source rows", 163, len(k2_cands),
          len(k2_cands) == 163, "All source candidate rows retained")
    f_ids = [r["row_id"] for r in phase_f]
    check("counts", "Phase F row_id uniqueness", len(phase_f), len(set(f_ids)),
          len(f_ids) == len(set(f_ids)), "Exact Phase F row_id uniqueness")
    check("counts", "K2 unit inventory", 42,
          sum(r["cohort"] == "K2" for r in units),
          sum(r["cohort"] == "K2" for r in units) == 42, "One output row per K2 roster row")
    check("counts", "Phase F unit inventory", 63,
          sum(r["cohort"] == "PHASE_F" for r in units),
          sum(r["cohort"] == "PHASE_F" for r in units) == 63,
          "One output row per Phase F row_id")
    check("counts", "Units total", 105, len(units), len(units) == 105,
          "Expected 42 K2 plus 63 Phase F")
    check("counts", "Component links", 207, len(components),
          len(components) == 207, "Expected 144 K2 plus 63 provisional Phase F")
    check("counts", "Target evidence", 171, len(targets),
          len(targets) == 171, "Expected 99 K4 + 9 K2 placeholders + 63 Phase F placeholders")
    check("counts", "K2 branch inventory", 84, len(branches),
          len(branches) == 84, "All unit/role records, including zero-candidate branches")
    check("counts", "Candidate inventory", 289, len(candidates),
          len(candidates) == 289, "Expected 163 K2 + 63 Phase F PS + 63 Phase F S2")
    k2_ids = {r["unit_id"] for r in k2}
    k2_d = [r for r in phase_d if r["unit_id"] in k2_ids]
    k2_links = [r for r in components if r["cohort"] == "K2"]
    f_links = [r for r in components if r["cohort"] == "PHASE_F"]
    check("joins", "K2 Phase D link rows", 144, len(k2_links),
          len(k2_links) == len(k2_d) == 144,
          "Exact D.unit_id restriction to K2 roster; one row per D/master match")
    f_d_counts = Counter(r["component_record_id"] for r in phase_d)
    f_link_success = [
        r for r in f_links if r["join_status"] == "PROVISIONAL_EXACT_ID_LINK"
    ]
    check("joins", "Phase F exact provisional D-to-master links", 63,
          len(f_link_success),
          len(f_link_success) == 63 and all(f_d_counts[r["source_row_id"]] == 1 for r in f_link_success),
          "Phase F row_id exact component_record_id, then exact source_row_ids == pflux_row")
    k4_applicable = [r for r in k4 if r["unit_id"] in k2_ids]
    check("joins", "Applicable K4 target rows", 99,
          sum(r["source_file"] == INPUTS[5] for r in targets),
          len(k4_applicable) == 99 and sum(r["source_file"] == INPUTS[5] for r in targets) == 99,
          "K4 records restricted to exact K2 unit IDs")
    no_pass_ids = {
        uid for uid in k2_ids
        if not any(r["unit_id"] == uid and r["unit_branch_verdict"] == "PROVISIONAL_PASS"
                   for r in k2_units)
    }
    represented = {
        r["source_unit_id"] for r in branches
        if r["source_unit_id"] in no_pass_ids
    }
    check("scope", "K2 non-passing units retained", 9, len(represented),
          len(no_pass_ids) == 9 and represented == no_pass_ids,
          "No branch pass for these units; all roster units retained regardless of target/asset/S2/SR evidence")
    check("scope", "No neighborhood verdict promoted", "no neighborhood pass",
          sum("NEIGHBORHOOD" in str(r.values()) for r in candidates),
          not any("NEIGHBORHOOD_PASS" in str(r.values()) for r in candidates),
          "Point/branch states remain saved-source statuses; no neighborhood inference")
    check("scope", "No missing link labeled NO_OVERLAP", 0,
          sum(r["evidence_status"] == "NO_OVERLAP" for r in prior),
          not any(r["evidence_status"] == "NO_OVERLAP" for r in prior),
          "Unknown-key gaps remain UNKNOWN/unresolved")
    check("scope", "No target eligibility promoted", "source-only or UNKNOWN",
          "field_target_eligibility excluded from derived inventory",
          not any("ELIGIBLE" in r.get("source_verdict", "") and
                  r.get("target_evidence_status") != "SAVED_K4_EVIDENCE" for r in targets),
          "K4 verdicts copied only; missing K4 rows are not ineligibility")
    rows.append(validation_row(
        "scope", "K4 target evidence scope", "recorded units only",
        f"{len({r['unit_id'] for r in k4 if r['unit_id'] in k2_ids})} K2 units",
        "RECORDED",
        "K4 verdicts are retained only for source-recorded units; absence is not target ineligibility",
    ))
    k2_candidate_keys = [
        r["source_record_key"] for r in candidates if r["cohort"] == "K2"
    ]
    check("source preservation", "K2 candidate row locators", len(k2_cands),
          len(k2_candidate_keys),
          len(k2_candidate_keys) == len(k2_cands) and len(set(k2_candidate_keys)) == len(k2_cands),
          "Candidate rows retained by physical CSV row, not collapsed by scene or coordinate")
    bad_source_keys = 0
    master_ids = {r["pflux_row"] for r in master}
    d_ids = {r["component_record_id"] for r in phase_d}
    for r in components:
        if r["master_pflux_row"] != UNKNOWN and r["master_pflux_row"] not in master_ids:
            bad_source_keys += 1
        if r["component_record_id"] != UNKNOWN and r["component_record_id"] not in d_ids:
            bad_source_keys += 1
    check("source preservation", "Component link keys resolve to named source rows", 0,
          bad_source_keys, bad_source_keys == 0,
          "Every populated D component ID/master pflux row exists in its named source")
    k4_keys = {r["_record_key"] for r in k4_applicable}
    bad_target_keys = sum(
        r["source_file"] == INPUTS[5] and r["source_record_key"] not in k4_keys
        for r in targets
    )
    check("source preservation", "K4 target source locators resolve", 0,
          bad_target_keys, bad_target_keys == 0,
          "Every saved K4 target row retains its exact physical source row locator")
    candidate_source_keys = {r["_record_key"] for r in k2_cands}
    bad_candidate_keys = sum(
        r["cohort"] == "K2"
        and not any(key in r["source_record_key"] for key in candidate_source_keys)
        for r in candidates
    )
    check("source preservation", "K2 candidate source locators resolve", 0,
          bad_candidate_keys, bad_candidate_keys == 0,
          "Every K2 candidate locator maps to a saved candidate row; branch locator retained too")
    ambiguous = sum(r["join_status"].startswith("UNRESOLVED_AMBIGUOUS") for r in components)
    missing_links = sum(r["join_status"].startswith("UNRESOLVED_NO") for r in components)
    rows.append(validation_row(
        "joins", "Duplicate or ambiguous component links", "reported",
        f"ambiguous={ambiguous}; unresolved_missing={missing_links}", "RECORDED",
        f"Retained at source grain; records: {INPUTS[3]}, {INPUTS[4]}, {INPUTS[6]}",
    ))
    for filename, before in input_before.items():
        after = input_after.get(filename)
        unchanged = bool(after and before["sha256"] == after["sha256"] and before["size"] == after["size"])
        check("preservation", f"Read-only input unchanged: {filename}",
              before["sha256"], after["sha256"] if after else "MISSING",
              unchanged, "Hash and size compared before/after; input was not modified")
    changed = [
        name for name, item in pre_snapshot.items()
        if name not in post_snapshot
        or item["sha256"] != post_snapshot[name]["sha256"]
        or item["size"] != post_snapshot[name]["size"]
    ]
    check("preservation", "Pre-existing regular files modified or removed", 0,
          len(changed), len(changed) == 0,
          "Recursive regular-file snapshot; symlinks not followed; "
          + (", ".join(changed[:20]) if changed else "zero changes/removals"))
    new_files = set(post_snapshot) - set(pre_snapshot)
    unexpected = sorted(name for name in new_files if name not in expected_new_names)
    check("preservation", "Unexpected new regular files", 0, len(unexpected),
          not unexpected, "New outputs restricted to planned phaseL0_ files")
    check("preservation", "New output naming", "all phaseL0_",
          len([n for n in new_files if not Path(n).name.startswith("phaseL0_")]),
          all(Path(n).name.startswith("phaseL0_") for n in new_files),
          "All generated artifacts in artifact root use phaseL0_ prefix")
    return rows


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--preflight":
        collisions = [n for n in OUTPUT_NAMES if (ARTIFACT_ROOT / n).exists() or (ARTIFACT_ROOT / n).is_symlink()]
        missing = [n for n in INPUTS if not (ARTIFACT_ROOT / n).is_file()]
        if collisions:
            print("PREFLIGHT_COLLISION " + ", ".join(collisions))
            return 3
        if missing:
            print("PREFLIGHT_MISSING_INPUT " + ", ".join(missing))
            return 4
        for name in INPUTS:
            with (ARTIFACT_ROOT / name).open("r", encoding="utf-8-sig", newline="") as stream:
                header = next(csv.reader(stream))
            missing_columns = sorted(set(SOURCE_COLUMNS[name]) - set(header))
            if missing_columns:
                print(f"PREFLIGHT_SCHEMA_ERROR {name}: {missing_columns}")
                return 5
        print("PREFLIGHT_OK: no output collision; all eight input schemas present; no production performed")
        return 0

    collisions = [n for n in OUTPUT_NAMES if (ARTIFACT_ROOT / n).exists() or (ARTIFACT_ROOT / n).is_symlink()]
    if collisions:
        print("OUTPUT_COLLISION; no files written: " + ", ".join(collisions))
        return 3

    start_utc = datetime.now(timezone.utc).isoformat(timespec="seconds")
    pre_snapshot = regular_snapshot(ARTIFACT_ROOT)
    input_before = {
        name: pre_snapshot.get(name) for name in INPUTS
    }
    script_bytes = Path(__file__).read_bytes()
    protocol_bytes = (STAGE / PROTOCOL_NAME).read_bytes()
    script_hash = hashlib.sha256(script_bytes).hexdigest()
    protocol_hash = hashlib.sha256(protocol_bytes).hexdigest()
    missing_inputs = [name for name, item in input_before.items() if item is None]

    # Only after the pre-existing-file snapshot is captured are the producer and protocol copied.
    write_bytes_exclusive(SCRIPT_NAME, script_bytes)
    write_bytes_exclusive(PROTOCOL_NAME, protocol_bytes)
    manifest_rows = []
    for name in INPUTS:
        item = input_before[name]
        manifest_rows.append({
            "path": str(ARTIFACT_ROOT / name),
            "sha256": item["sha256"] if item else UNKNOWN,
            "size_bytes": str(item["size"]) if item else UNKNOWN,
            "role": "required_read_only_source_csv",
            "availability": "PRESENT" if item else "MISSING",
        })
    manifest_rows.extend([
        {
            "path": str(ARTIFACT_ROOT / SCRIPT_NAME),
            "sha256": script_hash,
            "size_bytes": str(len(script_bytes)),
            "role": "producer_script",
            "availability": "PRESENT",
        },
        {
            "path": str(ARTIFACT_ROOT / PROTOCOL_NAME),
            "sha256": protocol_hash,
            "size_bytes": str(len(protocol_bytes)),
            "role": "standalone_phase_protocol",
            "availability": "PRESENT",
        },
    ])
    write_csv("phaseL0_input_manifest.csv",
              ["path", "sha256", "size_bytes", "role", "availability"], manifest_rows)
    metadata_rows = [
        ("run_started_utc", start_utc),
        ("interpreter", sys.executable),
        ("python_version", sys.version.replace("\n", " ")),
        ("platform", platform.platform()),
        ("dependencies", "Python standard library only; no external packages"),
        ("artifact_root", str(ARTIFACT_ROOT)),
        ("source_inputs", json_compact(INPUTS)),
        ("network_calls", "NONE"),
        ("data_downloads", "NONE"),
        ("processing_scope", "offline saved metadata only; no imagery/pixels/features/GEE/fitting"),
        ("parameters", "RFC-4180 UTF-8 CSV; exact source joins; stable row locators; UNKNOWN for unavailable"),
        ("producer_sha256", script_hash),
        ("protocol_sha256", protocol_hash),
        ("input_hashes_saved_before_processing", "YES"),
        ("preexisting_snapshot_scope", "recursive regular files under artifact root; symlinks and their targets not followed"),
    ]
    write_csv("phaseL0_run_metadata.csv", ["field", "value"],
              [{"field": k, "value": v} for k, v in metadata_rows])
    if missing_inputs:
        print("MISSING_INPUTS; manifest saved; stopping affected inventory: " + ", ".join(missing_inputs))
        write_csv(
            "phaseL0_validation.csv",
            ["section", "check", "expected", "observed", "result", "detail"],
            [validation_row(
                "inputs", "Required input availability", "all eight required source CSVs",
                json_compact(missing_inputs), "FAIL",
                "Missing exact named input path(s); no substitute used; affected inventory stopped",
            )],
        )
        return 4

    sources = [load_selected(name) for name in INPUTS]
    k2, k2_units, k2_candidates, phase_d, master, k4, phase_f, h3e = sources

    units = create_units(k2, phase_f)
    components = create_component_links(k2, phase_f, phase_d, master)
    targets = create_targets(k2, phase_f, k4, phase_d)
    branches = create_branches(k2_units, k2_candidates)
    candidates = create_candidates(k2_candidates, k2_units, phase_f)
    prior = create_prior_links(k2, phase_f, h3e, units)
    summary = make_summary(units, components, targets, branches, candidates, prior)

    write_csv("phaseL0_units.csv", UNIT_COLS + MISSING_COLS, units)
    write_csv("phaseL0_component_links.csv", COMPONENT_COLS + MISSING_COLS, components)
    write_csv("phaseL0_target_evidence.csv", TARGET_COLS + MISSING_COLS, targets)
    write_csv("phaseL0_branches.csv", BRANCH_COLS + MISSING_COLS, branches)
    write_csv("phaseL0_candidates.csv", CANDIDATE_COLS + MISSING_COLS, candidates)
    write_csv("phaseL0_prior_links.csv", PRIOR_COLS + MISSING_COLS, prior)
    write_csv(
        "phaseL0_summary.csv",
        ["scope", "metric", "value", "unit_of_count", "source_table", "note"],
        summary,
    )

    output_schemas = [
        ("phaseL0_units.csv", UNIT_COLS + MISSING_COLS, len(units)),
        ("phaseL0_component_links.csv", COMPONENT_COLS + MISSING_COLS, len(components)),
        ("phaseL0_target_evidence.csv", TARGET_COLS + MISSING_COLS, len(targets)),
        ("phaseL0_branches.csv", BRANCH_COLS + MISSING_COLS, len(branches)),
        ("phaseL0_candidates.csv", CANDIDATE_COLS + MISSING_COLS, len(candidates)),
        ("phaseL0_prior_links.csv", PRIOR_COLS + MISSING_COLS, len(prior)),
        (
            "phaseL0_summary.csv",
            ["scope", "metric", "value", "unit_of_count", "source_table", "note"],
            len(summary),
        ),
        (
            "phaseL0_input_manifest.csv",
            ["path", "sha256", "size_bytes", "role", "availability"],
            len(manifest_rows),
        ),
        ("phaseL0_run_metadata.csv", ["field", "value"], len(metadata_rows)),
    ]
    output_checks = []
    for name, columns, expected_count in output_schemas:
        okay, observed_count, detail = inspect_written_csv(name, columns, expected_count)
        output_checks.append(validation_row(
            "output integrity", f"Read-back schema and row count: {name}",
            f"{len(columns)} columns / {expected_count} rows",
            f"{len(columns)} expected columns / {observed_count} rows",
            "PASS" if okay else "FAIL", detail,
        ))

    # First post-processing checks compare the original snapshot to current regular files.
    post_before_validation = regular_snapshot(ARTIFACT_ROOT)
    input_after = {name: post_before_validation.get(name) for name in INPUTS}
    expected_new_so_far = set(OUTPUT_NAMES) - {
        "phaseL0_validation.csv", "phaseL0_preservation_manifest.csv",
        "phaseL0_output_manifest.csv",
    }
    validations = create_validation(
        sources, (units, components, targets, branches, candidates, prior),
        pre_snapshot, post_before_validation, input_before, input_after,
        expected_new_so_far,
    )
    validations.extend(output_checks)
    write_csv(
        "phaseL0_validation.csv",
        ["section", "check", "expected", "observed", "result", "detail"],
        validations,
    )
    validation_readback = inspect_written_csv(
        "phaseL0_validation.csv",
        ["section", "check", "expected", "observed", "result", "detail"],
        len(validations),
    )

    # Snapshot all completed non-manifest artifacts; manifest files themselves are explicitly
    # excluded from recursive post-snapshot hashing to avoid embedding a self-hash.
    post_snapshot = regular_snapshot(ARTIFACT_ROOT)
    changed_or_removed = [
        name for name, item in pre_snapshot.items()
        if name not in post_snapshot
        or item["sha256"] != post_snapshot[name]["sha256"]
        or item["size"] != post_snapshot[name]["size"]
    ]
    new_regular = set(post_snapshot) - set(pre_snapshot)
    unexpected = sorted(name for name in new_regular if name not in OUTPUT_NAMES)

    preservation_rows = []
    for name in sorted(pre_snapshot):
        before = pre_snapshot[name]
        after = post_snapshot.get(name)
        state = "UNCHANGED" if after and before == after else ("REMOVED" if not after else "MODIFIED")
        preservation_rows.append({
            "path": name,
            "sha256_before": before["sha256"],
            "size_before_bytes": str(before["size"]),
            "sha256_after": after["sha256"] if after else UNKNOWN,
            "size_after_bytes": str(after["size"]) if after else UNKNOWN,
            "status": state,
            "scope_note": "pre-existing regular file; symlinks and their targets excluded",
        })
    for name in sorted(new_regular):
        info = post_snapshot[name]
        preservation_rows.append({
            "path": name,
            "sha256_before": NOT_APPLICABLE,
            "size_before_bytes": NOT_APPLICABLE,
            "sha256_after": info["sha256"],
            "size_after_bytes": str(info["size"]),
            "status": "EXPECTED_NEW_PHASEL0_OUTPUT" if name in OUTPUT_NAMES else "UNEXPECTED_NEW_FILE",
            "scope_note": "new regular file; generated only with phaseL0_ prefix",
        })
    preservation_rows.append({
        "path": "phaseL0_preservation_manifest.csv",
        "sha256_before": NOT_APPLICABLE,
        "size_before_bytes": NOT_APPLICABLE,
        "sha256_after": "NOT_COMPUTED_SELF_HASH",
        "size_after_bytes": UNKNOWN,
        "status": "SELF_HASH_NOT_EMBEDDED",
        "scope_note": "created after preservation snapshot; its own hash is reported externally",
    })
    write_csv(
        "phaseL0_preservation_manifest.csv",
        ["path", "sha256_before", "size_before_bytes", "sha256_after",
         "size_after_bytes", "status", "scope_note"],
        preservation_rows,
    )

    # Output manifest hashes each output except itself; no self-hash is embedded.
    output_rows = []
    for name in OUTPUT_NAMES:
        path = ARTIFACT_ROOT / name
        if name == "phaseL0_output_manifest.csv":
            output_rows.append({
                "path": str(path), "sha256": "NOT_COMPUTED_SELF_HASH",
                "size_bytes": UNKNOWN, "role": "output_manifest",
                "availability": "SELF_HASH_NOT_EMBEDDED",
            })
        else:
            output_rows.append({
                "path": str(path),
                "sha256": sha256_file(path) if path.is_file() else UNKNOWN,
                "size_bytes": str(path.stat().st_size) if path.is_file() else UNKNOWN,
                "role": "phaseL0_output",
                "availability": "PRESENT" if path.is_file() else "MISSING",
            })
    write_csv(
        "phaseL0_output_manifest.csv",
        ["path", "sha256", "size_bytes", "role", "availability"],
        output_rows,
    )

    # Verify produced outputs, preservation, and source hashes after all writes.
    final_snapshot = regular_snapshot(ARTIFACT_ROOT)
    all_new_paths = set(final_snapshot) - set(pre_snapshot)
    changed_or_removed = [
        name for name, item in pre_snapshot.items()
        if name not in final_snapshot
        or item["sha256"] != final_snapshot[name]["sha256"]
        or item["size"] != final_snapshot[name]["size"]
    ]
    unexpected = sorted(name for name in all_new_paths if name not in OUTPUT_NAMES)
    nonprefix_new = sorted(n for n in all_new_paths if not Path(n).name.startswith("phaseL0_"))
    inputs_final = {name: final_snapshot.get(name) for name in INPUTS}
    input_changes = [
        name for name, before in input_before.items()
        if not before or not inputs_final.get(name)
        or before["sha256"] != inputs_final[name]["sha256"]
        or before["size"] != inputs_final[name]["size"]
    ]
    file_failures = [
        name for name in OUTPUT_NAMES
        if not (ARTIFACT_ROOT / name).is_file()
    ]
    if not validation_readback[0]:
        file_failures.append("phaseL0_validation.csv:read-back")
    if sha256_file(ARTIFACT_ROOT / SCRIPT_NAME) != script_hash:
        file_failures.append("phaseL0_producer.py:copy-hash")
    if sha256_file(ARTIFACT_ROOT / PROTOCOL_NAME) != protocol_hash:
        file_failures.append("phaseL0_protocol.md:copy-hash")
    preservation_readback = inspect_written_csv(
        "phaseL0_preservation_manifest.csv",
        ["path", "sha256_before", "size_before_bytes", "sha256_after",
         "size_after_bytes", "status", "scope_note"],
        len(preservation_rows),
    )
    output_manifest_readback = inspect_written_csv(
        "phaseL0_output_manifest.csv",
        ["path", "sha256", "size_bytes", "role", "availability"],
        len(OUTPUT_NAMES),
    )
    if not preservation_readback[0]:
        file_failures.append("phaseL0_preservation_manifest.csv:read-back")
    if not output_manifest_readback[0]:
        file_failures.append("phaseL0_output_manifest.csv:read-back")
    fatal = bool(changed_or_removed or unexpected or nonprefix_new or input_changes or file_failures)
    print(json.dumps({
        "status": "FAIL" if fatal or any(r["result"] == "FAIL" for r in validations) else "PASS",
        "run_started_utc": start_utc,
        "counts": {
            "units": len(units), "component_links": len(components),
            "target_evidence": len(targets), "branches": len(branches),
            "candidates": len(candidates), "prior_links": len(prior),
        },
        "changed_or_removed_preexisting": changed_or_removed,
        "unexpected_new_files": unexpected,
        "nonprefix_new_files": nonprefix_new,
        "input_changes": input_changes,
        "missing_output_files": file_failures,
        "output_hashes": {
            name: sha256_file(ARTIFACT_ROOT / name)
            for name in OUTPUT_NAMES if name != "phaseL0_output_manifest.csv"
            and (ARTIFACT_ROOT / name).is_file()
        },
        "output_manifest_sha256": sha256_file(ARTIFACT_ROOT / "phaseL0_output_manifest.csv"),
    }, ensure_ascii=False, sort_keys=True))
    return 1 if fatal or any(r["result"] == "FAIL" for r in validations) else 0


if __name__ == "__main__":
    raise SystemExit(main())
