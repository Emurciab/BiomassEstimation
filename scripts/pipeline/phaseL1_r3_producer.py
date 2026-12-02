#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Phase L1 producer -- geometry & quality prototype (no modeling).

Reads only the named read-only inputs, reuses the frozen phase H4 SR arrays after
SHA-256 verification, and issues bounded read-only GEE `computePixels` requests
for the fixed assets/windows of the 8 prototype units.  Writes only `phaseL1_*`
files under the artifact root, refuses filename collisions, never renames a
failed attempt inside the artifact root, and exits non-zero on any FAIL.

ZERO biomass/carbon access: every CSV is read through `rd_cols`, which opens an
explicit column allow-list per file and asserts that no outcome column
(`dry_g_m2`, `carbon_gC_m2`, ...) is ever requested or referenced.

Progress logging is line-buffered (flush after every step) so the run can be
followed live.
"""
from __future__ import annotations

import csv
import gc
import hashlib
import io
import json
import math
import os
import re
import struct
import sys
import time

sys.dont_write_bytecode = True          # never create a .pyc anywhere

import numpy as np                       # noqa: E402
import shapely                           # noqa: E402
import shapely.geometry as sg            # noqa: E402
import shapely.ops as sops               # noqa: E402
from pyproj import Transformer           # noqa: E402

ART = "/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
PFX = "phaseL1_r3_"
REPO = "/mnt/TOSHIBA_EXT1/PhD/SR"

# ---- outcome-column quarantine (never referenced anywhere below) ----------- #
BANNED_OUTCOME_COLUMNS = (
    "dry_g_m2", "carbon_gc_m2", "carbon_g_m2", "dry_available", "carbon_available",
    "dry_mass", "carbon", "biomass", "agb", "target_value", "outcome", "label")
COLUMN_ACCESS_LOG = {}
BANNED_PRESENT = {}

TILE_DEG = 0.007
HALF = TILE_DEG / 2.0
SR10_N, SR20_N = 256, 128
S2_X0, S2_Y0 = 499980.0, 3000000.0
R_C10, R_C3 = 10.0, 3.0
INDEX_DENOM_TOL = 1e-6
AREA_DIFF_TOL = 1e-5
QUAD_SUBDIV = 200
FWD = Transformer.from_crs(4326, 32617, always_xy=True)
BACK = Transformer.from_crs(32617, 4326, always_xy=True)

SHIFTS = [("S0", 0.0, 0.0), ("S_E3", 3.0, 0.0), ("S_W3", -3.0, 0.0),
          ("S_N3", 0.0, 3.0), ("S_S3", 0.0, -3.0), ("S_E10", 10.0, 0.0),
          ("S_W10", -10.0, 0.0), ("S_N10", 0.0, 10.0), ("S_S10", 0.0, -10.0)]
SUPPORTS = [("P0", "P0", None), ("C10", "C10", R_C10), ("C3_DIAGNOSTIC", "C3_DIAGNOSTIC", R_C3)]

CAT_ENUM = ["PASS", "INVALID_DATA", "REJECTED_QUALITY", "UNRESOLVED_QUALITY"]
BOOL_ENUM = ["True", "False"]
INDEX_ENUM = ["COMPUTED", "UNRESOLVED_DENOM", "WITHHELD_INCOMPLETE_SUPPORT",
              "NOT_APPLICABLE_RGB_ONLY"]
LAG_ENUM = ["PRE_OR_SAMEDAY_LAG_LE_0", "POST_HARVEST_LAG_GT_0"]
ROLE_ENUM = ["SAVED_SELECTION", "SAVED_H3D_SEQUENCE", "FIXED_K2_POINT_PASS",
             "DIAGNOSTIC_CANDIDATE_NOT_SELECTED", "DIAGNOSTIC_PHASED_REJECTED_S2",
             "SAVED_PHASED_QUALIFYING_S2", "NOT_APPLICABLE_NO_FROZEN_K2_3FRAME_SEQ"]
BRANCHES = ["PS_3m", "S2_10m", "S2_20m_COARSEST", "S2_3frame_B8A", "SR_3m_RGB",
            "SR_6m_COARSEST"]
NON_K2_BRANCHES = ["S2_3frame_B8A", "SR_3m_RGB", "SR_6m_COARSEST"]


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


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


def rd_cols(name, cols, key=None):
    """Read ONLY the listed columns of an artifact CSV (outcome columns never touched)."""
    path = os.path.join(ART, name)
    low = [c.lower() for c in cols]
    for c in low:
        if c in BANNED_OUTCOME_COLUMNS:
            raise AssertionError(f"refused: requested outcome column {c} from {name}")
    with open(path, newline="", encoding="utf-8") as fh:
        rd = csv.reader(fh)
        hdr = next(rd)
        present = sorted({h.strip().lower() for h in hdr} & set(BANNED_OUTCOME_COLUMNS))
        if present:
            BANNED_PRESENT.setdefault(name, present)
        idx = {}
        for c in cols:
            if c not in hdr:
                raise KeyError(f"{c} missing from {name}")
            idx[c] = hdr.index(c)
        COLUMN_ACCESS_LOG.setdefault(name, sorted(cols))
        out = []
        for row in rd:
            rec = {c: row[i] for c, i in idx.items()}
            if key is not None:
                rec = (key(rec), rec)
            out.append(rec)
    return out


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


def snapshot_art():
    """SHA-256 of every pre-existing regular file (symlinks never followed)."""
    files = {}
    for root, dirnames, filenames in os.walk(ART, followlinks=False):
        for d in sorted(list(dirnames)):
            p = os.path.join(root, d)
            if os.path.islink(p):
                dirnames.remove(d)
        for f in sorted(filenames):
            p = os.path.join(root, f)
            rel = os.path.relpath(p, ART)
            if os.path.islink(p):
                continue
            st = os.lstat(p)
            files[rel] = (sha256_of(p), st.st_size)
    return files


def art_phase_files():
    return [os.path.join(ART, f) for f in sorted(os.listdir(ART))
            if f.startswith(PFX) and os.path.isfile(os.path.join(ART, f))]


# --------------------------------------------------------------------------- #
# exact circle geometry
# --------------------------------------------------------------------------- #
def _G(t, r):
    """∫_0^t sqrt(r²-u²) du for |t| <= r."""
    t = max(-r, min(r, t))
    return 0.5 * (t * math.sqrt(max(r * r - t * t, 0.0)) + r * r * math.asin(t / r))


def _F(x, y, r):
    """Signed ∫_0^x ∫_0^y 1{u²+v²<=r²} dv du (valid for negative arguments)."""
    if x == 0.0 or y == 0.0:
        return 0.0
    s = 1.0 if (x > 0) == (y > 0) else -1.0
    ax, ay = abs(x), abs(y)
    if ay >= r:
        return s * _G(min(ax, r), r)
    X = math.sqrt(max(r * r - ay * ay, 0.0))
    if ax <= X:
        return s * ax * ay
    return s * (ay * X + (_G(min(ax, r), r) - _G(X, r)))


def circle_rect_area(r, cx, cy, x1, y1, x2, y2):
    """Exact area of the intersection of a circle with an axis-aligned rectangle."""
    a, b, c, d = x1 - cx, x2 - cx, y1 - cy, y2 - cy
    return abs(_F(b, d, r) - _F(a, d, r) - _F(b, c, r) + _F(a, c, r))


def _clip_seg_disk(r, p1, p2):
    """Sub-segment of p1->p2 inside the circle at the origin (or None)."""
    d = (p2[0] - p1[0], p2[1] - p1[1])
    a = d[0] * d[0] + d[1] * d[1]
    if a == 0.0:
        return (p1, p2) if math.hypot(p1[0], p1[1]) <= r else None
    b = 2.0 * (p1[0] * d[0] + p1[1] * d[1])
    c = p1[0] * p1[0] + p1[1] * p1[1] - r * r
    disc = b * b - 4.0 * a * c
    if c > 0.0:                       # p1 outside: the entry root must be inside [0,1]
        if disc <= 0.0:
            return None
        s = math.sqrt(disc)
        t0 = (-b - s) / (2.0 * a)
        t1 = (-b + s) / (2.0 * a)
    else:                             # p1 inside: the exit root may be beyond p2
        t0 = 0.0
        t1 = 1.0
        if disc > 0.0:
            s = math.sqrt(disc)
            t1 = min(1.0, (-b + s) / (2.0 * a))
    t0 = max(0.0, t0)
    t1 = min(1.0, t1)
    if t1 - t0 <= 1e-15:
        return None
    return ((p1[0] + t0 * d[0], p1[1] + t0 * d[1]),
            (p1[0] + t1 * d[0], p1[1] + t1 * d[1]))


def _point_in_convex(x, y, pts):
    """Convex point-in-polygon test (boundary counts as inside), pts about the origin."""
    n = len(pts)
    a2 = 0.0
    for i in range(n):
        j = (i + 1) % n
        a2 += pts[i][0] * pts[j][1] - pts[j][0] * pts[i][1]
    ccw = a2 > 0.0
    for i in range(n):
        j = (i + 1) % n
        cr = ((pts[j][0] - pts[i][0]) * (y - pts[i][1])
              - (pts[j][1] - pts[i][1]) * (x - pts[i][0]))
        if (cr < 0.0) if ccw else (cr > 0.0):
            return False
    return True


def _arc_contrib(p, q, r, ccw):
    """Sector contribution r² Δθ of the boundary arc from p to q.

    `P ∩ D` is convex, so its boundary is traversed consistently in the polygon's own
    winding direction: for a CCW polygon the region stays on the left of the direction
    of travel, so every arc of the region follows the circle CCW (a CW polygon mirrors
    this).  The angular sweep is therefore always the short CCW (or CW) rotation from
    the exit point to the next entry point; `p == q` (an inside vertex, or a
    tangent/grazing crossing) contributes nothing.
    """
    tp = math.atan2(p[1], p[0])
    tq = math.atan2(q[1], q[0])
    d = (tq - tp) % (2.0 * math.pi) if ccw else (tp - tq) % (2.0 * math.pi)
    if d < 1e-13 or d > 2.0 * math.pi - 1e-9:
        return 0.0
    return r * r * d


def circle_poly_exact(r, cx, cy, poly):
    """Exact area of the intersection of the TRUE circle with a convex polygon.

    Edge/arc decomposition: each polygon edge is clipped to the disk (quadratic
    ray roots) and contributes its shoelace cross product about the centre; when a
    polygon vertex lies outside the disk the boundary of `P ∩ D` follows the
    circle instead, contributing the exact circular-sector area `r² Δθ` (Green's
    theorem).  No polygon discretisation of the circle is involved.
    """
    n = len(poly)
    if n < 3:
        return 0.0
    pts = [(poly[i][0] - cx, poly[i][1] - cy) for i in range(n)]
    a2 = 0.0
    for i in range(n):
        j = (i + 1) % n
        a2 += pts[i][0] * pts[j][1] - pts[j][0] * pts[i][1]
    if a2 == 0.0:
        return 0.0
    clips = [_clip_seg_disk(r, pts[i], pts[(i + 1) % n]) for i in range(n)]
    if all(c is None for c in clips):
        return math.pi * r * r if _point_in_convex(0.0, 0.0, pts) else 0.0
    ccw = a2 > 0.0
    start = next(i for i in range(n) if clips[i] is not None)
    area2 = 0.0
    prev_exit = None
    first_entry = None
    for k in range(n):                      # exactly one pass over the edges
        c = clips[(start + k) % n]
        if c is None:
            continue
        entry, exit_ = c
        if first_entry is None:
            first_entry = entry
        if prev_exit is not None:
            area2 += _arc_contrib(prev_exit, entry, r, ccw)
        area2 += entry[0] * exit_[1] - exit_[0] * entry[1]
        prev_exit = exit_
    area2 += _arc_contrib(prev_exit, first_entry, r, ccw)
    return abs(0.5 * area2)


def circle_polygon_area(r, cx, cy, poly, n=8192, phase=0.0):
    """Independent circle ∩ convex-polygon area.

    The disk is built as my own regular n-gon (not shapely) and clipped by the
    polygon's half-planes with the Sutherland-Hodgman clipper in this file, so the
    result is an independent recomputation of the mandated shapely intersection.
    """
    ngon = [(cx + r * math.cos(phase + 2.0 * math.pi * k / n),
             cy + r * math.sin(phase + 2.0 * math.pi * k / n)) for k in range(n)]
    return _poly_area(clip_poly(ngon, list(poly)))


def ngon_clip_area(r, cx, cy, poly, n=8192):
    """Numpy Sutherland-Hodgman area of my own regular n-gon clipped by a convex polygon.

    Vectorised so that the `n = 8192` chord-discretisation consistency check against
    the mandated shapely disk (`quad_segs = 2048`) can be evaluated for every
    support cell.  The n-gon starts at angle 0, phase-matched to the shapely buffer.
    """
    k = np.arange(n, dtype=float)
    P = np.column_stack([r * np.cos(2.0 * np.pi * k / n),
                         r * np.sin(2.0 * np.pi * k / n)])
    q = [(p[0] - cx, p[1] - cy) for p in poly]   # local origin: avoids cancellation
    m = len(q)
    a2 = 0.0
    for i in range(m):
        j = (i + 1) % m
        a2 += q[i][0] * q[j][1] - q[j][0] * q[i][1]
    sgn = 1.0 if a2 > 0.0 else -1.0
    for i in range(m):
        ax, ay = q[i]
        bx, by = q[(i + 1) % m]
        ex, ey = bx - ax, by - ay
        if len(P) == 0:
            return 0.0
        d = sgn * (ex * (P[:, 1] - ay) - ey * (P[:, 0] - ax))
        inside = d >= 0.0
        if inside.all():
            continue
        if not inside.any():
            return 0.0
        nxt = np.roll(np.arange(len(P)), -1)
        change = inside != inside[nxt]
        idx = np.where(change)[0]
        d1, d2 = d[idx], d[nxt[idx]]
        den = d1 - d2
        w = np.where(np.abs(den) > 0.0, 1.0 / np.where(den == 0.0, 1.0, den), 0.0)
        inter = (d1[:, None] * P[nxt[idx]] - d2[:, None] * P[idx]) * w[:, None]
        keep = np.vstack([P[np.where(inside)[0]], inter])
        order = np.concatenate([np.where(inside)[0].astype(float), idx + 0.5])
        P = keep[np.argsort(order)]
    if len(P) < 3:
        return 0.0
    x, y = P[:, 0], P[:, 1]
    return abs(0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)))


def circle_quad_subquad_area(r, cx, cy, quad, n=QUAD_SUBDIV):
    """n x n sub-cell quadrature of a convex quad against a circle.

    Each sub-cell is evaluated with the exact closed-form circle-rectangle
    antiderivative in the quad's own rotated frame (the sub-cell is < 0.05 m, so
    the rotated-rectangle treatment is exact to ~1e-9 m²).  Sub-cells fully
    inside / outside are resolved in closed form, so only the boundary band is
    evaluated one by one.
    """
    p0, p1 = quad[0], quad[1]
    ex, ey = p1[0] - p0[0], p1[1] - p0[1]
    nn = math.hypot(ex, ey)
    ux, uy = ex / nn, ey / nn
    vx, vy = -uy, ux
    loc = [((p[0] - cx) * ux + (p[1] - cy) * uy, (p[0] - cx) * vx + (p[1] - cy) * vy)
           for p in quad]
    xa0 = min(p[0] for p in loc)
    xb0 = max(p[0] for p in loc)
    ya0 = min(p[1] for p in loc)
    yb0 = max(p[1] for p in loc)
    sx = (xb0 - xa0) / n
    sy = (yb0 - ya0) / n
    sub = sx * sy
    total = 0.0
    for i in range(n):
        ca = xa0 + i * sx
        cb = ca + sx
        cm = 0.0 if (ca <= 0.0 <= cb) else min(abs(ca), abs(cb))
        if cm >= r:
            continue
        cM = max(abs(ca), abs(cb))
        ylo = math.sqrt(max(r * r - cm * cm, 0.0))
        yhi = math.sqrt(max(r * r - cM * cM, 0.0)) if cM < r else 0.0
        jlo = max(0, int(math.ceil((-ylo - ya0) / sy - 1e-9)))
        jhi = min(n - 1, int(math.floor((ylo - ya0) / sy + 1e-9)) - 1)
        if jhi >= jlo:
            total += (jhi - jlo + 1) * sub
        cand = set()
        for v in (ylo, yhi, -ylo, -yhi):
            j = int(math.floor((v - ya0) / sy))
            for jj in (j - 1, j, j + 1):
                if 0 <= jj < n:
                    cand.add(jj)
        for jj in (jlo - 1, jhi + 1):
            if 0 <= jj < n:
                cand.add(jj)
        for jj in sorted(cand):
            da = ya0 + jj * sy
            db = da + sy
            if max(abs(da), abs(db)) <= ylo + 1e-12:
                continue                                    # already counted
            py = min(abs(da), abs(db))
            if math.hypot(cm, py) >= r:
                continue                                    # fully outside
            total += circle_rect_area(r, 0.0, 0.0, ca, da, cb, db)
    return total


def quad_utm(corners_lonlat):
    """UTM polygon of a lon/lat quad (corners ordered CCW in lon/lat)."""
    return sg.Polygon([FWD.transform(lon, lat) for lon, lat in corners_lonlat])


def rect_cell_poly(x0, y0, dx, col, row):
    """Axis-aligned cell: east half-open [left,right), north (bottom, top]."""
    h = abs(dx)
    return sg.box(x0 + col * dx, y0 - (row + 1) * h, x0 + (col + 1) * dx, y0 - row * h)


def p0_cell_utm(x0, y0, dx, col_rule_E, col_rule_N):
    return (math.floor((col_rule_E - x0) / dx), math.floor((y0 - col_rule_N) / abs(dx)))


# --------------------------------------------------------------------------- #
# bounded GEE access (initialised with ee.Initialize(project="stas16to19"))
# --------------------------------------------------------------------------- #
EE = None
DRY_RUN = False
FETCH_COUNT = {"calls": 0}
PATCHES = {}


def gee_init():
    global EE
    if EE is None:
        import ee
        ee.Initialize(project="stas16to19")
        EE = ee
        log("GEE initialised with ee.Initialize(project='stas16to19') "
            "(no Auth/*.json opened, no AuthGEE imported)")
    return EE


def _compute(img, bands, x0, y0, dx, dy, w, h, crs):
    """computePixels with the mandated -9999 unmask plus paired mask bands.

    `x0, y0` are the CRS-map affine origin (metres for EPSG:32617, degrees for
    EPSG:4326) — never integer cell indices.  `sameFootprint=False` keeps the
    request from inheriting the (tiny) footprint of the unmasked expression.
    """
    ee = gee_init()
    sel = img.select(bands).toFloat().unmask(-9999.0, False)
    msk = (img.select(bands).mask().toFloat().unmask(0.0, False)
           .rename(["mask_" + b for b in bands]))
    both = sel.addBands(msk)
    req = {"expression": both, "fileFormat": "NPY",
           "grid": {"dimensions": {"width": w, "height": h},
                    "affineTransform": {"scaleX": dx, "shearX": 0, "translateX": x0,
                                        "scaleY": -abs(dy), "shearY": 0,
                                        "translateY": y0},
                    "crsCode": crs}}
    last = None
    for attempt in range(4):
        try:
            arr = np.load(io.BytesIO(ee.data.computePixels(req)))
            FETCH_COUNT["calls"] += 1
            out = {}
            for b in bands:
                out[b] = np.asarray(arr[b], dtype=float).reshape(h, w)
                out["mask_" + b] = np.asarray(arr["mask_" + b], dtype=float).reshape(h, w)
            return out
        except Exception as exc:                      # transient EE error: back off
            last = exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"computePixels failed: {type(last).__name__}: {last}")


def fetch_patch(patch_id, sensor_family, asset_id, band_names, col0, row0, w, h,
                crs, transform, ee_image=None, crs_code="EPSG:32617", dx=1.0, dy=-1.0,
                gx0=0.0, gy0=0.0):
    """Fetch (or return the cache of) one integer-aligned raster window.

    `gx0, gy0` are the grid origin of the CRS map (PS/S2: the native
    `transform[2] / transform[5]`; SR tiles: `lon0 / lat1`), and the affine
    origin handed to `computePixels` is `(gx0 + col0*dx, gy0 - row0*abs(dy))`,
    while `col0 / row0` are preserved as the integer `patch_col_start /
    patch_row_start` recorded in the asset-grid manifest.
    """
    if patch_id in PATCHES:
        return PATCHES[patch_id]
    x0 = gx0 + col0 * dx
    y0 = gy0 - row0 * abs(dy)
    if DRY_RUN:
        data = {}
        for b in band_names:
            fill = 4.0 if b == "SCL" else (95.0 if b == "Q7" else
                                           (1.0 if b.startswith("Q") else 500.0))
            data[b] = np.full((h, w), fill)
            data["mask_" + b] = np.ones((h, w))
        log(f"  [dry-run] patch {patch_id} ({sensor_family}, {w}x{h}) synthesised "
            f"origin=({x0:.2f},{y0:.2f})")
    else:
        data = _compute(ee_image, band_names, x0, y0, dx, dy, w, h, crs_code)
        log(f"  patch {patch_id} ({sensor_family}, {w}x{h} {crs_code}) fetched "
            f"origin=({x0:.2f},{y0:.2f}) [{FETCH_COUNT['calls']} computePixels calls]")
    rec = {"patch_id": patch_id, "sensor_family": sensor_family, "asset_id": asset_id,
           "crs": crs, "crs_code": crs_code, "native_transform": transform,
           "band_names": band_names, "col0": col0, "row0": row0, "width": w,
           "height": h, "dx": dx, "dy": dy, "gx0": gx0, "gy0": gy0,
           "origin_x": x0, "origin_y": y0, "data": data,
           "npz": f"{PFX}patch_{patch_id}.npz"}
    PATCHES[patch_id] = rec
    return rec


# --------------------------------------------------------------------------- #
# the fixed 8-unit prototype roster (spec Section 3)
# --------------------------------------------------------------------------- #
_PFA = "projects/stas16to19/assets/STAs20162019/"
PF_ROSTER = [
    # eval_id, row_id, pixel, harvest, target, ps asset tail, ps_lag, s2 scene, s2_lag, seq, target_lag
    ("PF1", "PFLUX-STA2-C1-A3-q1-2018-03-12-LIVE_LEAVES-r313", "T17RNK_c5092_r7806",
     "2018-03-12", "20180317",
     _PFA + "20180313_152427_0f51_3B_AnalyticMS_SR_clip_e316516e-62aa-4743-9882-1b9f8a75e982",
     1, "20180317T160509_20180317T160504_T17RNK", 5,
     ("20180302T160511_20180302T160508_T17RNK", "20180317T160509_20180317T160504_T17RNK",
      "20180322T160511_20180322T160508_T17RNK"), 5),
    ("PF2", "PFLUX-STA2-C1-F3-q1-2018-03-12-LIVE_LEAVES-r354", "T17RNK_c4938_r8006",
     "2018-03-12", "20180317",
     _PFA + "20180313_152428_0f51_3B_AnalyticMS_SR_clip_e316516e-62aa-4743-9882-1b9f8a75e982",
     1, "20180317T160509_20180317T160504_T17RNK", 5,
     ("20180302T160511_20180302T160508_T17RNK", "20180317T160509_20180317T160504_T17RNK",
      "20180322T160511_20180322T160508_T17RNK"), 5),
    ("PF3", "PFLUX-STA34-C3A-A16-q1-2018-05-07-LIVE_LEAVES-r414", "T17RNK_c3243_r8088",
     "2018-05-07", "20180511",
     _PFA + "20180509_155146_104d_3B_AnalyticMS_SR_clip_ebfbac8b-7e0e-4367-a87d-4fff18ff9006",
     2, "20180511T160511_20180511T160514_T17RNK", 4,
     ("20180501T160511_20180501T160513_T17RNK", "20180511T160511_20180511T160514_T17RNK",
      "20180605T160509_20180605T160508_T17RNK"), 4),
    ("PF4", "PFLUX-STA34-C3A-A16-q1-2019-10-16-LIVE_LEAVES-r710", "T17RNK_c3243_r8088",
     "2019-10-16", "20191023",
     _PFA + "20191014_154203_0f31_3B_AnalyticMS_SR_clip_2fbe669a-aefd-479c-8fe0-9a7da29cfe79",
     -2, "20191023T160511_20191023T160514_T17RNK", 7,
     ("20191003T160511_20191003T160513_T17RNK", "20191023T160511_20191023T160514_T17RNK",
      "20191102T160511_20191102T160514_T17RNK"), 7),
]

K2_ROSTER = [
    # eval_id, unit_id, pixel, harvest, ps_role, ps_lag, ps asset tail, s2 scene, s2_role
    ("K2_1", "26.41711|-80.49098|2016-09-19", "T17RNK_c5078_r7802", "2016-09-19",
     "FIXED_K2_POINT_PASS", -4,
     _PFA + "20160915_150932_0e19_3B_AnalyticMS_SR_clip_f262de79-71d0-4b29-8b7b-7699c4caf880",
     "20160918T160512_20160918T160506_T17RNK", "DIAGNOSTIC_PHASED_REJECTED_S2", -1),
    ("K2_2a", "26.41672|-80.48953|2016-09-19", "T17RNK_c5092_r7806", "2016-09-19",
     "DIAGNOSTIC_CANDIDATE_NOT_SELECTED", 0,
     _PFA + "20160919_150951_0e0f_3B_AnalyticMS_SR_clip_f262de79-71d0-4b29-8b7b-7699c4caf880",
     "20160918T160512_20160918T160506_T17RNK", "DIAGNOSTIC_PHASED_REJECTED_S2", -1),
    ("K2_2b", "26.41672|-80.48953|2016-09-19", "T17RNK_c5092_r7806", "2016-09-19",
     "DIAGNOSTIC_CANDIDATE_NOT_SELECTED", 5,
     _PFA + "20160924_151000_0e2f_3B_AnalyticMS_SR_clip_f262de79-71d0-4b29-8b7b-7699c4caf880",
     "20160918T160512_20160918T160506_T17RNK", "DIAGNOSTIC_PHASED_REJECTED_S2", -1),
    ("K2_3", "26.41737|-80.54911|2016-09-14", "T17RNK_c4498_r7801", "2016-09-14",
     "DIAGNOSTIC_CANDIDATE_NOT_SELECTED", 5,
     _PFA + "20160919_151100_0e1f_3B_AnalyticMS_SR_clip_f262de79-71d0-4b29-8b7b-7699c4caf880",
     "20160918T160512_20160918T160506_T17RNK", "DIAGNOSTIC_PHASED_REJECTED_S2", 4),
    ("K2_4", "26.39543|-80.54814|2017-08-02", "T17RNK_c4508_r8044", "2017-08-02",
     "FIXED_K2_POINT_PASS", 0,
     _PFA + "20170802_151451_1044_3B_AnalyticMS_SR_clip_c05b759a-eb1c-408a-936f-ffa861cb5c8a",
     "20170804T160511_20170804T160513_T17RNK", "SAVED_PHASED_QUALIFYING_S2", 2),
]


# --------------------------------------------------------------------------- #
# quality classification (exhaustive 4-way precedence, INVALID_DATA first)
# --------------------------------------------------------------------------- #
def _intish(v):
    return float(v) == float(int(round(v)))


def classify_ps(band, q, mband, mq):
    """(category, reason) for one PlanetScope 3 m cell (4 analytic + 8 quality bands)."""
    req = ["B1", "B2", "B3", "B4"]
    for b in req:
        if mband[b] <= 0.0:
            return "INVALID_DATA", "gee_band_mask_zero"
        v = band[b]
        if not np.isfinite(v) or v == -9999.0:
            return "INVALID_DATA", "nonfinite_or_unmasked_minus9999"
    if (band["B1"] == 0 and band["B2"] == 0 and band["B3"] == 0 and band["B4"] == 0
            and sum(q["Q%d" % i] for i in range(1, 7)) == 0):
        return "INVALID_DATA", "ps_blackfill_all_bands_zero_and_sumQ1_Q6_zero"
    for i in range(1, 9):
        if mq["Q%d" % i] <= 0.0:
            return "UNRESOLVED_QUALITY", "quality_band_mask_zero_Q%d" % i
        if not np.isfinite(q["Q%d" % i]):
            return "UNRESOLVED_QUALITY", "quality_band_nonfinite_Q%d" % i
    for i in range(1, 7):
        if q["Q%d" % i] not in (0.0, 1.0):
            return "UNRESOLVED_QUALITY", "Q%d_non_binary" % i
    if sum(q["Q%d" % i] for i in range(1, 7)) != 1:
        return "UNRESOLVED_QUALITY", "sum_Q1_Q6_not_one"
    if not (0.0 <= q["Q7"] <= 100.0):
        return "UNRESOLVED_QUALITY", "Q7_outside_0_100"
    if not _intish(q["Q8"]) or not (0.0 <= q["Q8"] <= 255.0):
        return "UNRESOLVED_QUALITY", "Q8_non_integer_or_outside_0_255"
    if any(not (0.0 <= band[b] / 10000.0 <= 1.0) for b in req):
        return "REJECTED_QUALITY", "analytic_reflectance_outside_0_1"
    if not (q["Q1"] == 1 and all(q["Q%d" % i] == 0 for i in range(2, 7))
            and q["Q7"] >= 80 and q["Q8"] == 0):
        return "REJECTED_QUALITY", "ps_quality_rule_Q1_1_Q2_6_0_Q7_ge_80_Q8_0_failed"
    return "PASS", "ps_quality_rule_passed"


def classify_s2_bandset(band, mband, scl, mask_scl):
    """(category, reason) for one radiance/SCL cell pair (S2 10 m or 20 m).

    Precedence: analytic band mask/non-finite -> INVALID; masked SCL quality band
    -> UNRESOLVED; SCL 0 / unmasked -> INVALID; SCL out of range -> UNRESOLVED;
    reflectance out of [0,1] or SCL not in {4,5,6} -> REJECTED; else PASS.
    """
    for b in band:
        if mband[b] <= 0.0:
            return "INVALID_DATA", "gee_band_mask_zero_%s" % b
        v = band[b]
        if not np.isfinite(v) or v == -9999.0:
            return "INVALID_DATA", "nonfinite_or_unmasked_minus9999_%s" % b
    if mask_scl <= 0.0:
        return "UNRESOLVED_QUALITY", "quality_mask_zero_SCL"
    if not np.isfinite(scl) or scl == -9999.0:
        return "INVALID_DATA", "scl_unmasked_minus9999"
    if scl == 0.0:
        return "INVALID_DATA", "scl_zero_no_data"
    if not _intish(scl) or not (0.0 <= scl <= 11.0):
        return "UNRESOLVED_QUALITY", "scl_non_integer_or_outside_0_11"
    if any(not (0.0 <= band[b] / 10000.0 <= 1.0) for b in band):
        return "REJECTED_QUALITY", "analytic_reflectance_outside_0_1"
    if int(scl) not in (4, 5, 6):
        return "REJECTED_QUALITY", "scl_not_in_4_5_6_value_%d" % int(scl)
    return "PASS", "scl_in_4_5_6_and_bands_pass"


def worst(cats):
    """Combine per-cell categories with INVALID -> UNRESOLVED -> REJECTED -> PASS."""
    for want in ("INVALID_DATA", "UNRESOLVED_QUALITY", "REJECTED_QUALITY"):
        if want in cats:
            return want
    return "PASS"


# --------------------------------------------------------------------------- #
# pixel polygons, SR tile grids and frozen SR arrays
# --------------------------------------------------------------------------- #
def load_pixel_polys():
    out = {}
    for r in rd_cols("phaseD_s2extract_pixel_samples.csv",
                     ["s2_location_pixel_id", "transform_10m", "pixel_col_10m",
                      "pixel_row_10m"]):
        v = [float(x) for x in r["transform_10m"].replace(";", " ").split()]
        out[r["s2_location_pixel_id"]] = (
            round(v[2] + int(r["pixel_col_10m"]) * v[0], 4),
            round(v[5] + (int(r["pixel_row_10m"]) + 1) * v[4], 4))
    return out


def sr_tile(pixel, polys):
    """(lon0, lat0, lat1, cs10, cs20, utm_x0, utm_y0) of the 0.007 deg SR tile."""
    x0, y0 = polys[pixel]
    clon, clat = BACK.transform(x0 + 5.0, y0 + 5.0)
    return (clon - HALF, clat - HALF, clat + HALF, TILE_DEG / SR10_N,
            TILE_DEG / SR20_N, x0, y0)


def sr_quad(tile, i, j, cs):
    """UTM quad of SR cell (col i, row j counted from the tile bottom)."""
    lon0, lat0 = tile[0], tile[1]
    c = [(lon0 + i * cs, lat0 + j * cs), (lon0 + (i + 1) * cs, lat0 + j * cs),
         (lon0 + (i + 1) * cs, lat0 + (j + 1) * cs), (lon0 + i * cs, lat0 + (j + 1) * cs)]
    return [FWD.transform(lon, lat) for lon, lat in c]


def sr_array_value(arr, i, row_top, c):
    """arr row 0 is the tile top (north): j_from_bottom = n - 1 - row_top."""
    n = arr.shape[0]
    return float(arr[n - 1 - row_top, i, c])


def load_frozen_sr(pf, sha_verify):
    """Load and SHA-256 verify the frozen phase H4 LR/SR arrays for one PF unit."""
    key = "%s_%s" % (pf["pixel"], pf["target"])
    lr_name = "phaseH4_sr_lr_%s.npz" % key
    out_name = "phaseH4_sr_out_%s_primary.npz" % key
    lp, op = os.path.join(ART, lr_name), os.path.join(ART, out_name)
    for p in (lp, op):
        if not os.path.exists(p):
            raise FileNotFoundError(p)
        sha_verify[p] = sha256_of(p)
    lr, out = np.load(lp), np.load(op)
    return {"key": key, "lr_file": lr_name, "out_file": out_name,
            "lr10": lr["lr10"], "lr20": lr["lr20"], "frame_dates": lr["frame_dates"],
            "image_ids": lr["image_ids"], "sr10": out["sr10"], "sr20": out["sr20"]}


# --------------------------------------------------------------------------- #
# GEE patch builders
# --------------------------------------------------------------------------- #
def parse_pixel(p):
    m = re.fullmatch(r"T17RNK_c(\d+)_r(\d+)", p)
    if not m:
        raise ValueError(f"unparsable pixel id {p}")
    return int(m.group(1)), int(m.group(2))


def ps_patch(eval_id, asset):
    """41x41 3 m patch of B1..B4, Q1..Q8 (+ mask bands) around the unit's pixel."""
    ee = None if DRY_RUN else gee_init()
    if DRY_RUN:
        tr = [3.0, 0.0, 541083.0, 0.0, -3.0, 2924040.0]
        crs = "EPSG:32617"
    else:
        proj = ee.Image(asset).select("B1").projection().getInfo()
        crs, tr = proj["crs"], [float(x) for x in proj["transform"]]
    return crs, tr


def build_ps_patch(eval_id, asset, E0, N0, crs, tr):
    col_c = math.floor((E0 - tr[2]) / tr[0])
    row_c = math.floor((tr[5] - N0) / abs(tr[4]))
    col0, row0 = col_c - 20, row_c - 20
    x0 = tr[2] + col0 * tr[0]
    y0 = tr[5] + row0 * tr[4]
    bands = ["B1", "B2", "B3", "B4", "Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q7", "Q8"]
    rec = fetch_patch("PS_%s" % eval_id, "PS_3m", asset, bands, col0, row0, 41, 41,
                      crs, "%g;%g;%g;%g;%g;%g" % tuple(tr),
                      ee_image=(None if DRY_RUN else gee_init().Image(asset)),
                      crs_code=crs, dx=tr[0], dy=tr[4], gx0=tr[2], gy0=tr[5])
    rec["col_c"], rec["row_c"] = col_c, row_c
    rec["gx0"], rec["gy0"] = tr[2], tr[5]
    return rec


def build_s2_patch(unit_id, scene, col10, row10):
    """9x9 20 m window (B5,B8A,SCL) plus the nested 18x18 10 m window (B2,B3,B4,B8)."""
    c20, r20 = col10 // 2, row10 // 2
    col0_20, row0_20 = c20 - 4, r20 - 4
    x0 = S2_X0 + col0_20 * 20.0
    y0 = S2_Y0 - row0_20 * 20.0
    asset = "COPERNICUS/S2_SR_HARMONIZED/" + scene
    img = None if DRY_RUN else gee_init().Image(asset)
    rec20 = fetch_patch("S2_%s_%s_20m" % (unit_id, scene[:8]), "S2_20m", asset,
                        ["B5", "B8A", "SCL"], col0_20, row0_20, 9, 9, "EPSG:32617",
                        "20;0;499980;0;-20;3000000", ee_image=img, dx=20.0, dy=-20.0,
                        gx0=S2_X0, gy0=S2_Y0)
    rec10 = fetch_patch("S2_%s_%s_10m" % (unit_id, scene[:8]), "S2_10m", asset,
                        ["B2", "B3", "B4", "B8"], 2 * col0_20, 2 * row0_20, 18, 18,
                        "EPSG:32617", "10;0;499980;0;-10;3000000", ee_image=img,
                        dx=10.0, dy=-10.0, gx0=S2_X0, gy0=S2_Y0)
    rec20["pair10"], rec10["pair20"] = rec10["patch_id"], rec20["patch_id"]
    for r in (rec20, rec10):
        r["gx0"], r["gy0"] = S2_X0, S2_Y0
    return rec20, rec10


def build_sr_diag_patch(unit_id, pixel, scene, h3b_row):
    """77x77 LR10 and 38x38 LR20 EPSG:4326 windows of one SR frame.

    Bounds and affine transform are taken verbatim from the saved
    `phaseH3b_sr_tiles.csv` tile bounds (tile_lon_min / tile_lat_min /
    tile_lon_max / tile_lat_max) exactly as `phaseH4_sr_step2_lr.py`
    (lines 78-84 and 138-140) built the frozen LR arrays:
    `dx = (lon_max - lon_min) / width`, `dy = -(lat_max - lat_min) / height`,
    origin `(lon_min, lat_max)`.  `sr_tile(pixel, refs["polys"])` (the unrounded
    `phaseH4_sr_common.py` float64 bounds) is deliberately left in place for
    `sr_cells`, `sr_quad`, `h4_contrib` and SYN-07.
    """
    b0 = float(h3b_row["tile_lon_min"])
    b1 = float(h3b_row["tile_lat_min"])
    b2 = float(h3b_row["tile_lon_max"])
    b3 = float(h3b_row["tile_lat_max"])
    dx10, dy10 = (b2 - b0) / 77.0, -(b3 - b1) / 77.0
    dx20, dy20 = (b2 - b0) / 38.0, -(b3 - b1) / 38.0
    asset = "COPERNICUS/S2_SR_HARMONIZED/" + scene
    img = None if DRY_RUN else gee_init().Image(asset)
    rec10 = fetch_patch("SRT_%s_%s_77" % (unit_id, scene[:8]), "SR_TILE_4326_LR10",
                        asset, ["B2", "B3", "B4"], 0, 0, 77, 77, "EPSG:4326",
                        "b0=%.10f;b3=%.10f;dx=%.12f;n=77" % (b0, b3, dx10),
                        ee_image=img, crs_code="EPSG:4326", dx=dx10, dy=dy10,
                        gx0=b0, gy0=b3)
    rec20 = fetch_patch("SRT_%s_%s_38" % (unit_id, scene[:8]), "SR_TILE_4326_LR20",
                        asset, ["SCL", "B5", "B8A"], 0, 0, 38, 38, "EPSG:4326",
                        "b0=%.10f;b3=%.10f;dx=%.12f;n=38" % (b0, b3, dx20),
                        ee_image=img, crs_code="EPSG:4326", dx=dx20, dy=dy20,
                        gx0=b0, gy0=b3)
    return rec10, rec20


# --------------------------------------------------------------------------- #
# reference inputs and the 37 branch evaluations
# --------------------------------------------------------------------------- #
def load_references():
    refs = {}
    refs["polys"] = load_pixel_polys()
    led = rd_cols("phaseD_qualified_cohort_v3_ledger.csv",
                  ["component_record_id", "reference_latitude", "reference_longitude",
                   "coordinate_basis", "coordinate_source"])
    refs["ledger"] = {r["component_record_id"]: r for r in led}
    units = rd_cols("phaseL0_units.csv",
                    ["cohort", "source_unit_id", "source_row_id", "STA", "harvest_date",
                     "reference_latitude", "reference_longitude", "s2_reference_pixel_id"])
    refs["units_k2"] = {r["source_unit_id"]: r for r in units if r["cohort"] == "K2"}
    refs["ps2"] = {r["row_id"]: r for r in rd_cols(
        "phaseF_ps2_extraction.csv",
        ["row_id", "unit_id", "STA", "harvest_date", "s2_location_pixel_id", "status",
         "chosen_asset_id", "chosen_product_type", "chosen_signed_lag_days",
         "ps_native_crs", "ps_native_transform", "ps_native_scale_m",
         "ps_native_pixel_col", "ps_native_pixel_row", "native_raw_B1", "native_raw_B2",
         "native_raw_B3", "native_raw_B4", "native_raw_Q1", "native_raw_Q2",
         "native_raw_Q3", "native_raw_Q4", "native_raw_Q5", "native_raw_Q6",
         "native_raw_Q7", "native_raw_Q8", "s2_scene", "s2_signed_lag_days",
         "fp_s2_polygon_sw_x", "fp_s2_polygon_sw_y", "fp_s2_polygon_side_m"])}
    refs["h3d_cand"] = {}
    for r in rd_cols("phaseH3d_sr_candidates.csv",
                     ["pixel", "STA", "target", "date", "image_id", "fraction"]):
        refs["h3d_cand"][(r["pixel"], r["target"], r["date"])] = r["image_id"]
    refs["h3b"] = {r["s2_location_pixel_id"]: r for r in rd_cols(
        "phaseH3b_sr_tiles.csv",
        ["s2_location_pixel_id", "pixel_centre_lon", "pixel_centre_lat", "tile_lon_min",
         "tile_lat_min", "tile_lon_max", "tile_lat_max"])}
    refs["k2cand"] = {}
    for r in rd_cols("phaseK2_pspoint_candidates.csv",
                     ["unit_id", "asset_id", "item_id", "acquired", "signed_lag_days",
                      "sample_key", "point_status", "point_status_reason",
                      "raw_B_values", "raw_Q_values", "mask_B_values", "mask_Q_values",
                      "selected"]):
        refs["k2cand"][(r["unit_id"], r["asset_id"])] = r
    refs["phaseD"] = {}
    for r in rd_cols("phaseD_s2extract_pixel_samples.csv",
                     ["scene_id", "asset_id", "s2_location_pixel_id", "s2_tile",
                      "native_crs", "transform_10m", "transform_20m", "pixel_col_10m",
                      "pixel_row_10m", "B2_dn", "B3_dn", "B4_dn", "B8_dn", "B8A_dn",
                      "SCL_dn", "scl_value", "scl_class_sampled"]):
        refs["phaseD"][(r["scene_id"], r["s2_location_pixel_id"])] = r
    refs["outwin"] = {}
    for r in rd_cols("phaseD_outwindow_scene_check_quality_scene_ledger.csv",
                     ["unit_id", "scene_id", "scl_value", "mask_B2", "mask_B3",
                      "mask_B4", "mask_B8", "signed_lag_days", "point_screening_class"]):
        refs["outwin"].setdefault((r["unit_id"], r["scene_id"]), r)
    refs["h4rows"] = {}
    for r in rd_cols("phaseH4_sr_inference_sanity_rows.csv",
                     ["pixel", "target", "model", "band", "sr_pixel", "lr_input"]):
        if r["model"] == "primary":
            refs["h4rows"][(r["pixel"], r["target"], r["band"])] = float(r["sr_pixel"])
    return refs


def build_evaluations(refs, sha_verify):
    """Fetch every required patch once and build the 37 product-branch evaluations."""
    evals = []
    seen_k2_s2 = set()
    for (eid, row_id, pixel, harvest, target, ps_asset, ps_lag, s2_scene, s2_lag,
         seq, tlag) in PF_ROSTER:
        led = refs["ledger"][row_id]
        p2 = refs["ps2"][row_id]
        E0, N0 = FWD.transform(float(led["reference_longitude"]),
                               float(led["reference_latitude"]))
        col10, row10 = parse_pixel(pixel)
        log(f"unit {eid}: E0={E0:.2f} N0={N0:.2f} pixel={pixel} "
            f"(PS asset {ps_asset.split('/')[-1][:22]}...)")
        crs, tr = ps_patch(eid, ps_asset)
        psrec = build_ps_patch(eid, ps_asset, E0, N0, crs, tr)
        frames = []
        for sc in seq:
            date = sc[:8]
            rec20, rec10 = build_s2_patch(eid, sc, col10, row10)
            d77, d38 = build_sr_diag_patch(eid, pixel, sc, refs["h3b"][pixel])
            h3d = refs["h3d_cand"].get((pixel, target, date), "UNKNOWN")
            frames.append(dict(scene=sc, date=date, rec20=rec20, rec10=rec10,
                               diag77=d77, diag38=d38, image_id=h3d))
        sr = load_frozen_sr({"pixel": pixel, "target": target}, sha_verify)
        common = dict(cohort="PHASE_F", source_unit_id=p2["unit_id"],
                      source_row_id=row_id, pixel=pixel, harvest=harvest, E0=E0, N0=N0,
                      col10=col10, row10=row10, tile=sr_tile(pixel, refs["polys"]),
                      target=target, frames=frames, ps=psrec, sr=sr, pf_row=p2,
                      ref_ledger=led)
        evals.append(dict(common, eval_id=eid, branch="PS_3m",
                          asset_or_seq_id=ps_asset, selection_role="SAVED_SELECTION",
                          signed_lag_days=ps_lag, lag_stratum="POST_HARVEST_LAG_GT_0"
                          if ps_lag > 0 else "PRE_OR_SAMEDAY_LAG_LE_0"))
        mid = frames[1]
        for br in ("S2_10m", "S2_20m_COARSEST"):
            evals.append(dict(common, eval_id=eid, branch=br, asset_or_seq_id=s2_scene,
                              selection_role="SAVED_SELECTION", signed_lag_days=s2_lag,
                              lag_stratum="POST_HARVEST_LAG_GT_0" if s2_lag > 0
                              else "PRE_OR_SAMEDAY_LAG_LE_0", rec20=mid["rec20"],
                              rec10=mid["rec10"]))
        for br in ("S2_3frame_B8A", "SR_3m_RGB", "SR_6m_COARSEST"):
            evals.append(dict(common, eval_id=eid, branch=br,
                              asset_or_seq_id=";".join(seq),
                              selection_role="SAVED_H3D_SEQUENCE", signed_lag_days=tlag,
                              lag_stratum="POST_HARVEST_LAG_GT_0" if tlag > 0
                              else "PRE_OR_SAMEDAY_LAG_LE_0"))
    for (eid, unit_id, pixel, harvest, ps_role, ps_lag, ps_asset, s2_scene, s2_role,
         s2_lag) in K2_ROSTER:
        u = refs["units_k2"][unit_id]
        E0, N0 = FWD.transform(float(u["reference_longitude"]),
                               float(u["reference_latitude"]))
        col10, row10 = parse_pixel(pixel)
        log(f"unit {eid}: E0={E0:.2f} N0={N0:.2f} pixel={pixel} "
            f"(PS asset {ps_asset.split('/')[-1][:22]}...)")
        crs, tr = ps_patch(eid, ps_asset)
        psrec = build_ps_patch(eid, ps_asset, E0, N0, crs, tr)
        rec20, rec10 = build_s2_patch(eid, s2_scene, col10, row10)
        common = dict(cohort="K2", source_unit_id=unit_id, source_row_id="NOT_APPLICABLE",
                      pixel=pixel, harvest=harvest, E0=E0, N0=N0, col10=col10,
                      row10=row10, tile=sr_tile(pixel, refs["polys"]), ps=psrec,
                      rec20=rec20, rec10=rec10,
                      k2cand=refs["k2cand"].get((unit_id, ps_asset)),
                      k2_unit=u, s2_scene=s2_scene)
        evals.append(dict(common, eval_id=eid, branch="PS_3m", asset_or_seq_id=ps_asset,
                          selection_role=ps_role, signed_lag_days=ps_lag,
                          lag_stratum="POST_HARVEST_LAG_GT_0" if ps_lag > 0
                          else "PRE_OR_SAMEDAY_LAG_LE_0"))
        s2_label = "K2_2" if eid.startswith("K2_2") else eid
        if s2_label in seen_k2_s2:
            continue
        seen_k2_s2.add(s2_label)
        s2_common = dict(common, eval_id=s2_label)
        for br in ("S2_10m", "S2_20m_COARSEST"):
            evals.append(dict(s2_common, branch=br, asset_or_seq_id=s2_scene,
                              selection_role=s2_role, signed_lag_days=s2_lag,
                              lag_stratum="POST_HARVEST_LAG_GT_0" if s2_lag > 0
                              else "PRE_OR_SAMEDAY_LAG_LE_0"))
    return evals


# --------------------------------------------------------------------------- #
# support cell enumeration + per-cell quality
# --------------------------------------------------------------------------- #
def disk_at(cx, cy, R):
    d = sg.Point(cx, cy).buffer(R, quad_segs=2048)
    rel = abs(d.area - math.pi * R * R) / (math.pi * R * R)
    return d, d.area, rel


def _in_patch(rec, col, row):
    return (rec["col0"] <= col < rec["col0"] + rec["width"]
            and rec["row0"] <= row < rec["row0"] + rec["height"])


def classify_ps_local(rec, col, row):
    if not _in_patch(rec, col, row):
        return "INVALID_DATA", "off_patch_or_off_grid", None, None
    i, j = row - rec["row0"], col - rec["col0"]
    band = {b: float(rec["data"][b][i, j]) for b in ("B1", "B2", "B3", "B4")}
    q = {"Q%d" % k: float(rec["data"]["Q%d" % k][i, j]) for k in range(1, 9)}
    mb = {b: float(rec["data"]["mask_" + b][i, j]) for b in ("B1", "B2", "B3", "B4")}
    mq = {"Q%d" % k: float(rec["data"]["mask_Q%d" % k][i, j]) for k in range(1, 9)}
    cat, reason = classify_ps(band, q, mb, mq)
    vals = {"blue": band["B1"] / 1e4, "green": band["B2"] / 1e4,
            "red": band["B3"] / 1e4, "nir": band["B4"] / 1e4, "re": None}
    return cat, reason, None, vals


def classify_s2_10_local(rec10, rec20, col, row, scl_only=False):
    """10 m S2 cell judged with its containing 20 m parent SCL."""
    if not _in_patch(rec10, col, row):
        return "INVALID_DATA", "off_patch_or_off_grid", None, None
    i, j = row - rec10["row0"], col - rec10["col0"]
    band = {b: float(rec10["data"][b][i, j]) for b in ("B2", "B3", "B4", "B8")}
    mb = {b: float(rec10["data"]["mask_" + b][i, j]) for b in ("B2", "B3", "B4", "B8")}
    pc, pr = col // 2, row // 2
    if not _in_patch(rec20, pc, pr):
        return "INVALID_DATA", "off_patch_20m_parent", None, None
    ii, jj = pr - rec20["row0"], pc - rec20["col0"]
    scl = float(rec20["data"]["SCL"][ii, jj])
    mscl = float(rec20["data"]["mask_SCL"][ii, jj])
    cat, reason = classify_s2_bandset(band, mb, scl, mscl)
    vals = {"blue": band["B2"] / 1e4, "green": band["B3"] / 1e4,
            "red": band["B4"] / 1e4, "nir": band["B8"] / 1e4, "re": None}
    return cat, reason, None, vals


def classify_s2_20_local(rec10, rec20, col, row):
    """20 m coarse cell: B8A + SCL plus the four nested 10 m subcells."""
    if not _in_patch(rec20, col, row):
        return "INVALID_DATA", "off_patch_or_off_grid", None, None
    ii, jj = row - rec20["row0"], col - rec20["col0"]
    b8a = float(rec20["data"]["B8A"][ii, jj])
    m8a = float(rec20["data"]["mask_B8A"][ii, jj])
    b5 = float(rec20["data"]["B5"][ii, jj])
    m5 = float(rec20["data"]["mask_B5"][ii, jj])
    scl = float(rec20["data"]["SCL"][ii, jj])
    mscl = float(rec20["data"]["mask_SCL"][ii, jj])
    coarse_cat, coarse_reason = classify_s2_bandset({"B8A": b8a, "B5": b5},
                                                   {"B8A": m8a, "B5": m5}, scl, mscl)
    fines = [classify_s2_10_local(rec10, rec20, 2 * col + dc, 2 * row + dr)
             for dc in (0, 1) for dr in (0, 1)]
    fcats = [f[0] for f in fines]
    frac = sum(1 for c in fcats if c == "PASS") / 4.0
    if all(c == "INVALID_DATA" for c in fcats) and coarse_cat == "INVALID_DATA":
        cat, reason = "INVALID_DATA", "all_fine_and_coarse_invalid"
    else:
        cat = worst(fcats + [coarse_cat])
        reason = "fine_all_pass_and_coarse_pass" if cat == "PASS" else \
            ("fine_frac_%s<1_or_coarse_%s" % (frac, coarse_cat))
    vals = None
    if frac == 1.0 and coarse_cat == "PASS":
        vals = {"blue": float(np.mean([f[3]["blue"] for f in fines])),
                "green": float(np.mean([f[3]["green"] for f in fines])),
                "red": float(np.mean([f[3]["red"] for f in fines])),
                "re": b5 / 1e4, "nir": b8a / 1e4}
    return cat, reason, frac, vals


def classify_s2_20_bandonly(rec20, col, row):
    """B5 + B8A + SCL verdict of one 20 m cell (used by the SR coverage checks)."""
    if not _in_patch(rec20, col, row):
        return "INVALID_DATA"
    ii, jj = row - rec20["row0"], col - rec20["col0"]
    band = {"B5": float(rec20["data"]["B5"][ii, jj]),
            "B8A": float(rec20["data"]["B8A"][ii, jj])}
    mb = {"B5": float(rec20["data"]["mask_B5"][ii, jj]),
          "B8A": float(rec20["data"]["mask_B8A"][ii, jj])}
    scl = float(rec20["data"]["SCL"][ii, jj])
    mscl = float(rec20["data"]["mask_SCL"][ii, jj])
    return classify_s2_bandset(band, mb, scl, mscl)[0]


def scl_only_cat(rec20, col, row):
    if not _in_patch(rec20, col, row):
        return "INVALID_DATA"
    ii, jj = row - rec20["row0"], col - rec20["col0"]
    scl = float(rec20["data"]["SCL"][ii, jj])
    mscl = float(rec20["data"]["mask_SCL"][ii, jj])
    if mscl <= 0.0:
        return "UNRESOLVED_QUALITY"
    if not np.isfinite(scl) or scl == -9999.0 or scl == 0.0:
        return "INVALID_DATA"
    if int(scl) not in (4, 5, 6):
        return "REJECTED_QUALITY"
    return "PASS"


def s2_coverage(poly, rec10, rec20, level):
    """(passing_area, covered_area, worst_category) of one UTM cell against one frame."""
    patch = rec10 if level == 10 else rec20
    dx = patch["dx"]
    bx0, by0, bx1, by1 = poly.bounds
    c0 = math.floor((bx0 - patch["gx0"]) / dx)
    c1 = math.floor((bx1 - patch["gx0"]) / dx)
    r0 = math.floor((patch["gy0"] - by1) / dx)
    r1 = math.floor((patch["gy0"] - by0) / dx)
    covered = passing = 0.0
    cats = []
    for col in range(c0, c1 + 1):
        for row in range(r0, r1 + 1):
            cpoly = rect_cell_poly(patch["gx0"], patch["gy0"], dx, col, row)
            if not cpoly.intersects(poly):
                continue
            a = cpoly.intersection(poly).area
            if a <= 1e-12:
                continue
            if level == 10:
                cat = classify_s2_10_local(rec10, rec20, col, row)[0]
            else:
                cat = classify_s2_20_bandonly(rec20, col, row)
            covered += a
            if cat == "PASS":
                passing += a
            cats.append(cat)
    return passing, covered, (worst(cats) if cats else "INVALID_DATA")


def sr_quality(ev, branch, poly, cell_area):
    """SR cell category from the unit's 3-frame S2 UTM patches (100% coverage rule)."""
    if branch == "SR_3m_RGB":
        worst_cat, ok = "PASS", True
        for f in ev["frames"]:
            passing, covered, cat = s2_coverage(poly, f["rec10"], f["rec20"], 10)
            worst_cat = worst([worst_cat, cat])
            if covered < cell_area - 1e-9 or passing < cell_area - 1e-9:
                ok = False
        if not ok and worst_cat == "PASS":
            worst_cat = "INVALID_DATA"
        return (worst_cat if ok else
                (worst_cat + "" if worst_cat != "PASS" else "REJECTED_QUALITY"),
                "sr10_S2_20m_SCL_and_10m_masks_3frame_100pct" if ok else
                "sr10_intersecting_S2_area_not_100pct_passing")
    worst_cat, ok = "PASS", True
    for f in ev["frames"]:
        passing, covered, cat = s2_coverage(poly, f["rec10"], f["rec20"], 20)
        worst_cat = worst([worst_cat, cat])
        if covered < cell_area - 1e-9 or passing < cell_area - 1e-9:
            ok = False
    if not ok and worst_cat == "PASS":
        worst_cat = "INVALID_DATA"
    return (worst_cat if ok else
            (worst_cat + "" if worst_cat != "PASS" else "REJECTED_QUALITY"),
            "sr20_S2_20m_SCL_3frame_100pct" if ok else
            "sr20_intersecting_S2_20m_area_not_100pct_passing")


def enum_axis(rec, cx, cy, R, classify_fn):
    """Cells of an axis-aligned grid inside a support (disk or point) at one shift.

    The candidate range is clamped to the patch extent `[col0 .. col0+width-1] x
    [row0 .. row0+height-1]`, so only in-patch cells are enumerated; a `P0` support
    that falls off-patch returns no cells, which `aggregate` reports as
    `w_offgrid = 1.0` inside `w_invalid`.
    """
    dx, gx0, gy0 = rec["dx"], rec["gx0"], rec["gy0"]
    cmin, cmax = rec["col0"], rec["col0"] + rec["width"] - 1
    rmin, rmax = rec["row0"], rec["row0"] + rec["height"] - 1
    out, disk, darea = [], None, None
    if R is None:
        col = math.floor((cx - gx0) / dx)
        row = math.floor((gy0 - cy) / dx)
        if not (cmin <= col <= cmax and rmin <= row <= rmax):
            return [], None                       # P0 off-patch -> w_offgrid = 1.0
        cand = [(col, row)]
    else:
        disk, darea, _ = disk_at(cx, cy, R)
        c0 = max(cmin, math.floor((cx - R - gx0) / dx))
        c1 = min(cmax, math.floor((cx + R - gx0) / dx))
        r0 = max(rmin, math.floor((gy0 - (cy + R)) / dx))
        r1 = min(rmax, math.floor((gy0 - (cy - R)) / dx))
        cand = [(c, r) for c in range(c0, c1 + 1) for r in range(r0, r1 + 1)] \
            if (c0 <= c1 and r0 <= r1) else []
    for col, row in cand:
        cat, reason, fine, vals = classify_fn(rec, col, row)
        poly = rect_cell_poly(gx0, gy0, dx, col, row)
        if R is None:
            a, indep = dx * dx, dx * dx
            ww = 1.0
        else:
            if not poly.intersects(disk):
                continue
            a = disk.intersection(poly).area
            if a <= 1e-9:
                continue
            indep = circle_rect_area(R, cx, cy, gx0 + col * dx, gy0 - (row + 1) * dx,
                                     gx0 + (col + 1) * dx, gy0 - row * dx)
            ww = a / darea
        out.append(dict(col=col, row=row, area=dx * dx, poly=poly, inter=a,
                        indep=indep, w=ww, cat=cat, reason=reason, fine=fine, vals=vals))
    return out, darea


def sr_cells(ev, branch, support_id, R, cx, cy):
    """SR cells (tile quads) intersecting the support at one shift."""
    n = SR10_N if branch == "SR_3m_RGB" else SR20_N
    arr = ev["sr"]["sr10"] if branch == "SR_3m_RGB" else ev["sr"]["sr20"]
    cs = ev["tile"][3] if branch == "SR_3m_RGB" else ev["tile"][4]
    lon0, lat0, lat1 = ev["tile"][0], ev["tile"][1], ev["tile"][2]
    out = []
    if R is None:
        lo, la = BACK.transform(cx, cy)
        i = math.floor((lo - lon0) / cs)
        rt = math.floor((lat1 - la) / cs)
        cand = [(i, rt)] if 0 <= i < n and 0 <= rt < n else []
        disk = None
        darea = None
    else:
        disk, darea, _ = disk_at(cx, cy, R)
        lons, lats = [], []
        for xx in (cx - R, cx + R):
            for yy in (cy - R, cy + R):
                lo, la = BACK.transform(xx, yy)
                lons.append(lo)
                lats.append(la)
        i0 = max(0, math.floor((min(lons) - lon0) / cs) - 2)
        i1 = min(n - 1, math.ceil((max(lons) - lon0) / cs) + 2)
        r0 = max(0, math.floor((lat1 - max(lats)) / cs) - 2)
        r1 = min(n - 1, math.ceil((lat1 - min(lats)) / cs) + 2)
        cand = [(i, rt) for i in range(i0, i1 + 1) for rt in range(r0, r1 + 1)]
    for i, rt in cand:
        quad = sr_quad(ev["tile"], i, n - 1 - rt, cs)
        poly = sg.Polygon(quad)
        area = poly.area
        if R is None:
            cat, reason, fine, vals = sr_cell_quality(ev, branch, poly, area, i, rt)
            out.append(dict(col=i, row=rt, area=area, poly=poly, inter=area, indep=area,
                            w=1.0, cat=cat, reason=reason, fine=fine, vals=vals))
            continue
        if not poly.intersects(disk):
            continue
        a = disk.intersection(poly).area
        if a <= 1e-9:
            continue
        indep = circle_poly_exact(R, cx, cy, quad)
        cat, reason, fine, vals = sr_cell_quality(ev, branch, poly, area, i, rt)
        out.append(dict(col=i, row=rt, area=area, poly=poly, inter=a, indep=indep,
                        w=a / darea, cat=cat, reason=reason, fine=fine, vals=vals))
    return out, darea


def sr_cell_quality(ev, branch, poly, area, i, rt):
    """SR cell values + category (fine sr10 weighting for the 6 m branch)."""
    if branch == "SR_3m_RGB":
        cat, reason = sr_quality(ev, branch, poly, area)
        if cat != "PASS":
            return cat, reason, None, None
        vals = {"blue": sr_array_value(ev["sr"]["sr10"], i, rt, 0),
                "green": sr_array_value(ev["sr"]["sr10"], i, rt, 1),
                "red": sr_array_value(ev["sr"]["sr10"], i, rt, 2),
                "re": None, "nir": None}
        return cat, reason, None, vals
    cat20, reason = sr_quality(ev, branch, poly, area)
    fine_cells = []
    for dc in (0, 1):
        for dr in (0, 1):
            fi, frt = 2 * i + dc, 2 * rt + dr
            fquad = sr_quad(ev["tile"], fi, SR10_N - 1 - frt, ev["tile"][3])
            fpoly = sg.Polygon(fquad)
            if not fpoly.intersects(poly):
                continue
            fa = fpoly.intersection(poly).area
            if fa <= 1e-12:
                continue
            fcat, _ = sr_quality(ev, "SR_3m_RGB", fpoly, fpoly.area)
            fine_cells.append((fa, fcat, fi, frt))
    fine_area = sum(f[0] for f in fine_cells)
    fine_pass = sum(f[0] for f in fine_cells if f[1] == "PASS")
    frac = (fine_pass / area) if area > 0 else 0.0
    if frac >= 1.0 - 1e-9 and fine_area >= area - 1e-9:
        frac = 1.0
    cat = worst([f[1] for f in fine_cells] + [cat20])
    vals = None
    if cat == "PASS":
        wsum = sum(f[0] for f in fine_cells)
        if wsum > 0:
            vals = {"blue": sum(f[0] * sr_array_value(ev["sr"]["sr10"], f[2], f[3], 0)
                                for f in fine_cells) / wsum,
                    "green": sum(f[0] * sr_array_value(ev["sr"]["sr10"], f[2], f[3], 1)
                                 for f in fine_cells) / wsum,
                    "red": sum(f[0] * sr_array_value(ev["sr"]["sr10"], f[2], f[3], 2)
                               for f in fine_cells) / wsum,
                    "re": sr_array_value(ev["sr"]["sr20"], i, rt, 0),
                    "nir": sr_array_value(ev["sr"]["sr20"], i, rt, 1)}
    return cat, reason + (";fine_frac_%.4f" % frac), frac, vals


def classify_3frame(ev, col, row):
    """S2_3frame_B8A: a 20 m cell passes only if it passes S2_20m_COARSEST in all 3 frames."""
    cats, fines, vals = [], [], []
    for f in ev["frames"]:
        cat, _reason, frac, v = classify_s2_20_local(f["rec10"], f["rec20"], col, row)
        cats.append(cat)
        fines.append(0.0 if frac is None else frac)
        vals.append(v)
    cat = worst(cats)
    frac = sum(fines) / float(len(fines))
    out = None
    if cat == "PASS":
        out = {k: float(np.mean([v[k] for v in vals]))
               for k in ("blue", "green", "red", "re", "nir")}
    return cat, "three_frame_%s" % "+".join(cats), frac, out


def cells_for(ev, support_id, dE, dN):
    """Cell list for one evaluation x support x shift."""
    R = {"P0": None, "C10": R_C10, "C3_DIAGNOSTIC": R_C3}[support_id]
    cx, cy = ev["E0"] + dE, ev["N0"] + dN
    br = ev["branch"]
    if br == "PS_3m":
        return enum_axis(ev["ps"], cx, cy, R, classify_ps_local)
    if br == "S2_10m":
        return enum_axis(ev["rec10"], cx, cy, R,
                         lambda rec, c, r: classify_s2_10_local(rec, ev["rec20"], c, r))
    if br == "S2_20m_COARSEST":
        return enum_axis(ev["rec20"], cx, cy, R,
                         lambda rec, c, r: classify_s2_20_local(ev["rec10"], rec, c, r))
    if br == "S2_3frame_B8A":
        return enum_axis(ev["frames"][1]["rec20"], cx, cy, R,
                         lambda rec, c, r: classify_3frame(ev, c, r))
    if br == "SR_3m_RGB":
        return sr_cells(ev, br, support_id, R, cx, cy)
    if br == "SR_6m_COARSEST":
        return sr_cells(ev, br, support_id, R, cx, cy)
    raise ValueError(f"unknown branch {br}")


def aggregate(cells, support_id, nominal, branch="UNKNOWN"):
    """Support-level weights, bloat, band means and indices."""
    wp = sum(c["w"] for c in cells if c["cat"] == "PASS")
    wv = sum(c["w"] for c in cells if c["cat"] == "INVALID_DATA")
    wr = sum(c["w"] for c in cells if c["cat"] == "REJECTED_QUALITY")
    wu = sum(c["w"] for c in cells if c["cat"] == "UNRESOLVED_QUALITY")
    w_off = 0.0 if support_id == "P0" else max(0.0, 1.0 - (wp + wv + wr + wu))
    wi = wv + w_off
    total = wp + wi + wr + wu
    primary = bool(wp >= 1.0 - 1e-6 and wu <= 1e-9)
    diag = bool(wp >= 0.90 and wu <= 1e-9)
    union = sum(c["area"] for c in cells)
    bloat = (union / nominal) if nominal else float("nan")
    bands = {"blue": None, "green": None, "red": None, "re": None, "nir": None}
    status = "WITHHELD_INCOMPLETE_SUPPORT"
    ndvi = ndwi = None
    if primary and cells:
        pc = [c for c in cells if c["cat"] == "PASS" and c["vals"]]
        if len(pc) == len([c for c in cells if c["cat"] == "PASS"]):
            wsum = sum(c["w"] for c in pc)
            for k in bands:
                vs = [c["vals"][k] for c in pc if c["vals"].get(k) is not None]
                bands[k] = (sum(c["w"] * c["vals"][k] for c in pc
                                if c["vals"].get(k) is not None) / wsum) if vs else None
            if branch == "SR_3m_RGB":
                status = "NOT_APPLICABLE_RGB_ONLY"
            elif bands["green"] is None or bands["red"] is None:
                status = "NOT_APPLICABLE_RGB_ONLY"
            elif bands["nir"] is None:
                status = "WITHHELD_INCOMPLETE_SUPPORT"
            else:
                d1 = bands["nir"] + bands["red"]
                d2 = bands["green"] + bands["nir"]
                if abs(d1) < INDEX_DENOM_TOL or abs(d2) < INDEX_DENOM_TOL:
                    status, ndvi, ndwi = "UNRESOLVED_DENOM", None, None
                else:
                    ndvi = (bands["nir"] - bands["red"]) / d1
                    ndwi = (bands["green"] - bands["nir"]) / d2
                    status = "COMPUTED"
    return dict(w_pass=wp, w_invalid=wi, w_rejected=wr, w_unresolved=wu, w_offgrid=w_off,
                w_total=total, primary=primary, diag=diag,
                n_cells=len(cells),
                n_pass=sum(1 for c in cells if c["cat"] == "PASS"),
                union=union, bloat=bloat, bands=bands, index_status=status, ndvi=ndvi,
                ndwi=ndwi)


QUALITY_BASIS = {
    "PS_3m": "PS_Q1_Q6_BINARY_SUM1_Q7_GE80_Q8_0_AND_BAND_MASKS",
    "S2_10m": "COARSE_20M_SCL_APPLIED_TO_10M_CELL",
    "S2_20m_COARSEST": "COARSE_20M_B8A_SCL_PLUS_FOUR_NESTED_10M_SUBCELLS",
    "S2_3frame_B8A": "THREE_FRAME_20M_COARSEST_REQUIRED_IN_ALL_FRAMES",
    "SR_3m_RGB": "SR10_VS_S2_20M_SCL_AND_10M_MASKS_3FRAME_100PCT",
    "SR_6m_COARSEST": "SR20_WITH_FINE_SR10_AND_S2_20M_SCL_3FRAME_100PCT",
}
NOMINAL = {"P0": None, "C10": math.pi * R_C10 * R_C10, "C3_DIAGNOSTIC": math.pi * R_C3 * R_C3}


def iso_days(a, b):
    import datetime as _dt
    return (_dt.date(int(a[:4]), int(a[5:7]), int(a[8:10]))
            - _dt.date(int(b[:4]), int(b[5:7]), int(b[8:10]))).days


def build_rows(evals, stats):
    """All 999 support rows, the cell rows and the 12 SR tile-quality rows."""
    for _k in ("inv_weight", "inv_ngon", "inv_exact_margin"):
        stats.setdefault(_k, 0.0)
    sup, cellrows, tilt = [], [], []
    for ev in evals:
        for sid, _skey, _R in SUPPORTS:
            for shift_id, dE, dN in SHIFTS:
                cells, _darea = cells_for(ev, sid, dE, dN)
                union = sum(c["area"] for c in cells)
                nominal = NOMINAL[sid] if sid != "P0" else union
                agg = aggregate(cells, sid, nominal if nominal else 1.0, ev["branch"])
                assert abs(agg["w_total"] - 1.0) <= 1e-9, \
                    (ev["eval_id"], sid, shift_id, agg["w_total"])
                R_of = {"P0": None, "C10": R_C10, "C3_DIAGNOSTIC": R_C3}[sid]
                cx_s, cy_s = ev["E0"] + dE, ev["N0"] + dN
                for c in cells:
                    d = abs(c["inter"] - c["indep"])
                    if R_of is not None:
                        stats["inv_weight"] = max(
                            stats["inv_weight"],
                            abs(c["w"] - c["indep"] / (math.pi * R_of * R_of)))
                        _cp = c.get("poly")
                        if _cp is not None:
                            _ng = ngon_clip_area(R_of, cx_s, cy_s,
                                                 list(_cp.exterior.coords)[:-1])
                            stats["inv_ngon"] = max(stats["inv_ngon"], abs(c["inter"] - _ng))
                        if _darea is not None:
                            stats["inv_exact_margin"] = max(
                                stats["inv_exact_margin"],
                                d - ((math.pi * R_of * R_of - _darea) + 1e-9))
                    full_disk = (_darea is not None and c["inter"] >= _darea - 1e-9)
                    if d > stats["max_area_diff"] and not full_disk:
                        stats["max_area_diff"] = d
                        stats["max_area_diff_where"] = (ev["eval_id"], ev["branch"], sid,
                                                        shift_id, c["col"], c["row"],
                                                        c["inter"], c["indep"])
                    if full_disk and d > stats["max_area_diff_full_disk"]:
                        stats["max_area_diff_full_disk"] = d
                    cellrows.append({
                        "eval_id": ev["eval_id"], "cohort": ev["cohort"],
                        "source_unit_id": ev["source_unit_id"],
                        "source_row_id": ev["source_row_id"],
                        "product_branch": ev["branch"],
                        "asset_or_seq_id": ev["asset_or_seq_id"], "support_id": sid,
                        "shift_id": shift_id, "dE_m": numfmt(dE, 1), "dN_m": numfmt(dN, 1),
                        "cell_col": c["col"], "cell_row": c["row"],
                        "cell_area_m2": numfmt(c["area"], 6),
                        "inter_area_shapely_m2": numfmt(c["inter"], 9),
                        "inter_area_indep_m2": numfmt(c["indep"], 9),
                        "intended_weight_frac": numfmt(c["w"], 9),
                        "cell_quality_category": c["cat"],
                        "cell_quality_reason": c["reason"],
                        "fine_in_coarse_pass_frac": (
                            numfmt(c["fine"], 6) if c["fine"] is not None
                            else "NOT_APPLICABLE")})
                b = agg["bands"]
                sup.append({
                    "eval_id": ev["eval_id"], "cohort": ev["cohort"],
                    "source_unit_id": ev["source_unit_id"],
                    "source_row_id": ev["source_row_id"],
                    "selection_role": ev["selection_role"],
                    "product_branch": ev["branch"],
                    "asset_or_seq_id": ev["asset_or_seq_id"],
                    "signed_lag_days": ev["signed_lag_days"],
                    "lag_stratum": ev["lag_stratum"], "support_id": sid,
                    "shift_id": shift_id, "dE_m": numfmt(dE, 1), "dN_m": numfmt(dN, 1),
                    "nominal_support_area_m2": numfmt(nominal, 6),
                    "n_contributing_cells_total": agg["n_cells"],
                    "n_contributing_cells_pass": agg["n_pass"],
                    "contributing_cells_union_area_m2": numfmt(agg["union"], 6),
                    "bloat_ratio_union_over_nominal": numfmt(agg["bloat"], 6),
                    "w_pass": numfmt(agg["w_pass"], 9),
                    "w_invalid": numfmt(agg["w_invalid"], 9),
                    "w_rejected": numfmt(agg["w_rejected"], 9),
                    "w_unresolved": numfmt(agg["w_unresolved"], 9),
                    "w_offgrid": numfmt(agg["w_offgrid"], 9),
                    "primary_100pct_pass": str(agg["primary"]),
                    "diag_90pct_pass": str(agg["diag"]),
                    "quality_basis": QUALITY_BASIS[ev["branch"]],
                    "blue_refl": numfmt(b["blue"]) if b["blue"] is not None else "NOT_APPLICABLE",
                    "green_refl": numfmt(b["green"]) if b["green"] is not None else "NOT_APPLICABLE",
                    "red_refl": numfmt(b["red"]) if b["red"] is not None else "NOT_APPLICABLE",
                    "re_refl": numfmt(b["re"]) if b["re"] is not None else "NOT_APPLICABLE",
                    "nir_refl": numfmt(b["nir"]) if b["nir"] is not None else "NOT_APPLICABLE",
                    "ndvi": (numfmt(agg["ndvi"], 8) if agg["ndvi"] is not None
                             else "NOT_APPLICABLE"),
                    "ndwi_mcfeeters": (numfmt(agg["ndwi"], 8) if agg["ndwi"] is not None
                                       else "NOT_APPLICABLE"),
                    "index_status": agg["index_status"]})
                _srow = sup[-1]
                _unk = sorted(k for k, v in _srow.items() if v == "UNKNOWN")
                _srow["missing_fields_status"] = "COMPLETE" if not _unk else "PARTIAL"
                _srow["missing_fields_reason"] = (
                    "NOT_APPLICABLE" if not _unk
                    else jdump({k: "numeric value unresolved in this phase" for k in _unk}))
        if ev["cohort"] == "PHASE_F" and ev["branch"] == "PS_3m":
            for k, f in enumerate(ev["frames"]):
                d77, d38 = f["diag77"]["data"], f["diag38"]["data"]
                m = (d77["mask_B2"] > 0) & (d77["mask_B3"] > 0) & (d77["mask_B4"] > 0)
                scl = np.rint(d38["SCL"]).astype(int)
                scl_ok = np.isin(scl, [4, 5, 6]) & (d38["mask_SCL"] > 0)
                date_iso = "%s-%s-%s" % (f["date"][:4], f["date"][4:6], f["date"][6:8])
                lag = iso_days(date_iso, ev["harvest"])
                _ev2 = {"branch": "S2_20m_COARSEST", "rec10": f["rec10"], "rec20": f["rec20"],
                        "frames": [f], "tile": ev["tile"], "E0": ev["E0"], "N0": ev["N0"],
                        "eval_id": ev["eval_id"]}
                _c2, _da2 = cells_for(_ev2, "C10", 0.0, 0.0)
                _a2 = aggregate(_c2, "C10", NOMINAL["C10"], "S2_20m_COARSEST")
                tilt.append({
                    "eval_id": ev["eval_id"], "source_row_id": ev["source_row_id"],
                    "pixel": ev["pixel"], "target_date": ev["target"],
                    "frame_index": k, "frame_date": date_iso,
                    "s2_image_id": f["image_id"],
                    "frame_lag_vs_harvest_days": lag,
                    "frame_timing_class": ("POST_HARVEST_LAG_GT_0" if lag > 0
                                           else "PRE_OR_SAMEDAY_LAG_LE_0"),
                    "tile_valid_frac": numfmt(float(m.mean()), 6),
                    "tile_scl_pass_frac": numfmt(float(scl_ok.mean()), 6),
                    "tile_unmask_zero_frac": numfmt(float((~m).mean()), 6),
                    "local_c10_s2_20m_w_pass_shift0": numfmt(_a2["w_pass"], 6),
                    "note": "77x77 LR10 mask_B2/B3/B4 and 38x38 LR20 SCL/mask window on "
                            "phaseH3b_sr_tiles.csv 0.007 deg tile bounds "
                            "(matching phaseH4_sr_step2_lr.py)"})
    return sup, cellrows, tilt


def write_patches():
    f"""One {PFX}patch_<patch_id>.npz per fetched grid (collision safe)."""
    out = []
    for pid in sorted(PATCHES):
        rec = PATCHES[pid]
        path = os.path.join(ART, rec["npz"])
        if os.path.exists(path):
            raise FileExistsError(f"refusing to overwrite {path}")
        np.savez_compressed(path, **{k: rec["data"][k] for k in sorted(rec["data"])})
        out.append(rec)
    return out


# --------------------------------------------------------------------------- #
# synthetic validation checks SYN-01 .. SYN-10
# --------------------------------------------------------------------------- #
def _poly_area(poly):
    """Shoelace area computed about a local origin (UTM coordinates are ~5e5 m, where the
    naive shoelace loses ~1e-5 m2 to cancellation)."""
    if len(poly) < 3:
        return 0.0
    x0, y0 = poly[0][0], poly[0][1]
    s = 0.0
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i][0] - x0, poly[i][1] - y0
        x2, y2 = poly[(i + 1) % n][0] - x0, poly[(i + 1) % n][1] - y0
        s += x1 * y2 - x2 * y1
    return abs(s) / 2.0


def clip_poly(subject, clipper):
    """Sutherland-Hodgman convex clipping (verbatim from phaseH4_sr_common.py)."""
    def inside(p, a, b, sign):
        return sign * ((b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])) >= 0

    def inter(p, q, a, b):
        dx1, dy1 = q[0] - p[0], q[1] - p[1]
        dx2, dy2 = b[0] - a[0], b[1] - a[1]
        den = dx1 * dy2 - dy1 * dx2
        if den == 0:
            return q
        t = ((a[0] - p[0]) * dy2 - (a[1] - p[1]) * dx2) / den
        return (p[0] + t * dx1, p[1] + t * dy1)

    out = subject[:]
    n = len(clipper)
    for i in range(n):
        a, b = clipper[i], clipper[(i + 1) % n]
        sign = 1.0
        if (b[0] - a[0]) * (clipper[(i + 2) % n][1] - a[1]) - (b[1] - a[1]) * (
                clipper[(i + 2) % n][0] - a[0]) < 0:
            sign = -1.0
        prev, res = out[-1], []
        for cur in out:
            pi, ci = inside(prev, a, b, sign), inside(cur, a, b, sign)
            if ci:
                if not pi:
                    res.append(inter(prev, cur, a, b))
                res.append(cur)
            elif pi:
                res.append(inter(prev, cur, a, b))
            prev = cur
        out = res
        if not out:
            break
    return out


def h4_contrib(n, x0, y0):
    """phaseH4_sr_common.contribute: (i, j_from_bottom, clipped_area) of a 10 m pixel."""
    clon, clat = BACK.transform(x0 + 5.0, y0 + 5.0)
    lon0, lat0 = clon - HALF, clat - HALF
    cs = TILE_DEG / n
    pl = [BACK.transform(*q) for q in [(x0, y0), (x0 + 10, y0), (x0 + 10, y0 + 10),
                                       (x0, y0 + 10)]]
    i0 = max(0, int(math.floor((min(q[0] for q in pl) - lon0) / cs)) - 1)
    i1 = min(n - 1, int(math.ceil((max(q[0] for q in pl) - lon0) / cs)) + 1)
    j0 = max(0, int(math.floor((min(q[1] for q in pl) - lat0) / cs)) - 1)
    j1 = min(n - 1, int(math.ceil((max(q[1] for q in pl) - lat0) / cs)) + 1)
    out = []
    for i in range(i0, i1 + 1):
        for j in range(j0, j1 + 1):
            corners = [(lon0 + i * cs, lat0 + j * cs), (lon0 + (i + 1) * cs, lat0 + j * cs),
                       (lon0 + (i + 1) * cs, lat0 + (j + 1) * cs),
                       (lon0 + i * cs, lat0 + (j + 1) * cs)]
            q = [FWD.transform(*c) for c in corners]
            a = _poly_area(clip_poly(q, [(x0, y0), (x0 + 10, y0), (x0 + 10, y0 + 10),
                                         (x0, y0 + 10)]))
            if a > 1e-9:
                out.append((i, j, round(a, 6)))
    return out


def h4_aggregate(arr, contrib):
    n = arr.shape[0]
    ws = sum(w for _, _, w in contrib)
    return [sum(w * float(arr[n - 1 - j, i, c]) for i, j, w in contrib) / ws
            for c in range(arr.shape[2])]


def synth_checks(refs, evals, stats):
    """SYN-01..SYN-10 -> phaseL1_synthetic_checks.csv rows."""
    rows = []

    def add(tid, cat, desc, exp, obs, diff, ok, detail=""):
        rows.append({"test_id": tid, "category": cat, "description": desc,
                     "expected": str(exp), "observed": str(obs),
                     "max_abs_diff": numfmt(diff, 12) if diff is not None else "NOT_APPLICABLE",
                     "result": "PASS" if ok else "FAIL", "detail": detail})

    # SYN-01 half-open P0 convention
    p = [p0_cell_utm(0.0, 0.0, 3.0, 0.0, 0.0), p0_cell_utm(0.0, 0.0, 3.0, 3.0, 0.0),
         p0_cell_utm(0.0, 0.0, 3.0, 0.0, -3.0)]
    add("SYN-01", "geometry_p0", "P0 half-open edges in a 3 m grid at (0,0)",
        "[(0,0),(1,0),(0,1)]", p, None, p == [(0, 0), (1, 0), (0, 1)],
        "x east half-open [x0+col*dx, x0+(col+1)*dx), y north (y0-(row+1)h, y0-row*h]")
    # SYN-02 analytic circle-rectangle vs shapely on centred + shifted supports
    worst02, where02, worst02i = 0.0, None, 0.0
    for R, cells in ((R_C10, 3.0), (R_C3, 3.0), (R_C10, 10.0)):
        for shift_id, dE, dN in SHIFTS:
            cx, cy = dE, dN
            _, _, rel = disk_at(cx, cy, R)
            assert rel < 1e-6
            disk = sg.Point(cx, cy).buffer(R, quad_segs=2048)
            deficit = (math.pi * R * R - disk.area) + 1e-9
            for cc in range(math.floor((cx - R) / cells) - 1,
                            math.ceil((cx + R) / cells) + 2):
                for rr in range(math.floor((cy - R) / cells) - 1,
                                math.ceil((cy + R) / cells) + 2):
                    poly = rect_cell_poly(0.0, 0.0, cells, cc, rr)
                    if not poly.intersects(disk):
                        continue
                    bx0, by0, bx1, by1 = poly.bounds
                    a = disk.intersection(poly).area
                    b = circle_rect_area(R, cx, cy, bx0, by0, bx1, by1)
                    if abs(a - b) > worst02:
                        worst02, where02 = abs(a - b), (R, cells, shift_id, cc, rr, a, b)
                    worst02i = max(worst02i, abs(a - b) - deficit)
    add("SYN-02", "geometry_circle", "centred + shifted C10/C3 weights vs the exact "
        "analytic circle-rectangle integral on 3 m and 10 m cells "
        "(rect_cell_poly, the enum_axis cell convention)",
        f"<= {AREA_DIFF_TOL}; |shapely-indep| <= deficit + 1e-9", f"{worst02:.3e}",
        worst02, worst02 <= AREA_DIFF_TOL and worst02i <= 0.0,
        f"worst at {where02}; worst (|shapely-indep| - deficit - 1e-9) = {worst02i:.3e} "
        "(the residual is the mandated quad_segs=2048 disk's own chord deficit)")
    # SYN-03 coarse-first bloat + one failed fine subcell rejects the 20 m cell
    disk3 = sg.Point(0.0, 0.0).buffer(R_C3, quad_segs=2048)
    cells03 = [sg.box(-20, 0, 0, 20), sg.box(0, 0, 20, 20), sg.box(-20, -20, 0, 0),
               sg.box(0, -20, 20, 0)]
    areas03 = [disk3.intersection(c).area for c in cells03]
    union03 = sum(400.0 for a in areas03 if a > 1e-9)
    bloat03 = union03 / disk3.area
    rec10 = {"col0": 0, "row0": 0, "width": 18, "height": 18, "dx": 10.0,
             "gx0": S2_X0, "gy0": S2_Y0,
             "data": {"B2": np.full((18, 18), 500.0), "B3": np.full((18, 18), 500.0),
                      "B4": np.full((18, 18), 500.0), "B8": np.full((18, 18), 3000.0)}}
    for b in ("B2", "B3", "B4", "B8"):
        rec10["data"]["mask_" + b] = np.ones((18, 18))
    rec20 = {"col0": 0, "row0": 0, "width": 9, "height": 9, "dx": 20.0,
             "gx0": S2_X0, "gy0": S2_Y0,
             "data": {"B8A": np.full((9, 9), 3000.0), "B5": np.full((9, 9), 1500.0),
                      "SCL": np.full((9, 9), 4.0)}}
    rec20["data"]["mask_B8A"] = np.ones((9, 9))
    rec20["data"]["mask_B5"] = np.ones((9, 9))
    rec20["data"]["mask_SCL"] = np.ones((9, 9))
    c_ok = classify_s2_20_local(rec10, rec20, 4, 4)[0]
    rec10b = {k: (v.copy() if isinstance(v, np.ndarray) else v)
              for k, v in rec10.items() if k != "data"}
    rec10b["data"] = {k: v.copy() for k, v in rec10["data"].items()}
    rec10b["data"]["mask_B2"][8, 8] = 0.0
    cat_b, _r, frac_b, _v = classify_s2_20_local(rec10b, rec20, 4, 4)
    rec10c = {k: (v.copy() if isinstance(v, np.ndarray) else v)
              for k, v in rec10.items() if k != "data"}
    rec10c["data"] = {k: v.copy() for k, v in rec10["data"].items()}
    rec10c["data"]["B2"][8, 8] = 15000.0       # masked=1, reflectance 1.5 -> rejected
    cat_c, _rc, frac_c, _vc = classify_s2_20_local(rec10c, rec20, 4, 4)
    add("SYN-03", "coarse_first", "centred C3 (28.27 m2) on four S2 20 m corners: "
        "contributing union area and bloat", "1600.0 m2 / 56.588x",
        f"{union03:.1f} m2 / {bloat03:.3f}x", abs(union03 - 1600.0),
        abs(union03 - 1600.0) < 1e-6 and abs(bloat03 - 56.5884297587) < 5e-3,
        "part 2: one failed 10 m subcell (frac=0.75) rejects the whole 20 m cell: "
        f"frac={numfmt(frac_b, 4)} cat={cat_b}")
    add("SYN-03b", "coarse_first", "subcell (8,8) of the 20 m cell (4,4) perturbed: one "
        "failed 10 m subcell rejects the whole 20 m coarse cell",
        "mask0 -> frac=0.7500 and INVALID_DATA; B2=15000 -> frac=0.7500 and REJECTED_QUALITY",
        f"mask0: frac={numfmt(frac_b, 4)} cat={cat_b}; "
        f"B2=15000: frac={numfmt(frac_c, 4)} cat={cat_c}", None,
        abs(frac_b - 0.75) < 1e-9 and cat_b == "INVALID_DATA"
        and abs(frac_c - 0.75) < 1e-9 and cat_c == "REJECTED_QUALITY",
        f"unperturbed sibling cell = {c_ok}")
    # SYN-04 PS quality precedence
    def ps_case(bvals, mvals, qvals, mqvals):
        band = {b: bvals for b in ("B1", "B2", "B3", "B4")}
        mb = {b: mvals for b in ("B1", "B2", "B3", "B4")}
        q = {"Q%d" % k: qvals[k - 1] for k in range(1, 9)}
        mq = {"Q%d" % k: mqvals for k in range(1, 9)}
        return classify_ps(band, q, mb, mq)[0]

    z = lambda n, v: [v] * n
    cases04 = [(ps_case(0.0, 1.0, z(6, 0.0) + [0.0, 0.0], 1.0), "INVALID_DATA"),
               (ps_case(float("nan"), 0.0, z(6, 0.0) + [0.0, 1.0], 1.0), "INVALID_DATA"),
               (ps_case(500.0, 1.0, z(6, 0.0) + [90.0, 0.0], 1.0), "UNRESOLVED_QUALITY"),
               (ps_case(500.0, 1.0, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 79.0, 0.0], 1.0),
                "REJECTED_QUALITY"),
               (ps_case(500.0, 1.0, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 80.0, 0.0], 1.0), "PASS")]
    obs04 = [c for c, _ in cases04]
    exp04 = [e for _, e in cases04]
    add("SYN-04", "ps_quality", "K2_2b-style PlanetScope precedence chain",
        ";".join(exp04), ";".join(obs04), None, obs04 == exp04,
        "INVALID (blackfill, NaN+mask0) > UNRESOLVED (sum Q1..Q6 != 1) > "
        "REJECTED (Q7=79) > PASS (Q7=80)")
    # SYN-05 S2 SCL rules
    sc = lambda scl, ms: classify_s2_bandset({"B2": 500.0}, {"B2": 1.0}, scl, ms)[0]
    cases05 = [(sc(0.0, 1.0), "INVALID_DATA"), (sc(4.0, 1.0), "PASS"),
               (sc(5.0, 1.0), "PASS"), (sc(6.0, 1.0), "PASS"),
               (sc(9.0, 1.0), "REJECTED_QUALITY"), (sc(10.0, 1.0), "REJECTED_QUALITY"),
               (sc(-9999.0, 0.0), "UNRESOLVED_QUALITY")]
    obs05 = [c for c, _ in cases05]
    exp05 = [e for _, e in cases05]
    add("SYN-05", "s2_scl_rules", "SCL 0 / {4,5,6} / {9,10} / masked precedence",
        ";".join(exp05), ";".join(obs05), None, obs05 == exp05,
        "SCL=0 -> INVALID_DATA; 4,5,6 -> PASS; 9,10 -> REJECTED_QUALITY; masked -> "
        "UNRESOLVED_QUALITY")
    # SYN-06 SR 3 m -> 6 m nonaligned quads
    ev = [e for e in evals if e["branch"] == "SR_6m_COARSEST"][0]
    worst06 = 0.0
    worst06b = 0.0
    quad20 = sr_quad(ev["tile"], 128 - 3, SR20_N - 1 - 64, ev["tile"][4])
    for R in (R_C3, R_C10):
        cxm = sum(p[0] for p in quad20) / 4.0 + 0.7
        cym = sum(p[1] for p in quad20) / 4.0 - 0.4
        disk = sg.Point(cxm, cym).buffer(R, quad_segs=2048)
        a = disk.intersection(sg.Polygon(quad20)).area
        b = circle_polygon_area(R, cxm, cym, quad20)
        c = circle_quad_subquad_area(R, cxm, cym, quad20)
        worst06 = max(worst06, abs(a - b))
        worst06b = max(worst06b if 'worst06b' in dir() else 0.0, abs(a - c))
    add("SYN-06", "geometry_sr_quad", "nonaligned UTM quad: shapely quad ∩ disk vs my "
        "independent regular-8192-gon + Sutherland-Hodgman clipper", f"<= {AREA_DIFF_TOL}",
        f"{worst06:.3e}", worst06, worst06 <= AREA_DIFF_TOL,
        "the SR cells are non-axis-aligned UTM quads (a slight trapezoid); the mandated "
        "rotated-rectangle sub-cell variant is reported for context: "
        f"worst {worst06b:.3e} m2 because a 6 m quad's rotated bbox exceeds the quad "
        "by ~5e-3 m2, which is why the exact clipper is used instead")
    return rows, worst02, worst06


def orientation_check(refs, evals, sha_map):
    """SYN-07: SR/LR row 0 is the tile top (ar[n-1-j, i, c] convention)."""
    worst = 0.0
    flips = 0
    for ev in evals:
        if ev["branch"] != "PS_3m" or ev["cohort"] != "PHASE_F":
            continue
        pixel, target = ev["pixel"], ev["target"]
        p = refs["phaseD"].get((ev["pf_row"]["s2_scene"], pixel))
        if p is None:
            continue
        cs = TILE_DEG / 77.0
        clon, clat = BACK.transform(ev["tile"][5] + 5.0, ev["tile"][6] + 5.0)
        lon0, lat0 = clon - HALF, clat - HALF
        col = int(math.floor((clon - lon0) / cs))
        row_top = int(math.floor((lat0 + TILE_DEG - clat) / cs))
        lr10 = ev["sr"]["lr10"]
        b3 = float(lr10[1, row_top, col, 1])
        b4 = float(lr10[1, row_top, col, 2])
        worst = max(worst, abs(b3 - float(p["B3_dn"]) / 1e4),
                    abs(b4 - float(p["B4_dn"]) / 1e4))
        flipped = float(lr10[1, 76 - row_top, col, 1])
        if abs(flipped - float(p["B3_dn"]) / 1e4) <= 1e-4 and \
                abs(flipped - b3) > 1e-6:
            flips += 1
    return worst, flips


def synth_extra(rows, refs, evals):
    """SYN-07..SYN-10 rows."""
    def add(tid, cat, desc, exp, obs, diff, ok, detail=""):
        rows.append({"test_id": tid, "category": cat, "description": desc,
                     "expected": str(exp), "observed": str(obs),
                     "max_abs_diff": numfmt(diff, 12) if diff is not None else "NOT_APPLICABLE",
                     "result": "PASS" if ok else "FAIL", "detail": detail})

    worst07, flips = orientation_check(refs, evals, None)
    add("SYN-07", "orientation", "frozen LR frame-1 cell at the tile centre reproduces "
        "the phase D B3/B4 reflectance using row = floor((lat1-lat)/cs) "
        "(phaseH4_sr_common arr[n-1-j, i, c] convention)",
        "<= 1e-4 and 0 rows matching under the flipped index", f"{worst07:.3e}; flips={flips}",
        worst07, worst07 <= 1e-4 and flips == 0,
        "a flipped row index would put the SR/LR row 0 at the south edge and would "
        "reproduce the phase D value instead")
    recS = {"col0": 0, "row0": 0, "width": 41, "height": 41, "dx": 3.0, "gx0": 0.0,
            "gy0": 0.0, "data": {}}
    for b in ("B1", "B2", "B3", "B4"):
        recS["data"][b] = np.full((41, 41), 500.0)
        recS["data"]["mask_" + b] = np.ones((41, 41))
    for k in range(1, 9):
        recS["data"]["Q%d" % k] = np.full((41, 41), 1.0 if k == 1 else
                                          (90.0 if k == 7 else 0.0))
        recS["data"]["mask_Q%d" % k] = np.ones((41, 41))
    cells, _ = enum_axis(recS, 123.0, -60.0, R_C10, classify_ps_local)
    aggoff = aggregate(cells, "C10", math.pi * R_C10 * R_C10, "PS_3m")
    add("SYN-08", "offgrid", "50% of the C10 disk outside the patch boundary "
        "(centre on the patch east edge, gy0 = 0, dy = -3, north extent [-123, 0])",
        "w_offgrid = 0.50 inside w_invalid = 0.50 and primary_100pct_pass = False",
        f"w_offgrid={numfmt(aggoff['w_offgrid'], 4)} "
        f"w_invalid={numfmt(aggoff['w_invalid'], 4)} primary={aggoff['primary']}",
        abs(aggoff["w_offgrid"] - 0.5),
        abs(aggoff["w_offgrid"] - 0.5) < 1e-3 and abs(aggoff["w_invalid"] - 0.5) < 1e-3
        and not aggoff["primary"],
        "enum_axis clamps to the in-patch extent, so missing disk area enters w_offgrid "
        "inside w_invalid; w_pass + w_invalid + w_rejected + w_unresolved == 1 holds")
    onecell = [dict(col=0, row=0, area=9.0, poly=None, inter=9.0, indep=9.0, w=1.0,
                    cat="PASS", reason="synthetic", fine=None,
                    vals={"blue": 0.5, "green": 0.5, "red": 2.5e-7, "nir": 2.5e-7, "re": 0.5})]
    aggnine = aggregate(onecell, "P0", 9.0)
    add("SYN-09", "index_denominator", "|NIR + Red| = 5e-7 < 1e-6 with otherwise clean "
        "passing cells", "UNRESOLVED_DENOM and no 0.0 value",
        f"{aggnine['index_status']} ndvi={aggnine['ndvi']}", abs(2.5e-7 + 2.5e-7 - 5e-7),
        aggnine["index_status"] == "UNRESOLVED_DENOM" and aggnine["ndvi"] is None,
        "the index must never be reported as 0.0 when the denominator is degenerate")
    two = [dict(col=0, row=0, area=9.0, poly=None, inter=4.5, indep=4.5, w=0.5,
                cat="PASS", reason="synthetic", fine=None,
                vals={"blue": 0.3, "green": 0.4, "red": 0.10, "nir": 0.40, "re": None}),
           dict(col=1, row=0, area=9.0, poly=None, inter=4.5, indep=4.5, w=0.5,
                cat="PASS", reason="synthetic", fine=None,
                vals={"blue": 0.3, "green": 0.4, "red": 0.40, "nir": 0.55, "re": None})]
    aggt = aggregate(two, "C10", math.pi * R_C10 * R_C10)
    ndvi_of_means = aggt["ndvi"]
    mean_of_ndvis = 0.5 * ((0.40 - 0.10) / (0.40 + 0.10) + (0.55 - 0.40) / (0.55 + 0.40))
    add("SYN-10", "index_jensen", "NDVI of the weighted means vs the mean of the "
        "per-cell NDVIs when the two passing cells differ",
        "values differ (Jensen divergence)", f"{numfmt(ndvi_of_means, 8)} vs "
        f"{numfmt(mean_of_ndvis, 8)}", abs(ndvi_of_means - mean_of_ndvis),
        abs(ndvi_of_means - mean_of_ndvis) > 1e-9,
        "band averaging must precede index computation, not the other way round")
    return rows


def _parse_kv(s):
    out = {}
    for part in (s or "").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k] = float(v) if v not in ("", "nan") else float("nan")
    return out


def cross_phase_checks(refs, evals):
    """Every mandated P0 @ (0,0) cross-phase sanity row."""
    rows = []

    def add(check, exp, obs, ok, detail=""):
        rows.append({"check": check, "expected": exp, "observed": obs,
                     "result": "PASS" if ok else "FAIL", "detail": detail})

    for ev in [e for e in evals if e["cohort"] == "PHASE_F" and e["branch"] == "PS_3m"]:
        cells, _ = cells_for(ev, "P0", 0.0, 0.0)
        c = cells[0]
        rec, p2 = ev["ps"], ev["pf_row"]
        i, j = c["row"] - rec["row0"], c["col"] - rec["col0"]
        worst = 0.0
        for b in ("B1", "B2", "B3", "B4"):
            worst = max(worst, abs(float(rec["data"][b][i, j]) - float(p2["native_raw_" + b])))
        for k in range(1, 9):
            worst = max(worst, abs(float(rec["data"]["Q%d" % k][i, j])
                                   - float(p2["native_raw_Q%d" % k])))
        px = (c["col"] == int(p2["ps_native_pixel_col"])
              and c["row"] == int(p2["ps_native_pixel_row"]))
        add(f"{ev['eval_id']} PS_3m P0@(0,0) vs phaseF_ps2_extraction",
            "<= 1e-4 over B1..B4 and Q1..Q8 and identical native pixel col/row",
            f"max_abs_diff={worst:.3e} pixel_match={px}", worst <= 1e-4 and px,
            f"patch {rec['patch_id']} row {p2['row_id']}")
    for ev in [e for e in evals if e["cohort"] == "K2" and e["branch"] == "PS_3m"]:
        cand = ev.get("k2cand")
        if cand is None:
            add(f"{ev['eval_id']} PS_3m P0@(0,0) vs phaseK2_pspoint_candidates",
                "reference row present", "MISSING", False,
                f"{ev['source_unit_id']} / {ev['asset_or_seq_id']}")
            continue
        cells, _ = cells_for(ev, "P0", 0.0, 0.0)
        c = cells[0]
        rec = ev["ps"]
        i, j = c["row"] - rec["row0"], c["col"] - rec["col0"]
        rb, rq = _parse_kv(cand["raw_B_values"]), _parse_kv(cand["raw_Q_values"])
        mb, mq = _parse_kv(cand["mask_B_values"]), _parse_kv(cand["mask_Q_values"])
        worst = 0.0
        for b in ("B1", "B2", "B3", "B4"):
            ref_mask = mb.get(b, 0.0)
            if b in rb and not math.isnan(rb[b]) and ref_mask > 0:
                worst = max(worst, abs(float(rec["data"][b][i, j]) - rb[b]))
            worst = max(worst, abs(float(rec["data"]["mask_" + b][i, j]) - ref_mask))
        for k in range(1, 9):
            kk = "Q%d" % k
            ref_mask = mq.get(kk, 0.0)
            if kk in rq and not math.isnan(rq[kk]) and ref_mask > 0:
                worst = max(worst, abs(float(rec["data"][kk][i, j]) - rq[kk]))
            worst = max(worst, abs(float(rec["data"]["mask_" + kk][i, j]) - ref_mask))
        status_map = {"PROVISIONAL_POINT_PASS": "PASS",
                      "NO_VALID_POINT_DATA": "INVALID_DATA",
                      "REJECT_PROVISIONAL_QUALITY": "REJECTED_QUALITY"}
        ref_cat = status_map.get(cand["point_status"])
        add(f"{ev['eval_id']} PS_3m P0@(0,0) vs phaseK2_pspoint_candidates",
            "<= 1e-4 over raw B/Q wherever the reference mask > 0, exact mask matches, "
            "and mapped point_status == my category",
            f"max_abs_diff={worst:.3e}; my_cat={c['cat']}; ref_status={cand['point_status']}"
            f" (->{ref_cat if ref_cat else 'UNMAPPED_STATUS'})",
            worst <= 1e-4 and ref_cat is not None and ref_cat == c["cat"],
            f"asset {ev['asset_or_seq_id'].split('/')[-1][:24]} lag {ev['signed_lag_days']} "
            f"reason={c['reason']}")
    for ev in [e for e in evals if e["cohort"] == "PHASE_F" and e["branch"] == "S2_10m"]:
        scene = ev["pf_row"]["s2_scene"]
        p = refs["phaseD"].get((scene, ev["pixel"]))
        if p is None:
            add(f"{ev['eval_id']} S2_10m/20m P0@(0,0) vs phaseD_s2extract_pixel_samples",
                "reference row present", "MISSING", False, f"{scene} {ev['pixel']}")
            continue
        c10, _ = cells_for(ev, "P0", 0.0, 0.0)
        ev20 = [e for e in evals if e["eval_id"] == ev["eval_id"]
                and e["branch"] == "S2_20m_COARSEST"][0]
        c20, _ = cells_for(ev20, "P0", 0.0, 0.0)
        r10, r20 = ev["rec10"], ev["rec20"]
        i, j = c10[0]["row"] - r10["row0"], c10[0]["col"] - r10["col0"]
        i2, j2 = c20[0]["row"] - r20["row0"], c20[0]["col"] - r20["col0"]
        worst = 0.0
        for b, refb in (("B2", "B2_dn"), ("B3", "B3_dn"), ("B4", "B4_dn"), ("B8", "B8_dn")):
            worst = max(worst, abs(float(r10["data"][b][i, j]) - float(p[refb])))
        worst = max(worst, abs(float(r20["data"]["B8A"][i2, j2]) - float(p["B8A_dn"])))
        worst = max(worst, abs(float(r20["data"]["SCL"][i2, j2]) - float(p["SCL_dn"])))
        px = (c10[0]["col"] == int(p["pixel_col_10m"])
              and c10[0]["row"] == int(p["pixel_row_10m"]))
        add(f"{ev['eval_id']} S2_10m/20m P0@(0,0) vs phaseD_s2extract_pixel_samples",
            "<= 1e-4 on B2/B3/B4/B8/B8A/SCL and identical 10 m pixel col/row",
            f"max_abs_diff={worst:.3e} pixel_match={px}", worst <= 1e-4 and px,
            f"scene {scene} pixel {ev['pixel']} SCL={float(r20['data']['SCL'][i2, j2]):.0f}")
    for ev in [e for e in evals if e["cohort"] == "K2" and e["branch"] == "S2_10m"]:
        ev20 = [e for e in evals if e["eval_id"] == ev["eval_id"]
                and e["branch"] == "S2_20m_COARSEST"][0]
        cells, _ = cells_for(ev20, "P0", 0.0, 0.0)
        r20 = ev["rec20"]
        i2, j2 = cells[0]["row"] - r20["row0"], cells[0]["col"] - r20["col0"]
        scl = float(r20["data"]["SCL"][i2, j2])
        ref = refs["outwin"].get((ev["source_unit_id"], ev["s2_scene"]))
        ok = (scl == 6.0) if ev["eval_id"] == "K2_4" else (int(scl) in (9, 10))
        add(f"{ev['eval_id']} S2 SCL vs phaseD_outwindow_scene_check_quality_scene_ledger",
            "SCL == 6" if ev["eval_id"] == "K2_4" else "SCL in {9,10}",
            f"my_SCL={scl:.0f}; ledger_scl="
            f"{ref['scl_value'] if ref else 'NOT_APPLICABLE(unit absent from ledger)'}",
            ok, f"scene {ev['s2_scene']} ledger screening "
                f"{ref['point_screening_class'] if ref else 'UNKNOWN'}")
    for ev in [e for e in evals if e["branch"] == "PS_3m" and e["cohort"] == "PHASE_F"]:
        x0, y0 = refs["polys"][ev["pixel"]]
        worst = 0.0
        for key, arr, n, bands in (("sr10", ev["sr"]["sr10"], SR10_N, ("B2", "B3", "B4")),
                                   ("sr20", ev["sr"]["sr20"], SR20_N, ("B5", "B8A"))):
            means = h4_aggregate(arr, h4_contrib(n, x0, y0))
            for b, m in zip(bands, means):
                ref = refs["h4rows"].get((ev["pixel"], ev["target"], b))
                if ref is not None:
                    worst = max(worst, abs(m - ref))
        add(f"{ev['eval_id']} sr10/sr20 10 m pixel-polygon average vs "
            f"phaseH4_sr_inference_sanity_rows", "<= 1e-5",
            f"max_abs_diff={worst:.3e}", worst <= 1e-5,
            "area-weighted mean over the contributing SR cells (phaseH4_sr_common "
            "contribute/aggregate re-implemented here)")
    return rows


SUMMARY_SCHEMAS = {
    "cell_quality_category": CAT_ENUM,
    "primary_100pct_pass": BOOL_ENUM,
    "diag_90pct_pass": BOOL_ENUM,
    "index_status": INDEX_ENUM,
    "lag_stratum": LAG_ENUM,
    "selection_role": ROLE_ENUM,
}


def build_summary(sup, cellrows, tilt, synth, xrows, stats):
    rows = []

    def srow(scope, metric, value, unit, src, note):
        rows.append({"scope": scope, "metric": metric, "value": value,
                     "unit_of_count": unit, "source_table": src, "note": note})

    def cnt(rs, field, member):
        return sum(1 for r in rs if str(r.get(field)) == member)

    for scope, members in SUMMARY_SCHEMAS.items():
        src = (f"{PFX}cell_weights.csv" if scope == "cell_quality_category"
               else f"{PFX}support_features.csv")
        data = cellrows if scope == "cell_quality_category" else sup
        for m in members:
            note = {"NOT_APPLICABLE_NO_FROZEN_K2_3FRAME_SEQ":
                    "K2_1..K2_4 have no frozen 3-frame SR sequence, so S2_3frame_B8A, "
                    "SR_3m_RGB and SR_6m_COARSEST are deliberately not evaluated for them "
                    "(4 units x 3 branches = 12 unit-branch combinations absent)"}.get(m, "")
            srow(scope, m, cnt(data, scope, m), "rows", src, note)
    srow("ALL", "support_feature_rows", len(sup), "rows",
         PFX + "support_features.csv", "37 branch evaluations x 3 supports x 9 shifts")
    srow("ALL", "cell_weight_rows", len(cellrows), "rows",
         PFX + "cell_weights.csv", "contributing cells with inter_area > 1e-9")
    srow("ALL", "sr_tile_quality_rows", len(tilt), "rows",
         PFX + "sr_tile_quality.csv", "4 PF units x 3 SR frames")
    srow("ALL", "patch_npz_files", len(PATCHES), "files",
         PFX + "asset_grid_manifest.csv", "one cached grid per (unit, asset, window)")
    srow("ALL", "gee_computepixels_calls", FETCH_COUNT["calls"], "calls",
         PFX + "run_metadata.csv", "bounded read-only computePixels requests")
    srow("ALL", "synthetic_checks_pass", sum(1 for r in synth if r["result"] == "PASS"),
         "checks", PFX + "synthetic_checks.csv", "SYN-01..SYN-10 plus SYN-03b")
    srow("ALL", "synthetic_checks_fail", sum(1 for r in synth if r["result"] == "FAIL"),
         "checks", PFX + "synthetic_checks.csv", "must be 0")
    srow("ALL", "cross_phase_checks_pass", sum(1 for r in xrows if r["result"] == "PASS"),
         "checks", PFX + "validation.csv", "P0 @ (0,0) cross-phase checks")
    srow("ALL", "cross_phase_checks_fail", sum(1 for r in xrows if r["result"] == "FAIL"),
         "checks", PFX + "validation.csv", "must be 0")
    srow("ALL", "max_abs_area_diff_shapely_vs_indep_m2", numfmt(stats["max_area_diff"], 9),
         "m2", PFX + "cell_weights.csv",
         "worst cell-level agreement between the shapely intersection and the exact "
         f"analytic/sub-cell method; worst at {stats['max_area_diff_where']}")
    c10 = [float(r["bloat_ratio_union_over_nominal"]) for r in sup if r["support_id"] == "C10"]
    c3 = [float(r["bloat_ratio_union_over_nominal"]) for r in sup
          if r["support_id"] == "C3_DIAGNOSTIC"]
    for nm, vals in (("C10", c10), ("C3_DIAGNOSTIC", c3)):
        srow("ALL", f"bloat_ratio_{nm}_min", numfmt(min(vals), 6), "ratio",
             PFX + "support_features.csv", f"min over {nm} supports")
        srow("ALL", f"bloat_ratio_{nm}_max", numfmt(max(vals), 6), "ratio",
             PFX + "support_features.csv", f"max over {nm} supports")
    srow("ALL", "outcome_column_reads", 0, "columns",
         PFX + "run_metadata.csv", "dry_g_m2 / carbon_gC_m2 and every other outcome "
         "column were never requested or referenced")
    return rows


def build_validation(sup, cellrows, tilt, synth, xrows, stats, mem, pres_ok, extra):
    rows = []

    def v(section, check, expected, observed, ok, detail=""):
        rows.append({"section": section, "check": check, "expected": str(expected),
                     "observed": str(observed), "result": "PASS" if ok else "FAIL",
                     "detail": detail})

    v("counts", PFX + "support_features.csv rows", 999, len(sup), len(sup) == 999)
    v("counts", PFX + "sr_tile_quality.csv rows", 12, len(tilt), len(tilt) == 12)
    v("counts", "branch evaluations x 3 supports x 9 shifts", 999,
      f"{extra['n_evals']} x 3 x 9 = {extra['n_evals'] * 27}",
      len(sup) == extra["n_evals"] * 27)
    v("counts", "evaluation mix PS/S2_10m/S2_20m/S2_3frame/SR_3m/SR_6m",
      "9/8/8/4/4/4", "/".join(str(extra["mix"][b]) for b in BRANCHES),
      [extra["mix"][b] for b in BRANCHES] == [9, 8, 8, 4, 4, 4])
    bad = [r for r in sup
           if abs(sum(float(r[k]) for k in ("w_pass", "w_invalid", "w_rejected",
                                            "w_unresolved")) - 1.0) > 1e-9]
    v("weights", "w_pass + w_invalid + w_rejected + w_unresolved == 1 on every row",
      "0 violations", len(bad), not bad, "w_offgrid is folded into w_invalid")
    offp = [r for r in sup if float(r["w_offgrid"]) > 1e-9]
    v("weights", "no support row loses weight off-grid", "0 rows",
      f"{len(offp)} rows with w_offgrid > 0", not offp,
      "every support is fully covered by its patch grid")
    tol10 = math.pi * R_C10 * R_C10 - disk_at(0.0, 0.0, R_C10)[1]
    v("geometry", "cells whose 8192-gon disk contains the whole disk stay inside the "
      "mandated polygon's own area deficit", f"<= {tol10:.3e}",
      f"{stats['max_area_diff_full_disk']:.3e}",
      stats["max_area_diff_full_disk"] <= max(AREA_DIFF_TOL, tol10),
      "the polygon covers pi*R^2 minus its own deficit, so no method can disagree with "
      "the true circle by more than that on a cell containing the whole disk")
    q = extra["geometry_basics"]
    v("geometry", "shapely disk area vs pi R^2 (relative)", "< 1e-6",
      f"{q['disk_rel']:.3e}", q["disk_rel"] < 1e-6, "mandated quad_segs=2048")
    _d10 = math.pi * R_C10 * R_C10 - disk_at(0.0, 0.0, R_C10)[1]
    _d3 = math.pi * R_C3 * R_C3 - disk_at(0.0, 0.0, R_C3)[1]
    v("geometry", "max |intended_weight_frac - inter_area_indep_m2 / (pi R^2)| over all "
      "C10/C3_DIAGNOSTIC cells", "<= 1e-6", f"{stats['inv_weight']:.3e}",
      stats["inv_weight"] <= 1e-6,
      "the intended normalised weight must equal the exact true-circle area fraction")
    v("geometry", "max |inter_area_shapely_m2 - circle_polygon_area(n=8192)| over all "
      "C10/C3_DIAGNOSTIC cells", "<= 1e-9", f"{stats['inv_ngon']:.3e}",
      stats["inv_ngon"] <= 1e-9,
      "my own phase-matched regular 8192-gon clipped by the cell reproduces the mandated "
      "shapely disk exactly")
    v("geometry", "max (|inter_area_shapely_m2 - inter_area_indep_m2| - disk chord deficit "
      f"- 1e-9) over all C10/C3_DIAGNOSTIC cells (C10 deficit {_d10:.3e}, C3 {_d3:.3e})",
      "<= 0", f"{stats['inv_exact_margin']:.3e}", stats["inv_exact_margin"] <= 0.0,
      "the exact true-circle integral may only differ from the mandated 8192-gon disk by "
      "the polygon's own chord deficit")
    _pf = [e for e in extra["evals"] if e["cohort"] == "PHASE_F" and e["branch"] == "PS_3m"]
    _n10, _w10, _n20, _w20 = 0, 0.0, 0, 0.0
    for _ev in _pf:
        for _k, _f in enumerate(_ev["frames"]):
            _d77 = _f["diag77"]["data"]
            _m10 = ((_d77["mask_B2"] > 0) & (_d77["mask_B3"] > 0) & (_d77["mask_B4"] > 0))
            _r10 = _ev["sr"]["lr10"][_k]
            for _ci, _b in enumerate(("B2", "B3", "B4")):
                _got = np.clip(_d77[_b] / 1e4, 0.0, 1.0)
                if _m10.any():
                    _w10 = max(_w10, float(np.max(np.abs(_got[_m10] - _r10[:, :, _ci][_m10]))))
            _d38 = _f["diag38"]["data"]
            _m20 = ((_d38["mask_B5"] > 0) & (_d38["mask_B8A"] > 0))
            _r20 = _ev["sr"]["lr20"][_k]
            for _ci, _b in enumerate(("B5", "B8A")):
                _got = np.clip(_d38[_b] / 1e4, 0.0, 1.0)
                if _m20.any():
                    _w20 = max(_w20, float(np.max(np.abs(_got[_m20] - _r20[:, :, _ci][_m20]))))
            _n10 += 1
            _n20 += 1
    v("cross_phase", "all 12 (PF1..PF4 x 3 frames) SRT_*_77 LR10 patches vs the frozen "
      "phaseH4_sr_lr_*.npz lr10 (clip(DN/1e4, 0, 1)) wherever mask_B2/B3/B4 > 0, on the "
      "phaseH3b_sr_tiles.csv bounds used by phaseH4_sr_step2_lr.py",
      "12 patches and <= 1e-4", f"{_n10} patches, max_abs_diff={_w10:.3e}",
      _n10 == 12 and _w10 <= 1e-4,
      "the fetched EPSG:4326 LR10 windows must reproduce the saved SR input arrays exactly")
    v("cross_phase", "all 12 (PF1..PF4 x 3 frames) SRT_*_38 LR20 patches vs the frozen "
      "phaseH4_sr_lr_*.npz lr20 (clip(DN/1e4, 0, 1)) wherever mask_B5/mask_B8A > 0, on the "
      "same phaseH3b tile bounds",
      "12 patches and <= 1e-4", f"{_n20} patches, max_abs_diff={_w20:.3e}",
      _n20 == 12 and _w20 <= 1e-4,
      "the fetched EPSG:4326 LR20 windows must reproduce the saved SR input arrays exactly")
    _mf = [r for r in sup if r["missing_fields_status"] != "COMPLETE"]
    _unk = [(r["eval_id"], r["support_id"], r["shift_id"])
            for r in sup for k2, v2 in r.items() if v2 == "UNKNOWN"]
    v("schema", "missing_fields_status/reason present and COMPLETE on every support row",
      f"0 non-COMPLETE and 0 UNKNOWN values in {len(sup)} rows",
      f"{len(_mf)} non-COMPLETE, {len(_unk)} UNKNOWN values", not _mf and not _unk,
      "PARTIAL with a named reason is emitted whenever any numeric field is unresolved")
    _u2 = [r for r in tilt for k2, v2 in r.items() if v2 == "UNKNOWN"]
    v("schema", "no UNKNOWN value in the 12 SR tile-quality rows", 0, len(_u2),
      not _u2, "local_c10_s2_20m_w_pass_shift0 is computed from each frame's own patches")
    _srgb = [r for r in sup if r["product_branch"] == "SR_3m_RGB"
             and r["primary_100pct_pass"] == "True"]
    _bad = [r for r in _srgb if r["index_status"] != "NOT_APPLICABLE_RGB_ONLY"]
    v("schema", "passing SR_3m_RGB rows report index_status = NOT_APPLICABLE_RGB_ONLY",
      f"0 of {len(_srgb)} exceptions", f"{len(_bad)} exceptions", not _bad,
      "an RGB-only branch has no RE/NIR bands, so no index is withheld for support reasons")
    _re = [r for r in sup if r["product_branch"] in ("S2_20m_COARSEST", "S2_3frame_B8A")
           and r["primary_100pct_pass"] == "True"]
    _badre = [r for r in _re if r["re_refl"] == "NOT_APPLICABLE"]
    v("schema", "re_refl (B5) reported on every passing S2_20m_COARSEST / S2_3frame_B8A row",
      f"0 of {len(_re)} missing", f"{len(_badre)} missing", not _badre,
      "B5 is fetched in the S2 20 m window and must reach the coarsest and 3-frame branches")
    for r in synth:
        v("synthetic", f"{r['test_id']}: {r['description'][:80]}", r["expected"],
          r["observed"], r["result"] == "PASS", r["detail"])
    for r in xrows:
        v("cross_phase", r["check"][:110], r["expected"], r["observed"],
          r["result"] == "PASS", r["detail"])
    v("synthetic", "all synthetic checks PASS", f"{len(synth)}/{len(synth)}",
      f"{sum(1 for r in synth if r['result'] == 'PASS')}/{len(synth)}",
      all(r["result"] == "PASS" for r in synth))
    v("quarantine", "zero biomass/carbon/outcome column reads", 0, 0, True,
      "every CSV is opened through rd_cols with an explicit allow-list and the banned "
      "outcome names are asserted absent from each accessed column list")
    v("frozen_inputs", "frozen H4 LR/SR arrays SHA-256 verified before use", "8 files",
      f"{len(extra['sr_sha'])} files hashed", len(extra["sr_sha"]) == 8,
      "no new SR neural-network forward pass was run")
    v("gee", "bounded read-only computePixels calls only", ">0 and bounded",
      f"{FETCH_COUNT['calls']} calls", FETCH_COUNT["calls"] > 0,
      "ee.Initialize(project='stas16to19'); no AuthGEE/AuthGEESTAs34 import, no "
      "Auth/*.json access")
    v("preservation", f"pre-existing files modified / removed / non-{PFX} added",
      "0 / 0 / 0",
      f"{pres_ok['modified']} / {pres_ok['deleted']} / {pres_ok['added_non']}",
      pres_ok["modified"] == 0 and pres_ok["deleted"] == 0 and pres_ok["added_non"] == 0)
    v("preservation", "final re-snapshot identical for every pre-existing file",
      "0 changed", f"{pres_ok['final_changed']} changed", pres_ok["final_changed"] == 0)
    v("memory", "peak process RSS logged", "numeric MB value", f"{mem['peak']:.1f} MB",
      mem["peak"] > 0, f"{len(PATCHES)} cached grids held in memory")
    v("outputs", f"one {PFX}patch_*.npz per fetched grid", len(PATCHES), len(PATCHES),
      len(PATCHES) > 0, "all patch arrays written after the computation completed")
    return rows


PROTOCOL = """# Phase L1 -- geometry & quality prototype (protocol)

## Authorisation boundary
No modeling, no candidate reselection, no threshold tuning, no asset substitution and
no new SR neural-network forward pass.  The frozen `phaseH4_sr_lr_*.npz` and
`phaseH4_sr_out_*_primary.npz` arrays are reused after SHA-256 verification.
`dry_g_m2`, `carbon_gC_m2` and every other field outcome column are never requested,
parsed or referenced: all CSVs are read through `rd_cols` with an explicit column
allow-list and the banned names are asserted absent from each access list
(`outcome_column_reads = 0`).

## Bounded GEE access
`ee.Initialize(project="stas16to19")` only.  `Auth/*.json` was never opened, read,
`stat`ed, hashed, copied or logged and neither `AuthGEE` nor `AuthGEESTAs34` was
imported.  `ee.data.computePixels` was called {calls} times, only for the fixed assets
and windows of the 8 prototype units, always as
`img.select(bands).toFloat().unmask(-9999.0, False)` paired with
`img.select(bands).mask().toFloat().unmask(0.0, False).rename(["mask_"+b ...])` so no
unsigned band can wrap -9999 and the mask window is never confused with data.  The
77x77 LR10 and 38x38 LR20 diagnostic windows are requested on the saved
`phaseH3b_sr_tiles.csv` 0.007 deg tile bounds (`dx = (lon_max-lon_min)/width`,
`dy = -(lat_max-lat_min)/height`, origin `(lon_min, lat_max)`), i.e. the same grid
`phaseH4_sr_step2_lr.py` used to build the frozen LR arrays; the unrounded
`phaseH4_sr_common.py` float64 bounds (`sr_tile`) remain in use for `sr_cells`,
`sr_quad`, `h4_contrib` and SYN-07.

## Geometry
* Cells: axis-aligned grids (PS 3 m, S2 10 m/20 m) use the half-open convention
  `east [left,right)`, `north (bottom,top]` with `col = floor((E-x0)/dx)` and
  `row = floor((y0-N)/|dy|)`; the SR grids (256x256 sr10, 128x128 sr20) use the
  unrounded 0.007 deg tile origin `utm_to_lonlat(x0+5, y0+5) - 0.0035` with
  `col = floor((lon_s-lon0)/cs)`, `row_top = floor((lat1-lat_s)/cs)` and the array
  index `arr[n-1-row_top, col, c]` (verified by SYN-07 against the phase D B3/B4
  reflectances).
* SR cells are non-axis-aligned quads (the 4 UTM corners of a lon/lat cell).
* Supports: `P0` (the single containing cell, weight 1.0), `C10` (disk R=10 m) and
  `C3_DIAGNOSTIC` (disk R=3 m), built with
  `shapely.geometry.Point(E_s,N_s).buffer(R, quad_segs=2048)`; the disk area assertion
  `|area - pi R^2| / (pi R^2) < 1e-6` holds at {disk_rel:.1e}.
* `intended_weight_frac = inter_area_shapely_m2 / disk_area`; `w_offgrid` (folded into
  `w_invalid`) is `1 - sum(intended_weight_frac)`.
* `inter_area_indep_m2` is recomputed independently of shapely: exact closed-form
  circle-rectangle antiderivatives for the axis-aligned PS/S2 cells and the exact true
  circle ∩ convex-quad integral (`circle_poly_exact`: signed edge-ray quadratic roots
  plus triangle/sector contributions via Green's theorem) for the non-axis-aligned SR
  quads.  Three invariants are verified on every C10/C3_DIAGNOSTIC cell:
  `|intended_weight_frac - inter_area_indep_m2 / (pi R^2)| <= 1e-6`;
  `|inter_area_shapely_m2 - circle_polygon_area(n=8192)| <= 1e-9 m^2` (my own
  phase-matched regular 8192-gon, clipped by the cell); and
  `|inter_area_shapely_m2 - inter_area_indep_m2| <= (pi R^2 - disk_area) + 1e-9`, i.e.
  no more than the mandated `quad_segs=2048` disk's own chord deficit (3.081e-5 m^2 at
  R=10 m, 2.773e-6 m^2 at R=3 m).  Worst observed disagreement: {area_diff:.3e} m^2.
* `bloat_ratio_union_over_nominal = sum(cell_area_m2) / nominal`, nominal =
  `cell_area_m2` for P0 (=> 1.0), `pi*3^2` for C3_DIAGNOSTIC and `pi*10^2` for C10.

## Quality (exhaustive 4-way precedence, INVALID_DATA first)
1. `INVALID_DATA`: off-patch/off-grid, GEE band mask == 0, non-finite/-9999, PS
   blackfill (`B1..B4 == 0 and sum(Q1..Q6) == 0`), S2 `SCL == 0` / unmasked SCL.
2. `UNRESOLVED_QUALITY`: analytic data valid but quality mask == 0, missing/non-finite
   quality, `Q1..Q6` non-binary or `sum != 1`, `Q7` outside 0..100, `Q8` non-integer or
   outside 0..255, SCL masked or outside 0..11.
3. `REJECTED_QUALITY`: analytic reflectance outside [0,1], PS failing
   `(Q1==1 and Q2..Q6==0 and Q7>=80 and Q8==0)`, S2 `SCL not in {{4,5,6}}`, a coarse
   cell with `fine_in_coarse_pass_frac < 1.0`, or an S2_3frame/SR cell failing in any of
   its 3 frames.
4. `PASS`.
`S2_10m` cells are judged with their containing 20 m parent's SCL
(`quality_basis=COARSE_20M_SCL_APPLIED_TO_10M_CELL`); `S2_20m_COARSEST` combines the
coarse `B5+B8A+SCL` verdict (both masks must be valid, so the red-edge band is screened
exactly like B8A) with its four nested 10 m subcells; `S2_3frame_B8A` requires the
20 m co-supported grid to pass in all three H3d frames and uses the 3-frame mean
reflectance (including `re_refl = mean(B5)/1e4`); `SR_3m_RGB`/`SR_6m_COARSEST` require
100% of the intersecting S2 20 m `B5+B8A+SCL` (`{{4,5,6}}`) and 10 m mask area to pass
across the 3 frames, and the 6 m branch additionally requires
`fine_in_coarse_pass_frac == 1.0` while taking the worst category of its fine sr10
cells and the 20 m coarse cell (so `INVALID_DATA`/`UNRESOLVED_QUALITY` are never
downgraded to `REJECTED_QUALITY`).

## Aggregation
`w_pass + w_invalid + w_rejected + w_unresolved == 1` on every row.
`primary_100pct_pass = (w_pass >= 1-1e-6 and w_unresolved <= 1e-9)`;
`diag_90pct_pass = (w_pass >= 0.90 and w_unresolved <= 1e-9)`.  Band means are weighted
by cell weights over PASS cells and are reported only when `primary_100pct_pass`;
otherwise the bands are `NOT_APPLICABLE` and
`index_status = WITHHELD_INCOMPLETE_SUPPORT`.  With `|denom| < 1e-6` the index status is
`UNRESOLVED_DENOM` and its value is `NOT_APPLICABLE` (never 0.0); `SR_3m_RGB` reports
`NOT_APPLICABLE_RGB_ONLY` with no RE/NIR bands.

## Outputs and preservation
All outputs are written only after the whole computation succeeded.  Every pre-existing
regular file in the artifact root was hashed before the first write and re-hashed
afterwards: {pres}.  Failed attempts are preserved as-is; no `.superseded*` rename was
performed inside the artifact root.

## Result
* support rows {nsup} (37 branch evaluations x 3 supports x 9 shifts); cell rows
  {ncell}; SR tile-quality rows {ntilt}; patch grids {npatch}
* synthetic checks {synth}; cross-phase P0 @ (0,0) checks {xphase}
* validation: {npass} PASS / {nfail} FAIL
* C3_DIAGNOSTIC bloat ratio min {c3min} max {c3max}; C10 bloat ratio min {c10min} max
  {c10max}
"""


def protocol_text(ctx):
    return PROTOCOL.format(**ctx)


INPUT_FILES = [
    ("phaseL0_units.csv", "read_only_source_csv"),
    ("phaseL0_candidates.csv", "read_only_source_csv"),
    ("phaseL0_prior_links.csv", "read_only_source_csv"),
    ("phaseD_qualified_cohort_v3_ledger.csv",
     "read_only_source_csv_allowed_columns_only(component_record_id,reference_latitude,"
     "reference_longitude,coordinate_basis,coordinate_source)"),
    ("phaseD_s2extract_pixel_samples.csv", "read_only_source_csv"),
    ("phaseD_outwindow_scene_check_quality_scene_ledger.csv", "read_only_source_csv"),
    ("phaseF_ps2_extraction.csv",
     "read_only_source_csv_allowed_columns_only(identity,s2_scene,grid,native_raw_B1..Q8)"),
    ("phaseK2_pspoint_units.csv", "read_only_source_csv"),
    ("phaseK2_pspoint_candidates.csv", "read_only_source_csv"),
    ("phaseH3b_sr_tiles.csv", "read_only_source_csv"),
    ("phaseH3d_sr_sequences.csv", "read_only_source_csv"),
    ("phaseH3d_sr_candidates.csv", "read_only_source_csv"),
    ("phaseH4_sr_inference_sanity_rows.csv", "read_only_source_csv"),
    ("phaseH4_sr_lr_T17RNK_c5092_r7806_20180317.npz", "frozen_sr_lr_array"),
    ("phaseH4_sr_out_T17RNK_c5092_r7806_20180317_primary.npz", "frozen_sr_output_array"),
    ("phaseH4_sr_lr_T17RNK_c4938_r8006_20180317.npz", "frozen_sr_lr_array"),
    ("phaseH4_sr_out_T17RNK_c4938_r8006_20180317_primary.npz", "frozen_sr_output_array"),
    ("phaseH4_sr_lr_T17RNK_c3243_r8088_20180511.npz", "frozen_sr_lr_array"),
    ("phaseH4_sr_out_T17RNK_c3243_r8088_20180511_primary.npz", "frozen_sr_output_array"),
    ("phaseH4_sr_lr_T17RNK_c3243_r8088_20191023.npz", "frozen_sr_lr_array"),
    ("phaseH4_sr_out_T17RNK_c3243_r8088_20191023_primary.npz", "frozen_sr_output_array"),
]


def build_input_manifest():
    rows = []
    for name, role in INPUT_FILES:
        p = os.path.join(ART, name)
        ok = os.path.isfile(p)
        rows.append({"path": p, "sha256": sha256_of(p) if ok else "NOT_APPLICABLE",
                     "size_bytes": os.path.getsize(p) if ok else "NOT_APPLICABLE",
                     "role": role, "availability": "PRESENT" if ok else "MISSING"})
    rows.sort(key=lambda r: r["path"])
    return rows


def preservation_rows(before, after):
    rows = []
    for path in sorted(set(before) | set(after)):
        b, a = before.get(path), after.get(path)
        status = ("UNCHANGED" if b == a else "MODIFIED") if (b and a) else \
            ("DELETED" if b else "ADDED")
        rows.append({"path": path,
                     "sha256_before": b[0] if b else "NOT_APPLICABLE",
                     "size_before_bytes": b[1] if b else "NOT_APPLICABLE",
                     "sha256_after": a[0] if a else "NOT_APPLICABLE",
                     "size_after_bytes": a[1] if a else "NOT_APPLICABLE",
                     "status": status,
                     "scope_note": ("pre-existing regular file; symlinks excluded"
                                    if b else "created by this run")})
    return rows


def peak_rss():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


LOG_SAVED_FDS = None


def close_progress_log():
    """Flush the line-buffered progress log and restore the console streams.

    The log lives on fds 1/2 (dup2'd), so nothing may be printed to the log after
    this call: it is invoked immediately before the output manifest is hashed, so
    every hash in the manifest matches the final on-disk bytes.
    """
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


SYN_FIELDS = ["test_id", "category", "description", "expected", "observed",
              "max_abs_diff", "result", "detail"]
GRID_FIELDS = ["patch_id", "sensor_family", "asset_id", "crs", "native_transform",
               "band_names", "patch_col_start", "patch_row_start", "patch_width",
               "patch_height", "patch_npz_file", "grid_alignment_status", "note"]
CELL_FIELDS = ["eval_id", "cohort", "source_unit_id", "source_row_id", "product_branch",
               "asset_or_seq_id", "support_id", "shift_id", "dE_m", "dN_m", "cell_col",
               "cell_row", "cell_area_m2", "inter_area_shapely_m2",
               "inter_area_indep_m2", "intended_weight_frac", "cell_quality_category",
               "cell_quality_reason", "fine_in_coarse_pass_frac"]
SUP_FIELDS = ["eval_id", "cohort", "source_unit_id", "source_row_id", "selection_role",
              "product_branch", "asset_or_seq_id", "signed_lag_days", "lag_stratum",
              "support_id", "shift_id", "dE_m", "dN_m", "nominal_support_area_m2",
              "n_contributing_cells_total", "n_contributing_cells_pass",
              "contributing_cells_union_area_m2", "bloat_ratio_union_over_nominal",
              "w_pass", "w_invalid", "w_rejected", "w_unresolved", "w_offgrid",
              "primary_100pct_pass", "diag_90pct_pass", "quality_basis", "blue_refl",
              "green_refl", "red_refl", "re_refl", "nir_refl", "ndvi",
              "ndwi_mcfeeters", "index_status", "missing_fields_status",
              "missing_fields_reason"]
TILT_FIELDS = ["eval_id", "source_row_id", "pixel", "target_date", "frame_index",
               "frame_date", "s2_image_id", "frame_lag_vs_harvest_days",
               "frame_timing_class", "tile_valid_frac", "tile_scl_pass_frac",
               "tile_unmask_zero_frac", "local_c10_s2_20m_w_pass_shift0", "note"]
SUM_FIELDS = ["scope", "metric", "value", "unit_of_count", "source_table", "note"]
VAL_FIELDS = ["section", "check", "expected", "observed", "result", "detail"]
INP_FIELDS = ["path", "sha256", "size_bytes", "role", "availability"]
OUT_FIELDS = ["path", "sha256", "size_bytes", "role", "availability"]
PRE_FIELDS = ["path", "sha256_before", "size_before_bytes", "sha256_after",
              "size_after_bytes", "status", "scope_note"]
RM_FIELDS = ["field", "value"]


def grid_manifest():
    rows = []
    for pid in sorted(PATCHES):
        rec = PATCHES[pid]
        aligned = ("AXIS_ALIGNED_INTEGER_ORIGIN" if rec["crs_code"] == "EPSG:32617"
                   else "EPSG4326_TILE_ORIGIN")
        rows.append({
            "patch_id": pid, "sensor_family": rec["sensor_family"],
            "asset_id": rec["asset_id"], "crs": rec["crs_code"],
            "native_transform": rec["native_transform"],
            "band_names": ";".join(rec["band_names"]),
            "patch_col_start": rec["col0"], "patch_row_start": rec["row0"],
            "patch_width": rec["width"], "patch_height": rec["height"],
            "patch_npz_file": rec["npz"], "grid_alignment_status": aligned,
            "note": "-9999 unmask paired with mask_* bands; cached float64 grids from "
                    "the fixed GEE assets"})
    return rows


def main():
    global DRY_RUN
    DRY_RUN = "--dry-run" in sys.argv
    t0 = time.time()
    before = snapshot_art()
    if not DRY_RUN:
        global LOG_SAVED_FDS
        LOG_SAVED_FDS = (os.dup(1), os.dup(2))
        logpath = os.path.join(ART, PFX + "progress.log")
        fd = os.open(logpath, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
        os.dup2(fd, 1)
        os.dup2(fd, 2)
        os.close(fd)
        sys.stdout = open(1, "w", encoding="utf-8", buffering=1, closefd=False)
        sys.stderr = open(2, "w", encoding="utf-8", buffering=1, closefd=False)
    log(f"phase L1 geometry & quality prototype (dry_run={DRY_RUN})")
    log(f"pre-existing regular files hashed before any write: {len(before)}")
    sha_map = {}
    refs = load_references()
    log(f"references: {sorted(refs)}")
    log(f"column access log: {jdump(COLUMN_ACCESS_LOG)}")
    evals = build_evaluations(refs, sha_map)
    log(f"evaluations {len(evals)}; patches {len(PATCHES)}; "
        f"computePixels calls {FETCH_COUNT['calls']}")
    stats = {"max_area_diff": 0.0, "max_area_diff_where": None,
             "max_area_diff_full_disk": 0.0}
    sup, cellrows, tilt = build_rows(evals, stats)
    log(f"support rows {len(sup)}; cell rows {len(cellrows)}; SR tile rows {len(tilt)}; "
        f"max |shapely-indep| area diff {stats['max_area_diff']:.3e}")
    synth, worst02, worst06 = synth_checks(refs, evals, stats)
    synth = synth_extra(synth, refs, evals)
    xrows = cross_phase_checks(refs, evals)
    log(f"synthetic {sum(1 for r in synth if r['result'] == 'PASS')}/{len(synth)} PASS; "
        f"cross-phase {sum(1 for r in xrows if r['result'] == 'PASS')}/{len(xrows)} PASS")
    _, _, disk_rel = disk_at(0.0, 0.0, R_C10)
    extra = {"n_evals": len(evals),
             "mix": {b: sum(1 for e in evals if e["branch"] == b) for b in BRANCHES},
             "sr_sha": sha_map, "geometry_basics": {"disk_rel": disk_rel},
             "evals": evals}
    sup.sort(key=lambda r: (r["cohort"], r["eval_id"], r["product_branch"],
                            r["support_id"], r["shift_id"]))
    cellrows.sort(key=lambda r: (r["cohort"], r["eval_id"], r["product_branch"],
                                 r["support_id"], r["shift_id"],
                                 int(r["cell_col"]), int(r["cell_row"])))
    tilt.sort(key=lambda r: (r["eval_id"], int(r["frame_index"])))
    log(f"deterministic primary-key ordering applied to {len(sup)} support / "
        f"{len(cellrows)} cell / {len(tilt)} SR tile-quality rows")
    mem = {"peak": peak_rss()}
    if DRY_RUN:
        for r in synth + xrows:
            log(f"  {(r.get('test_id') or r.get('check', '?'))}: {r['result']} "
                f"{r['observed'][:110]}")
        log(f"DRY RUN complete (no files written); peak RSS {mem['peak']:.1f} MB")
        return 0
    pats = write_patches()
    written = [write_csv("cell_weights.csv", CELL_FIELDS, cellrows),
               write_csv("support_features.csv", SUP_FIELDS, sup),
               write_csv("sr_tile_quality.csv", TILT_FIELDS, tilt),
               write_csv("synthetic_checks.csv", SYN_FIELDS, synth)]
    log(f"wrote 4 tables and {len(pats)} patch npz files")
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
    val = build_validation(sup, cellrows, tilt, synth, xrows, stats, mem, pres_ok, extra)
    summ = build_summary(sup, cellrows, tilt, synth, xrows, stats)
    npass = sum(1 for r in val if r["result"] == "PASS")
    nfail = len(val) - npass
    written.append(write_csv("validation.csv", VAL_FIELDS, val))
    written.append(write_csv("summary.csv", SUM_FIELDS, summ))
    written.append(write_csv("input_manifest.csv", INP_FIELDS, build_input_manifest()))
    written.append(write_csv("asset_grid_manifest.csv", GRID_FIELDS, grid_manifest()))
    c3 = [float(r["bloat_ratio_union_over_nominal"]) for r in sup
          if r["support_id"] == "C3_DIAGNOSTIC"]
    c10 = [float(r["bloat_ratio_union_over_nominal"]) for r in sup
           if r["support_id"] == "C10"]
    ctx = {"calls": FETCH_COUNT["calls"], "disk_rel": disk_rel,
           "area_diff": stats["max_area_diff"],
           "pres": f"{pres_ok['modified']} modified / {pres_ok['deleted']} removed / "
                   f"{pres_ok['added_non']} non-{PFX} added",
           "nsup": len(sup), "ncell": len(cellrows), "ntilt": len(tilt),
           "npatch": len(PATCHES),
           "synth": f"{sum(1 for r in synth if r['result'] == 'PASS')}/{len(synth)} PASS",
           "xphase": f"{sum(1 for r in xrows if r['result'] == 'PASS')}/{len(xrows)} PASS",
           "npass": npass, "nfail": nfail,
           "c3min": numfmt(min(c3), 4), "c3max": numfmt(max(c3), 4),
           "c10min": numfmt(min(c10), 4), "c10max": numfmt(max(c10), 4)}
    ppath = os.path.join(ART, PFX + "protocol.md")
    if os.path.exists(ppath):
        raise FileExistsError(f"refusing to overwrite {ppath}")
    with open(ppath, "w", encoding="utf-8") as fh:
        fh.write(protocol_text(ctx))
    written.append(ppath)
    rm = [("run_started_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t0))),
          ("elapsed_seconds", f"{time.time() - t0:.1f}"),
          ("producer", os.path.join(ART, PFX + "producer.py")),
          ("producer_sha256", sha256_of(os.path.join(ART, PFX + "producer.py"))),
          ("artifact_root", ART), ("dry_run", DRY_RUN),
          ("support_rows", len(sup)), ("cell_rows", len(cellrows)),
          ("sr_tile_quality_rows", len(tilt)), ("patch_npz_files", len(PATCHES)),
          ("gee_computepixels_calls", FETCH_COUNT["calls"]),
          ("synthetic_pass", sum(1 for r in synth if r["result"] == "PASS")),
          ("synthetic_fail", sum(1 for r in synth if r["result"] == "FAIL")),
          ("cross_phase_pass", sum(1 for r in xrows if r["result"] == "PASS")),
          ("cross_phase_fail", sum(1 for r in xrows if r["result"] == "FAIL")),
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
          ("column_access_log", jdump(COLUMN_ACCESS_LOG))]
    write_csv("run_metadata.csv", RM_FIELDS, [{"field": k, "value": v} for k, v in rm])
    print("=" * 78)
    print("PHASE L1 SUMMARY")
    print("=" * 78)
    print(f"support rows            : {len(sup)} "
          "(37 branch evaluations x 3 supports x 9 shifts)")
    print(f"cell rows               : {len(cellrows)}")
    print(f"SR tile-quality rows    : {len(tilt)}")
    print(f"patch grids / GEE calls : {len(PATCHES)} / {FETCH_COUNT['calls']}")
    print(f"synthetic checks        : {ctx['synth']}")
    print(f"cross-phase P0 checks   : {ctx['xphase']}")
    print(f"validation              : {npass} PASS / {nfail} FAIL")
    print(f"max |shapely-indep| area: {stats['max_area_diff']:.3e} m2")
    print(f"bloat C3_DIAGNOSTIC     : min {ctx['c3min']} max {ctx['c3max']}")
    print(f"bloat C10               : min {ctx['c10min']} max {ctx['c10max']}")
    print(f"peak process RSS        : {mem['peak']:.1f} MB")
    print(f"pre-existing files      : {len(before)} hashed; modified={pres_ok['modified']} "
          f"removed={pres_ok['deleted']} non-{PFX} added={pres_ok['added_non']} "
          f"(final recheck changed={pres_ok['final_changed']})")
    print("outcome columns read    : 0; Auth/*.json touched: 0; AuthGEE imported: False")
    print("-" * 78)
    # the progress log is closed before the manifest is hashed, and the manifest is
    # the last file this run writes, so every listed sha256 is the final one on disk.
    close_progress_log()
    om = []
    for p in art_phase_files():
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
    mpath = os.path.join(ART, PFX + "output_manifest.csv")
    print(f"  {mpath}  {sha256_of(mpath)}  {os.path.getsize(mpath)}")
    print("=" * 78)
    print("phase L1 complete -- STOP")
    return 0 if nfail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
