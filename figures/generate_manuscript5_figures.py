#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate the 7-figure publication suite for Manuscript 5 (600 DPI PNG + vector PDF).

Visual style harmonized with Manuscript 2:
  - Bold diverging RdYlGn heatmaps centered at 0 (TwoSlopeNorm) with two-line bold cell values.
  - High-contrast Okabe-Ito / Manuscript 2 palette (#2E7D32, #D81B60, #1E88E5, #FB8C00, #C62828).
  - Editable vector fonts (pdf.fonttype = 42, ps.fonttype = 42) and DejaVu Sans typography.
  - 100% offline & zero modifications to frozen ART directory (dont_write_bytecode = True).
"""
import sys

sys.dont_write_bytecode = True

import collections
import csv
import hashlib
import json
import math
import os
import statistics

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.patches as patches
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pyproj

ART = "/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
DOCS_ROOT = "/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation"
POLY_DIR = os.path.join(DOCS_ROOT, "polygon_stas_Coordinates")
OUT_DIR = os.path.join(DOCS_ROOT, "figures")

# Global Manuscript 2 styling
plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "axes.linewidth": 0.9,
        "axes.edgecolor": "#222222",
        "axes.labelcolor": "#111111",
        "axes.titlecolor": "#111111",
        "xtick.color": "#222222",
        "ytick.color": "#222222",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.dpi": 600,
    }
)

# Palette aligned with Manuscript 2
C_GREEN_DARK = "#1B5E20"
C_GREEN = "#2E7D32"
C_GREEN_LT = "#43A047"
C_RED_DARK = "#B71C1C"
C_RED = "#C62828"
C_PINK = "#D81B60"
C_BLUE = "#1565C0"
C_CYAN = "#0288D1"
C_AMBER = "#EF6C00"
C_PURPLE = "#6A1B9A"
C_GRAY = "#546E7A"
C_LIGHT = "#ECEFF1"


def read_csv(name):
    with open(os.path.join(ART, name), newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def save_both(fig, stem):
    os.makedirs(OUT_DIR, exist_ok=True)
    png_path = os.path.join(OUT_DIR, f"{stem}.png")
    pdf_path = os.path.join(OUT_DIR, f"{stem}.pdf")
    fig.savefig(png_path, dpi=600, bbox_inches="tight", pad_inches=0.08)
    fig.savefig(pdf_path, dpi=600, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    return png_path, pdf_path


def style_ax(ax, grid_axis="y"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=9.5, width=0.8)
    if grid_axis:
        ax.grid(axis=grid_axis, linestyle="--", alpha=0.35, color="#B0BEC5", zorder=0)
        ax.set_axisbelow(True)


def text_color_for_rgba(rgba):
    r, g, b, _ = rgba
    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return "white" if lum < 0.43 else "#111111"


def fmt_p(p_str_or_val):
    if p_str_or_val in (None, "", "NOT_APPLICABLE", "NOT_AVAILABLE"):
        return "NA"
    p = float(p_str_or_val)
    if p < 0.0001:
        return "p<1e-4"
    if p < 0.001:
        return f"p={p:.4f}"
    if p < 0.01:
        return f"p={p:.3f}"
    return f"p={p:.3f}"


# =========================================================================== #
# FIGURE 1: Study Area Map & Multi-Sensor Spatial Support (PS vs SR vs S2)
# =========================================================================== #
def build_figure_1():
    units = read_csv("phaseL3b2a_units.csv")
    sav_rows = read_csv("phaseL3b3a_r2_sav_features.csv")
    sm = read_csv("phaseL3b2a_scene_manifest.csv")
    sm_idx = {(r["unit_id"], r["sensor_branch"]): r for r in sm}

    # Unique spatial locations per cohort
    site_pts = collections.OrderedDict()
    for u in units:
        k = (u["STA"], u["CELL"], u["site_id"])
        cf = u["cohort_family"]
        if k not in site_pts:
            site_pts[k] = {"lat": float(u["lat"]), "lon": float(u["lon"]), "cohort": cf, "STA": u["STA"], "CELL": u["CELL"]}
    sav_pts = {}
    for r in sav_rows:
        k = (r["STA"], r["cell"], r["site"], r["cohort"])
        if k not in sav_pts:
            sav_pts[k] = {"lat": float(r["lat"]), "lon": float(r["lon"]), "STA": r["STA"], "CELL": r["cell"], "cohort": r["cohort"]}

    # DBHYDRO gauges with verified SFWMD/WQP coordinates
    gauges = [
        ("G377B/D_T\n(Inflow)", "STA34", 26.3960, -80.6210, "in"),
        ("G378C/E_H\n(Outflow)", "STA34", 26.3635, -80.6260, "out"),
        ("G380B/E_T\n(Inflow)", "STA34", 26.3959, -80.6610, "in"),
        ("G384C_H\n(Outflow)", "STA34", 26.3780, -80.6613, "out"),
        ("G329B_T\n(Inflow)", "STA2", 26.4207, -80.4899, "in"),
        ("G330A–E_H\n(Outflow)", "STA2", 26.3794, -80.5173, "out"),
    ]

    polys = {}
    for tag in ("1e", "1w", "2", "34", "56"):
        gj = json.load(open(os.path.join(POLY_DIR, f"{tag}.geojson"), encoding="utf-8"))
        coords = np.array(gj["features"][0]["geometry"]["coordinates"][0], dtype=np.float64)
        polys[tag] = coords

    fig = plt.figure(figsize=(16.5, 9.6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.12, 1.0], hspace=0.30)
    gs_top = gs[0].subgridspec(1, 4, width_ratios=[1.05, 1.35, 0.95, 0.90], wspace=0.25)
    gs_bot = gs[1].subgridspec(1, 5, wspace=0.14)

    fig.suptitle(
        "South Florida STA Study Network, Hydrologic Gauges & Co-Registered Multi-Sensor Pixel Supports",
        fontsize=14.5, fontweight="bold", y=0.985,
    )

    # Cohort styles
    cstyles = {
        "PFLUX_TYPHA_SD": ("o", C_PINK, "PFLUX Typha (n=27 units)"),
        "MK_BIOMASS": ("^", C_BLUE, "STA-3/4 MK Plots (n=15 sites)"),
        "MK_OPTICAL_BRIDGE": ("^", C_BLUE, "STA-3/4 MK Plots (n=15 sites)"),
        "CT_STA1W_EXT": ("s", C_AMBER, "STA-1W CT Plots (n=18 sites)"),
        "SAV": ("D", C_GREEN, "STA-2 SAV Plots (n=29 quadrats)"),
    }

    # --- Panel a1: Regional overview ---
    ax0 = fig.add_subplot(gs_top[0, 0])
    sta_labels = {"1e": "STA-1E", "1w": "STA-1W", "2": "STA-2", "34": "STA-3/4", "56": "STA-5/6"}
    sta_offs = {"1e": (-0.005, -0.025), "1w": (0.0, 0.032), "2": (0.048, -0.010), "34": (0.0, -0.038), "56": (0.0, -0.026)}
    for tag, arr in polys.items():
        active = tag in ("1w", "2", "34")
        fc = "#E8F5E9" if active else "#ECEFF1"
        ec = C_GREEN_DARK if active else "#90A4AE"
        lw = 1.4 if active else 0.9
        ax0.fill(arr[:, 0], arr[:, 1], facecolor=fc, edgecolor=ec, linewidth=lw, alpha=0.85, zorder=1)
        cx, cy = float(np.mean(arr[:, 0])), float(np.mean(arr[:, 1]))
        off_x, off_y = sta_offs[tag]
        ax0.text(cx + off_x, cy + off_y, sta_labels[tag], fontsize=8.4, fontweight="bold" if active else "normal",
                 color="#111111" if active else "#607D8B", ha="center", va="center", zorder=4)

    for info in site_pts.values():
        mk, col, _ = cstyles[info["cohort"]]
        ax0.scatter(info["lon"], info["lat"], marker=mk, c=col, s=22, edgecolors="white", linewidths=0.4, zorder=5)
    for info in sav_pts.values():
        mk, col, _ = cstyles["SAV"]
        ax0.scatter(info["lon"], info["lat"], marker=mk, c=col, s=22, edgecolors="white", linewidths=0.4, zorder=5)

    ax0.set_xlim(-80.98, -80.20)
    ax0.set_ylim(26.27, 26.75)
    ax0.xaxis.set_major_locator(mticker.MaxNLocator(4))
    ax0.yaxis.set_major_locator(mticker.MaxNLocator(5))
    ax0.set_title("a) Everglades STA Network Overview", fontsize=11, fontweight="bold", pad=8)
    ax0.set_xlabel("Longitude (°W)", fontsize=9)
    ax0.set_ylabel("Latitude (°N)", fontsize=9)
    ax0.tick_params(labelsize=8)
    # 10 km scale bar
    lon_per_km = 1.0 / (111.32 * math.cos(math.radians(26.5)))
    ax0.plot([-80.93, -80.93 + 10.0 * lon_per_km], [26.30, 26.30], color="#111111", lw=2.2, zorder=6)
    ax0.text(-80.93 + 5.0 * lon_per_km, 26.312, "10 km", ha="center", fontsize=8, fontweight="bold")
    # North arrow
    ax0.annotate("N", xy=(-80.245, 26.728), xytext=(-80.245, 26.665),
                 arrowprops=dict(arrowstyle="-|>", color="#111111", lw=1.4),
                 ha="center", va="bottom", fontsize=9, fontweight="bold")
    style_ax(ax0, None)

    def plot_zoom_sta(ax, tag, title_txt, xlim, ylim, scale_km=2.0):
        arr = polys[tag]
        ax.fill(arr[:, 0], arr[:, 1], facecolor="#F1F8E9", edgecolor=C_GREEN_DARK, linewidth=1.4, zorder=1)
        seen_c = set()
        for k, info in site_pts.items():
            if info["STA"] == ("STA34" if tag == "34" else ("STA2" if tag == "2" else "STA1W")):
                mk, col, lbl = cstyles[info["cohort"]]
                ax.scatter(info["lon"], info["lat"], marker=mk, c=col, s=46, edgecolors="white",
                           linewidths=0.6, label=(lbl if lbl not in seen_c else None), zorder=5)
                seen_c.add(lbl)
        if tag == "2":
            for k, info in sav_pts.items():
                mk, col, lbl = cstyles["SAV"]
                ax.scatter(info["lon"], info["lat"], marker=mk, c=col, s=46, edgecolors="white",
                           linewidths=0.6, label=(lbl if lbl not in seen_c else None), zorder=5)
                seen_c.add(lbl)
        for glbl, gsta, glat, glon, gtype in gauges:
            if (gsta == "STA34" and tag == "34") or (gsta == "STA2" and tag == "2"):
                gcol = C_CYAN if gtype == "in" else C_PURPLE
                gmk = "v" if gtype == "in" else "^"
                ax.scatter(glon, glat, marker=gmk, c=gcol, s=75, edgecolors="#111111", linewidths=0.7, zorder=7)
                dy = 0.0042 if gtype == "in" else -0.0052
                va = "bottom" if gtype == "in" else "top"
                ax.text(glon, glat + dy, glbl, fontsize=7.5, fontweight="bold", color=gcol,
                        ha="center", va=va, bbox=dict(boxstyle="round,pad=0.14", fc="white", ec=gcol, alpha=0.88, lw=0.6), zorder=8)
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.xaxis.set_major_locator(mticker.MaxNLocator(4))
        ax.yaxis.set_major_locator(mticker.MaxNLocator(4))
        ax.set_title(title_txt, fontsize=10.5, fontweight="bold", pad=8)
        ax.set_xlabel("Longitude (°W)", fontsize=9)
        ax.tick_params(labelsize=8)
        lx = xlim[0] + 0.05 * (xlim[1] - xlim[0])
        ly = ylim[0] + 0.06 * (ylim[1] - ylim[0])
        lpk = 1.0 / (111.32 * math.cos(math.radians(0.5 * (ylim[0] + ylim[1]))))
        ax.plot([lx, lx + scale_km * lpk], [ly, ly], color="#111111", lw=2.2, zorder=8)
        ax.text(lx + 0.5 * scale_km * lpk, ly + 0.025 * (ylim[1] - ylim[0]), f"{scale_km:.0f} km", ha="center", fontsize=7.8, fontweight="bold")
        style_ax(ax, None)

    ax1 = fig.add_subplot(gs_top[0, 1])
    plot_zoom_sta(ax1, "34", "STA-3/4 (Cells 2A & 3A)", (-80.692, -80.602), (26.353, 26.408), 2.0)
    ax1.text(-80.622, 26.379, "Cell 2A\n(MK Plots)", fontsize=8, fontweight="bold", color=C_GREEN_DARK, ha="center", alpha=0.8)
    ax1.text(-80.668, 26.386, "Cell 3A\n(PFLUX)", fontsize=8, fontweight="bold", color=C_GREEN_DARK, ha="center", alpha=0.8)
    ax1.annotate("", xy=(-80.622, 26.369), xytext=(-80.622, 26.391), arrowprops=dict(arrowstyle="->", color="#455A64", lw=1.1, ls="--"))
    ax1.annotate("", xy=(-80.661, 26.381), xytext=(-80.661, 26.393), arrowprops=dict(arrowstyle="->", color="#455A64", lw=1.1, ls="--"))

    ax2 = fig.add_subplot(gs_top[0, 2])
    plot_zoom_sta(ax2, "2", "STA-2 (Cells 1 & 3)", (-80.578, -80.478), (26.364, 26.438), 2.0)
    ax2.text(-80.504, 26.403, "Cell 1\n(PFLUX)", fontsize=8, fontweight="bold", color=C_GREEN_DARK, ha="center", alpha=0.8)
    ax2.text(-80.553, 26.397, "Cell 3 / SAV", fontsize=8, fontweight="bold", color=C_GREEN_DARK, ha="center", alpha=0.8)

    ax3 = fig.add_subplot(gs_top[0, 3])
    plot_zoom_sta(ax3, "1w", "STA-1W (Cell 2A)", (-80.460, -80.410), (26.630, 26.668), 1.0)
    ax3.text(-80.443, 26.656, "Cell 2A\n(CT1–18 +\nJUMP AWD)", fontsize=8, fontweight="bold", color=C_GREEN_DARK, ha="center", alpha=0.85)

    # Legend across top panels (collect all handles cleanly)
    leg_handles = []
    for k in ("PFLUX_TYPHA_SD", "MK_OPTICAL_BRIDGE", "CT_STA1W_EXT", "SAV"):
        mk, col, lbl = cstyles[k]
        leg_handles.append(plt.Line2D([0], [0], marker=mk, color="w", markerfacecolor=col, markeredgecolor="#222222", markersize=7.5, label=lbl))
    leg_handles.append(plt.Line2D([0], [0], marker="v", color="w", markerfacecolor=C_CYAN, markeredgecolor="#111111", markersize=8, label="DBHYDRO Inflow Gauge (_T)"))
    leg_handles.append(plt.Line2D([0], [0], marker="^", color="w", markerfacecolor=C_PURPLE, markeredgecolor="#111111", markersize=8, label="DBHYDRO Outflow Gauge (_H)"))
    fig.legend(handles=leg_handles, loc="upper center", bbox_to_anchor=(0.5, 0.945), ncol=6, frameon=True,
               facecolor="white", edgecolor="#CFD8DC", fontsize=8.5)

    # Adjust top grid down slightly for shared legend
    gs.update(top=0.885, bottom=0.06, left=0.045, right=0.98)

    # --- Panel b: Real Co-registered Multi-Sensor Patch Comparison on MK_MK2_2017-11-27 ---
    cand = "MK_MK2_2017-11-27"
    sr_z = np.load(os.path.join(ART, "phaseL3b3a_r2_patches_sr.npz"), allow_pickle=False)
    ps_z = np.load(os.path.join(ART, "phaseL3b2a_patches_ps.npz"), allow_pickle=False)
    s2_z = np.load(os.path.join(ART, "phaseL3b2a_patches_s2_vswir.npz"), allow_pickle=False)

    idx_sr = list(sr_z["unit_id"]).index(cand)
    e0 = float(sr_z["E0_utm"][idx_sr])
    n0 = float(sr_z["N0_utm"][idx_sr])

    # Build 110m x 110m target grid (relative dx, dy in [-55, +55] m at 1m grid for smooth plotting)
    half_m = 55.0
    gx = np.linspace(-half_m, half_m, 111)
    gy = np.linspace(-half_m, half_m, 111)
    dxx, dyy = np.meshgrid(gx, gy)  # gy increases south->north, origin='lower'
    e_grid = e0 + dxx
    n_grid = n0 + dyy

    # 1. Native S2 10m & 20m
    rm_s2 = sm_idx[(cand, "S2_VSWIR_10B")]
    sk10 = rm_s2["patch_id_secondary"]
    sk20 = rm_s2["patch_id_primary"]
    ox_s2 = float(rm_s2["origin_x"])
    oy_s2 = float(rm_s2["origin_y"])
    col10 = np.clip(np.floor((e_grid - ox_s2) / 10.0).astype(int), 0, 17)
    row10 = np.clip(np.floor((oy_s2 - n_grid) / 10.0).astype(int), 0, 17)
    s2_rgb = np.stack(
        [
            s2_z[f"{sk10}__B4"][row10, col10] / 10000.0,
            s2_z[f"{sk10}__B3"][row10, col10] / 10000.0,
            s2_z[f"{sk10}__B2"][row10, col10] / 10000.0,
        ],
        axis=-1,
    )
    col20 = np.clip(np.floor((e_grid - ox_s2) / 20.0).astype(int), 0, 8)
    row20 = np.clip(np.floor((oy_s2 - n_grid) / 20.0).astype(int), 0, 8)
    s2_b8a = s2_z[f"{sk20}__B8A"][row20, col20] / 10000.0

    # 2. Causal GPU SR (WGS84 crop -> UTM inverse)
    inv = pyproj.Transformer.from_crs("EPSG:32617", "EPSG:4326", always_xy=True)
    lon_g, lat_g = inv.transform(e_grid, n_grid)
    lon_min = float(sr_z["lon_min"][idx_sr])
    lon_max = float(sr_z["lon_max"][idx_sr])
    lat_min = float(sr_z["lat_min"][idx_sr])
    lat_max = float(sr_z["lat_max"][idx_sr])
    N10_SR, N20_SR = 256, 128
    r0_10, c0_10 = int(sr_z["r0_10"]), int(sr_z["c0_10"])
    r0_20, c0_20 = int(sr_z["r0_20"]), int(sr_z["c0_20"])
    c_sr10 = np.clip(np.floor((lon_g - lon_min) * N10_SR / (lon_max - lon_min) - c0_10).astype(int), 0, 39)
    r_sr10 = np.clip(np.floor((lat_max - lat_g) * N10_SR / (lat_max - lat_min) - r0_10).astype(int), 0, 39)
    sr10_arr = sr_z["sr10_crop"][idx_sr]
    sr_rgb = np.stack(
        [sr10_arr[r_sr10, c_sr10, 2], sr10_arr[r_sr10, c_sr10, 1], sr10_arr[r_sr10, c_sr10, 0]],
        axis=-1,
    )
    c_sr20 = np.clip(np.floor((lon_g - lon_min) * N20_SR / (lon_max - lon_min) - c0_20).astype(int), 0, 19)
    r_sr20 = np.clip(np.floor((lat_max - lat_g) * N20_SR / (lat_max - lat_min) - r0_20).astype(int), 0, 19)
    sr_b8a = sr_z["sr20_crop"][idx_sr][r_sr20, c_sr20, 1]

    # 3. PlanetScope 3m
    rm_ps = sm_idx[(cand, "PS_3m")]
    pk = rm_ps["patch_id_primary"]
    ox_ps = float(rm_ps["origin_x"])
    oy_ps = float(rm_ps["origin_y"])
    col_ps = np.clip(np.floor((e_grid - ox_ps) / 3.0).astype(int), 0, 40)
    row_ps = np.clip(np.floor((oy_ps - n_grid) / 3.0).astype(int), 0, 40)
    ps_rgb = np.stack(
        [
            ps_z[f"{pk}__B3"][row_ps, col_ps] / 10000.0,
            ps_z[f"{pk}__B2"][row_ps, col_ps] / 10000.0,
            ps_z[f"{pk}__B1"][row_ps, col_ps] / 10000.0,
        ],
        axis=-1,
    )

    # DOS-1 dark-object path-radiance subtraction + single scalar gain (preserves natural R:G:B hue)
    s2_sr_rgb = np.concatenate([s2_rgb.reshape(-1, 3), sr_rgb.reshape(-1, 3)], axis=0)
    lo_s2 = np.nanpercentile(s2_sr_rgb, 1.0, axis=0)
    sc_s2 = max(float(np.nanpercentile(s2_sr_rgb - lo_s2, 99.0)), 1e-4)
    lo_ps = np.nanpercentile(ps_rgb.reshape(-1, 3), 1.0, axis=0)
    sc_ps = max(float(np.nanpercentile(ps_rgb.reshape(-1, 3) - lo_ps, 99.0)), 1e-4)

    def stretch_s2(arr):
        return np.clip((arr - lo_s2) / sc_s2, 0.0, 1.0)

    def stretch_ps(arr):
        return np.clip((arr - lo_ps) / sc_ps, 0.0, 1.0)

    b8a_lo = float(min(np.nanpercentile(s2_b8a, 2), np.nanpercentile(sr_b8a, 2)))
    b8a_hi = float(max(np.nanpercentile(s2_b8a, 98), np.nanpercentile(sr_b8a, 98)))

    patch_specs = [
        ("b) S2 10 m True Color\n(Native, lag = 0 d)", stretch_s2(s2_rgb), "rgb"),
        ("Causal SR 3 m True Color\n(3-Frame GPU, lag <= 0 d)", stretch_s2(sr_rgb), "rgb"),
        ("PlanetScope 3 m True Color\n(Reference, lag = 0 d)", stretch_ps(ps_rgb), "rgb"),
        ("Native S2 20 m NIR (B8A)\n(Red-Edge/NIR Anchor)", s2_b8a, "nir"),
        ("Causal SR 6 m NIR (B8A)\n(Preserves Gap Texture)", sr_b8a, "nir"),
    ]
    im_nir_last = None
    for j, (ptitle, img, kind) in enumerate(patch_specs):
        axp = fig.add_subplot(gs_bot[0, j])
        if kind == "rgb":
            axp.imshow(img, origin="lower", extent=[-half_m, half_m, -half_m, half_m], interpolation="nearest")
        else:
            im_nir_last = axp.imshow(
                img, origin="lower", extent=[-half_m, half_m, -half_m, half_m],
                cmap="YlGn", vmin=b8a_lo, vmax=b8a_hi, interpolation="nearest"
            )
        # Overlay C20, C10, and 0.25m2 center marker
        axp.add_patch(Circle((0, 0), 20.0, fill=False, edgecolor="white", linestyle="--", linewidth=1.5, zorder=5))
        axp.add_patch(Circle((0, 0), 10.0, fill=False, edgecolor="#FFD600", linestyle="-", linewidth=1.8, zorder=6))
        axp.scatter([0], [0], marker="+", s=90, color="#FF1744", linewidths=1.8, zorder=7)
        axp.set_title(ptitle, fontsize=9.8, fontweight="bold", pad=6)
        axp.set_xlabel("East–West offset (m)", fontsize=8.5)
        if j == 0:
            axp.set_ylabel("North–South offset (m)\n(STA34_2A_MK2, 2017-11-27)", fontsize=8.5)
        else:
            axp.set_yticklabels([])
        axp.set_xticks([-40, -20, 0, 20, 40])
        axp.set_yticks([-40, -20, 0, 20, 40])
        axp.tick_params(labelsize=8)
        if j == 0:
            sup_handles = [
                plt.Line2D([0], [0], color="#FFD600", lw=2.0, label="C10 (r=10 m, 314 m²)"),
                plt.Line2D([0], [0], color="white", lw=1.6, ls="--", label="C20 (r=20 m, 1,257 m²)"),
                plt.Line2D([0], [0], marker="+", color="#FF1744", lw=0, markersize=8, markeredgewidth=1.8, label="Plot center (0.25 m² quad)"),
            ]
            leg_p = axp.legend(handles=sup_handles, loc="lower left", fontsize=7.0, frameon=True,
                               facecolor="#111111", edgecolor="white", labelcolor="white", framealpha=0.72)

    # Colorbar next to last NIR patch
    cbar_ax = fig.add_axes([0.986, 0.08, 0.011, 0.34])
    cb = fig.colorbar(im_nir_last, cax=cbar_ax)
    cb.set_label("B8A Surface Reflectance", fontsize=8.5, fontweight="bold")
    cb.ax.tick_params(labelsize=8)

    return save_both(fig, "Figure_1_StudyArea_MultiSensor_Support")


# =========================================================================== #
# FIGURE 2: Why Legacy NDVI Fails (B1-B7) & Physical Reformulation (L3 -> L3b1)
# =========================================================================== #
def build_figure_2():
    pa = read_csv("phaseA_master_groundtruth.csv")
    o3 = read_csv("phaseL3_oof_metrics.csv")
    o3b1 = read_csv("phaseL3b1_r2_oof_metrics.csv")

    # Panel A data: Compute exact PFLUX 2018-19 Typha compartments (matching all 5 components on unit)
    t_rows = [
        r for r in pa
        if r["SPECIES"] == "Typha domingensis" and r["date"][:4] >= "2018"
        and r["COMPONENT"] in ("LIVE LEAVES", "DEAD LEAVES", "SHOOTBASE", "RHIZOMES", "ROOTS")
    ]
    by_q = collections.defaultdict(dict)
    for r in t_rows:
        if r["carbon_gC_m2"] not in ("", "NA", "NOT_AVAILABLE") and r["dry_g_m2"] not in ("", "NA", "NOT_AVAILABLE"):
            by_q[(r["date"], r["STA"], r["CELL"], r["SITE"], r["subsite_original"])][r["COMPONENT"]] = (
                float(r["dry_g_m2"]), float(r["carbon_gC_m2"])
            )
    full_qs = [q for q in by_q.values() if len(q) == 5]

    comps = [
        ("LIVE LEAVES", "Live Leaves\n(NDVI)", C_GREEN_LT),
        ("DEAD LEAVES", "Standing Dead\n(NPV)", C_AMBER),
        ("SHOOTBASE", "Submerged\nShootbase", C_BLUE),
        ("BELOWGROUND", "Rhizomes +\nRoots", "#78909C"),
    ]
    mean_c = {}
    mean_dry = {}
    for k, _, _ in comps[:3]:
        mean_c[k] = float(np.mean([q[k][1] for q in full_qs]))
        mean_dry[k] = float(np.mean([q[k][0] for q in full_qs]))
    mean_c["BELOWGROUND"] = float(np.mean([q["RHIZOMES"][1] + q["ROOTS"][1] for q in full_qs]))
    mean_dry["BELOWGROUND"] = float(np.mean([q["RHIZOMES"][0] + q["ROOTS"][0] for q in full_qs]))
    tot_c = sum(mean_c.values())

    # Panel B data: Geolocation-Resolution Paradox (collision % from B1 audit + L3 C10 vs P0 RMSE)
    def get_l3(exp, sup, br, tgt="TYPHA_LIVE_DRY_GM2", mod="M1_OLS_INDEX", sc="RAW_IDENTITY"):
        for r in o3:
            if (r["experiment_id"] == exp and r["support_id"] == sup and r["product_branch"] == br
                    and r["target_id"] == tgt and r["model_id"] == mod and r["response_scale"] == sc
                    and r["cv_scheme"] == "LOCO_C10_CLUSTER"):
                return float(r["rmse_pooled"]), float(r["r2_oof_vs_fold_mean"])
        raise KeyError((exp, sup, br))

    ps_c10_rmse, ps_c10_r2 = get_l3("E1_PF_4WAY_C10_PRIMARY", "C10", "PS_3m")
    ps_p0_rmse, ps_p0_r2 = get_l3("E2_PF_4WAY_P0_INTERSECT36", "P0", "PS_3m")
    sr_c10_rmse, sr_c10_r2 = get_l3("E1_PF_4WAY_C10_PRIMARY", "C10", "SR_6m_COARSEST")
    sr_p0_rmse, sr_p0_r2 = get_l3("E2_PF_4WAY_P0_INTERSECT36", "P0", "SR_6m_COARSEST")

    # Panel C data: L3 vs L3b-1 R2_OOF progression
    def get_l3b1(bid, br, tgt, mod):
        for r in o3b1:
            if (r["benchmark_id"] == bid and r["cv_scheme"] == "LOSO_SITE" and r["support_id"] == "C10"
                    and r["product_branch"] == br and r["target_id"] == tgt and r["model_id"] == mod):
                return float(r["r2_oof_vs_fold_mean"])
        raise KeyError((bid, br, tgt, mod))

    fig = plt.figure(figsize=(18.0, 6.2))
    fig.suptitle(
        "Physical Diagnosis of Phase L3 Failure (Barriers B1–B5) and Phase L3b-1 Reformulation",
        fontsize=14, fontweight="bold", y=0.975,
    )
    ax_a = fig.add_axes([0.055, 0.145, 0.255, 0.725])
    ax_b = fig.add_axes([0.365, 0.145, 0.250, 0.725])
    ax_c = fig.add_axes([0.765, 0.145, 0.220, 0.725])

    # --- Panel a: Carbon & Dry Biomass Partitioning ---
    ax = ax_a
    x = np.arange(len(comps))
    vals_c = [mean_c[k] for k, _, _ in comps]
    pcts = [100.0 * v / tot_c for v in vals_c]
    cols = [c for _, _, c in comps]
    bars = ax.bar(x, vals_c, color=cols, edgecolor="#222222", linewidth=0.9, width=0.60, zorder=3)
    for b, vc, pct, (k, _, _) in zip(bars, vals_c, pcts, comps):
        vd = mean_dry[k]
        ax.text(b.get_x() + b.get_width() / 2.0, vc + 18, f"{vc:.0f} g C\n({pct:.1f}%)\n[{vd:.0f} g dry]",
                ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#111111")
    # Bracket CANOPY (L+D) and TOTAL_AG cleanly above bar labels
    ax.annotate("", xy=(0.0, 975), xytext=(1.0, 975), arrowprops=dict(arrowstyle="<->", color=C_GREEN_DARK, lw=1.6))
    ax.text(0.5, 995, f"CANOPY (L+D): {100*(vals_c[0]+vals_c[1])/tot_c:.1f}% C", ha="center", fontsize=8.3, fontweight="bold", color=C_GREEN_DARK)
    ax.annotate("", xy=(0.0, 1095), xytext=(2.0, 1095), arrowprops=dict(arrowstyle="<->", color=C_BLUE, lw=1.6))
    ax.text(1.0, 1118, f"TOTAL AG: {100*(vals_c[0]+vals_c[1]+vals_c[2])/tot_c:.1f}% C (Mean={tot_c:.0f} g C/m²)", ha="center", fontsize=8.3, fontweight="bold", color=C_BLUE)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl, _ in comps], fontsize=8.5, fontweight="bold")
    ax.set_ylim(0, 1220)
    ax.set_ylabel("Mean Carbon Stock (g C m⁻²)", fontsize=10, fontweight="bold")
    ax.set_title(f"a) Typha Carbon Allocation (PFLUX, n={len(full_qs)})", fontsize=10.8, fontweight="bold", pad=10)
    style_ax(ax, "y")

    # --- Panel b: Geolocation-Resolution Paradox ---
    ax = ax_b
    grids = ["S2 20 m\n(400 m²)", "S2 10 m\n(100 m²)", "SR 6 m\n(36 m²)", "SR 3 m\n(9 m²)", "PS 3 m\n(9 m²)"]
    coll_pct = [51.4, 47.1, 44.0, 22.1, 9.9]
    g_cols = [C_RED, C_AMBER, "#FBC02D", C_CYAN, C_GREEN]
    xg = np.arange(len(grids))
    bars_g = ax.bar(xg, coll_pct, color=g_cols, edgecolor="#222222", linewidth=0.9, width=0.56, zorder=3)
    for b, v in zip(bars_g, coll_pct):
        ax.text(b.get_x() + b.get_width() / 2.0, v + 1.3, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold")
    ax.set_xticks(xg)
    ax.set_xticklabels(grids, fontsize=8.3, fontweight="bold")
    ax.set_ylim(0, 78)
    ax.set_ylabel("Within-Pixel Variance / Collision Share (%)", fontsize=9.6, fontweight="bold")
    ax.set_title("b) Scale vs. Geolocation Paradox (PF60)", fontsize=10.8, fontweight="bold", pad=10)
    # Stat box showing why P0 still fails vs C10!
    paradox_txt = (
        "Why finer single-pixel (P0) worsens L3 RMSE:\n"
        "• Pairs < 3 m: local SD = 578.5 g/m² (> Tot SD 527.1)\n"
        "• 60/60 PF60 coords fallback (~5–15 m offset)\n"
        f"• PS 3m C10→P0: {ps_c10_rmse:.1f}→{ps_p0_rmse:.1f} g/m² (R² {ps_c10_r2:.3f}→{ps_p0_r2:.3f})\n"
        f"• SR 6m C10→P0: {sr_c10_rmse:.1f}→{sr_p0_rmse:.1f} g/m² (R² {sr_c10_r2:.3f}→{sr_p0_r2:.3f})"
    )
    ax.text(0.97, 0.97, paradox_txt, transform=ax.transAxes, ha="right", va="top", fontsize=7.5,
            bbox=dict(boxstyle="round,pad=0.30", fc="#FFF8E1", ec=C_AMBER, lw=1.0), zorder=10)
    style_ax(ax, "y")

    # --- Panel c: Phase L3 -> Phase L3b-1 R2_OOF Breakthrough ---
    ax = ax_c
    items = [
        ("L3 Worst Best-Case\n(0/368 LOCO/LOSO > 0)", -0.0376),
        ("Live Leaves ~ NDVI\n(E5 S2 20 m)", get_l3b1("B1_COMPOSITE_E5_15SD", "S2_20m_COARSEST", "T1_LIVE_DRY", "M1_OLS_NDVI")),
        ("Live Leaves ~ NDVI\n(E5 S2 10 m)", get_l3b1("B1_COMPOSITE_E5_15SD", "S2_10m", "T1_LIVE_DRY", "M1_OLS_NDVI")),
        ("Live Leaves ~ NDVI\n(E5 PS 3 m)", get_l3b1("B1_COMPOSITE_E5_15SD", "PS_3m", "T1_LIVE_DRY", "M1_OLS_NDVI")),
        ("Live Leaves ~ NDVI\n(PF60 PS 3 m)", get_l3b1("B1_COMPOSITE_PF60_PS", "PS_3m", "T1_LIVE_DRY", "M1_OLS_NDVI")),
        ("Canopy(L+D) ~ WA-NIR\n(E5 S2 20 m)", get_l3b1("B1_COMPOSITE_E5_15SD", "S2_20m_COARSEST", "T2_CANOPY_LD_C", "M3_WATER_ANCHORED_NIR")),
        ("Canopy(L+D) ~ WA-NIR\n(E5 S2 10 m)", get_l3b1("B1_COMPOSITE_E5_15SD", "S2_10m", "T2_CANOPY_LD_C", "M3_WATER_ANCHORED_NIR")),
        ("Canopy(L+D) ~ WA-NIR\n(E5 PS 3 m)", get_l3b1("B1_COMPOSITE_E5_15SD", "PS_3m", "T2_CANOPY_LD_C", "M3_WATER_ANCHORED_NIR")),
        ("Canopy(L+D)_C ~ WA-NIR\n(PF60 PS 3 m)", get_l3b1("B1_COMPOSITE_PF60_PS", "PS_3m", "T2_CANOPY_LD_C", "M3_WATER_ANCHORED_NIR")),
        ("Canopy(L+D)_C ~ Red-Edge\n(B2_MGE2 S2 20 m)", get_l3b1("B2_COMPOSITE_E1_MGE2_10SD", "S2_20m_COARSEST", "T2_CANOPY_LD_C", "M5b_RE_NDRE_PSRI")),
    ]
    labels_c = [x[0] for x in items]
    vals_r2 = [x[1] for x in items]
    cmap = plt.get_cmap("RdYlGn")
    norm = mcolors.TwoSlopeNorm(vmin=-0.32, vcenter=0.0, vmax=0.65)
    bar_cols = [cmap(norm(v)) for v in vals_r2]
    yc = np.arange(len(items))
    ax.barh(yc, vals_r2, color=bar_cols, edgecolor="#222222", linewidth=0.8, height=0.68, zorder=3)
    ax.axvline(0.0, color="#111111", linewidth=1.2, zorder=4)
    ax.axhline(4.5, color="#546E7A", linestyle=":", linewidth=1.1, zorder=4)
    for y_i, v in zip(yc, vals_r2):
        ha = "left" if v >= 0 else "right"
        off = 0.015 if v >= 0 else -0.015
        ax.text(v + off, y_i, f"{v:+.3f}", ha=ha, va="center", fontsize=8.2, fontweight="bold",
                color=C_GREEN_DARK if v > 0 else C_RED_DARK)
    ax.set_yticks(yc)
    ax.set_yticklabels(labels_c, fontsize=7.9, fontweight="bold")
    ax.set_xlim(-0.44, 0.80)
    ax.set_xlabel("Out-of-Site LOSO_SITE R²_OOF", fontsize=9.8, fontweight="bold")
    ax.set_title("c) Legacy L3 Failure vs. L3b-1 Breakthrough", fontsize=10.8, fontweight="bold", pad=10)
    style_ax(ax, "x")
    return save_both(fig, "Figure_2_Barriers_Partitioning_Reformulation")


# =========================================================================== #
# FIGURE 3: Multi-Sensor Fusion Heatmap & Free Causal SR vs. Paid PS 3 m
# =========================================================================== #
def build_figure_3():
    oof = read_csv("phaseL3b3b_oof_metrics.csv")
    pairs = read_csv("phaseL3b3b_paired_comparisons.csv")

    oof_idx = {(r["experiment_id"], r["sub_cohort"], r["support_id"], r["target_id"], r["model_id"]): r for r in oof}

    rows_spec = [
        ("M_S2_NATIVE_VSWIR", "S2 Native VSWIR (10/20 m)"),
        ("M_PS_4B_FULL", "PlanetScope 4-Band (3 m)"),
        ("M_SUPERDOVE_PROXY", "SuperDove Proxy (PS + S2 B5)"),
        ("M_SR_RE_PSRI", "Causal SR (RE + PSRI, 3/6 m)"),
        ("M_SR_TEX", "Causal SR + Sub-Support Tex"),
        ("M_FUSE_S2_NATIVE_S1", "S2 Native + S1 SAR"),
        ("M_FUSE_PS_S2SWIR_S1", "PS 3 m + S2 SWIR + S1 SAR"),
        ("M_FUSE_SUPERDOVE_S2SWIR_S1", "SuperDove + S2 SWIR + S1 SAR"),
        ("M_FUSE_SR_S2SWIR_S1", "Causal SR + S2 SWIR + S1 SAR"),
        ("M_FUSE_SR_TEX_S2SWIR_S1", "Causal SR+Tex + SWIR + S1"),
    ]
    cols_spec = [
        ("EXP1A_PFLUX_ALL3", "ALL3", "C10", "T2_CANOPY_LD_C", "PFLUX C10\nCanopy C\n(n=19,G=9)"),
        ("EXP1B_MK2017_ALL3", "ALL3", "C10", "T4_LIVE_FRAC", "MK17 C10\nLive Frac\n(n=15,G=15)"),
        ("EXP1B_MK2017_ALL3", "ALL3", "C20", "T4_LIVE_FRAC", "MK17 C20\nLive Frac\n(n=15,G=15)"),
        ("EXP1B_MK2017_ALL3", "ALL3", "C20", "T2_CANOPY_LD_C", "MK17 C20\nCanopy C\n(n=15,G=15)"),
        ("EXP1D_MK_LAI", "ALL3", "C10", "LAI_2200", "MK LAI C10\nLAI-2200\n(n=35,G=13)"),
        ("EXP1D_MK_LAI", "ALL3", "C20", "LAI_2200", "MK LAI C20\nLAI-2200\n(n=35,G=13)"),
        ("EXP1E_MK_DENSITY6M2", "ALL3", "C10", "DEAD_SHOOTS_M2", "MK57 C10\nDead Shoots\n(n=57,G=15)"),
        ("EXP1E_MK_DENSITY6M2", "ALL3", "C20", "DEAD_SHOOTS_M2", "MK56 C20\nDead Shoots\n(n=56,G=15)"),
        ("EXP1E_MK_DENSITY6M2", "ALL3", "C10", "TOTAL_SHOOTS_M2", "MK57 C10\nTotal Shoots\n(n=57,G=15)"),
    ]

    mat = np.zeros((len(rows_spec), len(cols_spec)), dtype=np.float64)
    ann = [["" for _ in cols_spec] for _ in rows_spec]
    for i, (mid, _) in enumerate(rows_spec):
        for j, (eid, sc, sup, tid, _) in enumerate(cols_spec):
            r = oof_idx[(eid, sc, sup, tid, mid)]
            r2 = float(r["r2_oof_vs_fold_mean"])
            rho = float(r["spearman_rho_oof"])
            pv = float(r["p_exact_vs_m0_mse"])
            mat[i, j] = r2
            star = "*" if pv < 0.05 else ""
            ann[i][j] = f"{r2:+.3f}{star}\n(ρ={rho:+.2f})"

    fig = plt.figure(figsize=(18.6, 9.8))
    fig.suptitle(
        "Multi-Sensor Fusion & Free Causal Super-Resolution vs. Commercial PlanetScope 3 m (Phase L3b-3b)",
        fontsize=14, fontweight="bold", y=0.975,
    )

    # Dedicated horizontal lanes: [left heatmap] [cbar + gap] [y-labels] [right forest plot]
    ax_h = fig.add_axes([0.135, 0.115, 0.445, 0.785])
    cax_h = fig.add_axes([0.590, 0.165, 0.014, 0.685])
    ax_p = fig.add_axes([0.755, 0.115, 0.228, 0.785])

    # --- Panel a: Bold RdYlGn Heatmap ---
    cmap = plt.get_cmap("RdYlGn")
    norm = mcolors.TwoSlopeNorm(vmin=-0.45, vcenter=0.0, vmax=0.60)
    im = ax_h.imshow(mat, cmap=cmap, norm=norm, aspect="auto")
    for i in range(len(rows_spec)):
        for j in range(len(cols_spec)):
            rgba = cmap(norm(mat[i, j]))
            tc = text_color_for_rgba(rgba)
            ax_h.text(j, i, ann[i][j], ha="center", va="center", fontsize=7.8, fontweight="bold", color=tc)
    ax_h.set_xticks(np.arange(len(cols_spec)))
    ax_h.set_xticklabels([c[4] for c in cols_spec], fontsize=7.5, fontweight="bold")
    ax_h.set_yticks(np.arange(len(rows_spec)))
    ax_h.set_yticklabels([r[1] for r in rows_spec], fontsize=8.8, fontweight="bold")
    ax_h.set_xticks(np.arange(-0.5, len(cols_spec), 1), minor=True)
    ax_h.set_yticks(np.arange(-0.5, len(rows_spec), 1), minor=True)
    ax_h.grid(which="minor", color="#455A64", linewidth=0.6)
    ax_h.axhline(4.5, color="#111111", linewidth=2.2, zorder=5)
    ax_h.set_title("a) Out-of-Site LOSO_SITE Skill Matrix (R²_OOF, * p < 0.05 vs Fold Mean)", fontsize=11, fontweight="bold", pad=10)
    cbar = fig.colorbar(im, cax=cax_h)
    cbar.set_label("LOSO_SITE R²_OOF (+ = better than null)", fontsize=9.2, fontweight="bold", color=C_GREEN_DARK)
    cbar.ax.tick_params(labelsize=8.2)

    # --- Panel b: Paired SR vs PS / S2 Head-to-Head Forest Plot ---
    pair_lookup = {
        (r["comparison_kind"], r["experiment_id"], r["support_A"], r["target_id"], r["model_A"]): r
        for r in pairs
    }
    p_specs = [
        ("FUSE_SR_VS_FUSE_PS", "EXP1E_MK_DENSITY6M2", "C10", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1", "Dead Shoots C10\nSR+FUSE vs PS+FUSE"),
        ("FUSE_SR_VS_FUSE_PS", "EXP1E_MK_DENSITY6M2", "C20", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1", "Dead Shoots C20\nSR+FUSE vs PS+FUSE"),
        ("FUSE_SR_VS_FUSE_S2", "EXP1E_MK_DENSITY6M2", "C10", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1", "Dead Shoots C10\nSR+FUSE vs S2+FUSE"),
        ("SR_VS_PS_4B", "EXP1B_MK2017_ALL3", "C10", "T4_LIVE_FRAC", "M_SR_RE_PSRI", "Live Frac MK17 C10\nSR RE+PSRI vs PS 4B"),
        ("FUSE_SR_VS_FUSE_PS", "EXP1B_MK2017_ALL3", "C10", "T4_LIVE_FRAC", "M_FUSE_SR_S2SWIR_S1", "Live Frac MK17 C10\nSR+FUSE vs PS+FUSE"),
        ("FUSE_SR_VS_FUSE_PS", "EXP1D_MK_LAI", "C10", "LAI_2200", "M_FUSE_SR_S2SWIR_S1", "MK LAI-2200 C10\nSR+FUSE vs PS+FUSE"),
        ("FUSE_SR_VS_FUSE_S2", "EXP1D_MK_LAI", "C20", "LAI_2200", "M_FUSE_SR_TEX_S2SWIR_S1", "MK LAI-2200 C20\nSR+Tex+FUSE vs S2+FUSE"),
        ("FUSE_SR_VS_FUSE_PS", "EXP1A_PFLUX_ALL3", "C20", "T2_CANOPY_LD_C", "M_FUSE_SR_S2SWIR_S1", "PFLUX Canopy C C20\nSR+FUSE vs PS+FUSE"),
        ("FUSE_SR_VS_FUSE_PS", "EXP1B_MK2017_ALL3", "C20", "T4_LIVE_FRAC", "M_FUSE_SR_S2SWIR_S1", "Live Frac MK17 C20\nSR+FUSE vs PS+FUSE"),
        ("FUSE_SR_VS_FUSE_PS", "EXP1B_MK2017_ALL3", "C20", "T2_CANOPY_LD_C", "M_FUSE_SR_S2SWIR_S1", "Canopy C MK17 C20\nSR+FUSE vs PS+FUSE"),
    ]
    pct_deltas = []
    notes_p = []
    ylabels_p = []
    for k in range(len(p_specs)):
        kind, eid, sup, tid, mid, lbl = p_specs[k]
        r = pair_lookup[(kind, eid, sup, tid, mid)]
        rb = float(r["rmse_B"])
        dr = float(r["delta_rmse_A_minus_B"])
        pct = 100.0 * dr / rb
        pct_deltas.append(pct)
        pv = float(r["p_mse"])
        beats = f"{r['n_groups_A_beats_B_mse']}/{r['n_groups']}"
        star = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
        if pct < -18.0:
            notes_p.append(f"{pct:+.1f}%\n({beats}, {fmt_p(pv)}){star}")
        else:
            notes_p.append(f"{pct:+.1f}% ({beats}, {fmt_p(pv)}){star}")
        ylabels_p.append(lbl)

    yp = np.arange(len(p_specs))
    bcols = [C_GREEN_LT if d < 0 else C_PINK for d in pct_deltas]
    # Reverse top-to-bottom so Dead Shoots sits at top
    pct_rev = list(reversed(pct_deltas))
    bcols_rev = list(reversed(bcols))
    notes_rev = list(reversed(notes_p))
    ylbl_rev = list(reversed(ylabels_p))

    ax_p.barh(yp, pct_rev, color=bcols_rev, edgecolor="#222222", linewidth=0.8, height=0.64, zorder=3)
    ax_p.axvline(0.0, color="#111111", linewidth=1.3, zorder=4)
    for y_i, v, nt in zip(yp, pct_rev, notes_rev):
        ha = "right" if v < 0 else "left"
        off = -1.0 if v < 0 else 1.0
        ax_p.text(v + off, y_i, nt, ha=ha, va="center", fontsize=7.6, fontweight="bold",
                  color=C_GREEN_DARK if v < 0 else C_RED_DARK)
    ax_p.set_yticks(yp)
    ax_p.set_yticklabels(ylbl_rev, fontsize=8.0, fontweight="bold")
    ax_p.set_xlim(-56, 38)
    ax_p.set_xlabel("Paired ΔRMSE % (Left = Free Causal SR Wins)", fontsize=9.2, fontweight="bold")
    ax_p.set_title("b) Paired Head-to-Head: Causal SR vs. PS / S2", fontsize=11, fontweight="bold", pad=10)
    ax_p.text(0.02, 0.985, "← Free Causal SR Better\n(* p<0.05, ** p<0.01)", transform=ax_p.transAxes,
              ha="left", va="top", fontsize=7.5, fontweight="bold", color=C_GREEN_DARK,
              bbox=dict(boxstyle="round,pad=0.22", fc="#E8F5E9", ec=C_GREEN_DARK, lw=0.7), zorder=10)
    style_ax(ax_p, "x")
    return save_both(fig, "Figure_3_MultiSensor_Fusion_SR_vs_PS")


# =========================================================================== #
# FIGURE 4: Multi-Cell DBHYDRO NAVD88 Hydrology & Flooded-Marsh LiDAR Bias
# =========================================================================== #
def build_figure_4():
    hy_full = read_csv("phaseL3b3c_hydrology_full_navd88.csv")
    tgs = {r["unit_id"]: r for r in read_csv("phaseL3b2b_targets_harmonized.csv")}
    hab = read_csv("phaseL3b3c_hydrology_ablation.csv")
    pairs = read_csv("phaseL3b3c_paired_comparisons.csv")

    # Collect n=90 MK density units with field awd_cm
    mk_pts = []
    for r in hy_full:
        uid = r["unit_id"]
        t = tgs[uid]
        if t["has_mk_density6m2"] == "True" and t["awd_cm"] not in ("", "NOT_AVAILABLE", "NA"):
            grp = (
                "MK_THIRD_2017" if t["biomass_cohort"] == "MK_THIRD"
                else ("PRE_MAY2017" if r["stage_coverage_flag_l3b3a"] == "LOCAL_G377_G378" else "POST_MAY2017_DENS")
            )
            mk_pts.append({
                "awd": float(t["awd_cm"]),
                "H": float(r["H_interp_navd88_ft"]),
                "est": float(r["est_depth_dem_navd88_cm"]),
                "grp": grp,
            })

    fig = plt.figure(figsize=(18.6, 10.8))
    fig.suptitle(
        "Multi-Cell DBHYDRO NAVD88 Hydrology Closure & Flooded-Marsh Airborne LiDAR Bias (Phase L3b-3c)",
        fontsize=14.2, fontweight="bold", y=0.985,
    )

    grp_styles = {
        "PRE_MAY2017": ("o", C_BLUE, "Pre-May 2017 (n=45, legacy G377/G378 window)"),
        "POST_MAY2017_DENS": ("s", C_AMBER, "Post-May 2017 Density (n=30, DBHYDRO unlocked)"),
        "MK_THIRD_2017": ("^", C_PINK, "MK_THIRD 2017 Biomass (n=15, r=-0.656 w/ 3DEP)"),
    }

    # --- Panel a1: Pure DBHYDRO Stage vs Field AWD ---
    ax_a1 = fig.add_axes([0.055, 0.585, 0.415, 0.325])
    xs1 = np.array([p["H"] for p in mk_pts])
    ys1 = np.array([p["awd"] for p in mk_pts])
    for gk, (mk, col, lbl) in grp_styles.items():
        sub = [p for p in mk_pts if p["grp"] == gk]
        ax_a1.scatter([p["H"] for p in sub], [p["awd"] for p in sub], marker=mk, c=col, s=55,
                      edgecolors="white", linewidths=0.6, alpha=0.9, label=lbl, zorder=4)
    b1, b0 = np.polyfit(xs1, ys1, 1)
    xr = np.linspace(xs1.min() - 0.05, xs1.max() + 0.05, 50)
    ax_a1.plot(xr, b1 * xr + b0, color="#111111", linestyle="--", lw=1.6, zorder=5)
    ax_a1.set_ylim(38, 120)
    ax_a1.set_xlabel("Interpolated DBHYDRO Stage (ft NAVD88)", fontsize=10, fontweight="bold")
    ax_a1.set_ylabel("Field Average Water Depth AWD (cm)", fontsize=10, fontweight="bold")
    ax_a1.set_title("a1) Pure DBHYDRO Stage Tracks Field Depth Accurately (n=90)", fontsize=11, fontweight="bold", pad=8)
    ax_a1.text(0.03, 0.96,
               "All n=90: r = +0.918, ρ = +0.918\nPost-May 2017 (n=45): r = +0.907\nMK_THIRD 2017 (n=15): r = +0.741\nStage-Only LOSO R² = +0.810 (7.22 cm, p=6.1e-5)",
               transform=ax_a1.transAxes, va="top", ha="left", fontsize=8.3, fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.3", fc="#E8F5E9", ec=C_GREEN_DARK, lw=1.0), zorder=15)
    ax_a1.legend(loc="lower right", fontsize=7.8, frameon=True, facecolor="white", edgecolor="#CFD8DC", framealpha=0.95)
    style_ax(ax_a1, "both")

    # --- Panel a2: Naive H - 3DEP 1m LiDAR Bias ---
    ax_a2 = fig.add_axes([0.545, 0.585, 0.435, 0.325])
    for gk, (mk, col, lbl) in grp_styles.items():
        sub = [p for p in mk_pts if p["grp"] == gk]
        ax_a2.scatter([p["est"] for p in sub], [p["awd"] for p in sub], marker=mk, c=col, s=55,
                      edgecolors="white", linewidths=0.6, alpha=0.9, label=lbl, zorder=4)
    # 1:1 line and shifted +92.7 cm line
    lim_x = np.linspace(-55, 85, 50)
    ax_a2.plot(lim_x, lim_x, color="#455A64", linestyle=":", lw=1.4, label="1:1 Unbiased Line", zorder=3)
    ax_a2.plot(lim_x, lim_x + 92.7, color=C_RED_DARK, linestyle="--", lw=1.6, label="+92.7 cm LiDAR Canopy/Water Bias", zorder=5)
    # MK_THIRD inverted fit line
    sub_m3 = [p for p in mk_pts if p["grp"] == "MK_THIRD_2017"]
    xm3 = np.array([p["est"] for p in sub_m3])
    ym3 = np.array([p["awd"] for p in sub_m3])
    c1, c0 = np.polyfit(xm3, ym3, 1)
    xm3_r = np.linspace(xm3.min() - 2, xm3.max() + 2, 20)
    ax_a2.plot(xm3_r, c1 * xm3_r + c0, color=C_PINK, lw=2.0, zorder=6)

    ax_a2.set_xlim(-50, 45)
    ax_a2.set_ylim(24, 126)
    ax_a2.set_xlabel("Naive Stage − USGS 3DEP 1 m DEM (cm NAVD88)", fontsize=10, fontweight="bold")
    ax_a2.set_ylabel("Field Average Water Depth AWD (cm)", fontsize=10, fontweight="bold")
    ax_a2.set_title("a2) Airborne NIR LiDAR Reflects Off Water/Thatch (+92.7 cm Bias)", fontsize=11, fontweight="bold", pad=8)
    ax_a2.text(0.03, 0.96,
               "All n=90: r drops +0.918 → +0.309\nPost-May 2017 (n=45): collapses to r = +0.083\nMK_THIRD 2017 (n=15): INVERTS to r = -0.656\nMedian Bias (AWD − Est): +92.7 cm",
               transform=ax_a2.transAxes, va="top", ha="left", fontsize=8.3, fontweight="bold", color=C_RED_DARK,
               bbox=dict(boxstyle="round,pad=0.3", fc="#FFEBEE", ec=C_RED, lw=1.0, alpha=0.96), zorder=15)
    ax_a2.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#CFD8DC", framealpha=0.95)
    style_ax(ax_a2, "both")

    # --- Panel b: Hydrology Ablation Heatmap ---
    ax_b = fig.add_axes([0.115, 0.068, 0.415, 0.415])
    cax_b = fig.add_axes([0.538, 0.088, 0.013, 0.375])
    hab_idx = {(r["cohort_id"], r["support_id"], r["target_id"], r["base_model"], r["ablation_variant"]): r for r in hab}
    h_rows = [
        ("EXP2C_MK_DENSITY_FULL90_S1", "C10", "AWD_CM", "M_PHENO_HLS_S1_365D", "MK90 Water Depth\n(365d HLS+S1)"),
        ("EXP2C_MK_DENSITY_FULL90_S1", "C10", "DEAD_SHOOTS_M2", "M_S1_DUALPOL_RIDGE", "MK90 Dead Shoots\n(S1 SAR Only)"),
        ("EXP2C_MK_DENSITY_FULL57_ALL3", "C10", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1", "MK57 C10 Dead Shoots\n(SR+SWIR+S1)"),
        ("EXP2C_MK_DENSITY_FULL57_ALL3", "C20", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1", "MK56 C20 Dead Shoots\n(SR+SWIR+S1)"),
        ("EXP2C_MK2017_BIOMASS", "C20", "T1_LIVE_C", "M_FUSE_PS_S2SWIR_S1", "MK17 C20 Live Leaf C\n(PS+SWIR+S1)"),
        ("EXP2C_MK2017_BIOMASS", "C20", "T1_LIVE_C", "M_FUSE_S2_NATIVE_S1", "MK17 C20 Live Leaf C\n(S2+SWIR+S1)"),
        ("EXP2C_POOLED_ALL3_34", "C20", "T3_TOTAL_AG_C", "M_FUSE_SR_S2SWIR_S1", "Pooled C20 Total AG C\n(SR+SWIR+S1, n=33)"),
        ("EXP2C_POOLED_ALL3_34", "C20", "SHOOTBASE_C", "M_FUSE_SR_S2SWIR_S1", "Pooled C20 Shootbase C\n(SR+SWIR+S1, n=33)*"),
        ("EXP2C_POOLED_57_PHENO", "C10", "T4_LIVE_FRAC", "M_PHENO_HLS_S1_365D", "Pooled57 Live Frac\n(365d HLS+S1)"),
        ("EXP2C_PFLUX_ALL3_19", "C10", "T2_CANOPY_LD_C", "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO5", "PFLUX19 Canopy C\n(SR+PHENO5 Overfit Bound)"),
    ]
    h_vars = [
        ("BASE", "Base\n(No Hydro)"),
        ("PLUS_3DEP_1M", "+3DEP\n1 m DEM"),
        ("PLUS_DBHYDRO_STAGE_PURE", "+DBHYDRO\nPure Stage"),
        ("PLUS_DBHYDRO_HYDROPERIOD", "+DBHYDRO\nHydroperiod"),
        ("PLUS_DBHYDRO_STAGE_PLUS_3DEP", "+DB Stage\n+ 3DEP"),
        ("PLUS_DBHYDRO_LEGACY_DEMDEPTH", "+DB Legacy\nH−DEM"),
        ("PLUS_SAT_AWD_HAT_OOF", "+SAT_AWD\n(Nested OOF)"),
    ]
    hmat = np.zeros((len(h_rows), len(h_vars)), dtype=np.float64)
    hann = [["" for _ in h_vars] for _ in h_rows]
    for i, (cid, sup, tid, bmid, _) in enumerate(h_rows):
        for j, (vid, _) in enumerate(h_vars):
            r = hab_idx[(cid, sup, tid, bmid, vid)]
            r2 = float(r["r2_oof_vs_fold_mean"])
            hmat[i, j] = r2
            pm = r["p_mse_vs_base"]
            if vid == "BASE":
                hann[i][j] = f"{r2:+.3f}\n(Ref)"
            else:
                ptxt = fmt_p(pm)
                star = "*" if (pm != "NOT_APPLICABLE" and float(pm) < 0.05) else ""
                hann[i][j] = f"{r2:+.3f}{star}\n({ptxt})"

    cmap = plt.get_cmap("RdYlGn")
    norm = mcolors.TwoSlopeNorm(vmin=-0.45, vcenter=0.0, vmax=0.82)
    im_b = ax_b.imshow(hmat, cmap=cmap, norm=norm, aspect="auto")
    for i in range(len(h_rows)):
        for j in range(len(h_vars)):
            rgba = cmap(norm(hmat[i, j]))
            ax_b.text(j, i, hann[i][j], ha="center", va="center", fontsize=7.6, fontweight="bold", color=text_color_for_rgba(rgba))
    ax_b.set_xticks(np.arange(len(h_vars)))
    ax_b.set_xticklabels([v[1] for v in h_vars], fontsize=8.3, fontweight="bold")
    ax_b.set_yticks(np.arange(len(h_rows)))
    ax_b.set_yticklabels([r[4] for r in h_rows], fontsize=8.2, fontweight="bold")
    ax_b.set_xticks(np.arange(-0.5, len(h_vars), 1), minor=True)
    ax_b.set_yticks(np.arange(-0.5, len(h_rows), 1), minor=True)
    ax_b.grid(which="minor", color="#455A64", linewidth=0.6)
    ax_b.axhline(8.5, color="#111111", linewidth=1.8, linestyle="--")
    ax_b.set_title("b) Hydrologic Feature Ablation (R²_OOF & p vs. Base Row; * p < 0.05)", fontsize=10.8, fontweight="bold", pad=8)
    cb_b = fig.colorbar(im_b, cax=cax_b)
    cb_b.set_label("LOSO_SITE R²_OOF", fontsize=8.8, fontweight="bold")
    cb_b.ax.tick_params(labelsize=8)

    # --- Panel c: Paired SR vs PS/S2 Conditioned on Real DBHYDRO Stage ---
    ax_c = fig.add_axes([0.725, 0.068, 0.258, 0.415])
    p_idx = {(r["comparison_kind"], r["sub_cohort"], r["support_A"], r["target_id"], r["model_A"]): r for r in pairs}
    c_specs = [
        ("HYDRO_FUSE_SR_VS_PS", "EXP2C_MK_DENSITY_FULL57_ALL3", "C10", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "Dead Shoots C10 (+Stage)\nSR vs PS 3 m"),
        ("HYDRO_FUSE_SR_VS_PS", "EXP2C_MK_DENSITY_FULL57_ALL3", "C20", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "Dead Shoots C20 (+Stage)\nSR vs PS 3 m"),
        ("HYDRO_FUSE_SR_VS_S2", "EXP2C_MK_DENSITY_FULL57_ALL3", "C10", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "Dead Shoots C10 (+Stage)\nSR vs Native S2"),
        ("HYDRO_FUSE_SR_VS_S2", "EXP2C_MK_DENSITY_FULL74_S2", "C20", "TOTAL_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "Total Shoots C20 (+Stage)\nSR vs Native S2"),
        ("HYDRO_FUSE_SR_VS_PS", "EXP2C_POOLED_ALL3_34", "C10", "T2_CANOPY_LD_C", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "Pooled Canopy C C10 (+Stage)\nSR vs PS 3 m"),
        ("HYDRO_FUSE_SR_VS_S2", "EXP2C_POOLED_ALL3_34", "C20", "T2_CANOPY_LD_C", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "Pooled Canopy C C20 (+Stage)\nSR vs Native S2"),
        ("HYDRO_FUSE_SR_VS_PS", "EXP2C_POOLED_ALL3_34", "C20", "T4_LIVE_FRAC", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_STAGE_PURE", "Pooled Live Frac C20 (+Stage)\nSR vs PS 3 m"),
        ("HYDROPERIOD_FUSE_SR_VS_PS", "EXP2C_MK2017_BIOMASS", "C20", "T1_LIVE_C", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_HYDROPERIOD", "MK17 Live C C20 (+Hydroper)\nSR vs PS 3 m"),
    ]
    c_pct, c_lbl, c_note = [], [], []
    for knd, cid, sup, tid, ma, lbl in c_specs:
        r = p_idx[(knd, cid, sup, tid, ma)]
        pct = 100.0 * float(r["delta_rmse_A_minus_B"]) / float(r["rmse_B"])
        pv = float(r["p_mse"])
        beats = f"{r['n_groups_A_beats_B_mse']}/{r['n_groups']}"
        star = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
        c_pct.append(pct)
        c_lbl.append(lbl)
        if pct > 40.0:
            c_note.append(f"{pct:+.1f}%\n({beats}, {fmt_p(pv)}){star}")
        else:
            c_note.append(f"{pct:+.1f}% ({beats}, {fmt_p(pv)}){star}")

    y_c = np.arange(len(c_specs))
    c_pct_r = list(reversed(c_pct))
    c_lbl_r = list(reversed(c_lbl))
    c_note_r = list(reversed(c_note))
    c_col_r = [C_GREEN_LT if v < 0 else C_PINK for v in c_pct_r]
    ax_c.barh(y_c, c_pct_r, color=c_col_r, edgecolor="#222222", linewidth=0.8, height=0.64, zorder=3)
    ax_c.axvline(0.0, color="#111111", lw=1.3, zorder=4)
    for yi, v, nt in zip(y_c, c_pct_r, c_note_r):
        if v < 0:
            ax_c.text(2.5, yi, nt, ha="left", va="center", fontsize=7.7, fontweight="bold", color=C_GREEN_DARK)
        else:
            ax_c.text(v + 1.8, yi, nt, ha="left", va="center", fontsize=7.7, fontweight="bold", color=C_RED_DARK)
    ax_c.set_yticks(y_c)
    ax_c.set_yticklabels(c_lbl_r, fontsize=7.9, fontweight="bold")
    ax_c.set_xlim(-26, 134)
    ax_c.set_xlabel("Paired ΔRMSE % With DBHYDRO Stage (Left = Free SR Wins)", fontsize=8.8, fontweight="bold")
    ax_c.set_title("c) SR vs. PS/S2 Ranking Under Real Stage", fontsize=10.8, fontweight="bold", pad=8)
    style_ax(ax_c, "x")
    return save_both(fig, "Figure_4_DBHYDRO_Hydrology_LiDAR_Bias")


# =========================================================================== #
# FIGURE 5: Parity Scatters (a-d) + SAV Bio-Optics & Chara CaCO3 Bias (e-f)
# =========================================================================== #
def build_figure_5():
    p3c = read_csv("phaseL3b3c_oof_predictions.csv")
    h3c = {(r["cohort_id"], r["support_id"], r["target_id"], r["model_id"]): r for r in read_csv("phaseL3b3c_hydrology_ablation.csv")}
    p3b = read_csv("phaseL3b3b_oof_predictions.csv")
    o3b = {(r["experiment_id"], r["sub_cohort"], r["support_id"], r["target_id"], r["model_id"]): r for r in read_csv("phaseL3b3b_oof_metrics.csv")}
    sav = [r for r in read_csv("phaseL3b3a_r2_sav_features.csv") if r["cohort"] == "SAV_STA2_C1_2015"]
    pa = read_csv("phaseA_master_groundtruth.csv")

    fig = plt.figure(figsize=(16.5, 10.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.05, 0.92], hspace=0.33)
    gs_top = gs[0].subgridspec(1, 4, wspace=0.25)
    gs_bot = gs[1].subgridspec(1, 2, wspace=0.25)
    fig.suptitle(
        "Out-of-Site Parity Validation (Emergent Biophysical/Hydrologic Models) & SAV Water-Column/Carbon Limits",
        fontsize=14, fontweight="bold", y=0.985,
    )

    def get_preds(rows, exp, sc, sup, tid, mid, exp_key="experiment_id"):
        sub = [
            r for r in rows
            if r[exp_key] == exp and r["sub_cohort"] == sc and r["support_id"] == sup
            and r["target_id"] == tid and r["model_id"] == mid
        ]
        return np.array([float(r["y_obs"]) for r in sub]), np.array([float(r["y_pred"]) for r in sub])

    scatter_specs = [
        (
            get_preds(p3c, "EXP2C_HYDROLOGY", "EXP2C_MK_DENSITY_FULL74_S2", "C10", "AWD_CM", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_LEGACY_DEMDEPTH"),
            h3c[("EXP2C_MK_DENSITY_FULL74_S2", "C10", "AWD_CM", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_LEGACY_DEMDEPTH")],
            "a) Field Water Depth (AWD, cm)", "Observed AWD (cm)", "OOF Predicted AWD (cm)",
            C_CYAN, "SR+S2SWIR+S1 + DBHYDRO\nn=74, G=15 (p_vs_base=6.1e-5)",
        ),
        (
            get_preds(p3c, "EXP2C_HYDROLOGY", "EXP2C_MK_DENSITY_FULL57_ALL3", "C20", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_LEGACY_DEMDEPTH"),
            h3c[("EXP2C_MK_DENSITY_FULL57_ALL3", "C20", "DEAD_SHOOTS_M2", "M_FUSE_SR_S2SWIR_S1__PLUS_DBHYDRO_LEGACY_DEMDEPTH")],
            "b) Dead Shoot Density (shoots m⁻²)", "Observed Dead Shoots (m⁻²)", "OOF Predicted Dead Shoots (m⁻²)",
            C_GREEN, "SR+SWIR+S1 + DBHYDRO C20\nn=56, G=15 (p_vs_m0=0.013)",
        ),
        (
            get_preds(p3b, "EXP1B_MK2017_ALL3", "ALL3", "C20", "T4_LIVE_FRAC", "M_FUSE_PS_S2SWIR_S1"),
            o3b[("EXP1B_MK2017_ALL3", "ALL3", "C20", "T4_LIVE_FRAC", "M_FUSE_PS_S2SWIR_S1")],
            "c) Live Biomass Fraction (T4)", "Observed Live Fraction", "OOF Predicted Live Fraction",
            C_PINK, "PS 3m+S2SWIR+S1 C20 (p=0.017)\n(Free SR C10: R²=+0.488)",
        ),
        (
            get_preds(p3b, "EXP3F_ALL3_PLUS_PHENO", "PFLUX_ALL3_19", "C10", "T2_CANOPY_LD_C", "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO5"),
            o3b[("EXP3F_ALL3_PLUS_PHENO", "PFLUX_ALL3_19", "C10", "T2_CANOPY_LD_C", "M_FUSE_SR_S2SWIR_S1_PLUS_PHENO5")],
            "d) PFLUX Canopy Carbon (L+D)", "Observed Canopy C (g C m⁻²)", "OOF Predicted Canopy C (g C m⁻²)",
            C_AMBER, "SR+SWIR+S1 + 365d PHENO5\nn=19, G=9 (p_vs_base=0.0625)",
        ),
    ]

    for j, ((yo, yp), met, title_s, xlab, ylab, col, extra_note) in enumerate(scatter_specs):
        ax = fig.add_subplot(gs_top[0, j])
        r2v = float(met.get("r2_oof_vs_fold_mean"))
        rmsev = float(met.get("rmse_oof", met.get("rmse_pooled")))
        rhov = float(met.get("spearman_rho_oof"))
        lo = min(float(yo.min()), float(yp.min()))
        hi = max(float(yo.max()), float(yp.max()))
        pad = 0.08 * (hi - lo)
        ax.scatter(yo, yp, c=col, s=42, alpha=0.85, edgecolors="white", linewidths=0.5, zorder=4)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], "k--", lw=1.3, label="1:1 Line", zorder=3)
        slope, icpt = np.polyfit(yo, yp, 1)
        xr = np.linspace(lo - 0.3 * pad, hi + 0.3 * pad, 30)
        ax.plot(xr, slope * xr + icpt, color=col, lw=1.6, zorder=5)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_title(title_s, fontsize=10.5, fontweight="bold", pad=7)
        ax.set_xlabel(xlab, fontsize=9, fontweight="bold")
        if j == 0:
            ax.set_ylabel(ylab, fontsize=9, fontweight="bold")
        else:
            ax.set_ylabel(ylab, fontsize=8.5, fontweight="bold")
        stat_str = f"R²_OOF = {r2v:+.3f}\nRMSE = {rmsev:.2f}\nρ = {rhov:+.3f}\n{extra_note}"
        if j == 2:
            ax.text(0.96, 0.04, stat_str, transform=ax.transAxes, va="bottom", ha="right", fontsize=7.6, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=col, lw=0.9, alpha=0.95), zorder=15)
        else:
            ax.text(0.04, 0.96, stat_str, transform=ax.transAxes, va="top", ha="left", fontsize=7.6, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.28", fc="white", ec=col, lw=0.9, alpha=0.95), zorder=15)
        style_ax(ax, "both")

    # --- Panel e: SAV Water-Column Optical Attenuation (STA2 C1 2015, n=12) ---
    ax_e = fig.add_subplot(gs_bot[0, 0])
    wd = np.array([float(r["water_depth_cm"]) for r in sav])
    ndvi_h = np.array([float(r["hls_ndvi"]) for r in sav])
    nir_h = np.array([float(r["hls_nir"]) for r in sav])
    sites_s = [r["site"] for r in sav]
    site_mk = {"IN": ("o", "Inflow (C20)"), "MID": ("s", "Midflow (C128)"), "OUT": ("^", "Outflow (C200)")}
    sc_last = None
    for st in ("IN", "MID", "OUT"):
        m = np.array([s == st for s in sites_s])
        mk, lbl = site_mk[st]
        sc_last = ax_e.scatter(wd[m], ndvi_h[m], c=nir_h[m], cmap="YlGn", vmin=float(nir_h.min()) - 0.005,
                               vmax=float(nir_h.max()) + 0.005, marker=mk, s=95, edgecolors="#111111", linewidths=0.8, label=lbl, zorder=4)
    s1, s0 = np.polyfit(wd, ndvi_h, 1)
    xwd = np.linspace(wd.min() - 2, wd.max() + 2, 30)
    ax_e.plot(xwd, s1 * xwd + s0, color=C_RED_DARK, linestyle="--", lw=1.6, zorder=5)
    ax_e.set_ylim(0.44, 0.69)
    ax_e.set_xlabel("Field Water Depth Above SAV Canopy/Bed (cm)", fontsize=9.8, fontweight="bold")
    ax_e.set_ylabel("HLS Surface NDVI", fontsize=9.8, fontweight="bold")
    ax_e.set_title("e) Submerged Aquatic Vegetation Attenuation (STA-2 C1, n=12)", fontsize=11, fontweight="bold", pad=8)
    ax_e.text(0.97, 0.96,
              "Optical Water-Column Extinction (Barrier B7):\n"
              "• HLS NDVI vs Water Depth: r = -0.727 (ρ = -0.709)\n"
              "• HLS NDVI vs SAV Dry Mass: r = -0.887 (HLS_RAW R² = +0.791)\n"
              "• C3 K5 (94.1% Chara, G=2): OOF fails (HLS_RAW R² = -6.67)",
              transform=ax_e.transAxes, ha="right", va="top", fontsize=7.9, fontweight="bold",
              bbox=dict(boxstyle="round,pad=0.3", fc="#FFF8E1", ec=C_AMBER, lw=0.9, alpha=0.96), zorder=15)
    leg_e = ax_e.legend(loc="lower left", fontsize=8.2, frameon=True, facecolor="white", edgecolor="#CFD8DC")
    leg_e.set_zorder(15)
    cb_e = fig.colorbar(sc_last, ax=ax_e, fraction=0.04, pad=0.02)
    cb_e.set_label("HLS NIR Reflectance", fontsize=8.5, fontweight="bold")
    style_ax(ax_e, "both")

    # --- Panel f: Chara Inorganic CaCO3 vs Organic TOC Bias (Barrier B7) ---
    ax_f = fig.add_subplot(gs_bot[0, 1])
    tc_chara = [float(r["TC_pct"]) for r in pa if r["SPECIES"] == "Chara spp." and r["TC_pct"] not in ("", "NA", "NOT_AVAILABLE")]
    tc_pot = [float(r["TC_pct"]) for r in pa if r["SPECIES"] == "Potamogeton illinoensis" and r["TC_pct"] not in ("", "NA", "NOT_AVAILABLE")]
    tc_typha = [float(r["TC_pct"]) for r in pa if r["SPECIES"] == "Typha domingensis" and r["TC_pct"] not in ("", "NA", "NOT_AVAILABLE")]

    cats = [
        "Chara spp.\nUnacidified TC\n(Phase A, n=81)",
        "Chara spp.\nPFLUX Marl TC\n(C3 K5, n=17)",
        "Chara spp.\nHCl-Acidified TOC\n(Morrison 2020)",
        "Potamogeton\nUnacidified TC\n(Vascular, n=15)",
        "Typha dom.\nUnacidified TC\n(Emergent, n=652)",
    ]
    means_tc = [float(np.mean(tc_chara)), 25.6, 15.1, float(np.mean(tc_pot)), float(np.mean(tc_typha))]
    # Ranges/SD error bars
    errs_tc = [float(np.std(tc_chara)), 0.0, 1.0, float(np.std(tc_pot)), float(np.std(tc_typha))]
    cols_tc = [C_PINK, C_RED, C_GREEN_LT, C_CYAN, C_GREEN_DARK]
    xf = np.arange(len(cats))
    bars_f = ax_f.bar(xf, means_tc, yerr=errs_tc, capsize=4, color=cols_tc, edgecolor="#222222", linewidth=0.9, width=0.56, zorder=3)
    for b, m, err in zip(bars_f, means_tc, errs_tc):
        lbl = f"{m:.1f}%\n(14.1–16.1%)" if m == 15.1 else (f"{m:.1f}%\n(+10% CaCO₃)" if m == 25.6 else f"{m:.1f}%")
        ax_f.text(b.get_x() + b.get_width() / 2.0, m + err + 1.0, lbl, ha="center", va="bottom", fontsize=8.1, fontweight="bold")
    ax_f.annotate("", xy=(1.0, 35.0), xytext=(2.0, 35.0), arrowprops=dict(arrowstyle="<->", color=C_RED_DARK, lw=1.6))
    ax_f.text(1.45, 36.8, "Inorganic CaCO₃ Marl Inflates C Stock\n(16/17 SAV_K5 flagged organic_C=False)",
              ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=C_RED_DARK,
              bbox=dict(boxstyle="round,pad=0.25", fc="#FFEBEE", ec=C_RED, lw=0.8), zorder=15)
    ax_f.set_xticks(xf)
    ax_f.set_xticklabels(cats, fontsize=7.8, fontweight="bold")
    ax_f.set_ylim(0, 56)
    ax_f.set_ylabel("Measured Carbon Content (% Dry Mass)", fontsize=9.8, fontweight="bold")
    ax_f.set_title("f) Chara Carbonate Precipitation Bias (Unacidified TC vs. HCl-TOC)", fontsize=11, fontweight="bold", pad=8)
    style_ax(ax_f, "y")

    fig.subplots_adjust(left=0.055, right=0.98, top=0.90, bottom=0.10)
    return save_both(fig, "Figure_5_Phenology_Parity_SAV_BioOptics")


# =========================================================================== #
# FIGURE 6: Operational Regimes (Phase L3b-4) & Phase L4 Mapping Gate
# =========================================================================== #
def build_figure_6():
    rc = read_csv("phaseL3b3b_regime_classification.csv")
    tz = [r for r in read_csv("phaseL3b2b_transfer_and_hydrology.csv") if r["record_kind"] == "ZERO_SHOT_TRANSFER"]

    fig = plt.figure(figsize=(18.2, 6.8))
    fig.suptitle(
        "Operational Management Regime Screening (Phase L3b-4) & Empirical Phase L4 Continuous Mapping Gate",
        fontsize=14, fontweight="bold", y=0.975,
    )
    ax = fig.add_axes([0.052, 0.16, 0.398, 0.71])
    ax2 = fig.add_axes([0.635, 0.16, 0.345, 0.71])

    # --- Panel a: Regime classification ---
    task_pick = [
        ("REGIME_HIGH_DEAD_SHOOTS", "MK_DENSITY_S2ALL", "C20", "M_FUSE_SR_TEX_S2SWIR_S1", "High Dead\nShoots\n(SR+FUSE)"),
        ("REGIME_THATCH_ALERT", "POOLED_ALL3", "C20", "M_S2_NATIVE_VSWIR", "Thatch T4<0.30\n(Pooled\nS2 VSWIR)"),
        ("REGIME_THATCH_ALERT", "MK2017_ALL3", "C20", "M_FUSE_PS_S2SWIR_S1", "Thatch T4<0.30\n(MK17\nPS+FUSE)"),
        ("REGIME_CANOPY_TERCILES", "MK2017_ALL3", "C20", "M_FUSE_SR_TEX_S2SWIR_S1", "Canopy 3-Class\nTerciles\n(MK17 SR+Tex)"),
        ("REGIME_CANOPY_HIGH_1000", "MK2017_ALL3", "C20", "M_FUSE_PS_S2SWIR_S1", "Canopy >1000\ng C m⁻²\n(MK17 PS+FUSE)"),
    ]
    rc_idx = {(r["task_id"], r["cohort_id"], r["support_id"], r["model_id"]): r for r in rc}
    baccs, aucs, xlabs, pvals = [], [], [], []
    for tid, cid, sup, mid, lbl in task_pick:
        r = rc_idx[(tid, cid, sup, mid)]
        baccs.append(float(r["balanced_accuracy"]))
        aucs.append(float(r["roc_auc"]) if r["roc_auc"] != "NOT_APPLICABLE" else float("nan"))
        pvals.append(float(r["p_brier_vs_m0"]))
        xlabs.append(lbl)

    xa = np.arange(len(task_pick))
    w = 0.36
    b1 = ax.bar(xa - w / 2, baccs, width=w, color=[C_GREEN_LT if v >= 0.70 else C_AMBER for v in baccs],
                edgecolor="#222222", lw=0.9, label="Balanced Accuracy (bAcc)", zorder=3)
    auc_plot = [v if not math.isnan(v) else 0.0 for v in aucs]
    b2 = ax.bar(xa + w / 2, auc_plot, width=w, color=[C_BLUE if v > 0 else "none" for v in auc_plot],
                edgecolor=["#222222" if v > 0 else "none" for v in auc_plot], lw=0.9, alpha=0.85, label="ROC AUC (Binary)", zorder=3)

    for idx_b, (v, pv) in enumerate(zip(baccs, pvals)):
        ax.text(xa[idx_b] - w / 2, v + 0.015, f"{v:.3f}\n({fmt_p(pv)})", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    for idx_b, v in enumerate(aucs):
        if not math.isnan(v):
            ax.text(xa[idx_b] + w / 2, v + 0.015, f"{v:.3f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=C_BLUE)
        else:
            ax.text(xa[idx_b] + w / 2, 0.05, "3-Class\n(NA)", ha="center", va="bottom", fontsize=7.2, color="#607D8B", fontweight="bold")

    ax.axhline(0.70, color=C_GREEN_DARK, linestyle="--", lw=1.4, label="Operational Gate (0.70)", zorder=4)
    ax.axhline(0.50, color=C_RED, linestyle=":", lw=1.3, label="Binary Random Baseline (0.50)", zorder=4)
    ax.set_xticks(xa)
    ax.set_xticklabels(xlabs, fontsize=7.6, fontweight="bold")
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("Out-of-Site Classification Score (LOSO_SITE)", fontsize=9.8, fontweight="bold")
    ax.set_title("a) Management Regime Screening (Cleared Binary Alerts vs. Terciles)", fontsize=10.8, fontweight="bold", pad=10)
    ax.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", edgecolor="#CFD8DC")
    style_ax(ax, "y")

    # --- Panel b: Validated Capabilities vs Gated Cross-Cell Carbon Tasks ---
    best_zs = max([r for r in tz if r["target_id"] == "T2_CANOPY_LD_C"], key=lambda x: float(x["r2_vs_eval_mean"]))
    gate_items = [
        ("AWD Water Depth\n(MK74 SR + DBHYDRO)", 0.8302, True),
        ("PFLUX Canopy C\n(n=19 SR + PHENO5)", 0.6944, True),
        ("Dead Shoot Density\n(MK56 SR + DBHYDRO C20)", 0.6629, True),
        ("MK17 Live Leaf C\n(n=15 PS + Hydroperiod)", 0.6564, True),
        ("Live Biomass Frac T4\n(MK17 PS / SR C10)", 0.5798, True),
        ("Pooled Total AG C\n(n=33, G=24 PS+DBHYDRO)", 0.2353, False),
        ("Pooled Canopy C\n(n=33, G=24 PS+DBHYDRO)", 0.1362, False),
        ("Zero-Shot Cross-STA\n(MK3 → PFLUX Canopy C)", float(best_zs["r2_vs_eval_mean"]), False),
        ("Within-Cohort Shootbase\n(PFLUX27 Basal C, Submerged)", -0.0798, False),
    ]
    g_lbls = [x[0] for x in reversed(gate_items)]
    g_vals = [x[1] for x in reversed(gate_items)]
    g_pass = [x[2] for x in reversed(gate_items)]
    yg = np.arange(len(gate_items))
    g_cols = [C_GREEN_LT if p else (C_AMBER if v > 0.10 else C_RED) for v, p in zip(g_vals, g_pass)]

    ax2.barh(yg, g_vals, color=g_cols, edgecolor="#222222", lw=0.85, height=0.64, zorder=3)
    ax2.axvline(0.0, color="#111111", lw=1.2, zorder=4)
    ax2.axvline(0.50, color=C_GREEN_DARK, linestyle="--", lw=1.4, label="Phase L4 Mapping Readiness Reference (R²=0.50)", zorder=4)
    ax2.axhline(3.5, color="#111111", linestyle=":", lw=1.6, zorder=5)
    for yi, v, ok in zip(yg, g_vals, g_pass):
        tag = "CLEARED" if ok else "GATED (Needs Tier B)"
        if v >= 0:
            ax2.text(v + 0.018, yi, f"{v:+.3f}  [{tag}]", ha="left", va="center", fontsize=8.0, fontweight="bold",
                     color=C_GREEN_DARK if ok else C_RED_DARK)
        else:
            ax2.text(0.022, yi, f"{v:+.3f}  [{tag}]", ha="left", va="center", fontsize=8.0, fontweight="bold",
                     color=C_RED_DARK)
    ax2.set_yticks(yg)
    ax2.set_yticklabels(g_lbls, fontsize=8.1, fontweight="bold")
    ax2.set_xlim(-0.22, 1.26)
    ax2.set_xlabel("Out-of-Site / Zero-Shot R²_OOF", fontsize=9.8, fontweight="bold")
    ax2.set_title("b) Empirical Justification Keeping Cross-Cell Phase L4 Carbon Mapping Gated", fontsize=10.8, fontweight="bold", pad=10)
    ax2.legend(loc="lower right", fontsize=7.8, frameon=True, facecolor="white", edgecolor="#CFD8DC")
    style_ax(ax2, "x")
    return save_both(fig, "Figure_6_Operational_Regimes_L4_Gate")


# =========================================================================== #
# FIGURE 7: Agency Field-to-Satellite Co-Design Blueprint (Section 14)
# =========================================================================== #
def build_figure_7():
    fig, ax = plt.subplots(figsize=(16.5, 9.6))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    fig.suptitle(
        "Section 14 Operational Blueprint: Linking Physical Uncertainty Barriers to Agency Sampling Standards & Deployment Gates",
        fontsize=14, fontweight="bold", y=0.98,
    )

    def draw_box(x, y, w, h, title, body, fc, ec, title_bg=None):
        patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                               facecolor=fc, edgecolor=ec, linewidth=1.4, zorder=2)
        ax.add_patch(patch)
        if title_bg:
            hdr = FancyBboxPatch((x, y + h - 3.6), w, 3.6, boxstyle="round,pad=0.4,rounding_size=1.0",
                                 facecolor=title_bg, edgecolor=ec, linewidth=1.2, zorder=3)
            ax.add_patch(hdr)
            ax.text(x + w / 2, y + h - 1.8, title, ha="center", va="center", fontsize=8.8, fontweight="bold", color="white", zorder=4)
            ax.text(x + 1.0, y + h - 4.7, body, ha="left", va="top", fontsize=7.7, color="#111111", linespacing=1.28, zorder=4)
        else:
            ax.text(x + 1.0, y + h - 1.2, title, ha="left", va="top", fontsize=8.5, fontweight="bold", color=ec, zorder=4)
            ax.text(x + 1.0, y + h - 4.0, body, ha="left", va="top", fontsize=7.6, color="#111111", linespacing=1.25, zorder=4)

    # Column Headers
    for cx, cw, htxt, col in [
        (1.5, 29.0, "1. PROVEN BOTTLENECKS (Phases L0–L3c)", C_RED_DARK),
        (35.0, 32.0, "2. MANDATORY AGENCY CO-DESIGN SOPs (§14)", C_BLUE),
        (71.5, 27.0, "3. TIERED DEPLOYMENT GATES", C_GREEN_DARK),
    ]:
        pill = FancyBboxPatch((cx, 91.5), cw, 5.2, boxstyle="round,pad=0.3,rounding_size=1.2",
                              facecolor=col, edgecolor="#111111", linewidth=1.2, zorder=3)
        ax.add_patch(pill)
        ax.text(cx + cw / 2, 94.1, htxt, ha="center", va="center", fontsize=10.0, fontweight="bold", color="white", zorder=4)

    # Column 1: 7+1 Diagnosed Barriers
    b_items = [
        ("B1: 70.1% Micro-Quadrat Nugget & GPS Paradox", "0.25 m² clips (<3 m SD 578.5 g/m²) + 100% fallback GPS\ndefeat single-pixel P0 matching despite 9.9% PS collisions.", 78.5),
        ("B2: 69.0% Standing-Dead Canopy Dilution", "NPV leaves hold 45.0% C vs 20.2% live (n=89 PFLUX);\nsenescent stalks raise Red & cancel NDVI (SR ρ = -0.273).", 65.5),
        ("B3/B4: Scale–Target Mismatch & Saturation", "Raw 0.25 m² R² = 0; site-date CANOPY(L+D) ~ WA-NIR\njumps to +0.538; 90% stands > LAI 3 w/ 0 water anchors.", 52.5),
        ("B5 + 3DEP Bias: Hidden Shootbase & LiDAR Error", "Submerged stem holds 22.2% C; airborne NIR 3DEP 1 m DEM\nshows +92.7 cm water/thatch bias (r = -0.656 on MK_THIRD).", 39.5),
        ("B6: 39.7% Cloud Loss & Causal Timing Leakage", "50/126 PF quadrats lost to optical clouds; legacy 3rd SR\nframes post-harvest; .unmask(0) corrupts global pooling.", 26.5),
        ("B7: SAV Column Extinction & Chara CaCO₃", "Water absorption cuts SAV NDVI (r = -0.727); Chara\nmarl TC (25.6%) inflates true organic TOC (14.1–16.1%).", 13.5),
    ]
    for bt, bb, by in b_items:
        draw_box(1.5, by, 29.0, 11.2, bt, bb, "#FFF5F5", C_RED, None)

    # Column 2: 8-Point Agency Field-to-Satellite SOPs grouped into 5 crisp blocks
    sop_items = [
        ("SOP 1 & 2: RTK-GNSS Nested C10/C20 Clusters + Matrix",
         "• Sub-meter RTK/PPK-GNSS (<=0.3–0.5 m) on plot centers & corners.\n• Aggregate 4–5 subplots inside 10 m radius / 20 m pixel PSU.\n• Log FULL footprint: live, standing dead, non-target cover, water (explicit 0.0).", 71.0, 18.2),
        ("SOP 3: Acid-Fumigated HCl-TOC & Chain of Custody",
         "• Mandate HCl-treated organic TOC (+ separate TIC) for calcifiers/marl.\n• Immutable digital UUID linking frame wet/tare weights to lab runs.", 53.0, 15.6),
        ("SOP 4 & 5: Causal Timing & Cluster Power Allocation",
         "• Harvest 0–5 d AFTER clear-sky overpass (lag <= 0) or use non-destructive LAI.\n• Allocate >=15–20 independent sites (>200 m apart) spanning 0 g/m² water anchors.", 35.0, 15.6),
        ("SOP 6 & 7: Edge Buffers, Hydrology & Cloud-Safe SR",
         "• >=20 m levee/canal buffer; pair DBHYDRO NAVD88 stage + bed bathymetry.\n• Use causal [t-2..t0] S2+SWIR+S1 fusion + median edge padding (no unmask(0)).", 17.5, 15.2),
        ("SOP 8 & Tier B Instruments (Targeted Hardware)",
         "• Geographic holdout basins + UAS-LiDAR/SWIR + NISAR L-band + Hyperspectral.\n• Leveloggers & site bathymetric surveys to remove basal submergence bias.", 2.2, 13.2),
    ]
    for st, sb, sy, sh in sop_items:
        draw_box(35.0, sy, 32.0, sh, st, sb, "#F3F8FE", C_BLUE, C_BLUE)

    # Column 3: Four-Tier Deployment Gate + Status Badges
    gates = [
        ("TIER 0: Data & Provenance Gate  [CLEARED]",
         "• 0 unverified lab chemistry/tare targets; UUID manifest.\n• INVALID_DATA-first masks; exact CRS & datum (NAVD88).", "#E8F5E9", C_GREEN_DARK, 73.5, 15.6),
        ("TIER 1: Grouped Hindcast & Causal Replication  [CLEARED]",
         "• Free Causal SR+SWIR+S1 replicates/beats PS 3 m on\n  Dead Shoots (+0.663, p=0.002), Live Frac (+0.488), LAI.\n• Binary management alerts pass: High Dead (0.808), Thatch (0.730).", "#E8F5E9", C_GREEN_DARK, 52.5, 18.8),
        ("TIER 2: Causal Out-of-Basin Transfer  [CONDITIONAL]",
         "• 365d HLS+S1 PFLUX Canopy (+0.694) & AWD (+0.830) strong\n  within-domain; zero-shot STA-3/4→STA-2 capped at +0.069.\n• Requires SWIR-aware SR retraining (Step A4) + external basin holdouts.", "#FFF8E1", C_AMBER, 30.5, 19.6),
        ("TIER 3: Landscape Carbon Mapping (Phase L4)  [GATED]",
         "• AUTHORIZATION WITHHELD for continuous cross-cell C maps.\n• Pooled Canopy C <= +0.136; Total AG C <= +0.235; basal hidden.\n• Unlocks ONLY after §14 RTK clusters + UAS-LiDAR/bathymetry + NISAR.", "#FFEBEE", C_RED_DARK, 8.5, 19.6),
    ]
    for gt, gb, gfc, gec, gy, gh in gates:
        draw_box(71.5, gy, 27.0, gh, gt, gb, gfc, gec, gec)

    # Connecting arrows Col 1 -> Col 2 and Col 2 -> Col 3
    for y_a in (83, 70, 58, 45, 31, 18):
        ax.add_patch(FancyArrowPatch((30.8, y_a), (34.7, y_a if y_a > 20 else 25),
                                     arrowstyle="-|>", mutation_scale=13, lw=1.3, color="#546E7A", zorder=5))
    for y_a in (80, 61, 41, 20):
        ax.add_patch(FancyArrowPatch((67.3, y_a), (71.2, y_a),
                                     arrowstyle="-|>", mutation_scale=15, lw=1.6, color=C_BLUE, zorder=5))
    ax.add_patch(FancyArrowPatch((67.3, 8.8), (71.2, 14.5),
                                 arrowstyle="-|>", mutation_scale=15, lw=1.6, color=C_BLUE, zorder=5))

    ax.text(50.0, 0.4, "Note: All barrier magnitudes, correlation values, and gate decisions trace directly to audited Phase L0–L3c archives (0 discrepancies).",
            ha="center", va="bottom", fontsize=8.0, style="italic", color="#455A64")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.03)
    return save_both(fig, "Figure_7_Agency_Codesign_Blueprint")


def main():
    builders = [
        ("Figure 1", build_figure_1),
        ("Figure 2", build_figure_2),
        ("Figure 3", build_figure_3),
        ("Figure 4", build_figure_4),
        ("Figure 5", build_figure_5),
        ("Figure 6", build_figure_6),
        ("Figure 7", build_figure_7),
    ]
    for name, fn in builders:
        png_p, pdf_p = fn()
        print(f"[OK] {name}: PNG={os.path.basename(png_p)} ({os.path.getsize(png_p)} B, sha={sha256_of(png_p)[:12]}), "
              f"PDF={os.path.basename(pdf_p)} ({os.path.getsize(pdf_p)} B)", flush=True)


if __name__ == "__main__":
    main()
