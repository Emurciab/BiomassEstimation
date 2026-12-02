#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Diagnostic 6-row x 5-column multi-date, multi-site RGB & B8A patch comparison gallery.

Compares Native S2 10 m True Color, Causal SR 3 m True Color, PlanetScope 3 m True Color,
Native S2 20 m NIR (B8A), and Causal SR 6 m NIR (B8A) across 6 diverse sunlit STA units
spanning different STAs/cells, seasons (summer/spring/autumn/winter), and PS2 satellites.
Uses DOS-1 dark-object subtraction + single scalar gain on RGB to preserve R:G:B ratios.
"""
import sys

sys.dont_write_bytecode = True

import csv
import os

import matplotlib

matplotlib.use("Agg")
from matplotlib.patches import Circle
import matplotlib.pyplot as plt
import numpy as np
import pyproj

ART = "/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files"
OUT_PNG = "/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation/figures/Diagnostic_MultiSite_MultiDate_RGB_NIR_Gallery.png"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans"],
        "axes.linewidth": 0.9,
    }
)


def read_csv(name):
    with open(os.path.join(ART, name), newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def main():
    sr_z = np.load(os.path.join(ART, "phaseL3b3a_r2_patches_sr.npz"), allow_pickle=False)
    ps_z = np.load(os.path.join(ART, "phaseL3b2a_patches_ps.npz"), allow_pickle=False)
    s2_z = np.load(os.path.join(ART, "phaseL3b2a_patches_s2_vswir.npz"), allow_pickle=False)

    sm = {(r["unit_id"], r["sensor_branch"]): r for r in read_csv("phaseL3b2a_scene_manifest.csv")}
    tgs = {r["unit_id"]: r for r in read_csv("phaseL3b2b_targets_harmonized.csv")}
    feats = read_csv("phaseL3b2a_features_c10_c20.csv")
    ps_f = {r["unit_id"]: r for r in feats if r["sensor_branch"] == "PS_3m" and r["support_id"] == "C10"}
    s2_f = {r["unit_id"]: r for r in feats if r["sensor_branch"] == "S2_VSWIR_10B" and r["support_id"] == "C10"}
    sr_f = {r["unit_id"]: r for r in read_csv("phaseL3b3a_r2_sr_features_c10_c20.csv") if r["support_id"] == "C10"}

    sr_units = list(sr_z["unit_id"])
    N10_SR, N20_SR = 256, 128
    r0_10, c0_10 = int(sr_z["r0_10"]), int(sr_z["c0_10"])
    r0_20, c0_20 = int(sr_z["r0_20"]), int(sr_z["c0_20"])
    inv = pyproj.Transformer.from_crs("EPSG:32617", "EPSG:4326", always_xy=True)

    half_m = 55.0
    gx = np.linspace(-half_m, half_m, 111)
    gy = np.linspace(-half_m, half_m, 111)
    dxx, dyy = np.meshgrid(gx, gy)

    cands = [
        ("MK_MK2_2017-11-27", "Autumn Edge (Fig. 1b)"),
        ("PF_STA2_C1_A3_2018-03-12", "STA-2 Spring Marsh"),
        ("MK_MK1_2016-07-11", "Peak Summer Wet"),
        ("PF_STA34_C3A_A16_2018-05-07", "STA-3/4 C3A Late Spring"),
        ("PF_STA34_C3A_A59_2019-01-22", "Winter High-Thatch"),
        ("PF_STA34_C3A_A23_2019-10-16", "Autumn High-Thatch"),
    ]

    fig, axes = plt.subplots(len(cands), 5, figsize=(17.2, 19.6))
    fig.suptitle(
        "Multi-Site & Multi-Date S2 / Causal SR / PlanetScope True-Color & NIR Comparison (Hue-Preserving Scalar Stretch)",
        fontsize=14.2, fontweight="bold", y=0.988,
    )

    col_titles = [
        "S2 10 m True Color\n(Native L2A)",
        "Causal SR 3 m True Color\n(GPU Super-Resolved)",
        "PlanetScope 3 m True Color\n(Dove-Classic PS2 SR)",
        "Native S2 20 m NIR\n(B8A Anchor)",
        "Causal SR 6 m NIR\n(B8A Sub-20m Detail)",
    ]

    for i, (cand, season_lbl) in enumerate(cands):
        idx_sr = sr_units.index(cand)
        e0 = float(sr_z["E0_utm"][idx_sr])
        n0 = float(sr_z["N0_utm"][idx_sr])
        e_grid = e0 + dxx
        n_grid = n0 + dyy

        rm_s2 = sm[(cand, "S2_VSWIR_10B")]
        rm_ps = sm[(cand, "PS_3m")]
        sk10, sk20 = rm_s2["patch_id_secondary"], rm_s2["patch_id_primary"]
        pk = rm_ps["patch_id_primary"]

        ox_s2, oy_s2 = float(rm_s2["origin_x"]), float(rm_s2["origin_y"])
        col10 = np.clip(np.floor((e_grid - ox_s2) / 10.0).astype(int), 0, 17)
        row10 = np.clip(np.floor((oy_s2 - n_grid) / 10.0).astype(int), 0, 17)
        s2_rgb = np.stack([
            s2_z[f"{sk10}__B4"][row10, col10] / 10000.0,
            s2_z[f"{sk10}__B3"][row10, col10] / 10000.0,
            s2_z[f"{sk10}__B2"][row10, col10] / 10000.0,
        ], axis=-1)
        col20 = np.clip(np.floor((e_grid - ox_s2) / 20.0).astype(int), 0, 8)
        row20 = np.clip(np.floor((oy_s2 - n_grid) / 20.0).astype(int), 0, 8)
        s2_b8a = s2_z[f"{sk20}__B8A"][row20, col20] / 10000.0

        lon_g, lat_g = inv.transform(e_grid, n_grid)
        lon_min, lon_max = float(sr_z["lon_min"][idx_sr]), float(sr_z["lon_max"][idx_sr])
        lat_min, lat_max = float(sr_z["lat_min"][idx_sr]), float(sr_z["lat_max"][idx_sr])
        c_sr10 = np.clip(np.floor((lon_g - lon_min) * N10_SR / (lon_max - lon_min) - c0_10).astype(int), 0, 39)
        r_sr10 = np.clip(np.floor((lat_max - lat_g) * N10_SR / (lat_max - lat_min) - r0_10).astype(int), 0, 39)
        sr10_arr = sr_z["sr10_crop"][idx_sr]
        sr_rgb = np.stack([sr10_arr[r_sr10, c_sr10, 2], sr10_arr[r_sr10, c_sr10, 1], sr10_arr[r_sr10, c_sr10, 0]], axis=-1)
        c_sr20 = np.clip(np.floor((lon_g - lon_min) * N20_SR / (lon_max - lon_min) - c0_20).astype(int), 0, 19)
        r_sr20 = np.clip(np.floor((lat_max - lat_g) * N20_SR / (lat_max - lat_min) - r0_20).astype(int), 0, 19)
        sr_b8a = sr_z["sr20_crop"][idx_sr][r_sr20, c_sr20, 1]

        ox_ps, oy_ps = float(rm_ps["origin_x"]), float(rm_ps["origin_y"])
        col_ps = np.clip(np.floor((e_grid - ox_ps) / 3.0).astype(int), 0, 40)
        row_ps = np.clip(np.floor((oy_ps - n_grid) / 3.0).astype(int), 0, 40)
        ps_rgb = np.stack([
            ps_z[f"{pk}__B3"][row_ps, col_ps] / 10000.0,
            ps_z[f"{pk}__B2"][row_ps, col_ps] / 10000.0,
            ps_z[f"{pk}__B1"][row_ps, col_ps] / 10000.0,
        ], axis=-1)
        ps_nir = ps_z[f"{pk}__B4"][row_ps, col_ps] / 10000.0
        s2_nir10 = s2_z[f"{sk10}__B8"][row10, col10] / 10000.0

        s2_sr_rgb = np.concatenate([s2_rgb.reshape(-1, 3), sr_rgb.reshape(-1, 3)], axis=0)
        lo_s2 = float(np.nanpercentile(s2_sr_rgb, 1.0))
        hi_s2 = float(np.nanpercentile(s2_sr_rgb, 99.0))
        sc_s2 = max(hi_s2 - lo_s2, 1e-4)
        lo_ps = float(np.nanpercentile(ps_rgb, 1.0))
        hi_ps = float(np.nanpercentile(ps_rgb, 99.0))
        sc_ps = max(hi_ps - lo_ps, 1e-4)

        b8a_lo = float(min(np.nanpercentile(s2_b8a, 2), np.nanpercentile(sr_b8a, 2)))
        b8a_hi = float(max(np.nanpercentile(s2_b8a, 98), np.nanpercentile(sr_b8a, 98)))

        tg = tgs[cand]
        sat = rm_ps["scene_id"].split("/")[-1].split("_")[2]
        r_nir = float(np.corrcoef(s2_nir10.ravel(), ps_nir.ravel())[0, 1])
        ps_rg = float(ps_f[cand]["red_refl"]) / float(ps_f[cand]["green_refl"])
        s2_rg = float(s2_f[cand]["red_refl"]) / float(s2_f[cand]["green_refl"])
        t4s = f"{float(tg['t4_live_frac']):.2f}" if tg["t4_live_frac"] not in ("", "NA", "NOT_AVAILABLE", "NOT_APPLICABLE") else "NA"

        row_imgs = [
            (np.clip((s2_rgb - lo_s2) / sc_s2, 0.0, 1.0), "rgb"),
            (np.clip((sr_rgb - lo_s2) / sc_s2, 0.0, 1.0), "rgb"),
            (np.clip((ps_rgb - lo_ps) / sc_ps, 0.0, 1.0), "rgb"),
            (s2_b8a, "nir"),
            (sr_b8a, "nir"),
        ]
        for j, (img, kind) in enumerate(row_imgs):
            ax = axes[i, j]
            if kind == "rgb":
                ax.imshow(img, origin="lower", extent=[-half_m, half_m, -half_m, half_m], interpolation="nearest")
            else:
                im_n = ax.imshow(img, origin="lower", extent=[-half_m, half_m, -half_m, half_m], cmap="YlGn", vmin=b8a_lo, vmax=b8a_hi, interpolation="nearest")
            ax.add_patch(Circle((0, 0), 20.0, fill=False, edgecolor="white", linestyle="--", linewidth=1.3, zorder=5))
            ax.add_patch(Circle((0, 0), 10.0, fill=False, edgecolor="#FFD600", linestyle="-", linewidth=1.6, zorder=6))
            ax.scatter([0], [0], marker="+", s=70, color="#FF1744", linewidths=1.5, zorder=7)
            if i == 0:
                ax.set_title(col_titles[j], fontsize=10.2, fontweight="bold", pad=8)
            if j == 0:
                ylab = (
                    f"{cand}\n{tg['STA']} {tg['CELL']} ({season_lbl})\n"
                    f"PS={sat}, lags={rm_ps['signed_lag_days']}/{rm_s2['signed_lag_days']} d\n"
                    f"R/G: PS={ps_rg:.2f} vs S2={s2_rg:.2f}\n"
                    f"r(NIR)={r_nir:+.2f}, T4={t4s}"
                )
                ax.set_ylabel(ylab, fontsize=8.0, fontweight="bold")
            else:
                ax.set_yticklabels([])
            if i == len(cands) - 1:
                ax.set_xlabel("East–West offset (m)", fontsize=8.5)
                ax.set_xticks([-40, 0, 40])
            else:
                ax.set_xticklabels([])
                ax.set_xticks([-40, 0, 40])
            ax.set_yticks([-40, 0, 40])
            ax.tick_params(labelsize=8)

        # Put compact lag/mode tag at top-left of PS & SR tiles for quick reading
        axes[i, 1].text(0.03, 0.96, sr_f[cand]["sr_temporal_mode"].replace("CAUSAL_", ""), transform=axes[i, 1].transAxes,
                        ha="left", va="top", fontsize=7.0, fontweight="bold", color="white",
                        bbox=dict(boxstyle="round,pad=0.18", fc="#111111", alpha=0.62, lw=0))
        axes[i, 2].text(0.03, 0.96, f"PS2 {sat} (lag={rm_ps['signed_lag_days']}d)", transform=axes[i, 2].transAxes,
                        ha="left", va="top", fontsize=7.0, fontweight="bold", color="white",
                        bbox=dict(boxstyle="round,pad=0.18", fc="#111111", alpha=0.62, lw=0))
        axes[i, 0].text(0.03, 0.96, f"S2 (lag={rm_s2['signed_lag_days']}d)", transform=axes[i, 0].transAxes,
                        ha="left", va="top", fontsize=7.0, fontweight="bold", color="white",
                        bbox=dict(boxstyle="round,pad=0.18", fc="#111111", alpha=0.62, lw=0))

    fig.text(
        0.52, 0.008,
        "Note: Across n=83 matched C10 units, 85.5% show higher Red/Green ratio on 4-band Dove-Classic (PS2) than Sentinel-2 (med 1.189 vs 1.093) even in green summer scenes.\n"
        "Pure scalar min-max stretch (1–99% across all 3 bands jointly) applied per row (shared S2/SR; independent PS2) so R:G:B hue ratios remain unaltered. Gold = C10, white dashed = C20.",
        ha="center", va="bottom", fontsize=8.8, style="italic", color="#37474F",
    )
    fig.subplots_adjust(left=0.135, right=0.985, top=0.94, bottom=0.045, wspace=0.10, hspace=0.12)
    fig.savefig(OUT_PNG, dpi=300)
    plt.close(fig)
    print(f"[OK] Saved {OUT_PNG} ({os.path.getsize(OUT_PNG)} B)")


if __name__ == "__main__":
    main()
