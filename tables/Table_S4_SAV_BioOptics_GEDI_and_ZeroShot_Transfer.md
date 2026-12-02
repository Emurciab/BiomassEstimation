### Table S4. Submerged aquatic vegetation (SAV) water-column attenuation and Chara carbonate bias, GEDI L2A hit sparsity, and zero-shot cross-STA/cross-cohort transfer ceilings.

**(a) SAV Water-Column Light Extinction Correlations & Out-of-Site Models (STA-2 Cells 1 & 3)**

| SAV Cohort | Eval Mode | Target | Feature / Model | n / G | r / RMSE | ρ | LOSO R² | Chara Rate |
| :--- | :---: | :--- | :--- | :---: | ---: | ---: | ---: | ---: |
| SAV_STA2_C1_2015 | CORR | WATER_DEPTH_CM | hls_nir | 12 / 3 | r=-0.555 | -0.660 | NA (Corr) | 0.6667 |
| SAV_STA2_C1_2015 | CORR | DRY_G_M2 | hls_nir | 12 / 3 | r=-0.866 | -0.874 | NA (Corr) | 0.6667 |
| SAV_STA2_C1_2015 | CORR | WATER_DEPTH_CM | hls_ndvi | 12 / 3 | r=-0.727 | -0.709 | NA (Corr) | 0.6667 |
| SAV_STA2_C1_2015 | CORR | DRY_G_M2 | hls_ndvi | 12 / 3 | r=-0.887 | -0.874 | NA (Corr) | 0.6667 |
| SAV_STA2_C1_2015 | CORR | WATER_DEPTH_CM | hls_mndwi | 12 / 3 | r=+0.543 | +0.667 | NA (Corr) | 0.6667 |
| SAV_STA2_C1_2015 | CORR | DRY_G_M2 | hls_mndwi | 12 / 3 | r=+0.884 | +0.825 | NA (Corr) | 0.6667 |
| SAV_STA2_C1_2015 | CORR | WATER_DEPTH_CM | lyzenga_lnG_over_lnB | 12 / 3 | r=-0.206 | -0.028 | NA (Corr) | 0.6667 |
| SAV_STA2_C1_2015 | CORR | DRY_G_M2 | lyzenga_lnG_over_lnB | 12 / 3 | r=-0.578 | -0.476 | NA (Corr) | 0.6667 |
| SAV_STA2_C1_2015 | LOSO_OOF | SAV_DRY_G_M2 | HLS_RAW | 12 / 3 | RMSE=180.0 | +0.867 | +0.791 | 0.6667 |
| SAV_STA2_C1_2015 | LOSO_OOF | SAV_DRY_G_M2 | HLS_LYZENGA | 12 / 3 | RMSE=198.4 | +0.545 | +0.747 | 0.6667 |
| SAV_STA2_C1_2015 | LOSO_OOF | SAV_DRY_G_M2 | HLS_PLUS_DEPTH | 12 / 3 | RMSE=190.2 | +0.671 | +0.767 | 0.6667 |
| SAV_STA2_C3_K5 | CORR | RECORDED_DRY_G_M2_SUM | hls_nir | 17 / 2 | r=+0.373 | +0.335 | NA (Corr) | 0.9412 |
| SAV_STA2_C3_K5 | CORR | RECORDED_DRY_G_M2_SUM | hls_ndvi | 17 / 2 | r=+0.096 | +0.374 | NA (Corr) | 0.9412 |
| SAV_STA2_C3_K5 | CORR | RECORDED_DRY_G_M2_SUM | hls_mndwi | 17 / 2 | r=-0.513 | -0.352 | NA (Corr) | 0.9412 |
| SAV_STA2_C3_K5 | CORR | RECORDED_DRY_G_M2_SUM | lyzenga_lnG_over_lnB | 17 / 2 | r=+0.254 | +0.190 | NA (Corr) | 0.9412 |
| SAV_STA2_C3_K5 | LOSO_OOF | RECORDED_DRY_G_M2_SUM | HLS_RAW | 17 / 2 | RMSE=400.9 | +0.185 | -6.666 | 0.9412 |
| SAV_STA2_C3_K5 | LOSO_OOF | RECORDED_DRY_G_M2_SUM | HLS_LYZENGA | 17 / 2 | RMSE=159.2 | +0.568 | -0.208 | 0.9412 |
| SAV_STA2_C3_K5 | LOSO_OOF | RECORDED_DRY_G_M2_SUM | HLS_PLUS_DEM | 17 / 2 | RMSE=598.2 | +0.185 | -16.065 | 0.9412 |

**(b) Macrophyte Measured Carbon Content (% Dry Mass) & Carbonate Precipitation Bias**

| Species / Compartment / Flag | n | Mean TC% | SD TC% | Min–Max / Range | Provenance / Caveat |
| :--- | ---: | ---: | ---: | :---: | :--- |
| Calcifying SAV (Unacidified TC) | 81 | 22.37% | 2.31% | 19.3–36.1% | phaseA_master_groundtruth.csv |
| Vascular SAV (Unacidified TC) | 15 | 34.62% | 4.30% | 24.9–45.4% | phaseA_master_groundtruth.csv |
| Emergent Macrophyte (All Comp. TC) | 652 | 43.28% | 2.05% | 32.9–54.6% | phaseA_master_groundtruth.csv |
|   Typha: LIVE LEAVES | 125 | 42.39% | 1.52% | 39.3–52.4% | phaseA_master_groundtruth.csv |
|   Typha: DEAD LEAVES | 132 | 44.94% | 1.42% | 32.9–49.0% | phaseA_master_groundtruth.csv |
|   Typha: SHOOTBASE | 132 | 42.87% | 1.34% | 37.6–47.7% | phaseA_master_groundtruth.csv |
|   Typha: RHIZOMES | 131 | 41.40% | 1.86% | 36.0–46.7% | phaseA_master_groundtruth.csv |
|   Typha: ROOTS | 132 | 44.73% | 1.43% | 41.6–54.6% | phaseA_master_groundtruth.csv |
| STA-2 C3 K5 Calcifier Marl Flag | 16/17 | 25.6% (literature ref) | vs 14.1–16.1% HCl-TOC | +10% inorganic CaCO₃ | NO__CHARA_TC_VS_TOC_UNRESOLVED |

**(c) GEDI L2A Orbit Overlap Across Post-Launch 2019-10 Field Plots (<=50 m Radius)**

| Unit ID | Site | Date | Status | rh98 (m) | rh75 (m) | rh50 (m) | Quality Flag |
| :--- | :--- | :---: | :--- | ---: | ---: | ---: | :---: |
| PF_STA34_C3A_A16_2019-10-16 | STA34_C3A_A16 | 2019-10-16 | NO_GEDI_HIT | NA | NA | NA | NA |
| PF_STA34_C3A_A20_2019-10-16 | STA34_C3A_A20 | 2019-10-16 | NO_GEDI_HIT | NA | NA | NA | NA |
| PF_STA34_C3A_A23_2019-10-16 | STA34_C3A_A23 | 2019-10-16 | NO_GEDI_HIT | NA | NA | NA | NA |
| PF_STA34_C3A_A52_2019-10-21 | STA34_C3A_A52 | 2019-10-21 | NO_GEDI_HIT | NA | NA | NA | NA |
| PF_STA34_C3A_A56_2019-10-21 | STA34_C3A_A56 | 2019-10-21 | HIT_WITHIN_50M | 2.970000 | 0.930000 | -0.070000 | 1 |
| PF_STA34_C3A_A59_2019-10-21 | STA34_C3A_A59 | 2019-10-21 | HIT_WITHIN_50M | 2.870000 | 0.890000 | -0.220000 | 1 |

**(d) Best Zero-Shot Cross-STA & Cross-Cohort Transfer Per Scope/Target (Phase L3b-2b)**

| Transfer Direction | Target | Best Model (Support) | n_tr -> n_ev | RMSE_eval | R²_eval | Spearman ρ |
| :--- | :--- | :--- | :---: | ---: | ---: | ---: |
| MK2_MK3_TO_CT_FINAL_S1 | T1_LIVE_C | M_S1_DUALPOL_RIDGE (C10) | 30 -> 8 | 178.99 | -0.130 | +0.286 |
| MK2_MK3_TO_CT_FINAL_S1 | T2_CANOPY_LD_C | M_S1_VH_DB (C10) | 30 -> 8 | 723.82 | -0.784 | -0.452 |
| MK2_MK3_TO_CT_FINAL_S1 | T4_LIVE_FRAC | M_S1_DUALPOL_RIDGE (C10) | 30 -> 8 | 0.22 | -1.258 | +0.000 |
| MK2_TO_MK3_S1 | T1_LIVE_C | M_S1_VH_DB (C20) | 15 -> 15 | 229.57 | -5.237 | -0.257 |
| MK2_TO_MK3_S1 | T2_CANOPY_LD_C | M_S1_VH_DB (C20) | 15 -> 15 | 659.99 | -0.333 | -0.175 |
| MK2_TO_MK3_S1 | T4_LIVE_FRAC | M_S1_DUALPOL_RIDGE (C10) | 15 -> 15 | 0.14 | -0.097 | +0.146 |
| MK3_TO_MK2_S1 | T1_LIVE_C | M_S1_DUALPOL_RIDGE (C10) | 15 -> 15 | 265.35 | -1.794 | +0.214 |
| MK3_TO_MK2_S1 | T2_CANOPY_LD_C | M_S1_VH_DB (C10) | 15 -> 15 | 806.00 | -0.862 | -0.461 |
| MK3_TO_MK2_S1 | T4_LIVE_FRAC | M_S1_DUALPOL_RIDGE (C10) | 15 -> 15 | 0.16 | -0.356 | +0.407 |
| MK3_TO_PF_ALL3 | T1_LIVE_C | M_PS_TEX_HURDLE (C10) | 15 -> 19 | 224.16 | -0.853 | -0.004 |
| MK3_TO_PF_ALL3 | T2_CANOPY_LD_C | M_S1_DUALPOL_RIDGE (C10) | 15 -> 19 | 340.47 | +0.028 | +0.507 |
| MK3_TO_PF_ALL3 | T4_LIVE_FRAC | M_S1_DUALPOL_RIDGE (C10) | 15 -> 19 | 0.17 | -1.313 | -0.177 |
| MK3_TO_PF_PS | T1_LIVE_C | M_PS_TEX_HURDLE (C10) | 15 -> 23 | 212.01 | -0.948 | -0.068 |
| MK3_TO_PF_PS | T2_CANOPY_LD_C | M_PS_NIR_WA (C10) | 15 -> 23 | 416.74 | -0.489 | +0.478 |
| MK3_TO_PF_PS | T4_LIVE_FRAC | M_PS_NDVI (C10) | 15 -> 23 | 0.18 | -1.765 | -0.045 |
| MK3_TO_PF_S1 | T1_LIVE_C | M_S1_VH_DB (C20) | 15 -> 24 | 217.57 | -1.042 | -0.248 |
| MK3_TO_PF_S1 | T2_CANOPY_LD_C | M_S1_DUALPOL_RIDGE (C10) | 15 -> 24 | 331.75 | +0.069 | +0.489 |
| MK3_TO_PF_S1 | T4_LIVE_FRAC | M_S1_DUALPOL_RIDGE (C20) | 15 -> 24 | 0.17 | -1.691 | +0.236 |
| MK3_TO_PF_S2 | T1_LIVE_C | M_S2_UNMIX_3EM (C10) | 15 -> 22 | 223.98 | -1.079 | +0.370 |
| MK3_TO_PF_S2 | T2_CANOPY_LD_C | M_S2_UNMIX_3EM (C10) | 15 -> 22 | 385.46 | -0.051 | -0.459 |
| MK3_TO_PF_S2 | T4_LIVE_FRAC | M_S2_SWIR_NDSVI_NDTI (C10) | 15 -> 22 | 0.19 | -2.232 | +0.176 |
| MK_LAI_TO_CT_LAI_NOV_S2 | LAI_2200 | M_S2_VSWIR_RIDGE (C10) | 37 -> 14 | 1.25 | -0.926 | -0.204 |
| PF_MK2_MK3_TO_CT_FINAL_S1 | T1_LIVE_C | M_S1_DUALPOL_RIDGE (C10) | 54 -> 8 | 183.74 | -0.191 | -0.619 |
| PF_MK2_MK3_TO_CT_FINAL_S1 | T2_CANOPY_LD_C | M_S1_VH_DB (C10) | 54 -> 8 | 653.90 | -0.456 | -0.452 |
| PF_MK2_MK3_TO_CT_FINAL_S1 | T4_LIVE_FRAC | M_S1_DUALPOL_RIDGE (C10) | 54 -> 8 | 0.19 | -0.715 | +0.143 |
| PF_MK3_TO_CT_FINAL_S1 | T1_LIVE_C | M_S1_VH_DB (C10) | 39 -> 8 | 193.75 | -0.324 | -0.619 |
| PF_MK3_TO_CT_FINAL_S1 | T2_CANOPY_LD_C | M_S1_VH_DB (C10) | 39 -> 8 | 546.17 | -0.016 | -0.452 |
| PF_MK3_TO_CT_FINAL_S1 | T4_LIVE_FRAC | M_S1_DUALPOL_RIDGE (C20) | 39 -> 8 | 0.18 | -0.460 | +0.095 |
| PF_TO_MK3_ALL3 | T1_LIVE_C | M_S1_VH_DB (C10) | 19 -> 15 | 174.80 | -2.616 | -0.268 |
| PF_TO_MK3_ALL3 | T2_CANOPY_LD_C | M_S1_DUALPOL_RIDGE (C10) | 19 -> 15 | 571.89 | -0.001 | +0.007 |
| PF_TO_MK3_ALL3 | T4_LIVE_FRAC | M_S1_DUALPOL_RIDGE (C10) | 19 -> 15 | 0.16 | -0.426 | -0.157 |
| PF_TO_MK3_PS | T1_LIVE_C | M_PS_TEX_HURDLE (C10) | 23 -> 15 | 177.93 | -2.747 | -0.211 |
| PF_TO_MK3_PS | T2_CANOPY_LD_C | M_PS_TEX_HURDLE (C10) | 23 -> 15 | 633.51 | -0.228 | -0.493 |
| PF_TO_MK3_PS | T4_LIVE_FRAC | M_PS_TEX_HURDLE (C10) | 23 -> 15 | 0.17 | -0.596 | -0.436 |
| PF_TO_MK3_S1 | T1_LIVE_C | M_S1_VH_DB (C20) | 24 -> 15 | 165.82 | -2.254 | -0.257 |
| PF_TO_MK3_S1 | T2_CANOPY_LD_C | M_S1_DUALPOL_RIDGE (C10) | 24 -> 15 | 571.16 | +0.002 | +0.021 |
| PF_TO_MK3_S1 | T4_LIVE_FRAC | M_S1_DUALPOL_RIDGE (C20) | 24 -> 15 | 0.17 | -0.577 | +0.286 |
| PF_TO_MK3_S2 | T1_LIVE_C | M_S2_UNMIX_3EM (C20) | 22 -> 15 | 193.04 | -3.410 | -0.050 |
| PF_TO_MK3_S2 | T2_CANOPY_LD_C | M_S2_RE_PSRI (C10) | 22 -> 15 | 601.37 | -0.106 | -0.557 |
| PF_TO_MK3_S2 | T4_LIVE_FRAC | M_S2_RE_PSRI (C20) | 22 -> 15 | 0.16 | -0.415 | +0.582 |

- *Note:* Panels (a–c) establish why SAV modeling and spaceborne GEDI waveform canopy height cannot support operational STA carbon mapping without bathymetric depth decoupling, HCl-TOC chemistry, and Tier B airborne LiDAR.
- *Note:* Panel (d) confirms zero-shot transfer across cells/STAs never exceeds R²_eval = +0.0694 (MK3 -> PFLUX S1 Canopy C), empirically justifying Tier 3 Phase L4 gating.
