### Table 4. Multi-sensor optical+SWIR+SAR fusion skill (LOSO_SITE) and paired head-to-head comparison of Free Causal Super-Resolution against commercial PlanetScope 3 m and native Sentinel-2.

**(a) Key LOSO_SITE Multi-Sensor Fusion & Phenology Models (Phase L3b-3b)**

| Target / Cohort / Support | Model Branch | n / G | RMSE | MAE | R²_OOF | ρ_OOF | p vs M0 |
| :--- | :--- | :---: | ---: | ---: | ---: | ---: | ---: |
| MK57 Dead Shoots (m⁻²) C10 | Causal SR+SWIR+S1 (p=6) | 57 / 15 | 2.24 | 1.77 | +0.500 | +0.711 | 0.014* |
| MK57 Dead Shoots (m⁻²) C10 | PS 3 m+SWIR+S1 (p=6) | 57 / 15 | 2.53 | 1.82 | +0.359 | +0.622 | 0.031* |
| MK56 Dead Shoots (m⁻²) C20 | Causal SR+SWIR+S1 (p=6) | 56 / 15 | 2.24 | 1.73 | +0.499 | +0.740 | 0.016* |
| MK57 Total Shoots (m⁻²) C10 | PS 3 m+SWIR+S1 (p=6) | 57 / 15 | 4.14 | 3.17 | +0.353 | +0.589 | 0.029* |
| MK17 Live Frac (T4) C10 | Causal SR+SWIR+S1 (p=6) | 15 / 15 | 0.10 | 0.08 | +0.487 | +0.621 | 0.130 |
| MK17 Live Frac (T4) C10 | PS 4-Band Full (p=6) | 15 / 15 | 0.20 | 0.17 | -0.930 | -0.114 | 0.145 |
| MK17 Live Frac (T4) C20 | PS 3 m+SWIR+S1 (p=6) | 15 / 15 | 0.09 | 0.07 | +0.580 | +0.821 | 0.017* |
| MK17 Live Frac (T4) C20 | Causal SR+SWIR+S1 (p=6) | 15 / 15 | 0.10 | 0.08 | +0.494 | +0.643 | 0.107 |
| MK17 Canopy C (g C m⁻²) C20 | PS 3 m+SWIR+S1 (p=6) | 15 / 15 | 548.19 | 382.12 | +0.199 | +0.418 | 0.184 |
| MK LAI-2200 C10 | Causal SR+SWIR+S1 (p=6) | 20 / 13 | 1.05 | 0.87 | -0.070 | -0.520 | 0.859 |
| PFLUX Canopy C (g C m⁻²) C10 | Causal SR WA-NIR (p=1) | 19 / 9 | 285.20 | 234.63 | +0.469 | +0.679 | 0.453 |
| PFLUX19 Canopy C (+PHENO5) | SR+SWIR+S1+PHENO5 (p=11) | 19 / 9 | 216.43 | 178.06 | +0.694 | +0.844 | 0.184 |

**(b) Paired Head-to-Head Exact Group Permutation Tests: Free Causal SR vs. PlanetScope / Native S2 (Fig. 3b)**

| Target / Support | Paired Contrast (A vs B) | RMSE_A | RMSE_B | ΔRMSE % | Group Wins | p_mse (2^G) | Verdict |
| :--- | :--- | ---: | ---: | ---: | :---: | ---: | :--- |
| Dead Shoots C10 | SR+FUSE vs PS+FUSE | 2.24 | 2.53 | -11.7% | 12/15 | 0.020* | SR wins* |
| Dead Shoots C20 | SR+FUSE vs PS+FUSE | 2.24 | 2.54 | -11.6% | 13/15 | 0.031* | SR wins* |
| Dead Shoots C10 | SR+FUSE vs S2+FUSE | 2.32 | 2.46 | -6.0% | 9/15 | 0.126 | Parity |
| Live Frac MK17 C10 | SR RE+PSRI vs PS 4B | 0.15 | 0.20 | -25.1% | 13/15 | 0.015* | SR wins* |
| Live Frac MK17 C10 | SR+FUSE vs PS+FUSE | 0.10 | 0.14 | -28.8% | 11/15 | 0.019* | SR wins* |
| MK LAI-2200 C10 | SR+FUSE vs PS+FUSE | 1.05 | 1.07 | -2.1% | 9/13 | 0.040* | SR wins* |
| MK LAI-2200 C20 | SR+Tex+FUSE vs S2+FUSE | 1.04 | 1.06 | -1.6% | 8/15 | 0.778 | Parity |
| PFLUX Canopy C C20 | SR+FUSE vs PS+FUSE | 390.38 | 404.93 | -3.6% | 8/9 | 0.062 | Parity |
| Live Frac MK17 C20 | SR+FUSE vs PS+FUSE | 0.10 | 0.09 | +9.8% | 4/15 | 0.631 | Parity |
| Canopy C MK17 C20 | SR+FUSE vs PS+FUSE | 629.03 | 548.19 | +14.7% | 2/15 | 0.008** | PS wins* |

- *Note:* All metrics computed strictly out-of-site (LOSO_SITE) using Ridge regression; FUSE_SR_VS_FUSE_PS maintains strict p=6 parity (phaseL3b3b_oof_metrics.csv & phaseL3b3b_paired_comparisons.csv).
- *Note:* Negative ΔRMSE % and p_mse < 0.05 (* p<0.05, ** p<0.01) indicate statistically significant error reduction by Free Causal SR over comparator B via exact/MC 2^G group sign-flip test.
- *Note:* Cross-era virtual SuperDove hindcasting interpretation: SR > PS gains occur in multi-date, multi-satellite PS2 cohorts (MK57: 16 scenes / 13 satellites, r(PS, S2 B8A)=+0.708 vs SR +0.971; PFLUX: 11 scenes / 11 satellites, r=+0.727 vs +0.911) and via SR's 6 m Red-Edge (B5, absent on PS2) + 3-frame temporal denoising. Within single-campaign MK17 (3 scenes / 3 satellites, r(PS, S2 B8)=+0.932), native 3 m PS retains the C20 Canopy C lead (+14.7% SR penalty, p=0.008). Against modern 2022+ 8-band SuperDove, Causal SR remains bounded as a cost-free proxy pending post-2022 and out-of-basin field benchmarks.
