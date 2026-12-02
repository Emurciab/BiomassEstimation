### Table 5. DBHYDRO NAVD88 water-stage validation, flooded-marsh USGS 3DEP 1 m NIR LiDAR bias, hydrologic ablation gains, and paired Causal SR vs. PlanetScope comparisons under real stage.

**(a) Field Water Depth (AWD) Truth Audit: Pure DBHYDRO Stage vs. Naive Stage − USGS 3DEP 1 m DEM**

| Evaluation Subset | n | r (Pure Stage) | ρ (Pure Stage) | r (H − 3DEP) | ρ (H − 3DEP) | Median Bias (AWD − Est) | Key Finding |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| All MK Density + Biomass (n=90) | 90 | +0.918 | +0.918 | +0.309 | +0.247 | +92.7 cm | Stage-only LOSO R²=+0.810 (7.22 cm, p=<0.0001) |
| Pre-May 2017 Legacy Window (n=45) | 45 | +0.921 | +0.928 | +0.400 | +0.422 | +92.8 cm | NIR LiDAR reflects water/thatch surface |
| Post-May 2017 Unlocked DBHYDRO (n=45) | 45 | +0.907 | +0.900 | +0.083 | +0.012 | +92.7 cm | NIR LiDAR reflects water/thatch surface |
| MK_THIRD 2017 Biomass Only (n=15) | 15 | +0.741 | +0.782 | -0.656 | -0.704 | +92.7 cm | Naive H-DEM inverts to negative correlation |

**(b) Hydrologic Ablation Impact Relative to No-Hydrology Base Model (LOSO_SITE)**

| Cohort / Target / Base Model | n / G | Base R² | +3DEP 1 m R² (p) | Best Hydro Variant | Best R²_OOF | Best RMSE | p vs Base |
| :--- | :---: | ---: | ---: | :--- | ---: | ---: | ---: |
| MK90 Water Depth (365d HLS+S1) | 90 / 15 | +0.495 | +0.512 (0.170) | +DBHYDRO_LEGACY_DEMDEPTH | +0.799** | 7.42 | 0.003** |
| MK90 Dead Shoots (S1 SAR Only) | 90 / 15 | +0.007 | +0.280 (0.071) | +DBHYDRO_LEGACY_DEMDEPTH | +0.297 | 2.59 | 0.111 |
| MK57 C10 Dead Shoots (SR+SWIR+S1) | 57 / 15 | +0.500 | +0.465 (0.003) | +DBHYDRO_LEGACY_DEMDEPTH | +0.620 | 1.95 | 0.092 |
| MK56 C20 Dead Shoots (SR+SWIR+S1) | 56 / 15 | +0.499 | +0.462 (0.017) | +DBHYDRO_LEGACY_DEMDEPTH | +0.663* | 1.84 | 0.029* |
| MK17 C20 Live Leaf C (PS+SWIR+S1) | 15 / 15 | -0.474 | -0.262 (0.566) | +DBHYDRO_HYDROPERIOD | +0.656* | 57.73 | 0.022* |
| MK17 C20 Live Leaf C (S2+SWIR+S1) | 15 / 15 | -0.219 | -0.059 (0.968) | +DBHYDRO_LEGACY_DEMDEPTH | +0.594* | 62.77 | 0.038* |
| Pooled C20 Total AG C (SR+SWIR+S1) | 33 / 24 | +0.075 | +0.081 (0.504) | +DBHYDRO_LEGACY_DEMDEPTH | +0.230* | 467.23 | 0.016* |
| Pooled C20 Shootbase C* (SR+SWIR+S1) | 33 / 24 | +0.522 | +0.474 (0.132) | +DBHYDRO_STAGE_+3DEP | +0.689* | 107.55 | 0.029* |
| Pooled57 Live Frac (365d HLS+S1) | 57 / 24 | +0.221 | +0.228 (0.958) | +DBHYDRO_LEGACY_DEMDEPTH | +0.376* | 0.11 | 0.019* |
| PFLUX19 Canopy C (SR+PHENO5 Bound) | 19 / 9 | +0.694 | +0.496 (0.105) | +SAT_AWD_HAT_OOF | +0.611 | 244.15 | 0.223 |

**(c) Paired Causal SR vs. PlanetScope / Native S2 Ranking Conditioned on Real DBHYDRO Stage**

| Target & Condition | Contrast (A vs B) | RMSE_A | RMSE_B | ΔRMSE % | Group Wins | p_mse |
| :--- | :--- | ---: | ---: | ---: | :---: | ---: |
| Dead Shoots C10 (+Stage) | SR vs PS 3 m | 2.12 | 2.53 | -16.4% | 11/15 | 0.017* |
| Dead Shoots C20 (+Stage) | SR vs PS 3 m | 2.14 | 2.56 | -16.6% | 11/15 | 0.002** |
| Dead Shoots C10 (+Stage) | SR vs Native S2 | 2.12 | 2.49 | -15.0% | 11/15 | 0.016* |
| Total Shoots C20 (+Stage) | SR vs Native S2 | 4.27 | 4.32 | -1.2% | 11/15 | 0.009** |
| Pooled Canopy C C10 (+Stage) | SR vs PS 3 m | 459.72 | 496.77 | -7.5% | 17/24 | 0.033* |
| Pooled Canopy C C20 (+Stage) | SR vs Native S2 | 459.54 | 496.27 | -7.4% | 14/24 | 0.023* |
| Pooled Live Frac C20 (+Stage) | SR vs PS 3 m | 0.12 | 0.14 | -13.2% | 18/24 | 0.014* |
| MK17 Live C C20 (+Hydroperiod) | SR vs PS 3 m | 106.56 | 57.73 | +84.6% | 7/15 | 0.043* |

- *Note:* Stage series parsed exclusively from Approved ('A') ONEP NAVD88 daily means in sfwmd-data-202611231758.csv (phaseL3b3c_stage_diagnostics.csv).
- *Note:* * Pooled Shootbase C includes the station-level is_mk_station protocol offset covariate in BASE (PFLUX 327.8 vs MK_THIRD 52.7 g C m⁻²); within-cohort submerged Shootbase C remains unrecoverable (R² = -0.080).
- *Note:* In small-sample PFLUX19 (n=19, G=9), appending stage covariates to SR+PHENO5 induces overfitting (honest negative bound: +0.694 to +0.065, p=0.004 vs Base).
