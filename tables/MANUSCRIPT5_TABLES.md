# Manuscript 5 Publication Table Suite (Main Tables 1–6 & Supplementary Tables S1–S4)

Auto-generated offline via [`generate_manuscript5_tables.py`](generate_manuscript5_tables.py) from frozen `ART` archives.

---

### Table 1. Harmonic summary of Everglades Stormwater Treatment Area (STA) emergent and submerged macrophyte field cohorts, spatial grouping structure, coordinate tiers, and causal C10 sensor availability.

| Cohort / Dataset | STA & Cell | Date Window | Units (n) | Groups (G) | Coord. Tier | C10 Sensor Avail. | Primary Biophysical & Hydrologic Targets |
| :--- | :--- | :--- | ---: | ---: | :--- | :--- | :--- |
| PFLUX Emergent Typha | STA2 C1, STA34 C3A | 2015-11 to 2019-10 | 27 | 9 | CENTROID_FALLBACK (24); CENTROID_PRIMARY (3) | 22 / 19 | T1–T3 (Dry & C), T4_LIVE_FRAC, Shootbase C |
| STA-3/4 MK Biomass (MK2+MK3) | STA34 2A | 2015-10 to 2017-11 | 30 | 15 | STN_REF (30) | 15 / 15 | T1–T3 (Dry & C), T4_LIVE_FRAC, Dead/Total Shoots, AWD |
| STA-3/4 MK Optical + Density Bridge | STA34 2A | 2016-06 to 2018-01 | 85 | 15 | STN_REF (85) | 66 / 49 | LAI_2200, Dead/Total Shoots, Live Frac, AWD_CM |
| STA-1W Cattail Extension | STA1W 2A | 2015-09 to 2015-11 | 36 | 18 | PLOT_GARMIN_GDB (36) | 14 / 0 | T1–T2 (Dry & C), LAI_2200, AWD_CM (S1/S2 only) |
| STA-2 Cell 1 SAV (2015) | STA2 C1 | 2015-11-19 | 12 | 3 | Quadrat (12) | 12 HLS / 12 S2 | Dry Mass, Water Depth (Chara=66.7%, Org C unverified) |
| STA-2 Cell 3 K5 SAV (2016) | STA2 C3 | 2016-09 to 2017-08 | 17 | 2 | Quadrat (17) | 17 HLS / 17 S2 | Recorded Dry Mass (Chara=94.1%, 16/17 Marl Unresolved) |
| Total Audited Field Units | 3 STAs (5 Cells) | 2015-09 to 2019-10 | 207 (178 EAV + 29 SAV) | 57 EAV + 5 SAV | Mixed GPS Tiers | 117 S2 / 83 ALL3 (EAV) | Harmonized EAV + SAV Bio-Optics |

- *Note:* EAV cohorts originate from phaseL3b2b_targets_harmonized.csv (n=178 units); SAV cohorts originate from phaseL3b3a_r2_sav_features.csv (n=29 quadrats).
- *Note:* Inside PFLUX 2018-2019 harvests, n=89/95 unique Typha quadrats contain complete 5-component dry and measured TC% records (Fig. 2a); CT_STA1W_EXT predates dense PlanetScope coverage (C10_ALL3 = 0).
- *Note:* C10 S2/ALL3 gives emergent units passing >=90% pixel completeness for Sentinel-2 and 3-way S2+S1+PlanetScope intersections, respectively.

---

### Table 2. Remote sensing predictor branches, feature dimensionalities, causal temporal constraints, and ancillary hydrologic inputs evaluated under strict LOSO_SITE cross-validation.

| Stream / Model Family | Spectral / Physical Features Used | Dim (p) | GSD | Temporal Window & Coverage Notes | Primary Frozen Artifact |
| :--- | :--- | :---: | :---: | :--- | :--- |
| S2 Native VSWIR (10/20 m) | B8A (20 m), NDRE1 (B5/B8A), PSRI, NDII (B11), NDSVI, STI | 6 (4) | 10–20 m | 100% causal (lag <= 0 d); baseline multi-spectral SWIR benchmark | phaseL3b2a_features_c10_c20.csv |
| PlanetScope 4B (PS2 3 m) | NIR, NDVI, VARI, plus C10/C20 within-circle NIR P90, IQR, CV | 6 | 3 m | Commercial sub-support texture & high-res benchmark; 0 SWIR/RE | phaseL3b2a_features_c10_c20.csv |
| SuperDove Proxy (PS + S2 B5) | PS NIR, PS NDVI + synthetic Red-Edge (S2 B5 + PS B4/NIR) | 4 | 3 m / 20 m | Tests whether 3 m NIR + B5 RE suffices without SWIR or SAR | phaseL3b3b_producer.py |
| Causal GPU SR (3/6 m) & Tex | SR 6 m B8A, SR NDRE1, SR PSRI, SR NDVI + B8A P90/IQR/CV, NDRE1 IQR | 4 (8 w/ Tex) | 3 m / 6 m | 117 units (58 3-fr, 30 2-fr, 29 1-fr); med r=0.982 (20m), 0.968 (10m) | phaseL3b3a_r2_sr_features_c10_c20.csv |
| Sentinel-1 Dual-Pol SAR | VV gamma0 (dB), VH gamma0 (dB), VH/VV ratio (dB), RVI | 4 | 10 m | Cloud-free all-weather microwave structure; confounded by AWD without Hydro | phaseL3b2a_features_c10_c20.csv |
| Optical+SWIR+S1 Fusion | Branch NIR (SR/PS/S2) + RE (NDRE1) + S2 SWIR (NDII, NDSVI) + S1 (VH, RVI) | 6 (8 w/ Tex) | 3–20 m | Strict p=6 parity between M_FUSE_SR_S2SWIR_S1 and M_FUSE_PS_S2SWIR_S1 | phaseL3b3b_oof_metrics.csv |
| 365-d Causal HLS + S1 Phenology | HLS NIR/NDVI/NDMI/NDSVI quantiles, flood frac, S1 365-d mean/std/p90 (+PHENO5) | 5–11 | 10–30 m | 178/178 units covered; HLS 365d clear=3–42, S1=2–33 | phaseL3b3a_r2_phenology_365d.csv |
| DBHYDRO NAVD88 + USGS 3DEP 1 m | Inflow/outflow interp stage (ft NAVD88), head drop, 30/90/180d anomalies, 3DEP 1m/10m | 1–6 | Gauge / 1 m | 13 Approved ONEP gauges: 142/142 STA-3/4+2 (+35/36 JUMP = 177/178) | phaseL3b3c_hydrology_full_navd88.csv |

- *Note:* All predictors enforced causal pre- or same-day imaging (max_img_date <= harvest_date) with median edge padding inside GPU Super-Resolution (zero .unmask(0) cliffs).
- *Note:* Causal SR fidelity computed on masked C10 circular footprints against native S2 patches (phaseL3b3a_r2_summary.csv).
- *Note:* Cross-era domain note: Causal SR (EMO-TSR) was trained on 2022-2024 Sentinel-2 <-> 8-band SuperDove (PSB.SD) pairs and decodes 6 m Red-Edge (B5) + B8A, whereas 2016-2019 PlanetScope scenes come from 4-band Dove-Classic (PS2) lacking Red-Edge, with broader visible bandpasses (71/83 = 85.5% matched C10 units have PS R/G > S2 R/G) and occasional unmasked UDM2 cloud-shadow leaks (e.g., 20180122_152222_103e).

---

### Table 3. Physical diagnosis of Phase L3 failure barriers (B1–B7) and quantitative out-of-site (LOSO_SITE) improvement under Phase L3b-1 target and radiometric reformulation.

**(a) Verified Physical Uncertainty Barriers (Phases L0–L3c)**

| Barrier | Empirical Magnitude | Failure Mechanism | Prescribed Reformulation |
| :--- | :--- | :--- | :--- |
| B1: Micro-Quadrat Nugget & GPS Paradox | PF60 P0 collision: S2 20m=51.4%, SR 6m=43.9%, PS 3m=9.9% | PS P0 worsens C10 RMSE (596.5 → 601.0 g m⁻²); SR (584.7 → 588.8) | Composite nested C10/C20 clusters + RTK-GNSS |
| B2: Standing-Dead Canopy Dilution | n=89 PFLUX: Dead C=45.0% vs Live=20.2% (69.0% canopy NPV) | Senescent stalks elevate Red & invert NDVI vs Live Biomass (R² <= -0.138) | Model Canopy(L+D) C with WA-NIR, Red-Edge & SWIR |
| B3/B4: Scale Mismatch & Optical Saturation | Mean total C=1713 g C m⁻²; Canopy(L+D)=65.1%; >LAI 3 | Raw 0.25 m² NDVI models fail globally (0/368 L3 non-M0 folds R² > 0) | Site-date compositing + Red-Edge (NDRE) + S1 SAR |
| B5 + 3DEP: Hidden Basal C & LiDAR Bias | Shootbase=22.2% C (380 g C m⁻²); 3DEP bias = +92.7 cm | Optical leaves miss submerged basal stem; naive H - DEM inverts MK_THIRD (r=-0.656) | Pure DBHYDRO NAVD88 stage + bathymetric bed surveys |
| B6: Optical Cloud Loss & Timing Leakage | 39.7% optical cloud attrition; legacy post-harvest 3rd frames & unmask(0) | Corrupts global temporal attention and retrospective-only transfer claims | Causal [t-2..t0] S2+SWIR+S1 fusion + median edge pad |
| B7: SAV Water Extinction & Marl CaCO₃ | STA-2 C1 NDVI vs depth r=-0.727; C3 K5 16/17 flagged TC!=TOC unresolved | Water absorption overrides SAV reflectance out-of-site (K5 R²=-6.67); +10% marl C | Separate vascular vs calcifier guilds + HCl-TOC |

**(b) Phase L3 Legacy vs. Phase L3b-1 Reformulation Benchmarks (C10 / Site-Date Out-of-Site)**

| Stage / Cohort | Sensor | Target | Model | n / G | RMSE | R²_OOF | Spearman ρ | p vs M0 |
| :--- | :--- | :--- | :--- | :---: | ---: | ---: | ---: | ---: |
| Legacy L3 Best | SR_3m_RGB | TYPHA_LIVE_CARBON_GCM2 | M1_OLS_INDEX | 51 / 9 | 246.0 | -0.038 | NA | 0.703 |
| L3b-1 E5 NDVI | S2_20m_COARSEST | T1_LIVE_DRY | M1_OLS_NDVI | 15 / 8 | 450.6 | -0.267 | -0.557 | 0.250 |
| L3b-1 E5 NDVI | S2_10m | T1_LIVE_DRY | M1_OLS_NDVI | 15 / 8 | 444.1 | -0.230 | -0.604 | 0.320 |
| L3b-1 E5 NDVI | PS_3m | T1_LIVE_DRY | M1_OLS_NDVI | 15 / 8 | 436.9 | -0.191 | -0.518 | 0.219 |
| L3b-1 PF60 NDVI | PS_3m | T1_LIVE_DRY | M1_OLS_NDVI | 15 / 8 | 416.8 | -0.138 | -0.471 | 0.320 |
| L3b-1 WA-NIR | S2_20m_COARSEST | T2_CANOPY_LD_C | M3_WATER_ANCHORED_NIR | 15 / 8 | 269.8 | +0.264 | +0.489 | 0.836 |
| L3b-1 WA-NIR | S2_10m | T2_CANOPY_LD_C | M3_WATER_ANCHORED_NIR | 15 / 8 | 263.7 | +0.297 | +0.468 | 0.898 |
| L3b-1 WA-NIR | PS_3m | T2_CANOPY_LD_C | M3_WATER_ANCHORED_NIR | 15 / 8 | 222.6 | +0.499 | +0.614 | 0.742 |
| L3b-1 PF60 WA-NIR | PS_3m | T2_CANOPY_LD_C | M3_WATER_ANCHORED_NIR | 15 / 8 | 217.2 | +0.538 | +0.664 | 0.617 |
| L3b-1 MGE2 Red-Edge | S2_20m_COARSEST | T2_CANOPY_LD_C | M5b_RE_NDRE_PSRI | 10 / 6 | 214.4 | +0.625 | +0.794 | 0.219 |

- *Note:* Panel (a) metrics trace directly to phaseA_master_groundtruth.csv (n=89 complete 5-comp PFLUX 2018-19 quadrats), phaseL3b1_r2_scale_geolocation_diagnostics.csv, phaseL3b3c_stage_diagnostics.csv, and phaseL3b3a_r2_sav_features.csv.
- *Note:* In Panel (b), Legacy L3 Best is the top non-M0 result across all 368 LOCO/LOSO models (phaseL3_oof_metrics.csv, E4_PF_RGB_3WAY_C10); all Phase L3b-1 rows come from phaseL3b1_r2_oof_metrics.csv.

---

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

---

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

---

### Table 6. Operational regime screening accuracy (Phase L3b-4), empirical gating scorecard for continuous Phase L4 landscape carbon mapping, and Section 14 agency co-design SOP summary.

**(a) Phase L3b-4 Operational Management Regime Classification (LOSO_SITE)**

| Task | Cohort (Sup) | Model | n / G | Class Counts | bAcc | Macro-F1 | κ | AUC | p_Brier | Status |
| :--- | :--- | :--- | :---: | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| High Dead Shoots (>median) | MK_DENSITY_S2ALL (C20) | M_FUSE_SR_TEX_S2SWIR_S1 | 73 / 15 | pos=36/neg=37 | 0.808 | 0.808 | +0.616 | 0.821 | 0.026* | CLEARED (>=0.70, p<0.05) |
| High Dead Shoots (All90 365d) | MK_DENSITY_ALL90 (C10) | M_PHENO_HLS_365D_ALL | 90 / 15 | pos=45/neg=45 | 0.756 | 0.756 | +0.511 | 0.777 | 0.032* | CLEARED (>=0.70, p<0.05) |
| Thatch Alert (T4 < 0.30) | POOLED_ALL3 (C20) | M_S2_NATIVE_VSWIR | 33 / 24 | pos=17/neg=16 | 0.730 | 0.726 | +0.457 | 0.776 | 0.026* | CLEARED (>=0.70, p<0.05) |
| Thatch Alert (MK17 T4 < 0.30) | MK2017_ALL3 (C20) | M_FUSE_PS_S2SWIR_S1 | 15 / 15 | pos=11/neg=4 | 0.580 | 0.583 | +0.189 | 0.818 | 0.769 | GATED (<0.70 / NS) |
| Canopy 3-Class Terciles | MK2017_ALL3 (C20) | M_FUSE_SR_TEX_S2SWIR_S1 | 15 / 15 | c0=5/c1=5/c2=5 | 0.600 | 0.479 | +0.400 | NA | 0.602 | GATED (<0.70 / NS) |
| High Canopy (>1000 g C m⁻²) | MK2017_ALL3 (C20) | M_FUSE_PS_S2SWIR_S1 | 15 / 15 | pos=5/neg=10 | 0.550 | 0.550 | +0.100 | 0.600 | 0.692 | GATED (<0.70 / NS) |

**(b) Empirical Phase L4 Continuous Landscape Mapping Gate Scorecard (Fig. 6b)**

| Capability / Benchmark | Best Model & Support | n / G | R²_OOF | RMSE_OOF | Gate Decision | Operational Interpretation |
| :--- | :--- | :---: | ---: | ---: | :--- | :--- |
| AWD Water Depth (MK74) | M_FUSE_SR+DBHYDRO (C10) | 74 / 15 | +0.830 | 6.84 cm | TIER 1–2 CLEARED | Operational within-STA hydrology |
| PFLUX Canopy C (L+D) | M_FUSE_SR+PHENO5 (C10) | 19 / 9 | +0.694 | 216.4 g C m⁻² | TIER 2 CONDITIONAL | Within-cohort only (no stage add-on) |
| Dead Shoot Density (MK56) | M_FUSE_SR+DBHYDRO (C20) | 56 / 15 | +0.663 | 1.84 m⁻² | TIER 1 CLEARED | Causal SR beats PS 3 m (p=0.002) |
| MK17 Live Leaf C | M_FUSE_PS+Hydroperiod (C20) | 15 / 15 | +0.656 | 57.7 g C m⁻² | TIER 1 CLEARED | Cohort-specific w/ hydroperiod (p=0.022) |
| Live Biomass Fraction (T4) | M_FUSE_PS (C20; SR C10=+0.487) | 15 / 15 | +0.580 | 0.09 | TIER 1 CLEARED | Supports operational thatch alerts |
| Pooled Total AG C | M_FUSE_PS+DBHYDRO (C20) | 33 / 24 | +0.235 | 465.7 g C m⁻² | TIER 3 GATED (L4 WITHHELD) | Cross-cell carbon fails R² >= 0.50 |
| Pooled Canopy C | M_FUSE_PS+DBHYDRO (C20) | 33 / 24 | +0.136 | 441.5 g C m⁻² | TIER 3 GATED (L4 WITHHELD) | Cannot bridge protocol/cohort variance |
| Zero-Shot Cross-STA Transfer | MK_THIRD_S1->PFLUX_S1 (M_S1_DUALPOL_RIDGE) | 15 -> 24 | +0.069 | 331.8 g C m⁻² | TIER 3 GATED (L4 WITHHELD) | Zero-shot transfer unviable |
| Within-Cohort Shootbase C | M_PHENO_HLS_S1_365D (PFLUX27) | 27 / 9 | -0.080 | 133.4 g C m⁻² | TIER 3 GATED (L4 WITHHELD) | Submerged stem blind to optical RS |

**(c) Section 14 Agency Field-to-Satellite Co-Design SOP Mapping**

| SOP Group | Barriers Fixed | Mandatory Sampling / Processing Upgrade | Gate Link | Primary Scientific Payoff |
| :--- | :--- | :--- | :--- | :--- |
| SOP 1 & 2 | B1, B3 | Sub-m RTK-GNSS (<=0.3–0.5 m) nested 4–5 subplot C10/C20 clusters + full-footprint cover/0.0 log | Tier 0 / Tier 3 | Bounds GPS mismatch & mixed-cover bias |
| SOP 3 | B7 | Acid-fumigated HCl-TOC (+TIC) for calcifiers/marl + immutable digital wet/tare/lab UUIDs | Tier 0 | Prevents +10% inorganic CaCO₃ C inflation |
| SOP 4 & 5 | B4, B6 | Harvest 0–5 d AFTER clear-sky pass (lag <= 0) across >=15–20 sites (>200 m apart) down to 0 g/m² water | Tier 1 / Tier 2 | Eliminates causal leakage & stabilizes 0 anchor |
| SOP 6 & 7 | B5, B6 | >=20 m levee buffer + DBHYDRO NAVD88 stage/bathymetry + causal [t-2..t0] S2+SWIR+S1 + median pad | Tier 1 / Tier 2 | Fixes 3DEP +92.7 cm bias & SR tile cliffs |
| SOP 8 & Tier B | B3–B7 | Strict geographic holdout basins + UAS-LiDAR/SWIR + NISAR L-band + Hyperspectral + bed leveloggers | Tier 2 -> Tier 3 | Required to unlock Phase L4 landscape C maps |

- *Note:* Panel (a) metrics from phaseL3b3b_regime_classification.csv; binary classifiers clearing bAcc >= 0.70 and p_Brier < 0.05 satisfy Tier 1 operational screening.
- *Note:* Panel (b) cross-verifies Fig. 6b directly against phaseL3b3c_hydrology_ablation.csv, phaseL3b3c_oof_metrics.csv, phaseL3b3b_oof_metrics.csv, and phaseL3b2b_transfer_and_hydrology.csv.

---

### Table S1. Inventory, temporal coverage, datum verification (NAVD88 vs. NGVD29), and parallel culvert consistency across the 13 SFWMD DBHYDRO ONEP stage gauges.

**(a) Approved ('A') ONEP NAVD88 Daily Stage Series Parsed from sfwmd-data-202611231758.csv**

| Station | TS ID | STA & Cell | Hydraulic Role | Valid Days | Date Span | Stage Range (ft) | NAVD88−NGVD29 | Barrel Spread |
| :--- | :--- | :--- | :--- | ---: | :--- | :---: | ---: | ---: |
| G329B_T | 41659 | STA-2 Cell 1 | Inflow Tailwater | 2153 | 2015-01-01 to 2020-11-22 | 10.56–14.38 | NA (No legacy file) | Single gauge |
| G330A_H | 42457 | STA-2 Cell 1 | Outflow Headwater | 2153 | 2015-01-01 to 2020-11-22 | 10.57–12.84 | NA (No legacy file) | 0.73 cm |
| G330B_H | 41646 | STA-2 Cell 1 | Outflow Headwater | 2153 | 2015-01-01 to 2020-11-22 | 10.57–12.84 | NA (No legacy file) | 0.73 cm |
| G330C_H | 41648 | STA-2 Cell 1 | Outflow Headwater | 2153 | 2015-01-01 to 2020-11-22 | 10.57–12.79 | NA (No legacy file) | 0.73 cm |
| G330D_H | 41650 | STA-2 Cell 1 | Outflow Headwater | 2153 | 2015-01-01 to 2020-11-22 | 10.60–12.77 | NA (No legacy file) | 0.73 cm |
| G330E_H | 41652 | STA-2 Cell 1 | Outflow Headwater | 2153 | 2015-01-01 to 2020-11-22 | 10.57–12.77 | NA (No legacy file) | 0.73 cm |
| G377B_T | 41976 | STA-3/4 Cell 2A | Inflow Tailwater | 2153 | 2015-01-01 to 2020-11-22 | 7.43–13.02 | -1.441 ft | 0.70 cm |
| G377D_T | 41978 | STA-3/4 Cell 2A | Inflow Tailwater | 2153 | 2015-01-01 to 2020-11-22 | 7.43–13.03 | -1.441 ft | 0.70 cm |
| G378C_H | 67456 | STA-3/4 Cell 2A | Outflow Headwater | 2153 | 2015-01-01 to 2020-11-22 | 8.32–12.32 | -1.450 ft | 0.70 cm |
| G378E_H | 67462 | STA-3/4 Cell 2A | Outflow Headwater | 2153 | 2015-01-01 to 2020-11-22 | 8.36–12.34 | -1.451 ft | 0.70 cm |
| G380B_T | 41981 | STA-3/4 Cell 3A | Inflow Tailwater | 2153 | 2015-01-01 to 2020-11-22 | 9.75–12.70 | NA (No legacy file) | 1.16 cm |
| G380E_T | 41983 | STA-3/4 Cell 3A | Inflow Tailwater | 2153 | 2015-01-01 to 2020-11-22 | 9.82–12.79 | NA (No legacy file) | 1.16 cm |
| G384C_H | 67468 | STA-3/4 Cell 3A | Outflow Headwater | 2100 | 2015-01-01 to 2020-11-22 | 9.38–12.22 | NA (No legacy file) | Single gauge |

**(b) Cell-Level Hydraulic Head Drop & Stage–DEM Summary**

| Audit Section | Scope ID | Station / Cohort | Units (n) | Metric 1 | Metric 2 | Metric 3 |
| :--- | :--- | :--- | ---: | :--- | :--- | :--- |
| CELL_HYDROLOGY_SUMMARY | STA2_C1 | STA2_C1 | 9 | med_H_navd88_ft=12.56 | med_head_drop_ft=1.08 | med_est_depth_dem_cm=21.05 |
| CELL_HYDROLOGY_SUMMARY | STA34_2A | STA34_2A | 115 | med_H_navd88_ft=10.21 | med_head_drop_ft=0.77 | med_est_depth_dem_cm=-11.87 |
| CELL_HYDROLOGY_SUMMARY | STA34_C3A | STA34_C3A | 18 | med_H_navd88_ft=10.62 | med_head_drop_ft=1.23 | med_est_depth_dem_cm=-16.14 |
| SAV_STA2_C1_CHECK | SAV_STA2_C1_2015 | G329B_T_to_G330_H | 12 | med_field_water_depth_cm=63.50 | med_est_depth_dem_cm=96.14 | med_dem_1m_m=2.85 |

- *Note:* All 13 ONEP series carry APPROVAL_STATUS='A', PARAMETER='STG', FREQUENCY='DA', STATISTIC='MEAN', UNITS='ft NAVD88'.
- *Note:* NAVD88 minus NGVD29 offset (-1.441 to -1.451 ft at STA-3/4) confirms zero double-datum shift between legacy Cell 2A CSVs and DBHYDRO Insights export.

---

### Table S2. Complete 10 × 9 Phase L3b-3b out-of-site (LOSO_SITE) R²_OOF and Spearman ρ skill matrix matching Figure 3a.

| Model Branch | PFLUX C10 Canopy C | MK17 C10 Live Frac | MK17 C20 Live Frac | MK17 C20 Canopy C | MK LAI C10 | MK LAI C20 | MK57 C10 Dead Shoots | MK56 C20 Dead Shoots | MK57 C10 Total Shoots |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| S2 Native VSWIR (10/20 m) | -0.127 (-0.30) | +0.303 (+0.60) | +0.403 (+0.65) | -0.191 (+0.41) | -0.303 (-0.26) | -3.475 (-0.25) | +0.352* (+0.60) | +0.348* (+0.59) | +0.296* (+0.52) |
| PlanetScope 4-Band (3 m) | -0.130 (-0.61) | -0.930 (-0.11) | +0.117 (+0.49) | +0.159 (+0.50) | -0.050 (+0.31) | +0.066 (+0.20) | +0.257 (+0.53) | +0.275 (+0.56) | +0.244 (+0.51) |
| SuperDove Proxy (PS + S2 B5) | -0.086 (-0.65) | +0.077 (+0.54) | +0.235 (+0.70) | -0.222 (-0.05) | -0.530 (-0.64) | -0.427 (-0.51) | +0.150 (+0.38) | +0.182 (+0.42) | +0.126 (+0.42) |
| Causal SR (RE + PSRI, 3/6 m) | -0.208 (-0.16) | -0.083 (+0.53) | +0.215 (+0.63) | +0.161 (+0.40) | -0.239 (-0.25) | -0.226 (-0.25) | +0.467* (+0.64) | +0.484* (+0.66) | +0.330 (+0.53) |
| Causal SR + Sub-Support Tex | -0.265 (-0.21) | +0.281 (+0.51) | -0.057 (+0.32) | -0.348 (+0.15) | -0.273 (-0.04) | -0.277 (-0.18) | +0.463* (+0.65) | +0.414* (+0.62) | +0.343* (+0.56) |
| S2 Native + S1 SAR | -0.107 (-0.33) | +0.268 (+0.60) | +0.399 (+0.59) | +0.141 (+0.30) | -0.085 (-0.56) | -0.078 (-0.55) | +0.378* (+0.64) | +0.379* (+0.65) | +0.343* (+0.58) |
| PS 3 m + S2 SWIR + S1 SAR | -0.205 (-0.56) | -0.011 (+0.42) | +0.580* (+0.82) | +0.199 (+0.42) | -0.117 (-0.59) | -0.103 (-0.57) | +0.359* (+0.62) | +0.359* (+0.63) | +0.353* (+0.59) |
| SuperDove + S2 SWIR + S1 SAR | -0.016 (-0.59) | -0.368 (-0.35) | -0.169 (+0.24) | -0.322 (+0.02) | -0.496 (-0.62) | -0.121 (-0.59) | +0.356* (+0.63) | +0.345* (+0.62) | +0.344* (+0.58) |
| Causal SR + S2 SWIR + S1 SAR | -0.325 (-0.31) | +0.487 (+0.62) | +0.494 (+0.64) | -0.054 (+0.28) | -0.070 (-0.52) | -0.062 (-0.45) | +0.500* (+0.71) | +0.499* (+0.74) | +0.310 (+0.56) |
| Causal SR+Tex + SWIR + S1 | -0.447 (-0.33) | +0.225 (+0.49) | +0.038 (+0.44) | -0.180 (+0.35) | -0.044 (-0.36) | -0.031 (-0.37) | +0.424* (+0.69) | +0.436* (+0.71) | +0.282 (+0.54) |

- *Note:* Cell format: R²_OOF (Spearman ρ); asterisk (*) denotes exact/MC 2^G p < 0.05 vs fold-mean baseline M0.
- *Note:* The accompanying long-format Table_S2_Full_L3b3b_10x9_Skill_Matrix.csv provides full 6-decimal R²_OOF, RMSE, MAE, Bias, ρ, and p_vs_M0 across all 90 cells (phaseL3b3b_oof_metrics.csv).

---

### Table S3. Complete 10 × 7 Phase L3b-3c hydrologic feature ablation matrix (LOSO_SITE R²_OOF and p vs. Base model) matching Figure 4b.

| Cohort / Target / Base Model | Base (No Hydro) | +3DEP 1 m DEM | +DBHYDRO Pure Stage | +DBHYDRO Hydroperiod | +DB Stage + 3DEP | +DB Legacy H−DEM | +SAT_AWD (Nested OOF) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| MK90 Water Depth (365d HLS+S1) | +0.495 (Ref) | +0.512 (0.170) | +0.768** (0.001) | +0.776** (0.0009) | +0.773** (0.005) | +0.799** (0.003) | +0.491 (0.692) |
| MK90 Dead Shoots (S1 SAR Only) | +0.007 (Ref) | +0.280 (0.071) | +0.228 (0.197) | +0.210 (0.223) | +0.284* (0.045) | +0.297 (0.111) | +0.261* (0.034) |
| MK57 C10 Dead Shoots (SR+SWIR+S1) | +0.500 (Ref) | +0.465** (0.003) | +0.553 (0.420) | +0.539 (0.580) | +0.608 (0.125) | +0.620 (0.092) | +0.494 (0.604) |
| MK56 C20 Dead Shoots (SR+SWIR+S1) | +0.499 (Ref) | +0.462* (0.017) | +0.546 (0.372) | +0.532 (0.517) | +0.617 (0.091) | +0.663* (0.029) | +0.488 (0.429) |
| MK17 C20 Live Leaf C (PS+SWIR+S1) | -0.474 (Ref) | -0.262 (0.566) | -0.092 (0.383) | +0.656* (0.022) | -0.088 (0.381) | +0.402 (0.063) | -0.269 (0.995) |
| MK17 C20 Live Leaf C (S2+SWIR+S1) | -0.219 (Ref) | -0.059 (0.968) | -0.014 (0.627) | -0.362 (0.845) | -0.440 (0.648) | +0.594* (0.038) | -0.058 (0.996) |
| Pooled C20 Total AG C (SR+SWIR+S1, n=33) | +0.075 (Ref) | +0.081 (0.504) | +0.126 (0.385) | +0.200* (0.031) | +0.210* (0.017) | +0.230* (0.016) | +0.041 (0.310) |
| Pooled C20 Shootbase C* (SR+SWIR+S1, n=33) | +0.522 (Ref) | +0.474 (0.132) | +0.637 (0.102) | +0.603 (0.274) | +0.689* (0.029) | +0.684* (0.027) | +0.552 (0.743) |
| Pooled57 Live Frac (365d HLS+S1) | +0.221 (Ref) | +0.228 (0.958) | +0.288 (0.208) | +0.340 (0.110) | +0.304 (0.153) | +0.376* (0.019) | +0.230 (0.793) |
| PFLUX19 Canopy C (SR+PHENO5 Bound) | +0.694 (Ref) | +0.496 (0.105) | +0.065** (0.004) | +0.001** (0.004) | +0.151 (0.086) | +0.074* (0.031) | +0.611 (0.223) |

- *Note:* Cell format: R²_OOF (p_mse vs Base row); * p < 0.05. Matches Figure 4b heatmap verbatim (phaseL3b3c_hydrology_ablation.csv).
- *Note:* Table_S3_Full_L3b3c_Hydrology_Ablation_Matrix.csv provides the 70-row long-format table with RMSE_OOF and ΔRMSE_vs_base.

---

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

---
