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
