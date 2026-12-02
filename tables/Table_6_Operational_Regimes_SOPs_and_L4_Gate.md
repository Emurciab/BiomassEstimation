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
