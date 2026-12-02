# Manuscript 5 Publication Figure Suite — Captions, Provenance & Export Audit

**Manuscript:** *Mapping Remote Sensing to Aquatic Vegetation Biomass & Carbon in South Florida Stormwater Treatment Areas*  
**Figure Directory:** [`/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation/figures/`](./)  
**Generator Script:** [`generate_manuscript5_figures.py`](generate_manuscript5_figures.py) (`600 DPI` raster PNG + editable Type-42 vector PDF, DejaVu Sans, harmonized with Manuscript 2 visual standards)  
**Offline Environment & Reproducibility Command:**
```bash
/home/eamurciab/miniconda3/envs/tf_gpu/bin/python -B /mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation/figures/generate_manuscript5_figures.py
```

---

## Publication Figure Captions

### Figure 1 — Study Network, Hydrologic Gauges & Co-Registered Multi-Sensor Spatial Supports
**Files:** [`Figure_1_StudyArea_MultiSensor_Support.png`](Figure_1_StudyArea_MultiSensor_Support.png) | [`Figure_1_StudyArea_MultiSensor_Support.pdf`](Figure_1_StudyArea_MultiSensor_Support.pdf)

> **Figure 1. Everglades Stormwater Treatment Area (STA) field network, SFWMD DBHYDRO stage gauges, and co-registered multi-sensor spatial pixel supports.**  
> **(a)** Regional overview across Everglades STAs (`STA-1E`, `STA-1W`, `STA-2`, `STA-3/4`, and `STA-5/6`; polygon outlines from [`polygon_stas_Coordinates/`](../data/sta_polygons/)) alongside zoomed site maps for `STA-3/4` (Cells 2A and 3A), `STA-2` (Cells 1 and 3), and `STA-1W` (Cell 2A). Markers show unique site-cohort sampling locations across PFLUX emergent *Typha* (`n=27` units), `STA-3/4` MK plots (`n=15` sites), `STA-1W` CT plots (`n=18` sites), and `STA-2` Submerged Aquatic Vegetation (SAV) quadrats (`n=29` quadrats: 12 in C1 + 17 in C3 K5), paired with SFWMD DBHYDRO inflow tailwater (`_T`) and outflow headwater (`_H`) stage gauges (`G377B/D_T`, `G378C/E_H`, `G380B/E_T`, `G384C_H`, `G329B_T`, `G330A–E_H`).  
> **(b)** UTM Zone 17N (`EPSG:32617`) aligned `110 m × 110 m` spatial support comparison centered on plot `STA34_2A_MK2` on `2017-11-27` (`MK_MK2_2017-11-27`, `100%` clear `UDM2` sunlit scene, verified free of unmasked `UDM2` cloud shadow), contrasting native Sentinel-2 `10 m` true color (`lag = 0 d`), 3-frame GPU causal super-resolved (Causal SR) `3 m` true color (`lag <= 0 d`), commercial PlanetScope `3 m` true color reference (`lag = 0 d`), native Sentinel-2 `20 m` NIR (`B8A`), and Causal SR `6 m` NIR (`B8A`). True-color tiles apply DOS-1 dark-object path-radiance subtraction with a uniform scalar gain (shared across `S2`/`Causal SR` and independent on legacy `PS2` to remove additive aerosol/path-radiance offset while preserving R:G:B reflectance ratios); the warmer/yellower true-color hue on `PS 3 m` reflects legacy pre-2020 4-band `PS2` visible bandpasses (`PS R/G > S2 R/G` on `71/83 = 85.5%` matched `C10` units, median `1.189` vs. `1.093`). Overlaid rings denote the `0.25 m²` quadrat center (`+`), `C10` cluster support (`r = 10 m`, `314 m²`, solid gold), and `C20` support (`r = 20 m`, `1,257 m²`, dashed white).  
> *Audited Sources:* `phaseL3b2a_units.csv`, `phaseL3b3a_r2_sav_features.csv`, `phaseL3b2a_scene_manifest.csv`, `phaseL3b3a_r2_patches_sr.npz`, `phaseL3b2a_patches_ps.npz`, `phaseL3b2a_patches_s2_vswir.npz`, and `1e/1w/2/34/56.geojson`.

---

### Figure 2 — Physical Diagnosis of Phase L3 Failure (Barriers B1–B5) and Phase L3b-1 Reformulation
**Files:** [`Figure_2_Barriers_Partitioning_Reformulation.png`](Figure_2_Barriers_Partitioning_Reformulation.png) | [`Figure_2_Barriers_Partitioning_Reformulation.pdf`](Figure_2_Barriers_Partitioning_Reformulation.pdf)

> **Figure 2. Biophysical carbon partitioning, geolocation-resolution paradox, and out-of-site (`LOSO_SITE`) reformulation from Phase L3 to Phase L3b-1.**  
> **(a)** Mean compartment carbon stock (`g C m⁻²`) and dry biomass (`g dry m⁻²`) across the `n=89` matched complete 5-component 2018–2019 PFLUX *Typha domingensis* quadrats in `phaseA_master_groundtruth.csv` (out of 95 total 2018–2019 keys after excluding 6 quadrats missing live-leaf or rhizome entries; total mean carbon stock `1,713 g C m⁻²`): Live Leaves represent only `20.2%` of total carbon (`345 g C m⁻²`, `821 g dry m⁻²`), whereas Standing Dead Leaves (non-photosynthetic vegetation, NPV) hold `45.0%` (`770 g C m⁻²`, `1,706 g dry m⁻²`), Submerged Shootbase holds `22.2%` (`380 g C m⁻²`, `881 g dry m⁻²`), and Belowground Rhizomes + Roots hold `12.7%` (`217 g C m⁻²`, `501 g dry m⁻²`). Thus, exposed canopy (`LIVE + DEAD LEAVES`) comprises `65.1%` of total carbon (`69.0%` dead share within the emergent canopy), and total aboveground biomass accounts for `87.3%`.  
> **(b)** Scale vs. geolocation paradox in `PF60`: coarsening grids from `PS 3 m` (`9 m²`) to `S2 20 m` (`400 m²`) increases subplot spatial collision rates from `9.9%` to `51.4%`, yet matching at single-pixel `P0` worsens legacy L3 `LOCO_C10_CLUSTER` live-biomass error relative to cluster `C10` (`PS 3 m`: RMSE `596.5 → 601.0 g m⁻²`, `R² -0.102 → -0.119`; `SR 6 m`: RMSE `584.7 → 588.8 g m⁻²`, `R² -0.059 → -0.074`) due to sub-3 m micro-quadrat variance (`SD = 578.5 g m⁻²` > total `527.1 g m⁻²`) and ~5–15 m fallback GPS offsets (`60/60`).  
> **(c)** `LOSO_SITE` `R²_OOF` shift when reformulating target and radiometric formulation from legacy L3 (`0/368` positive folds; worst best-case `-0.038`) and NDVI on Live Leaves (`-0.267` to `-0.138`) to site-date Canopy Carbon (`T2_CANOPY_LD_C`) modeled via Water-Anchored NIR (`+0.264` on `E5 S2 20 m`, `+0.297` on `E5 S2 10 m`, `+0.499` on `E5 PS 3 m`, `+0.538` on `PF60 PS 3 m`) and Sentinel-2 Red-Edge (`B2_MGE2`, `+0.625`).  
> *Audited Sources:* `phaseA_master_groundtruth.csv`, `phaseL3_oof_metrics.csv`, and `phaseL3b1_r2_oof_metrics.csv`.

---

### Figure 3 — Multi-Sensor Fusion Skill Matrix & Paired Free Causal SR vs. Commercial PlanetScope 3 m
**Files:** [`Figure_3_MultiSensor_Fusion_SR_vs_PS.png`](Figure_3_MultiSensor_Fusion_SR_vs_PS.png) | [`Figure_3_MultiSensor_Fusion_SR_vs_PS.pdf`](Figure_3_MultiSensor_Fusion_SR_vs_PS.pdf)

> **Figure 3. Cross-sensor out-of-site (`LOSO_SITE`) performance and paired head-to-head error comparisons for free causal super-resolution vs. commercial PlanetScope `3 m` and native Sentinel-2 (Phase L3b-3b).**  
> **(a)** Diverging `RdYlGn` skill matrix (`R²_OOF` centered at `0` with Spearman `ρ`; asterisks `*` denote `p < 0.05` vs. fold-mean baseline `M0`) spanning five single-sensor branches (above divider) and five optical+SWIR+Sentinel-1 SAR fusion branches (below divider) across nine `(cohort, support, target)` evaluations. Single-sensor commercial PlanetScope `4B` and synthetic SuperDove proxies struggle or fail on `MK17` and `MK LAI`, whereas adding `S2 SWIR + S1 SAR` elevates `PS 3 m` on `MK17 C20 Live Frac` (`R² = +0.580*`, `ρ = +0.82`) and elevates `Causal SR` on `MK17 C10 Live Frac` (`+0.487`, `ρ = +0.62`), `MK17 C20 Live Frac` (`+0.494`, `ρ = +0.64`), and `MK57 C10 Dead Shoots` (`+0.500*`, `ρ = +0.71`).  
> **(b)** Paired head-to-head ΔRMSE (`%`, negative left = free Causal SR outperforms comparator; wins/groups and paired significance `* p < 0.05`, `** p < 0.01`). Free `Causal SR + FUSE` achieves statistically significant RMSE reductions over commercial `PS + FUSE` on `Dead Shoots C10` (`-11.7%`, `12/15`, `p = 0.020*`), `Dead Shoots C20` (`-11.6%`, `13/15`, `p = 0.031*`), `Live Frac MK17 C10` (`-28.8%`, `11/15`, `p = 0.019*`; single-sensor `SR RE+PSRI vs PS 4B`: `-25.1%`, `13/15`, `p = 0.015*`), and `MK LAI-2200 C10` (`-2.1%`, `9/13`, `p = 0.040*`). These gains reflect cross-era "virtual SuperDove hindcasting" (`2022–2024` SuperDove-trained SR suppressing multi-satellite calibration drift across `13` Dove satellites in `MK57` [`r(PS, S2 B8A) = +0.708` vs. `SR +0.971`], supplying `6 m` Red-Edge `B5` absent on legacy `PS2`, and applying 3-frame temporal denoising). Conversely, within the low-drift single-campaign `MK17` cohort (`3` satellites dominated by `0f32` `10/15`; `r(PS, S2 B8) = +0.932`), native `3 m` `PS + FUSE` retains the `C20` Canopy C advantage (`+14.7%` SR penalty, `2/15`, `p = 0.008**`), highlighting true `3 m` spatial sensitivity to SWIR-assisted `C20` canopy mass when inter-date flock drift is minimal.  
> *Audited Sources:* `phaseL3b3b_oof_metrics.csv` and `phaseL3b3b_paired_comparisons.csv`.

---

### Figure 4 — Multi-Cell DBHYDRO NAVD88 Hydrology Closure & Flooded-Marsh Airborne LiDAR Bias
**Files:** [`Figure_4_DBHYDRO_Hydrology_LiDAR_Bias.png`](Figure_4_DBHYDRO_Hydrology_LiDAR_Bias.png) | [`Figure_4_DBHYDRO_Hydrology_LiDAR_Bias.pdf`](Figure_4_DBHYDRO_Hydrology_LiDAR_Bias.pdf)

> **Figure 4. Resolution of water-depth regimes using multi-cell SFWMD DBHYDRO NAVD88 gauges and physical diagnosis of flooded-marsh airborne NIR LiDAR elevation bias (Phase L3b-3c).**  
> **(a1)** Field average water depth (`AWD`, cm) vs. interpolated inflow/outflow DBHYDRO surface stage (`ft NAVD88`) across all `n=90` `MK` density/biomass units (`All n=90`: Pearson `r = +0.918`, Spearman `ρ = +0.918`; unlocked post-May 2017 density + `MK_THIRD` `n=45`: `r = +0.907`; `MK_THIRD 2017` `n=15`: `r = +0.741`; Stage-only `LOSO_SITE R² = +0.810`, `RMSE = 7.22 cm`, `p = 6.1e-5`).  
> **(a2)** Naive stage minus USGS `3DEP 1 m` bare-earth LiDAR DEM (`cm NAVD88`) fails against field `AWD` because airborne NIR LiDAR reflects off the standing water surface and dense *Typha* thatch rather than submerged marsh peat (`All n=90`: `r` drops `+0.918 → +0.309`; post-May 2017 `n=45`: collapses to `r = +0.083`; `MK_THIRD 2017` `n=15`: inverts to `r = -0.656`; median bias `AWD - Est = +92.7 cm`, dashed red line offset above dotted `1:1` unbiased reference).  
> **(b)** Hydrologic feature ablation heatmap (`LOSO_SITE R²_OOF` and `p` vs. `BASE` no-hydrology row; `* p < 0.05`) across 10 target-cohort combinations and 7 hydrologic treatments. Pure DBHYDRO stage/hydroperiod significantly boosts `MK90 Water Depth` (`+0.495 → +0.768* / +0.776* / +0.799*`), `MK90 Dead Shoots S1-only` (`+0.007 → +0.284*`), `MK17 C20 Live Leaf C (PS+SWIR+S1)` (`-0.474 → +0.656*`, `p = 0.022`), `Pooled C20 Total AG C` (`+0.075 → +0.230*`, `p = 0.016`), and `Pooled C20 Shootbase C` (`+0.522 → +0.689*`, `p = 0.029`). Bottom dashed row isolates small-sample `PFLUX19` (`SR+PHENO5`), where DBHYDRO stage perturbations do not replace 365-day phenology.  
> **(c)** Paired ΔRMSE (`%`) head-to-head comparison of `Causal SR` vs. `PS 3 m` or native `S2` conditioned on real DBHYDRO stage/hydroperiod: `Free SR` significantly beats `PS 3 m` and native `S2` across `7/8` structural/pooled targets, including `Dead Shoots C10` (`-16.4%`, `11/15`, `p = 0.017*`), `Dead Shoots C20` (`-16.6%`, `11/15`, `p = 0.002**`), `Pooled Canopy C C10` (`-7.5%`, `17/24`, `p = 0.033*`), and `Pooled Live Frac C20` (`-13.2%`, `18/24`, `p = 0.014*`), whereas `PS + Hydroperiod` retains the advantage for `MK17 Live Leaf C C20` (`+84.6%` SR penalty, `7/15`, `p = 0.043*`), reflecting the same cross-era multi-flock stability (`11–13` Dove satellites in multi-year `MK57`/`Pooled` cohorts) vs. single-campaign `3 m` spatial sharpness (`3` satellites in `MK17`) tradeoff.  
> *Audited Sources:* `phaseL3b3c_hydrology_full_navd88.csv`, `phaseL3b2b_targets_harmonized.csv`, `phaseL3b3c_hydrology_ablation.csv`, and `phaseL3b3c_paired_comparisons.csv`.

---

### Figure 5 — Out-of-Site Parity Validation (Emergent Models) & SAV Water-Column / Carbonate Limits
**Files:** [`Figure_5_Phenology_Parity_SAV_BioOptics.png`](Figure_5_Phenology_Parity_SAV_BioOptics.png) | [`Figure_5_Phenology_Parity_SAV_BioOptics.pdf`](Figure_5_Phenology_Parity_SAV_BioOptics.pdf)

> **Figure 5. Out-of-site (`LOSO_SITE`) parity scatter plots for top emergent models (a–d) and physical bio-optical and analytical chemistry barriers governing Submerged Aquatic Vegetation (e–f).**  
> **(a–d)** Predicted vs. observed out-of-site validation with `1:1` parity dashed line and OLS regression trend: **(a)** Field Water Depth `AWD` (`MK74`, `SR+S2SWIR+S1+DBHYDRO`: `R²_OOF = +0.830`, `RMSE = 6.84 cm`, `ρ = +0.903`, `p = 6.1e-5`); **(b)** Standing Dead Shoot Density (`MK56 C20`, `SR+SWIR+S1+DBHYDRO`: `R²_OOF = +0.663`, `RMSE = 1.84 shoots m⁻²`, `ρ = +0.775`, `p = 0.013`); **(c)** Live Biomass Fraction `T4` (`MK17 C20`, `PS 3 m+S2SWIR+S1`: `R²_OOF = +0.580`, `RMSE = 0.09`, `ρ = +0.821`, `p = 0.017`; free `Causal SR C10` achieves `R²_OOF = +0.488`); **(d)** PFLUX Canopy Carbon `L+D` (`n=19, G=9`, `SR+SWIR+S1 + 365d PHENO5`: `R²_OOF = +0.694`, `RMSE = 216.43 g C m⁻²`, `ρ = +0.844`, `p = 0.0625`).  
> **(e)** Exponential water-column light extinction in `STA-2` Cell 1 SAV quadrats (`n=12`): increasing water depth above canopy/bed from inflow (`C20`) through midflow (`C128`) to outflow (`C200`) depresses `HLS` surface NDVI (`r = -0.727`, `ρ = -0.709`) and `HLS NIR` reflectance (marker fill), yielding strong apparent within-cell collinearity (`r = -0.887` vs. dry mass; `HLS_RAW R² = +0.791`) that fails out-of-site (`C3 K5` `G=2`: `HLS_RAW R² = -6.67`).  
> **(f)** Inorganic calcium carbonate (`CaCO₃` marl) bias in unacidified Total Carbon (`TC`): unacidified `Chara spp.` TC (`phaseA`, `n=81`, `mean = 22.4% ± 2.3% SD`; `STA-2 C3 K5`, `25.6%`) exceeds literature HCl-acidified organic TOC (`14.1–16.1%`, mean `15.1%`) by roughly `+10% CaCO₃`, causing `16/17` quadrats in `SAV_STA2_C3_K5` (`chara_present = YES`) to be flagged `NO__CHARA_TC_VS_TOC_UNRESOLVED` relative to non-calcifying *Potamogeton illinoensis* (`n=15`, `34.6% ± 4.3%`) and emergent *Typha domingensis* (`n=652`, `43.3% ± 2.1%`).  
> *Audited Sources:* `phaseL3b3c_oof_predictions.csv`, `phaseL3b3c_hydrology_ablation.csv`, `phaseL3b3b_oof_predictions.csv`, `phaseL3b3b_oof_metrics.csv`, `phaseL3b3a_r2_sav_features.csv`, and `phaseA_master_groundtruth.csv`.

---

### Figure 6 — Operational Management Regime Screening (Phase L3b-4) & Empirical Phase L4 Mapping Gate
**Files:** [`Figure_6_Operational_Regimes_L4_Gate.png`](Figure_6_Operational_Regimes_L4_Gate.png) | [`Figure_6_Operational_Regimes_L4_Gate.pdf`](Figure_6_Operational_Regimes_L4_Gate.pdf)

> **Figure 6. Discrete operational regime screening (`LOSO_SITE`) and empirical gating threshold separating validated biophysical products from unready continuous landscape carbon mapping.**  
> **(a)** Balanced Accuracy (`bAcc`, green/amber bars vs. `0.70` operational gate) and binary `ROC AUC` (blue bars vs. `0.50` random baseline) across five candidate operational tasks (`p_brier_vs_m0` above `bAcc` bars). Binary screening clears the `0.70` operational gate for `High Dead Shoots` (`MK_DENSITY_S2ALL C20`, `SR+Tex+SWIR+S1`: `bAcc = 0.808`, `ROC AUC = 0.821`, `p = 0.026`) and `Thatch Alert T4 < 0.30` (`POOLED_ALL3 C20`, `S2 VSWIR`: `bAcc = 0.730`, `ROC AUC = 0.776`, `p = 0.026`), whereas finer 3-class `Canopy Terciles` (`bAcc = 0.600`, `p = 0.602`; multi-class binary ROC AUC `NA`) and extreme-stock alerts (`Canopy > 1000 g C m⁻²`: `bAcc = 0.550`, `p = 0.692`) remain unready.  
> **(b)** Empirical scorecard (`R²_OOF` vs. `R² = 0.50` Phase L4 readiness reference): five hydrologic and structural emergent models clear deployment (`AWD +0.830`, `PFLUX Canopy C +0.694`, `Dead Shoot Density +0.663`, `MK17 Live Leaf C +0.656`, `Live Biomass Frac T4 +0.580`), whereas cross-cell `Pooled Total AG C` (`+0.235`, `n=33, G=24`), `Pooled Canopy C` (`+0.136`, `n=33, G=24`), `Zero-Shot Cross-STA Transfer` (`+0.069`), and submerged `Shootbase C` (`-0.080`, `PFLUX27`) remain empirically **GATED**, withholding continuous wall-to-wall Phase L4 landscape carbon map generation until Section 14 agency co-design requirements and Tier B instrumentation are implemented.  
> *Audited Sources:* `phaseL3b3b_regime_classification.csv`, `phaseL3b2b_transfer_and_hydrology.csv`, `phaseL3b3b_oof_metrics.csv`, and `phaseL3b3c_hydrology_ablation.csv` / `phaseL3b3c_oof_metrics.csv`.

---

### Figure 7 — Section 14 Operational Agency Co-Design Blueprint
**Files:** [`Figure_7_Agency_Codesign_Blueprint.png`](Figure_7_Agency_Codesign_Blueprint.png) | [`Figure_7_Agency_Codesign_Blueprint.pdf`](Figure_7_Agency_Codesign_Blueprint.pdf)

> **Figure 7. End-to-end operational blueprint linking diagnosed Phase L0–L3c biophysical and radiometric uncertainty barriers (`B1–B7`) to mandatory Section 14 agency field-to-satellite SOPs and a four-tier deployment governance framework.**  
> **Column 1 (Bottlenecks):** Summarizes `B1` micro-quadrat variance & GPS fallback paradox, `B2` standing-dead NPV canopy dilution (`69.0%` canopy dead share; `45.0%` vs `20.2%` total C on `n=89` matched 2018–2019 PFLUX quadrats; `SR ρ = -0.273`), `B3/B4` scale-target mismatch & NIR saturation, `B5 + 3DEP` submerged shootbase mass (`22.2%` C) & flooded airborne LiDAR elevation bias (`+92.7 cm`), `B6` `39.7%` optical cloud loss (`50/126` PF quadrats) & causal lag leakage, and `B7` SAV water-column light extinction & unacidified *Chara* `CaCO₃` marl inflation.  
> **Column 2 (Mandatory Agency SOPs):** Prescribes `SOP 1–8` (`0.3–0.5 m` RTK-GNSS nested `C10`/`C20` clusters, full-footprint zero-cover logging, acid-fumigated HCl-TOC with immutable lab-to-frame UUIDs, causal post-overpass harvest windows `lag <= 0`, `>= 15–20` well-spaced sites spanning water anchors, `>= 20 m` levee buffers + DBHYDRO NAVD88 bathymetry + cloud-safe S2+SWIR+S1 fusion, and Tier B hardware: UAS-LiDAR/SWIR, NISAR L-band, hyperspectral, and site leveloggers).  
> **Column 3 (Deployment Gates):** Maps current gate statuses — `TIER 0` (Data & Provenance: **CLEARED**), `TIER 1` (Grouped Hindcast & Causal SR Replication: **CLEARED**), `TIER 2` (Causal Out-of-Basin Transfer: **CONDITIONAL** on SWIR-aware SR retraining Step A4 + external basin holdouts), and `TIER 3` (Continuous Landscape Carbon Mapping Phase L4: **GATED** pending `§14` RTK clusters + Tier B hardware).  
> *Audited Sources:* Synthesized directly from audited Phase L0–L3c ledger metrics (`0` discrepancies).

---

## Export Audit Table (Generated via `tf_gpu/bin/python -B`)

| Figure File | Type | Dimensions / DPI | File Size | SHA-256 Checksum |
|---|---|---|---:|---|
| [`Figure_1_StudyArea_MultiSensor_Support.png`](Figure_1_StudyArea_MultiSensor_Support.png) | PNG | `10212 × 5506 px` (`600 DPI`) | `1,813,893 B` | `6d0d6c34c7ed0936e635d3cc9f83dcc8363227c091827ff5d131483eb9d669e0` |
| [`Figure_1_StudyArea_MultiSensor_Support.pdf`](Figure_1_StudyArea_MultiSensor_Support.pdf) | PDF | Vector (`fonttype=42`) | `177,548 B` | `631f0ea1baa0d52ddd0594698e4137a65cb16473512b914ba81ecf6b98899bbd` |
| [`Figure_2_Barriers_Partitioning_Reformulation.png`](Figure_2_Barriers_Partitioning_Reformulation.png) | PNG | `10577 × 3432 px` (`600 DPI`) | `1,401,374 B` | `2a2a7122e18d359a157673edff0028e7cbbdc61cd31408de6da4290a20bec717` |
| [`Figure_2_Barriers_Partitioning_Reformulation.pdf`](Figure_2_Barriers_Partitioning_Reformulation.pdf) | PDF | Vector (`fonttype=42`) | `34,959 B` | `31cdef93ae77af2edf8db59a428dd4b6d4a05fb8c5e68d1ae0be89ce66c008ad` |
| [`Figure_3_MultiSensor_Fusion_SR_vs_PS.png`](Figure_3_MultiSensor_Fusion_SR_vs_PS.png) | PNG | `11252 × 5409 px` (`600 DPI`) | `2,452,772 B` | `7d9563daab2b04b1d9fed04ba4f3b5f0b360dbefc3cf259414faa43c58175383` |
| [`Figure_3_MultiSensor_Fusion_SR_vs_PS.pdf`](Figure_3_MultiSensor_Fusion_SR_vs_PS.pdf) | PDF | Vector (`fonttype=42`) | `179,869 B` | `fc8d2d9e9b2c86890f748eb35cdcc572b30cc3a4486e309ad99556a587b724da` |
| [`Figure_4_DBHYDRO_Hydrology_LiDAR_Bias.png`](Figure_4_DBHYDRO_Hydrology_LiDAR_Bias.png) | PNG | `10938 × 6277 px` (`600 DPI`) | `3,502,407 B` | `84bede62a83ee45ba05ad7f13e9f8d88bc17f4c61789f3acae83b4b4fdae4406` |
| [`Figure_4_DBHYDRO_Hydrology_LiDAR_Bias.pdf`](Figure_4_DBHYDRO_Hydrology_LiDAR_Bias.pdf) | PDF | Vector (`fonttype=42`) | `115,207 B` | `905369cfa078e25009ead86b9873177deca0c22b812f4ce7ecb2199face96ba2` |
| [`Figure_5_Phenology_Parity_SAV_BioOptics.png`](Figure_5_Phenology_Parity_SAV_BioOptics.png) | PNG | `9613 × 5824 px` (`600 DPI`) | `2,621,087 B` | `d5552b13de1aa0e13845a1e711f7da5afac8be4ff965199773d688aecb7f1678` |
| [`Figure_5_Phenology_Parity_SAV_BioOptics.pdf`](Figure_5_Phenology_Parity_SAV_BioOptics.pdf) | PDF | Vector (`fonttype=42`) | `43,972 B` | `16d9b13bc66034dd45f1cdefbf82534019a70fe22d9777b648f0f5e16c64d663` |
| [`Figure_6_Operational_Regimes_L4_Gate.png`](Figure_6_Operational_Regimes_L4_Gate.png) | PNG | `10600 × 3732 px` (`600 DPI`) | `1,370,025 B` | `0f96b3fb5e6803c4183307635e7d37b8dc532900dc8251a2df6e02c6a7801ecd` |
| [`Figure_6_Operational_Regimes_L4_Gate.pdf`](Figure_6_Operational_Regimes_L4_Gate.pdf) | PDF | Vector (`fonttype=42`) | `32,133 B` | `45b259228b83809247abb2fb068ff9b1cf05aff2ad5d52d3615768180edfdadf` |
| [`Figure_7_Agency_Codesign_Blueprint.png`](Figure_7_Agency_Codesign_Blueprint.png) | PNG | `9797 × 5568 px` (`600 DPI`) | `2,673,643 B` | `ef81068c557f339212f5b93c0126b963416bf15e295ed13494145ba6e4719d6a` |
| [`Figure_7_Agency_Codesign_Blueprint.pdf`](Figure_7_Agency_Codesign_Blueprint.pdf) | PDF | Vector (`fonttype=42`) | `50,438 B` | `595baa6f6ee146bd9a88234d455b4312328638ddf465898d3e164c9772fcf8da` |

---

## Diagnostic Companion Figure (Not in Main 7-Figure Suite)

### Diagnostic Multi-Site & Multi-Date RGB/NIR Gallery
**Files:** [`Diagnostic_MultiSite_MultiDate_RGB_NIR_Gallery.png`](Diagnostic_MultiSite_MultiDate_RGB_NIR_Gallery.png) | [`generate_multisite_rgb_gallery.py`](generate_multisite_rgb_gallery.py)

> **Diagnostic Figure S1 (Companion Quality-Control Gallery). Multi-site, multi-date, and multi-satellite comparison across six sunlit STA units (`EPSG:32617`, `110 m × 110 m` windows).**  
> Contrasts native Sentinel-2 `10 m` true color, 3-frame Causal SR `3 m` true color, commercial Dove-Classic `PS2` `3 m` true color, native Sentinel-2 `20 m` NIR (`B8A`), and Causal SR `6 m` NIR (`B8A`) across autumn, winter, spring, and summer campaigns (`MK_MK2_2017-11-27`, `PF_STA2_C1_A3_2018-03-12`, `MK_MK1_2016-07-11`, `PF_STA34_C3A_A16_2018-05-07`, `PF_STA34_C3A_A59_2019-01-22`, and `PF_STA34_C3A_A23_2019-10-16`). Applied a pure joint `1–99%` scalar stretch (shared across `S2`/`Causal SR`, independent on `PS2`) to preserve native `R:G:B` ratios: legacy `2016–2019` `PS2` scenes systematically show warmer/yellower hues (`PS R/G > S2 R/G` on `71/83 = 85.5%` matched `C10` units; median `1.189` vs. `S2 1.093` and `Causal SR 1.095`) even in lush summer green stands.

| Companion File | Type | Dimensions / DPI | File Size | SHA-256 Checksum |
|---|---|---|---:|---|
| [`Diagnostic_MultiSite_MultiDate_RGB_NIR_Gallery.png`](Diagnostic_MultiSite_MultiDate_RGB_NIR_Gallery.png) | PNG | `5160 × 5880 px` (`300 DPI`) | `1,563,314 B` | `1ee15acd01b02fe8e1395bda5f7c8541150df4d4da18aedef63e1ec87bd1b30f` |
| [`generate_multisite_rgb_gallery.py`](generate_multisite_rgb_gallery.py) | Script | Python (`-B` enforced) | `10,714 B` | `38b0bf38a1d0050632b508dd73a332e48327c8496042eab5bededddda90c822d` |

---

## Frozen Archive Immutability Verification

- **Frozen `ART` Directory** (`/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files`): `1,156` regular files (`__pycache__ == 12` files) — unmodified.
- **Project Scripts (`/mnt/TOSHIBA_EXT1/PhD/SR/scripts`)**: `159` `.pyc` files — unmodified (`-B` / `sys.dont_write_bytecode = True` enforced).

