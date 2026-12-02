# Wetland Biomass & Carbon Estimation (`BiomassEstimation`)

**Working Manuscript:** *From Cover Maps to Continuous Biophysical Stocks: Physical Limits, Multi-Sensor Fusion, Hydrologic Coupling, and Virtual SuperDove Hindcasting for Aquatic Vegetation Biomass and Carbon in Everglades Stormwater Treatment Areas*

[![Repository Status](https://img.shields.io/badge/Phase-L0--L3c_Audited-2E7D32)](#pipeline-architecture--reproducibility)
[![Cross-Validation](https://img.shields.io/badge/Validation-LOSO__SITE_%2B_2%5EG_Permutation-1565C0)](docs/MANUSCRIPT5_METHODOLOGY.md#29-statistical-modeling-compositional-partitioning-operational-classification-and-grouped-validation-tables36)
[![Phase L4 Gate](https://img.shields.io/badge/Wall--to--Wall_C_Mapping-Gated_Until_%C2%A714_SOPs-C62828)](figures/Figure_6_Operational_Regimes_L4_Gate.png)

This repository contains the audited documentation, publication figures, publication tables, STA wetland boundary polygons, final staged offline/online pipeline code (`Phases L0–L3c`), and summary statistical ledgers for **Manuscript 5** on emergent (*Typha domingensis*) and submerged (`SAV`) macrophyte biophysical monitoring across South Florida Everglades Stormwater Treatment Areas (`STA-1W`, `STA-2`, and `STA-3/4`).

---

## Core Research Questions & Headline Findings

- **RQ1 (Finer Resolution vs. Field Scale):** *Does finer-resolution imagery improve biomass and carbon estimation when used at a scale closer to the field measurement?*  
  **Verdict — No at single-pixel `P0` scale; yes at geolocation-safe `C10`/`C20` cluster supports when target physics and spectral breadth are aligned.** Matching `0.25 m²` live-leaf quadrats to single pixels (`P0`: `9 m²` PlanetScope) degraded error (`596.5 → 601.0 g m⁻²`) due to `~5–15 m` fallback GPS uncertainty and sub-`3 m` tussock variance (**Geolocation–Resolution Paradox, `B1`**), while `0/368` preregistered live-leaf models beat fold means (`B2`: standing dead leaves hold `45.0%` of total C vs. `20.2%` live leaves). Shifting to exposed **Canopy Carbon (`LIVE + DEAD`)** on `C10`/`C20` disks restored a clean resolution gain (`PS 3 m +0.499 > S2 10 m +0.297 > S2 20 m +0.264`; `MK17 C20 Live Frac` with `SWIR + S1`: `+0.580*`, `ρ = +0.82`), though multi-year calibration drift (`11–13` Dove satellites) and missing Red-Edge still caused legacy `PS2` to trail coarser `S2` on multi-date dead-shoot time series (`p = 0.017*`).
- **RQ2 (Super-Resolution Value Retention):** *Does upscaled (super-resolved) imagery preserve gains in biomass and carbon estimation from commercial finer-resolution imagery?*  
  **Verdict — Yes across multi-year (`2016–2019`) and Red-Edge tasks via cross-era "virtual SuperDove hindcasting," bounded by a native `3 m` spatial ceiling inside low-drift single campaigns.** Free 3-frame `2022–2024` SuperDove-trained Causal `SR` (`3 m` RGB + `6 m B5/B8A`, median-padded) matched or beat commercial `PS 3 m` on multi-year `Dead Shoots` (`-11.7%` / `-16.6%` with gauge stage, `p = 0.002**`), `MK17 C10 Live Frac` (`-28.8%, p = 0.019*`), and `PFLUX Canopy C +PHENO5` (`+0.694` vs. `-0.175`), while beating native `S2` (`-10.3%` / `-15.0%`). Inside clean single-campaign `MK17` (`3` satellites, `r = +0.932`), native `3 m` `PS2` retained a significant edge on `C20 Canopy C` (`+14.7%` SR penalty, `p = 0.008**`) and `+Hydroperiod Live Leaf C` (`+84.6%, p = 0.043*`).
- **Operational Hydrologic & Bio-Optical Guardrails:** Approved SFWMD `DBHYDRO NAVD88` gauge stage tracks field water depth (`AWD`) at `r = +0.918` (`R²_OOF = +0.830` fused), whereas subtracting airborne `USGS 3DEP 1 m` NIR LiDAR collapses (`r = +0.309`, `-0.656` inverted on `MK_THIRD`, **`+92.7 cm` water/thatch bias**). Binary management screening (`High Dead Shoots`: `bAcc = 0.808, AUC = 0.821`; `Thatch Alert`: `bAcc = 0.730`) clears deployment, while continuous wall-to-wall `Phase L4` carbon mapping stays responsibly **GATED** (`Pooled Total AG C R² <= +0.235`, `SAV` light extinction & `~+10% CaCO₃` marl bias).

![Figure 3 — Multi-Sensor Fusion & Free Causal Super-Resolution vs. Commercial PlanetScope 3 m](figures/Figure_3_MultiSensor_Fusion_SR_vs_PS.png)

---

## Repository Contents

```text
BiomassEstimation/
├── README.md                          # Project overview, key findings, & navigation
├── .gitignore                         # Excludes credentials, raw imagery patches, & large dumps
├── docs/                              # Complete manuscript synthesis, methods, plans, & learnings
├── figures/                           # All 7 publication figures (.png/.pdf), Diagnostic S1, & scripts
├── tables/                            # All 10 publication tables (.md/.tex/.csv), manifest, & generator
├── scripts/pipeline/                  # 11 authoritative Phase L0–L3c analysis & modeling scripts
├── results/phase_ledgers/             # 42 compact audited metrics, paired tests, & validation CSVs
└── data/sta_polygons/                 # GeoJSON boundaries for STA-1E, 1W, 2, 3/4, & 5/6
```

### 1. Primary Documentation ([`docs/`](docs/))
- [`docs/MANUSCRIPT5_RESULTS_AND_DISCUSSION.md`](docs/MANUSCRIPT5_RESULTS_AND_DISCUSSION.md) — Publication-ready Results (§3), Discussion (§4), and Conclusions (§5) including the unified 3-way `S2` vs. `PS 3 m` vs. `Causal SR` scorecard and full `Figure 3` walkthrough.
- [`docs/MANUSCRIPT5_METHODOLOGY.md`](docs/MANUSCRIPT5_METHODOLOGY.md) — Complete specification of every physical, geometric, radiometric, and statistical method (`§2.1–2.10`) plus explicit separation of What Worked vs. What Failed (`§2.11`).
- [`docs/SPATIAL_UNCERTAINTY_ANALYSIS_PLAN.md`](docs/SPATIAL_UNCERTAINTY_ANALYSIS_PLAN.md) — Full experimental protocol (`Phases L0–L3c`), `Section 13` cross-era radiometric guardrails, and `Section 14` agency co-design SOPs.
- [`docs/METHODOLOGICAL_LEARNINGS_AND_AGENT_PLAYBOOK.md`](docs/METHODOLOGICAL_LEARNINGS_AND_AGENT_PLAYBOOK.md) — Ten transferable Earth-observation pitfalls (`.unmask(0)` blackfill, `-1.037 dB` Jensen error, `UDM2` shadows, `PS2` vs. SuperDove shift, datum audits) and mandatory checks.
- [`docs/ALTERNATIVES_FOR_AQUATIC_BIOMASS_CARBON_RS.md`](docs/ALTERNATIVES_FOR_AQUATIC_BIOMASS_CARBON_RS.md) — Physical alternatives and remediation roadmap (canopy vs. live-leaf, VSWIR + SAR, 365-d phenology, gauge hydrology, SAV bio-optics).
- [`docs/DATA_AVAILABILITY.md`](docs/DATA_AVAILABILITY.md) — Source-by-source data provenance and access statement.

### 2. Publication Figures ([`figures/`](figures/)) & Tables ([`tables/`](tables/))
- **Captions & Manifest:** [`figures/FIGURE_CAPTIONS.md`](figures/FIGURE_CAPTIONS.md) · [`tables/MANUSCRIPT5_TABLES.md`](tables/MANUSCRIPT5_TABLES.md) · [`tables/TABLE_MANIFEST.md`](tables/TABLE_MANIFEST.md)
- **Generator Scripts:** [`figures/generate_manuscript5_figures.py`](figures/generate_manuscript5_figures.py) · [`figures/generate_multisite_rgb_gallery.py`](figures/generate_multisite_rgb_gallery.py) · [`tables/generate_manuscript5_tables.py`](tables/generate_manuscript5_tables.py)
- **Figures (`Figure 1`–`Figure 7` + `Diagnostic Gallery S1`):**
  [`Fig 1`](figures/Figure_1_StudyArea_MultiSensor_Support.png) · [`Fig 2`](figures/Figure_2_Barriers_Partitioning_Reformulation.png) · [`Fig 3`](figures/Figure_3_MultiSensor_Fusion_SR_vs_PS.png) · [`Fig 4`](figures/Figure_4_DBHYDRO_Hydrology_LiDAR_Bias.png) · [`Fig 5`](figures/Figure_5_Phenology_Parity_SAV_BioOptics.png) · [`Fig 6`](figures/Figure_6_Operational_Regimes_L4_Gate.png) · [`Fig 7`](figures/Figure_7_Agency_Codesign_Blueprint.png) · [`Gallery S1`](figures/Diagnostic_MultiSite_MultiDate_RGB_NIR_Gallery.png)
- **Tables (`Table 1`–`Table 6` + `Table S1`–`Table S4`):**
  [`Table 1`](tables/Table_1_Field_Cohorts_Targets.md) · [`Table 2`](tables/Table_2_Sensors_Models_Provenance.md) · [`Table 3`](tables/Table_3_Barriers_and_L3b1_Reformulation.md) · [`Table 4`](tables/Table_4_MultiSensor_Fusion_and_SR_vs_PS.md) · [`Table 5`](tables/Table_5_DBHYDRO_Hydrology_LiDAR_and_Stage_SR.md) · [`Table 6`](tables/Table_6_Operational_Regimes_SOPs_and_L4_Gate.md) · [`Table S1`](tables/Table_S1_DBHYDRO_Stations_Datum_Audit.md) · [`Table S2`](tables/Table_S2_Full_L3b3b_10x9_Skill_Matrix.md) · [`Table S3`](tables/Table_S3_Full_L3b3c_Hydrology_Ablation_Matrix.md) · [`Table S4`](tables/Table_S4_SAV_BioOptics_GEDI_and_ZeroShot_Transfer.md)

---

## Pipeline Architecture & Reproducibility (`scripts/pipeline/` & `results/phase_ledgers/`)

| Phase | Authoritative Script (`scripts/pipeline/`) | Audited Role | Key Summary CSVs (`results/phase_ledgers/`) |
| :--- | :--- | :--- | :--- |
| **`L0`** | [`phaseL0_producer.py`](scripts/pipeline/phaseL0_producer.py) | Blind field deduplication, UUID & GPS tier locking | `phaseL0_summary.csv`, `phaseL0_validation.csv` |
| **`L0b`** | [`phaseL0b_producer.py`](scripts/pipeline/phaseL0b_producer.py) | Streaming SR checkpoint & training-archive provenance audit | `phaseL0b_summary.csv`, `phaseL0b_validation.csv` |
| **`L1`** | [`phaseL1_r3_producer.py`](scripts/pipeline/phaseL1_r3_producer.py) | Projected metric support geometry, coarse-first weights, & `W_intended` masks | `phaseL1_r3_summary.csv`, `phaseL1_r3_validation.csv` |
| **`L2`** | [`phaseL2_r3_producer.py`](scripts/pipeline/phaseL2_r3_producer.py) | Multi-sensor availability funnel & 9-shift positional sensitivity | `phaseL2_r3_summary.csv`, `phaseL2_r3_shift_and_support_diagnostics.csv` |
| **`L3`** | [`phaseL3_producer.py`](scripts/pipeline/phaseL3_producer.py) | Preregistered confirmatory VIS–NIR live-leaf benchmark (`0/368` positive) | `phaseL3_oof_metrics.csv`, `phaseL3_paired_comparisons.csv` |
| **`L3b-1`** | [`phaseL3b1_r2_producer.py`](scripts/pipeline/phaseL3b1_r2_producer.py) | Canopy (`LIVE + DEAD`) + `WA-NIR` + ANOVA compositing reformulation | `phaseL3b1_r2_oof_metrics.csv`, `phaseL3b1_r2_scale_geolocation_diagnostics.csv` |
| **`L3b-2a`** | [`phaseL3b2a_producer.py`](scripts/pipeline/phaseL3b2a_producer.py) | Blind causal GEE extraction (`S2 VSWIR`, linear-power `S1`, `PS 3 m`) | `phaseL3b2a_summary.csv`, `phaseL3b2a_validation.csv` |
| **`L3b-2b`** | [`phaseL3b2b_producer.py`](scripts/pipeline/phaseL3b2b_producer.py) | Offline `VSWIR + SAR` fusion, 3-endmember `NNLS` unmixing, & transfer tests | `phaseL3b2b_oof_metrics.csv`, `phaseL3b2b_transfer_and_hydrology.csv` |
| **`L3b-3a`** | [`phaseL3b3a_r2_producer.py`](scripts/pipeline/phaseL3b3a_r2_producer.py) | Blind causal 3-frame GPU `SR` (`SCL`-median pad), `365-d HLS+S1`, `SAV`, `GEDI` | `phaseL3b3a_r2_summary.csv`, `phaseL3b3a_r2_gedi_overlap.csv` |
| **`L3b-3b`** | [`phaseL3b3b_producer.py`](scripts/pipeline/phaseL3b3b_producer.py) | Offline `S2` vs. `PS` vs. `SR` fusion parity (`Fig. 3`) & `L3b-4` screening (`Fig. 6`) | `phaseL3b3b_oof_metrics.csv`, `phaseL3b3b_regime_classification.csv` |
| **`L3b-3c`** | [`phaseL3b3c_producer.py`](scripts/pipeline/phaseL3b3c_producer.py) | Multi-cell `DBHYDRO NAVD88` hydrology closure & `3DEP` LiDAR audit (`Fig. 4`) | `phaseL3b3c_oof_metrics.csv`, `phaseL3b3c_hydrology_ablation.csv` |

---

## Data Availability & Exclusion Notice

To keep this public repository clean, lightweight, and compliant with third-party data/credential restrictions, the following items are intentionally **excluded**:
1. **Credentials & authentication scripts:** All Google Earth Engine service-account keys (`Auth/*.json`) and project-specific login scripts.
2. **Commercial imagery & multi-GB caches:** Commercial PlanetScope `3 m` `.npz` pixel patches, large intermediate `.npz` archives, and trained PyTorch checkpoint weights (`best_model.pt`).
3. **Raw SFWMD field media, raw agency workbooks, & oversized row-level dumps:** Raw site `.jpg` photos, agency `.xlsx`/`.xls`/`.docx`/`.gdb` files, reference PDFs, and per-fold row-level `oof_predictions.csv` dumps (`5–36 MB` each). *(Aggregated out-of-site performance, paired permutation tests, ablation matrices, and table CSVs are included in [`results/phase_ledgers/`](results/phase_ledgers/) and [`tables/`](tables/).)*

> **Note for local re-execution:** Because the phase scripts record original local workstation paths (`ART` and `M5` directories), re-running [`scripts/pipeline/`](scripts/pipeline/) end-to-end requires setting the input/output paths in those scripts to your local archive location and supplying your own Google Earth Engine authorization for online stages (`L3b-2a` / `L3b-3a`). Run offline Python scripts with `python -B` to avoid polluting clean directories with `__pycache__`.
