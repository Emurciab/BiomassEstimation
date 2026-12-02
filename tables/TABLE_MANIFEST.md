# Manuscript 5 Publication Table Suite — Manifest, Provenance & Audit Ledger

**Manuscript:** *Mapping Remote Sensing to Aquatic Vegetation Biomass & Carbon in South Florida Stormwater Treatment Areas*  
**Table Directory:** [`/mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation/tables/`](./)  
**Generator Script:** [`generate_manuscript5_tables.py`](generate_manuscript5_tables.py) (100% offline, zero manual transcriptions, Manuscript 2 `booktabs` + `threeparttable` LaTeX formatting)  
**Combined Compilations:** [`MANUSCRIPT5_TABLES.md`](MANUSCRIPT5_TABLES.md) | [`MANUSCRIPT5_TABLES_ALL.tex`](MANUSCRIPT5_TABLES_ALL.tex) (requires `\usepackage{booktabs,threeparttable,array}`)

**Offline Reproduction Command:**
```bash
/home/eamurciab/miniconda3/envs/tf_gpu/bin/python -B /mnt/TOSHIBA_EXT1/PhD/SR/docs/manuscript/Manuscript_5_Biomass_RS_Estimation/tables/generate_manuscript5_tables.py
```

---

## Table Inventory & Source Provenance

| # | LaTeX Label | Panels / Rows | Primary Audited Sources (`ART` & `DOCS_ROOT`) | Formats |
|---|---|---:|---|---|
| **Table 1** | `\label{tab:m5_cohorts_targets}` | 1 / 7 | `phaseL3b2b_targets_harmonized.csv`, `phaseL3b3a_r2_sav_features.csv`, `phaseA_master_groundtruth.csv` (`n=89` complete 5-comp PFLUX) | [CSV](Table_1_Field_Cohorts_Targets.csv) · [MD](Table_1_Field_Cohorts_Targets.md) · [TEX](Table_1_Field_Cohorts_Targets.tex) |
| **Table 2** | `\label{tab:m5_sensors_models}` | 1 / 8 | `phaseL3b3a_r2_summary.csv`, `phaseL3b3b_producer.py` (`MODEL_COLS`), `phaseL3b3b_oof_metrics.csv`, `phaseL3b3c_hydrology_full_navd88.csv` | [CSV](Table_2_Sensors_Models_Provenance.csv) · [MD](Table_2_Sensors_Models_Provenance.md) · [TEX](Table_2_Sensors_Models_Provenance.tex) |
| **Table 3** | `\label{tab:m5_barriers_l3b1}` | 2 / 16 | `phaseA_master_groundtruth.csv`, `phaseL3b1_r2_scale_geolocation_diagnostics.csv`, `phaseL3_oof_metrics.csv`, `phaseL3b1_r2_oof_metrics.csv`, `phaseL3b3c_stage_diagnostics.csv`, `phaseL3b3a_r2_sav_features.csv` | [CSV](Table_3_Barriers_and_L3b1_Reformulation.csv) · [MD](Table_3_Barriers_and_L3b1_Reformulation.md) · [TEX](Table_3_Barriers_and_L3b1_Reformulation.tex) |
| **Table 4** | `\label{tab:m5_fusion_sr_vs_ps}` | 2 / 22 | `phaseL3b3b_oof_metrics.csv`, `phaseL3b3b_paired_comparisons.csv` | [CSV](Table_4_MultiSensor_Fusion_and_SR_vs_PS.csv) · [MD](Table_4_MultiSensor_Fusion_and_SR_vs_PS.md) · [TEX](Table_4_MultiSensor_Fusion_and_SR_vs_PS.tex) |
| **Table 5** | `\label{tab:m5_dbhydro_lidar}` | 3 / 22 | `phaseL3b3c_stage_diagnostics.csv`, `phaseL3b3c_oof_metrics.csv`, `phaseL3b3c_hydrology_ablation.csv`, `phaseL3b3c_paired_comparisons.csv` | [CSV](Table_5_DBHYDRO_Hydrology_LiDAR_and_Stage_SR.csv) · [MD](Table_5_DBHYDRO_Hydrology_LiDAR_and_Stage_SR.md) · [TEX](Table_5_DBHYDRO_Hydrology_LiDAR_and_Stage_SR.tex) |
| **Table 6** | `\label{tab:m5_regimes_sops_gates}` | 3 / 20 | `phaseL3b3b_regime_classification.csv`, `phaseL3b3b_oof_metrics.csv`, `phaseL3b3c_hydrology_ablation.csv`, `phaseL3b3c_oof_metrics.csv`, `phaseL3b2b_transfer_and_hydrology.csv` | [CSV](Table_6_Operational_Regimes_SOPs_and_L4_Gate.csv) · [MD](Table_6_Operational_Regimes_SOPs_and_L4_Gate.md) · [TEX](Table_6_Operational_Regimes_SOPs_and_L4_Gate.tex) |
| **Table S1** | `\label{tab:m5_s1_dbhydro}` | 2 / 17 | `sfwmd-data-202611231758.csv` (13 Approved `ONEP` `NAVD88` gauges), `phaseL3b3c_stage_diagnostics.csv` | [CSV](Table_S1_DBHYDRO_Stations_Datum_Audit.csv) · [MD](Table_S1_DBHYDRO_Stations_Datum_Audit.md) · [TEX](Table_S1_DBHYDRO_Stations_Datum_Audit.tex) |
| **Table S2** | `\label{tab:m5_s2_l3b3b_matrix}` | 1 / 10 (90 CSV rows) | `phaseL3b3b_oof_metrics.csv` (full `10 × 9` Figure 3a skill matrix; CSV in full long format) | [CSV](Table_S2_Full_L3b3b_10x9_Skill_Matrix.csv) · [MD](Table_S2_Full_L3b3b_10x9_Skill_Matrix.md) · [TEX](Table_S2_Full_L3b3b_10x9_Skill_Matrix.tex) |
| **Table S3** | `\label{tab:m5_s3_l3b3c_ablation}` | 1 / 10 (70 CSV rows) | `phaseL3b3c_hydrology_ablation.csv` (full `10 × 7` Figure 4b ablation matrix; CSV in full long format) | [CSV](Table_S3_Full_L3b3c_Hydrology_Ablation_Matrix.csv) · [MD](Table_S3_Full_L3b3c_Hydrology_Ablation_Matrix.md) · [TEX](Table_S3_Full_L3b3c_Hydrology_Ablation_Matrix.tex) |
| **Table S4** | `\label{tab:m5_s4_sav_gedi_transfer}` | 4 / 73 | `phaseL3b3b_phenology_and_sav.csv`, `phaseA_master_groundtruth.csv`, `phaseL3b3a_r2_sav_features.csv`, `phaseL3b3a_r2_gedi_overlap.csv`, `phaseL3b2b_transfer_and_hydrology.csv` | [CSV](Table_S4_SAV_BioOptics_GEDI_and_ZeroShot_Transfer.csv) · [MD](Table_S4_SAV_BioOptics_GEDI_and_ZeroShot_Transfer.md) · [TEX](Table_S4_SAV_BioOptics_GEDI_and_ZeroShot_Transfer.tex) |

---

## Automated Verification & Export SHA-256 Audit

- **Structural & Syntax Checks (`0` errors across all 33 files):**
  - Rectangular CSV integrity verified across all 10 `.csv` files (`len(rows) >= 2`, uniform column widths per file, zero `None`/`NaN` placeholders).
  - Pure 7-bit ASCII LaTeX compliance verified across all 11 `.tex` files (`ord(ch) <= 127` everywhere), balanced `{}` braces, exact `&` column alignment against `\begin{tabular}` column specs, and zero stray unescaped `_`, `$`, `#`, `%` outside `\label{...}` and `\ensuremath{...}`. Note: `pdflatex` is not installed on this host, so verification relied on automated structural parsing plus manual inspection.
- **Frozen Archive Immutability:**
  - `ART` (`/home/eamurciab/.copilot/session-state/5a3a73f3-46bb-4e27-a46e-abc0db4a6255/files`): `1,156` regular files (`__pycache__ == 12` files) — unmodified.
  - Project Scripts (`/mnt/TOSHIBA_EXT1/PhD/SR/scripts`): `159` `.pyc` files — unmodified.

| File | Size (Bytes) | SHA-256 Checksum |
|---|---:|---|
| `generate_manuscript5_tables.py` | 75,603 | `e1f941692d57d472b6822804e71848d51b5d357e919bd19adfa9df5d6c15ab62` |
| `MANUSCRIPT5_TABLES.md` | 38,423 | `36e464508a6dffcc64482ec07f3bbd6c95ca8d118d7dec5e3d5342ae4eed06da` |
| `MANUSCRIPT5_TABLES_ALL.tex` | 49,765 | `fde377bd96fd7acd1e9b5cec34b764eebb2c2e7c4bd02914e755015acfabd5e4` |
| `Table_1_Field_Cohorts_Targets.csv` | 1,173 | `6976e43fa05cc2d673e33f9f8bcb85471496037621fb0e6e74c599b3b4f43d3c` |
| `Table_1_Field_Cohorts_Targets.md` | 2,078 | `6599da88d6b4db92d70a127c3e97c60db3eafcd1c7fd55fd2fb175abbdeeea80` |
| `Table_1_Field_Cohorts_Targets.tex` | 2,581 | `00707a5c34472a89afcb90e14b969e00fb9b709ef6773fdba630be17dd00bd1a` |
| `Table_2_Sensors_Models_Provenance.csv` | 1,809 | `c093d3a95023031dab3df68fc413166ac619a65ffb19eebfa6df111f8ce9e758` |
| `Table_2_Sensors_Models_Provenance.md` | 2,861 | `14cc645a8b3ed64cb0aa26b3191414c17c9672dfd4f7298641d1e794b360979b` |
| `Table_2_Sensors_Models_Provenance.tex` | 3,417 | `98e09c5138818e717e38c8c916e9a6bb878bb3e81b171bdd6a049f8d76c47ccf` |
| `Table_3_Barriers_and_L3b1_Reformulation.csv` | 2,857 | `b83aa6ec1597cbb1ed21a2bd6af15ce21eff3894d0b79fb340b9b6fd6effbd1e` |
| `Table_3_Barriers_and_L3b1_Reformulation.md` | 3,569 | `485292a99756b3eda522df815ada9ec60e3aa0d4ef7ff40aa54299f4b091abbd` |
| `Table_3_Barriers_and_L3b1_Reformulation.tex` | 4,623 | `d67e5ba84a10be57179ea2873c95e74b7d2a6ae4c25a9a9ddc9f0288d7221035` |
| `Table_4_MultiSensor_Fusion_and_SR_vs_PS.csv` | 2,614 | `aa99d218f53efa4b59929eedf7b7c88a3e5d1d25e9a5121c274ef88fa3274b30` |
| `Table_4_MultiSensor_Fusion_and_SR_vs_PS.md` | 3,931 | `c879ccc1585ec897aa7d608c77e02c87650d547b34476ae9bbe319b092de0826` |
| `Table_4_MultiSensor_Fusion_and_SR_vs_PS.tex` | 4,957 | `1ff53c8359b3e6aa1ea6649ccf21638c65441708a559a14f6db17f98c67573b9` |
| `Table_5_DBHYDRO_Hydrology_LiDAR_and_Stage_SR.csv` | 3,131 | `e006234a97fc649943ef17b324d247c5aa7fb6bfc31fc9a97ae8f8b4a72afe76` |
| `Table_5_DBHYDRO_Hydrology_LiDAR_and_Stage_SR.md` | 4,059 | `178f9915eaa8ca9d96363bab6912bad22c1cf6029737798d3a601a9275458959` |
| `Table_5_DBHYDRO_Hydrology_LiDAR_and_Stage_SR.tex` | 5,189 | `9e9803dc5306e51dfc8b50364ea336913d3567e3dafe3fb87c4ce08c0a82ddd3` |
| `Table_6_Operational_Regimes_SOPs_and_L4_Gate.csv` | 3,999 | `db4d9f3d1cf1a929249b13ddbe18c3168372dd3ca15493ced22fd050de7ae6a2` |
| `Table_6_Operational_Regimes_SOPs_and_L4_Gate.md` | 4,589 | `1728d7fb56c4cad5b490be588a466b4b7e24482d307a17e9a40233eb0cc3f9e8` |
| `Table_6_Operational_Regimes_SOPs_and_L4_Gate.tex` | 6,187 | `12d03a4b9c22d60bd17d5c7811671ff32854b7cb6387d30e036d19d6b915097a` |
| `Table_S1_DBHYDRO_Stations_Datum_Audit.csv` | 2,625 | `3e52e75e841cca02560d094d89a497a11ac1201552308265eb86b5f538021361` |
| `Table_S1_DBHYDRO_Stations_Datum_Audit.md` | 3,251 | `ce93892b1040a0bab9fcd80c7aa6a5e0ffceb944eb8973acf352b7f526aaf576` |
| `Table_S1_DBHYDRO_Stations_Datum_Audit.tex` | 4,073 | `bd97866778e36be94b268f260636d7deb07e154b159e10e798acf0e9da3794b1` |
| `Table_S2_Full_L3b3b_10x9_Skill_Matrix.csv` | 15,179 | `0345054e936ac91b2b5a803e1e08f161a13765298c09f453eaa9f849c497280d` |
| `Table_S2_Full_L3b3b_10x9_Skill_Matrix.md` | 2,574 | `df9e4b53d86c620604729d437f8722d8cfd73e78ded149af7ce17da273490822` |
| `Table_S2_Full_L3b3b_10x9_Skill_Matrix.tex` | 3,154 | `0229ba2c5d1d8f82b7f04561bc45b42590432671ec7bfec2713ad2e54ffc7b62` |
| `Table_S3_Full_L3b3c_Hydrology_Ablation_Matrix.csv` | 13,580 | `eb7cf11320637d0ba84c3f9d5ba6bd3ed3e37925b20666045e6d8afa7af1b56b` |
| `Table_S3_Full_L3b3c_Hydrology_Ablation_Matrix.md` | 2,239 | `5192660a25176cb69786a19c416b7c0f5d078732650f857fb2ae16d092146bdf` |
| `Table_S3_Full_L3b3c_Hydrology_Ablation_Matrix.tex` | 2,757 | `dc80c312ba3aa50b7111c7c09419534cd3c2b22e6c1cdc8934f4368327e1d9ab` |
| `Table_S4_SAV_BioOptics_GEDI_and_ZeroShot_Transfer.csv` | 8,577 | `fe94af5b7bdbf81213e49ac3e836143c446c1c4dc3164fbe7820b11d5daa1069` |
| `Table_S4_SAV_BioOptics_GEDI_and_ZeroShot_Transfer.md` | 8,904 | `3e520bfd434c10855b6acf3fc975277247366d9de54343c0373c7a9bd0af5c57` |
| `Table_S4_SAV_BioOptics_GEDI_and_ZeroShot_Transfer.tex` | 12,051 | `4f1dc528e04c1ad29e0cdb9054a68da7146834061aad14d9df65fdd2bda349fc` |

