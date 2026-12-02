# DATA AVAILABILITY — Ground-Truth Field Data
**Manuscript 5 — Mapping Remote Sensing to Aquatic Vegetation Carbon Biomass**

Scope: this document inventories the **ground-truth (field) data only** that can be used to
train/validate an RS → carbon-biomass model. It does not cover the RS side (Sentinel-2 / EMO-TSR
imagery), which must still be generated for the field dates.

Data root: `docs/manuscript/Manuscript_5_Biomass_RS_Estimation/`
Two source trees: `data biomass/data biomass/` (SAV/EAV stoichiometry programme) and `Data/Data/`
(STA-1W / STA-3/4 Cell 2A cattail inundation study).

---

## 1. PRIMARY TRAINING TABLE — `data biomass/data biomass/PFLUX_veg_data.csv`

A single consolidated, machine-readable table already linking **dry weight + total carbon** per
sample. This is the core ground-truth dataset.

- **Rows:** 841 component-samples → **564 unique quadrat × date observations**.
- **Period:** 2015-11-16 → 2019-10-21.
- **Columns:** `SDATE, STA, CELL, SITE, SUBSITE, SPECIES, COMPONENT, ASH, TC, TN, DRYWT, TP, EVENT, STATION`
  - `DRYWT` = dry weight (g) per component per quadrat
  - `TC` = total carbon (%) — **present for 840/841 rows**
  - `TN`, `TP`, `ASH` also available
  - `SITE` = plot code, `SUBSITE` = quadrat number (1–8)
- **Carbon mass is directly computable:** `C (g) = DRYWT × TC / 100` (840 rows with both).
- **This table is the source data for Dombrowski et al. (2023)** (in `data biomass/…`; see Section 10).
  That paper reports **areal biomass in kg m⁻²**, and its published values match the PFLUX per-quadrat
  sums × 4 **exactly** for STA-2 Cell 1 (inflow above-ground 3.37 kg m⁻² = 3370 g m⁻²; outflow
  3.04; below-ground 1.37 / 1.82) — confirming the quadrat is 0.25 m² and giving the **areal-biomass
  training target** directly. (STA-3/4 Cell 3A shows a ~1.7× offset vs the paper → reconcile which
  plots/occasions were used.)

**Coverage (unique quadrat × date observations):**

| STA | CELL | Vegetation | 2015 | 2016 | 2017 | 2018 | 2019 |
|-----|------|-----------|------|------|------|------|------|
| STA2 | C1 | EAV (Typha) | 12 | 28 | – | 30 | – |
| STA2 | C3 | SAV | 12 | 21 | 22 | – | – |
| STA34 | C3A | EAV (Typha) | – | – | – | 129 | 259 |
| STA34 | C3B | SAV (Chara) | – | – | – | 11 | 40 |

**Species:** Typha domingensis (653), Chara spp. (81), Sagittaria lancifolia (31),
Potamogeton illinoensis (15), Nymphaea odorata (15), Cladium jamaicense (13), SAV (12),
Algae (12), Najas guadalupensis (7), Mikania scandens (2).

**Components (target options):** ROOTS, DEAD LEAVES, RHIZOMES, LIVE LEAVES, SHOOTBASE,
ABOVEGROUND SAV, MIXED. Total biomass/carbon = sum of the five Typha components.

**Measured carbon fractions (mean TC %, by component):**
LIVE LEAVES 42.2, DEAD LEAVES 44.9, ROOTS 44.5, RHIZOMES 41.6, SHOOTBASE 43.0,
ABOVEGROUND SAV 25.6 (SAV/Chara ≈ 23–26 % — note the strong EAV vs SAV difference).

**Plot codes present:** STA2 C1 = {A3, F3, OUT}; STA2 C3 = {C20, C128, C200};
STA34 C3A = {A16, A20, A23, A52, A56, A59}; STA34 C3B = {D3, D7, B3, B11, D11}.

---

## 2. COMPANION PER-QUADRAT DRY-WEIGHT WORKBOOKS (same programme, 2015–2019)

`data biomass/data biomass/` — raw weights backing the table above (useful for QA / fill gaps):

| File | Cell / sites | Rows | Key fields |
|------|-------------|------|-----------|
| `STA2C1 EAV sample weights march 2018.xlsx` | STA2 C1 (A3/F3/Out) | 253 | Cell, Site, Component, Species, Total/Bag/Sample Weight, Subsamples 1–4 |
| `EAV weights Cell 3A May 2018.xlsx` | STA34 C3A | 184 | Site, Quadrat, Component, Species, Weights |
| `EAV_Weights_Oct2019.xlsx` | STA34 C3A | 211 | … Wet Weight, First/Second Dry Weight |
| `SAV weights Cell 3B May 2018.xlsx` | STA34 C3B | 50 | Cell, Site, Species, Total/Bag/Sample Weight |
| `SAV_weights_Oct2019.xlsx` | STA34 C3B | 24 | … Wet/Dry Weights, Subsample Weight |
| `ST34_2_2019_weights_EAVandSAV.xlsx` | STA34 C3A + C3B | EAV 261 / SAV 28 | Site, Quadrat, Component, Species, Weights |
| `SAV sample weights Aug 2017.xlsx` | STA2 C3 (C20/C128/C200) | 41 | Site, Quadrat, Species, Dry Weight, Coverage, **Latitude, Longitude** |
| `SAV sample weights Sept 2016.xlsx` | STA2 C3 | 37 | Site, Quadrat, Species, Total/Sample Weight |
| `EAV sample weights Sept 2016.xlsx` | STA2 C1 | ~35 | Site, Quadrat, Component, Total/Bag/Sample Weight |

---

## 3. GEOREFERENCING (coordinates for joining to RS)

| File | Covers | Fields |
|------|--------|--------|
| `data biomass/…/STA2_Vegetation Collection Points.xlsx` | STA2 C1 (A3, F3, OUT) + C3 (C20, C128, C200) | Plot, ID, Latitude, Longitude; "Quadrats only" sheet adds Easting/Northing |
| `data biomass/…/STA34 SAV-EAV_GPSpoints2019.xlsx` | STA34 C3A (A16/A20/A23/A52/A56/A59) + C3B (B3/B7/B10/B11/D3/D7/D11) | Site, Latitude, Longitude, Date, Time |
| `Data/Data/…/STA34 WQ & Well Coordinates.csv` | STA34 Cell 2A (MK1–MK15) + wells | Name, Type, Latitude, Longitude |

- **Fully georeferenced:** all four PFLUX cell-units (STA2 C1/C3, STA34 C3A/C3B) — plot-level
  coordinates exist for every `SITE` code in `PFLUX_veg_data.csv`.
- **Not found (tabular):** STA-1W Cell 2A `CT1–CT20` plot coordinates (may be in the PPTX/PDFs).

---

## 4. SECOND DATASET — STA-1W / STA-3/4 CELL 2A CATTAIL BIOMASS + CARBON (2014–2018)

`Data/Data/` — independent component-resolved cattail (Typha) biomass with measured carbon.

| File | Content | Rows / fields |
|------|---------|---------------|
| `STA1W & STA34_2015/STA34_STA1W_Cattail_biomass_2015.xlsx` | 2015 biomass, plots CT1–CT20 (STA-1W) & MK1–MK15 (STA-3/4) | 35 rows; Total Leaves/Roots/Rhizomes/Shootbase/Dead (g); dates Feb–Mar 2015 |
| `…/biomass/STA-34_Cell2A_Biomass_Data_2014.xlsx` | 2014 biomass (sampled Oct–Nov 2014) | 15 rows; components already per **(0.5×0.5 m²) = 0.25 m²** |
| `…/biomass/STA 3-4 Cell 2A_Biomass Data_2015.xlsx` | 2015 dry-weight summary | 15 rows (MK1–MK15), 2015-11-30/12-01 |
| `…/biomass/STA 3-4_Cell2A_Biomass Data_2017.xlsx` | 2017 biomass | 15 rows (Dry Weight Summary) |
| `STA1W Cell2A_Monitoring Data/Biomass_soils/STA 1W Cell 2A_Biomass Data_2015.xlsx` | STA-1W biomass + methods | Plant Biomass (303 rows), Biomass Nutrients (102 rows) |
| `…/STA-1W_Plant Biomass Nutrients_FinalSampling.xlsx` / `…InitialSampling.xlsx` | STA-1W carbon/nutrients | long format |
| `…/biomass/STA-34_Cell2A_Biomass_Nutrient Content_2015.xlsx` | **carbon** per plot/component | 74 rows; `Plot, Component, TC %, TN %, TP mg/kg` |
| `…/biomass/STA-34_Cell2A_Biomass_Nutrient Content_2017.xlsx` | **carbon** per plot/component | 75 rows; same fields |
| `STA1W & STA34_2015/STA34_STA1W_soil_nutrient content_2014_2015.xlsx` | LIMS long format | sheet `Plant_Biomass` = 525 rows; `STATION, COLLECT_DATE, TEST_NAME (TC/TN/TP), VALUE, UNITS` |

Note: 2014 and early-2015 dates **predate Sentinel-2** (operational from 2015-06-23) → usable only
with Landsat-8.

---

## 5. AUXILIARY FIELD PREDICTORS (same plots/dates)

- **Leaf Area Index (LAI)** — direct biomass proxy:
  - `Data/Data/STA1W Cell2A_Monitoring Data/Cattail Density/STA 1W_LeafGroth_LAI_photo_2015.xlsx`
  - `Data/Data/STA34 Cell2A_2015_2018/2016 Wet Season/STA34_LeafGrowth_LAI_Photo_2016_2017.xlsx`
  - `Data/Data/STA34 Cell2A_2015_2018/2017 Wet Season/STA34_Leaf Growth_LAI_Photo_2017_2018.xlsx`
  - Fields: `Date, Time, STA, Plot, Leaf Area Index` (values ≈ 1.4–3.1).
  - **Raw instrument files (`.TXT`, LAI-2200/2000 canopy analyser):** **134 files = 67 "Corrected" +
    67 "Original"** under `Data/Data/…/LAI Meter Files/{Corrected,Original} Files/`, covering
    **STA-1W Cell 2A plots CT1–CT20** (1st monitoring Jul 2015, 2nd monitoring Sep 2015) and
    **STA-3/4 Cell 2A plots MK1–MK15** (1st monitoring Jun 2015, 2nd monitoring Aug 2015). Each file
    holds the header, computed results (`LAI, SEL, ACF, DIFN, MTA, SEM, SMP`), the 5-ring summary and
    the raw A/B observations. Parsed **67 LAI values (0.28–3.16, mean 1.54)** — the provenance of the
    LAI columns in the workbooks above. (Corrected = recomputed/QC'd; Original = as-downloaded.)
- **Photosynthesis (LI-6400 raw `.txt`):** `Data/Data/STA34 Cell2A_2015_2018/2015 Wet Season/1st
  Monitoring/Photosynthesis Files/cattail 6-16-15.txt` and `cattail 6-23-15.txt` (instrument config
  header + gas-exchange data table) — provenance of the workbook Photosynthesis sheets.
- Plant density, leaf elongation, water depth/cover: in the same workbooks and the
  `*_Field Sheet *.xlsx` files in `data biomass/`.

---

## 6. QUADRAT GEOMETRY & NORMALISATION

- EAV quadrat = **0.5 m × 0.5 m = 0.25 m²** (documented in `DataOne_Insitu Study_Information.docx`
  and the 2014 biomass summary headers).
- `PFLUX.DRYWT` is **per component per quadrat in grams** → **divide by 0.25 m² (i.e. ×4)** to obtain
  g m⁻² before joining to RS. **Confirmed for both vegetation types** by Dombrowski et al. (2023):
  EAV harvested with a PVC quadrat and SAV with a **0.25 m² metal box corer** (paper states "biomass
  data were quadrupled … i.e. m²"), so the same ×4 applies to EAV and SAV.
- Quadrat → pixel scale: 0.25 m² quadrat vs SR 3 m pixel → extract a 3×3 pixel window (mean + std).

---

## 7. SUMMARY — WHAT IS TRAINABLE

- **~564 georeferenced quadrat×date observations (2015–2019)** with **measured dry weight AND
  measured total carbon (%)** → target variable `carbon gC m⁻²` available without assuming a fixed
  0.45 factor.
- Component-level targets enable separate models for total / above-ground live / dead / below-ground.
- Two vegetation types with clearly different carbon fractions and canopy structure:
  **EAV (Typha, C≈42 %)** and **SAV (Chara/Potamogeton, C≈25 %)** → separate models recommended.
- A second, independent cattail dataset (STA-1W / STA-3/4 C2A, 2014–2018) adds component-resolved
  carbon and LAI, usable for external validation or pooling.

## 8. KNOWN GAPS / CAVEATS

1. **RS side not yet built** — no SR/S2 band values at the field points/dates; must run EMO-TSR on
   matched Sentinel-2 scenes (this is the remaining blocker, not the ground truth).
2. **Date matching** — field dates are single days vs ~5-day S2 revisit and cloud cover; a ±N-day
   cloud-free match window must be defined (some dates may have no usable scene).
3. **Carbon not in every raw workbook** — PFLUX and the STA-34 nutrient files carry `TC %`; the pure
   weight files (e.g. `ST34_2_2019_weights_…`) need TC joined or a literature fraction.
4. **STA-1W `CT` plot coordinates missing** from tabular files.
5. **Two programmes must be harmonised** (plot naming, quadrat size, component definitions) before
   pooling.
6. **Plot-level (not always per-quadrat) coordinates** for older years → check cross-year quadrat drift.

---

## 9. EXTERNAL CARBON-FRACTION REFERENCE — Morrison et al. (2020)

`TableS1_bulk_mean_values.csv` (transcription of Table S1), from
`Morrison_MultipleMarkers.pdf` (Water Research 168:115153) + `2020_Morrison_WaterResearch_supp.pdf`.
**Not a biomass dataset** — no dry weights per area. Use it as a **species/site carbon-fraction and
source-signature reference**.

- **Study:** biomarker survey, **sampled May 2018**, at 4 STA 3/4 sites — EAV in/out (`A20`, `A56`)
  and SAV in/out (`B7`, `D7`) — plus 2 WCA 2A reference sites (`F4` intermediate, `U3` unimpacted).
- **CSV:** 38 rows × 14 cols (`Site, Site Code, Sample Type, TN %, TOC %, δ13C, TP, TPi, TPo, TSS, POC, DOC, SRP, TDP, TPP`).
  Two blocks: (a) bulk environmental samples (POM, Soil, Floc, Peri, Trap); (b) **plant/algal endmembers**.

**Plant/algal endmember carbon content (TOC %) — the directly usable part:**

| Sample Type | Site code | TOC % | TN % | δ13C |
|-------------|-----------|-------|------|------|
| Typha spp. live AG | A20 | 39.3 | 1.0 | −27.7 |
| Typha spp. live shootbase | A20 | 35.6 | 0.6 | −27.1 |
| Typha spp. dead AG | A56 | 43.4 | 0.6 | −28.2 |
| Typha spp. live AG | D7 | 33.5 | 0.6 | −28.3 |
| Typha spp. dead AG | D7 | 42.6 | 0.5 | −27.7 |
| Chara spp. | mid-STA 3/4 | 16.1 | 1.3 | −25.7 |
| Chara spp. | D7 | 14.6 | 1.2 | −28.6 |
| Chara spp. | U3 | 14.1 | 1.5 | −22.2 |
| Cladium jamaicense live AG | F4 | 43.4 | 0.5 | −26.6 |
| Nymphaea odorata dead AG | F4 | 39.0 | 0.8 | −24.8 |
| Eleocharis spp. live AG | U3 | 37.9 | 1.0 | −26.2 |
| Floating vegetation | A20 | 33.5 | 2.6 | −29.8 |
| Algae on litter | D7 | 19.2 | 1.1 | −26.1 |
| Benthic algae | D7 | 15.7 | 1.0 | −19.5 |
| Floating algae | D7 | 24.2 | 1.8 | −28.9 |

**Overlap with the training data:** Morrison sites `A20`, `A56` (= STA34 Cell 3A, EAV/Typha) and
`D7` (= STA34 Cell 3B, SAV/Chara) are the **same sites** as in `PFLUX_veg_data.csv`, and the
biomass quadrats there were sampled **2018-05-07 / 05-09** (C3A) and **2018-04-30** (C3B) — i.e.
**contemporaneous** with Morrison's May 2018 sampling. `B7` is a SAV site present in the 2019 GPS
file but not in PFLUX. Reference sites `F4`, `U3` are in WCA 2A (no matching biomass).

**How to combine:**
1. **Carbon-fraction lookup** (`species → TOC %`) to (a) fill carbon fraction where `PFLUX.TC` is
   missing and (b) independently cross-check the measured `TC %`.
2. **Site-level join** on `Site Code` (+ May 2018) to attach Morrison `TOC %` / `δ13C` to the
   matching biomass quadrats.
3. **δ13C as a covariate / attribution check** for mixed-pixel EAV-vs-SAV/algae source
   discrimination.
4. Keep the POM/soil/floc/peri/trap rows as a **separate context table** — do not merge into the
   biomass target.

**Caveats:** (i) single season (May 2018), small n, no seasonal variability; (ii) `TOC %` is organic
C vs the biomass files' `TC %` (total C) — for plant tissue ≈ equal but reconcile before pooling;
(iii) Chara TOC here (14–16 %) is lower than PFLUX SAV `TC` (≈26 %) — a method/handling difference
to resolve before combining; (iv) reference-site rows have no biomass counterpart.

**Why carbon-per-dry-mass is present but dry mass (per area) is absent — by design, not an omission:**
- The study measures **composition** (a fingerprint for source attribution), not **quantity** (standing stock).
  Standing stock per unit area is irrelevant to a biomarker/source-tracking question.
- **`TOC %` is an intensive property** (a ratio, C per dry mass) — it is independent of how much tissue was
  collected and is obtainable from any small subsample. It is a by-product of the same CNS elemental
  analysis and is the basis for normalising every biomarker (amino acids µmol·gOC⁻¹, pigments µg·gOC⁻¹,
  lignin "equivalent of 5 mg ± 1 mg of OC").
- **Dry mass per area is an extensive property** — it requires delimiting a known ground area and
  harvesting *all* biomass inside it (the 0.25 m² quadrat protocol used by the biomass dataset), i.e. a
  completely different field design.
- The endmembers are **grab samples** of picked tissue (the supplement explicitly labels one a
  "Chara spp. **grab sample**"), so they have **no defined area → no g m⁻²**. The same intensive-only
  pattern holds for their water metrics: TSS and POC are normalised to water **volume** (mg L⁻¹), not area.
- Effort was bounded by the number of expensive biomarker / FT-ICR-MS analyses (authors note a limited
  number of samples and no seasonal coverage).
- **Net:** Morrison supplies the **conversion factor** (gC per g dry); the biomass dataset supplies the
  **extent** (g m⁻²). Carbon stock = biomass × TOC fraction — which is exactly how the two are combined.

## 10. OTHER GROUND-TRUTH ASSETS (GPS waypoints, photos, docs)

Everything in the two trees that is not a spreadsheet or a `.txt`:

**GPS waypoint databases (`.gdb`, Garmin MapSource format — header `MsRcf`; NOT ESRI geodatabases):**
- `Data/Data/STA34 Cell2A_2015_2018/2015 Wet Season/1st Monitoring/GPS Data File/2015-06.gdb`
- `…/2nd Monitoring/GPS Data File/2015-08.gdb`
- `…/2nd Monitoring/GPS Data File/STA-3-4_Wells.gdb`
- Contain **plot GPS waypoints (WGS84)**: `WMK1–WMK15` (= STA-3/4 Cell 2A cattail plots —
  coordinates match `STA34 WQ & Well Coordinates.csv` exactly), `WCt1–WCt20` (CT plots,
  ≈26.64–26.65 °N / 80.42–80.44 °W — **the STA-1W Cell 2A CT coordinates otherwise missing from the
  tabular files**), `WFR1–WFR25` (a Jan–Feb 2015 transect ≈26.395 °N), `WWell1–5` (wells),
  `W001–W004`, `WRamp`, plus recorded track logs.
- Not readable by GDAL; coordinates were extracted with a small int32‑semicircle parser and
  cross-checked against the WQ CSV (WMK values agree).

**Field photographs (74 `.JPG`):** named `PLOT_DATE_DIRECTION.JPG` (e.g. `CT10_2015-07-23_NW.JPG`,
`CT14_2015-07-24_SSW_with netting.JPG`). Per-plot canopy photos for STA-1W (CT1–20; Jul & Sep 2015)
and STA-3/4 (MK1–15; Jun & Aug 2015).

**Field datasheet scans (4 `.pdf`):** `2015-06`, `2015-07`, `2015-08`, `2015-09_Field Datasheets.pdf`
— the raw paper forms for each monitoring.

**Plots & levelogger map (1 `.pptx`):**
`STA34 Cell2A_2015_2018/STA34_Cell 2A Plots & Levelogger Locations.pptx` (single-slide location map).

**Study documentation (`.docx`):** `DataOne_Insitu Study_Information.docx` (study metadata/methods,
already summarised), `VI_App5C-_VegAssess_JK.docx` + `VI_App5C-_VegAssess_JK_MOP.update 070518.docx`
(vegetation-assessment protocol for the STA-2 flow-way study — EAV FW1 / SAV FW3; the design source
of the `PFLUX_veg_data.csv` sampling), `EAV_report_sept 2016.docx`, `FINAL_STA_Stoichiometry.docx`.

**Literature PDFs (3):** `Dombrowski_2023_STA_Veg_nutrient.pdf` — **the published paper for
`PFLUX_veg_data.csv`** (Ecological Engineering 195:107080; same cells/components, reports biomass
**kg m⁻²**, P/N/**C content (g kg⁻¹)**, storage (g m⁻²), and confirms the 0.25 m² quadrat);
`Julian2020_Article_UnderstandingStoichiometricMec (1).pdf` (Oecologia; STA-2 EAV/SAV nutrient
stoichiometry/homeostasis — companion to the same STA-2 data); and Morrison (2020) main + supp (Section 9).

*The `data biomass/data biomass/` tree is flat: 23 files — 16 `.xlsx` + 1 `.csv` (all mapped/read
above), 4 `.docx` (protocols/reports), 2 `.pdf` (literature, above). No GPS/photos/txt there.*

**LI-6400 photosynthesis raw exports (redundant formats):** 15 `.xls` + 15 extensionless HTML files
(the "cattail MM-DD-YY" files) + 2 `.txt` — all the same instrument config header + gas-exchange table.

---

---

*Generated from a full read of the two data trees — every `.xlsx` / `.csv`, the `.TXT` LAI/photosynthesis
files, the Garmin `.gdb` waypoint databases, the `.docx`/`.pptx` docs — plus the Morrison et al. (2020)
manuscript and supplementary PDFs. Environment: `pandas 3.0.6` + `openpyxl 3.1.5` (conda env `teros`);
PDFs via `pdftotext`; `.gdb` via a custom int32‑semicircle parser.*

