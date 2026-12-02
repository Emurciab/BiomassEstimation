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
