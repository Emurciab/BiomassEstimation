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
