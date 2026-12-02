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
