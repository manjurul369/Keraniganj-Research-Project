# Which file gives which table or figure

All paths are inside `results/`. The files are created when the code is run. They are not in the repository.
Numbers follow the manuscript of 28 December 2026.

## Main text

| Item | Content | Step | File |
|---|---|---|---|
| Table 1 | Data used | – | `data/README.md` |
| Table 2 | Yearly LST, NDVI and NDBI | input | `data/yearly/LST_annual_MarMay_1995_2025.csv`, `NDVI_NDBI_MarMay_1995_2025.csv` |
| Table 3 | Area of each land-cover class | input, d1 | `data/landcover/LULC_area_1995_2025.csv`, `article/error_adjusted_area.csv` |
| Table 4 | Descriptive statistics | input, d1 | calculated from Tables 2 and 3; trends in `article/trends.csv` |
| Table 5 | Accuracy of the land-cover maps | input | `data/landcover/LULC_accuracy_*.csv` |
| Table 6 | Accuracy of yearly forecasts | a2 | `yearly/accuracy_1_year.csv`, `yearly/accuracy_1_5_years.csv`, `yearly/Yearly_results.xlsx` |
| Table 7 | Observed and predicted values to 2040 | a1, a3 | `yearly/backtest_*_models.csv`, `yearly/forecast_2026_2040.csv` |
| Table 8 | Accuracy of hot spot forecasts | b1, b5 | `hotspots/bt_B_1.csv`, `hotspots/Hotspot_results.xlsx` |
| Table 9 | Effect of greening | c5 | `causes/cooling_scenarios.csv`, `causes/landcover_effects.csv` |
| Fig. 1 | Study area | – | made in GIS software |
| Fig. 2 | Workflow | d3 | `article/figures/Figure_2` |
| Fig. 3 | Land-cover change | d2 | `article/figures/Figure_3` |
| Fig. 4 | Yearly means and forecasts | d2 | `article/figures/Figure_4` |
| Fig. 5 | Hot spots | d2 | `article/figures/Figure_5` |
| Fig. 6 | Causes of heat | d2 | `article/figures/Figure_6` |
| Fig. 7 | Cooling scenarios | d2 | `article/figures/Figure_7` |

## Supplement

| Item | Content | Step | File |
|---|---|---|---|
| Table S1 | Sensors, scenes and dates | input | `data/yearly/LST_annual_MarMay_1995_2025.csv` |
| Tables S2, S3, S8 | Classes, training pixels and confusion matrices of the land-cover maps | – | `gee/01_Keraniganj_LULC_Classification.js` |
| Table S4 | Forecast error by lead time | a3 | `yearly/accuracy_1_15_years.csv` |
| Table S5 | CO2 estimate | d1 | `article/co2_uncertainty.csv` |
| Table S6 | Land-cover change matrix | d1 | `article/transition_1995_2025_km2.csv` |
| Table S7 | Mapped and error-adjusted areas | d1 | `article/error_adjusted_area.csv` |
| Table S9 | Trends | d1 | `article/trends.csv`, `article/trend_with_air_temperature.csv` |
| Table S10 | All yearly models | a2 | `yearly/accuracy_1_year.csv`, `yearly/accuracy_1_5_years.csv` |
| Table S11 | Emerging hot spots | c1 | `causes/ehsa_patterns.csv` |
| Table S12 | All hot spot forecasts | b1, b5 | `hotspots/bt_*.csv`, `hotspots/Hotspot_results.xlsx` |
| Table S13 | Conformal zones | c3 | `causes/conformal_summary.csv`, `causes/conformal_by_year.csv` |
| Table S14 | Land cover by hot spot history | c5 | `causes/landcover_by_history.csv` |
| Table S15 | Explanatory models | c4 | `causes/explain_accuracy.csv`, `causes/shap_*.csv`, `causes/gwr_*.csv` |
| Table S16 | Built-up change and warming | c7 | `causes/builtup_curve.csv` |
| Table S17 | All scenarios and test | c5, c6 | `causes/cooling_scenarios.csv`, `causes/landcover_effects.csv`, `causes/scenario_holdout.csv` |
| Fig. S1 | Hot spot area and reliability | d4 | `article/figures/Figure_S1` |
