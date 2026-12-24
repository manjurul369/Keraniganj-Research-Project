# Workflow

`python run_all.py --list` prints the same steps with their dependencies.

```mermaid
flowchart LR
    D[data/] --> A[A Yearly means<br>src/yearly]
    D --> B[B Hot spots<br>src/hotspots]
    D --> C[C Causes and cooling<br>src/causes]
    B -->|2026 hot spots<br>hot spot history| C
    A --> F[D Article statistics and figures<br>src/article]
    B --> F
    C --> F
```

## Preparation

| Step | Script | Purpose |
|---|---|---|
| a0 | `preparation/ndvi_ndbi_yearly_means.py` | Area-weighted yearly NDVI and NDBI means from the 30 m maps, compared with `data/yearly/` |

## A. Yearly means

| Step | Script | Purpose |
|---|---|---|
| – | `yearly/time_series_models.py` | The 16 time-series models, their combination and the rolling-origin backtest |
| – | `yearly/yearly_models.py` | Models with extra predictors, scores, forecasts and the leakage test |
| a1 | `yearly/a1_backtests.py` | Tests all models for origins 2015–2024 |
| a2 | `yearly/a2_accuracy_and_forecast.py` | Accuracy tables, model chosen in advance, leakage test, forecast 2026–2030 |
| a3 | `yearly/a3_forecast_2040.py` | Forecast 2026–2040. The bands come from tests at the same lead time, up to 15 years |
| a4 | `yearly/a4_figures.py` | Extra figures |

## B. Hot spots

| Step | Script | Purpose |
|---|---|---|
| b1 | `hotspots/hotspot.py A\|B 1\|5 [air]` | Definitions, features, models and tests. A: hottest 10% of cells; B: Gi\* hot spots. 1 or 5: years ahead. `air`: adds air temperature |
| b2 | `hotspots/b2_leakage_test.py` | Later maps are replaced with noise. As a control, the last permitted map is changed too |
| b3 | `hotspots/b3_maps_2026_2030.py` | Forecast maps for 2026 and 2030, hot spot history and yearly areas |
| b4 | `hotspots/b4_calibration.py` | Checks the forecast probabilities |
| b5 | `hotspots/b5_figures_and_tables.py` | Extra figures and `Hotspot_results.xlsx` |

A hot spot is a 120 m cell with a Getis-Ord Gi\* value (3 × 3 cells) that is significantly high at p < 0.05 after
false discovery rate correction. Areas count only the part of each cell inside the boundary.

## C. Causes and cooling

| Step | Script | Purpose |
|---|---|---|
| – | `causes/common.py` | Puts all maps on the 120 m LST grid |
| c1 | `causes/c1_emerging_hot_spots.py` | Emerging hot spot types: space-time Gi\* and the Mann–Kendall trend |
| c2 | `causes/c2_forecast_with_land_data.py base\|extra` | One-year forecasts without and with NDVI, NDBI and land cover, with a leakage test |
| c3 | `causes/c3_conformal_zones.py` | Conformal prediction: hot, clear or uncertain |
| c4 | `causes/causes.py` | XGBoost with SHAP, 2 km spatial-block cross-validation, ordinary and geographically weighted regression |
| c5 | `causes/scenarios.py` | Land-cover effects from cells that changed, and cooling scenarios |
| c6 | `causes/c6_scenario_holdout.py` | Scenario models fitted up to 2015 and tested on the 2015–2025 change |
| c7 | `causes/c7_builtup_curve.py` | Built-up effect with and without NDVI and NDBI in the model |
| c8 | `causes/c8_figures_and_tables.py` | Extra figures and `Advanced_results.xlsx` |

## D. Article

| Step | Script | Purpose |
|---|---|---|
| d1 | `article/d1_article_statistics.py` | Land-cover change, error-adjusted areas, LST by class, conversion effect, trends, CO2 |
| d2 | `article/article_figures.py [3 4 5 6 7]` | Figures 3–7 |
| d3 | `article/figure2_workflow.py` | Figure 2 |
| d4 | `article/figureS1.py` | Figure S1 |
