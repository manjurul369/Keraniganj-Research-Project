"""Run after the backtests: accuracy tables, honest selection, leakage test, 2026-2030 forecasts -> results/Yearly_results.xlsx"""

import pandas as pd
import numpy as np
import yearly_models as M

bt = pd.read_csv(M.RES / "backtest_time_series_models.csv")
ex = pd.read_csv(M.RES / "backtest_supplementary_models.csv")
b1 = pd.concat([bt[bt.h == 1], ex])
a1, a5 = M.accuracy(b1), M.accuracy(bt, range(1, 6))
cols = [
    "Rank",
    "Variable",
    "Model",
    "Type",
    "MAE",
    "RMSE",
    "MAPE %",
    "R2 (out-of-sample)",
    "R2 (vs test-years mean)",
    "Skill vs naive %",
    "n",
]
best1 = a1.groupby("Variable", observed=True).head(1)
best5 = a5.groupby("Variable", observed=True).head(1)
dmrows = []
for v in M.VARS:
    b = best1[best1.Variable == v].Model.iloc[0]
    for ref in ("Naive (last value)", "Long-term mean", "Sensor-era mean"):
        if ref != b:
            dmrows.append([v, b, ref, M.dm(pd.concat([bt, ex]), v, b, ref)])
dmt = pd.DataFrame(dmrows, columns=["Variable", "Best model", "Compared with", "Diebold-Mariano p"])
h, hh = M.honest_selection(b1)
fc = pd.concat(
    [M.forecast(best5[best5.Variable == v].Model.iloc[0], v, bt=bt) for v in M.VARS]
    + [M.forecast("Theil-Sen trend", "LST", bt=bt).assign(Model="Theil-Sen trend (reference)")]
)
fc["Role"] = np.where(fc.Model.str.contains("reference"), "Reference: long-term trend", "Best model, 1-5 years ahead")
lk = M.leakage_test()
with pd.ExcelWriter(M.RES / "Yearly_results.xlsx") as w:
    best = pd.concat([best1.assign(Horizon="1 year ahead"), best5.assign(Horizon="1-5 years ahead")])[
        ["Horizon"] + cols
    ]
    best.to_excel(w, sheet_name="Best model", index=False)
    a1.groupby("Variable", observed=True).head(5)[cols].to_excel(w, sheet_name="Top 5, 1 year", index=False)
    a5.groupby("Variable", observed=True).head(5)[cols].to_excel(w, sheet_name="Top 5, 1-5 years", index=False)
    a1[cols].to_excel(w, sheet_name="All models, 1 year", index=False)
    a5[cols].to_excel(w, sheet_name="All models, 1-5 years", index=False)
    a1[a1.Type == "Supplementary data"][cols].to_excel(w, sheet_name="Supplementary-data models", index=False)
    dmt.to_excel(w, sheet_name="Significance", index=False)
    hh.reset_index().to_excel(w, sheet_name="Honest selection", index=False)
    h.to_excel(w, sheet_name="Honest selection by year", index=False)
    fc.to_excel(w, sheet_name="Forecast 2026-2030", index=False)
    lk.to_excel(w, sheet_name="Leakage test", index=False)
    M.predictor_table().reset_index().to_excel(w, sheet_name="Predictors", index=False)
    for ws in w.book.worksheets:
        for c in ws.columns:
            ws.column_dimensions[c[0].column_letter].width = min(45, max(9, max(len(str(x.value)) for x in c) + 2))
        for row in ws.iter_rows(min_row=2):
            for x in row:
                if isinstance(x.value, float):
                    x.number_format = "0.0000"
a1.to_csv(M.RES / "accuracy_1_year.csv", index=False)
a5.to_csv(M.RES / "accuracy_1_5_years.csv", index=False)
fc.to_csv(M.RES / "forecast_2026_2030.csv", index=False)
print(best.round(4).to_string(index=False))
print(dmt.round(3))
print(hh[["MAE", "RMSE", "R2 (out-of-sample)"]].round(4))
print(fc.round(4).to_string(index=False))
print("leakage-free:", lk["Leakage-free"].all(), len(lk), lk["Max change in forecast"].max())
