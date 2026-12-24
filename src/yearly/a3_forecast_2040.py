"""Forecasts of LST, NDVI and NDBI for 2026-2040 with bands from tests at the same lead time (origins 2004-2024, only data up to the origin).
Leads are pooled in groups of five years; t quantile with (number of origins - 1) degrees of freedom, because errors from one origin are related."""

import numpy as np
import pandas as pd
import yearly_models as M
from scipy import stats

A = M.A
USE = {"LST": "Theil-Sen trend", "NDVI": "Long-term mean", "NDBI": "Combination"}
COMP = ["Naive (last value)", "Long-term mean", "Theil-Sen trend", "Combination", "Random forest"]
GR = {"1-5": range(1, 6), "6-10": range(6, 11), "11-15": range(11, 16)}
NEED = sorted(set(COMP + A.COMBO) - {"Combination"})


def run(s, h, names=NEED):
    P = {k: np.asarray(A.MODELS[k](s, h), float) for k in names}
    if all(k in P for k in A.COMBO):
        P["Combination"] = np.mean([P[k] for k in A.COMBO], 0)
    return P


if __name__ == "__main__":
    R = [
        [v, k, o, i + 1, s[o + i + 1], p[i], s[s.index <= o].mean()]
        for v in M.VARS
        for s in [M.load(v)]
        for o in range(2004, 2025)
        for h in [min(15, 2025 - o)]
        for k, p in run(s[s.index <= o], h).items()
        if k in COMP
        for i in range(h)
    ]
    b = pd.DataFrame(R, columns=["Variable", "Model", "Origin", "h", "Observed", "Predicted", "TrainMean"])
    b.to_csv(M.RES / "backtest_1_15_years.csv", index=False)
    b["Lead"] = b.h.map({h: g for g, r in GR.items() for h in r})
    b["e"] = b.Predicted - b.Observed
    a = (
        b.groupby(["Variable", "Lead", "Model"])
        .agg(
            Tests=("e", "size"),
            Origins=("Origin", "nunique"),
            MAE=("e", lambda e: e.abs().mean()),
            RMSE=("e", lambda e: np.sqrt((e**2).mean())),
            Bias=("e", "mean"),
        )
        .reset_index()
    )
    a["Used"] = [USE[v] == m for v, m in zip(a.Variable, a.Model)]
    a.to_csv(M.RES / "accuracy_1_15_years.csv", index=False)
    F = []
    for v, k in USE.items():
        w = 0
        p = run(M.load(v), 15)[k]
        for i, y in enumerate(range(2026, 2041)):
            q = a[(a.Variable == v) & (a.Model == k) & (a.Lead == next(g for g, r in GR.items() if i + 1 in r))].iloc[0]
            w = max(w, q.RMSE * stats.t.ppf(0.975, q.Origins - 1))  # a band never narrows with lead time
            F.append([v, k, y, p[i], p[i] - w, p[i] + w, w])
    F = pd.DataFrame(F, columns=["Variable", "Model", "Year", "Forecast", "Low 95%", "High 95%", "Half width"])
    F.to_csv(M.RES / "forecast_2026_2040.csv", index=False)
    old = pd.read_csv(M.RES / "forecast_2026_2030.csv")
    old["Model"] = old.Model.str.replace(" (reference)", "", regex=False)
    c = F.merge(old, on=["Variable", "Model", "Year"])
    assert len(c) == 15 and np.allclose(c.Forecast_x, c.Forecast_y)
    print("2026-2030 centre values equal the earlier forecasts")
    # leakage check: noise after the origin must not change any forecast
    rng = np.random.default_rng(0)
    worst = 0
    for v in M.VARS:
        s = M.load(v)
        for o in (2010, 2018):
            z = s.copy()
            z[z.index > o] = rng.normal(0, 100, (z.index > o).sum())
            x, y = run(s[s.index <= o], 5), run(z[z.index <= o], 5)
            worst = max(worst, *(abs(x[k] - y[k]).max() for k in x))
    print("largest change with noise after origin", worst)
    print(a.round(4).to_string())
    print(F.round(4).to_string())
