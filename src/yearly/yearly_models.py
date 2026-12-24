"""Yearly forecasting of LST, NDVI and NDBI: supplementary-data models, scores, honest selection, forecasts and leakage test.

Every forecast uses only years up to its origin (rolling origin, 2015-2024, 1-5 years ahead).
Supplementary data are used only where their value is known before the forecast year.
"""

import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / d) for d in ("", "yearly", "hotspots", "causes")]
from paths import *
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import RidgeCV
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import time_series_models as A

warnings.filterwarnings("ignore")
RES, FIG = RES_YEARLY, FIG_YEARLY
VARS, load = A.VARS, A.load


def master():
    return pd.read_csv(YEARLY / "master-data.csv").set_index("Year")


# ------------------------------------------------------------------ supplementary predictors
def known_at(series, years):
    """Value of the most recent observation at or before each year (no interpolation, which would use later maps)."""
    s = series.dropna()
    return pd.Series([s[s.index <= y].iloc[-1] if (s.index <= y).any() else np.nan for y in years], index=years)


def oni_raw():
    o = pd.read_csv(YEARLY / "ENSO_ONI_1994_2025.csv")
    return o.pivot(index="year", columns="season", values="anomaly_C")


def predictor_table(m=None, oni=None):
    """Row y holds only information available before the March-May season of year y."""
    m = master() if m is None else m
    oni = oni_raw() if oni is None else oni
    yrs = range(1995, 2026)
    X = m[VARS].reindex(yrs).copy()
    for v in VARS:
        X[f"{v} last year"] = X[v].shift(1)
    X["ENSO (Oct-Dec, previous year)"] = oni["OND"].reindex([y - 1 for y in yrs]).values
    X["Built-up % (latest map)"] = known_at(m["LULC_BuiltUp_pct"], [y - 1 for y in yrs]).values
    X["Vegetation % (latest map)"] = known_at(m["LULC_Vegetation_pct"], [y - 1 for y in yrs]).values
    X["CO2 (latest map)"] = known_at(m["CO2"], [y - 1 for y in yrs]).values
    X["year"] = X.index
    X["Landsat 8/9 era"] = (X.index >= A.SENSOR_CHANGE) * 1.0
    return X


LAG = ["LST last year", "NDVI last year", "NDBI last year"]
EXOG_SPECS = {  # fixed before testing; every one is reported
    "Trend + ENSO": ["year", "ENSO (Oct-Dec, previous year)"],
    "Trend + land cover": ["year", "Built-up % (latest map)", "Vegetation % (latest map)"],
    "Trend + CO2": ["year", "CO2 (latest map)"],
    "Trend + last year's values": ["year"] + LAG,
    "Trend + land cover + ENSO": [
        "year",
        "Built-up % (latest map)",
        "Vegetation % (latest map)",
        "ENSO (Oct-Dec, previous year)",
    ],
    "All supplementary": [
        "year",
        "Built-up % (latest map)",
        "Vegetation % (latest map)",
        "CO2 (latest map)",
        "ENSO (Oct-Dec, previous year)",
    ]
    + LAG,
}
FAMILIES = {
    "ridge": lambda: make_pipeline(StandardScaler(), RidgeCV(np.logspace(-2, 3, 11))),
    "random forest": lambda: RandomForestRegressor(300, min_samples_leaf=3, random_state=42, n_jobs=-1),
}


def exog_backtest(X=None, origins=None):
    X = predictor_table() if X is None else X
    rows = []
    for v in VARS:
        for o in origins or A.ORIGINS:
            y = o + 1
            if y not in X.index:
                continue
            tr = X.loc[X.index <= o]
            for name, cols in EXOG_SPECS.items():
                c = cols + (["Landsat 8/9 era"] if v != "LST" else [])
                t2 = tr.dropna(subset=c + [v])
                for fam, mk in FAMILIES.items():
                    p = float(mk().fit(t2[c], t2[v]).predict(X.loc[[y], c])[0])
                    rows.append([v, f"{name} ({fam})", o, 1, y, X.loc[y, v], p, tr[v].mean()])
    return pd.DataFrame(
        rows, columns=["Variable", "Model", "Origin", "h", "Year", "Observed", "Predicted", "TrainMean"]
    )


# ------------------------------------------------------------------ scoring
def score(g):
    e = g.Observed - g.Predicted
    return pd.Series(
        {
            "n": len(g),
            "MAE": e.abs().mean(),
            "RMSE": np.sqrt((e**2).mean()),
            "MAPE %": (e / g.Observed).abs().mean() * 100,
            "Bias": -e.mean(),
            "R2 (out-of-sample)": 1 - (e**2).sum() / ((g.Observed - g.TrainMean) ** 2).sum(),
            "R2 (vs test-years mean)": 1 - (e**2).sum() / ((g.Observed - g.Observed.mean()) ** 2).sum(),
        }
    )


def family(m):
    if "(" in m and any(k in m for k in EXOG_SPECS):
        return "Supplementary data"
    return A.FAMILY.get(m, "Statistical")


def accuracy(bt, hs=(1,)):
    q = bt[bt.h.isin(hs)]
    a = q.groupby(["Variable", "Model"]).apply(score).reset_index()
    a.insert(2, "Type", a.Model.map(family))
    naive = a[a.Model == "Naive (last value)"].set_index("Variable").RMSE
    a["Skill vs naive %"] = (1 - a.RMSE / a.Variable.map(naive)) * 100
    a["Variable"] = pd.Categorical(a.Variable, VARS)
    a = a.sort_values(["Variable", "RMSE"]).reset_index(drop=True)
    a.insert(0, "Rank", a.groupby("Variable", observed=True).cumcount() + 1)
    return a


def dm(bt, v, m1, m2, h=1):
    q = bt[(bt.Variable == v) & (bt.h == h)]
    e = lambda m: q[q.Model == m].set_index("Year").pipe(lambda d: d.Observed - d.Predicted)
    d = (e(m1) ** 2 - e(m2) ** 2).dropna().values
    n = len(d)
    t = d.mean() / np.sqrt(d.var(ddof=0) / n) * np.sqrt((n - 1) / n)
    return 2 * stats.t.sf(abs(t), n - 1)


def honest_selection(bt, start=2018):
    """Each year, use the model with the lowest error in earlier test years only."""
    rows = []
    for v in VARS:
        q = bt[(bt.Variable == v) & (bt.h == 1)]
        for y in sorted(q.Year.unique()):
            if y < start:
                continue
            past = q[q.Year < y]
            m = past.assign(e=(past.Observed - past.Predicted) ** 2).groupby("Model").e.mean().idxmin()
            r = q[(q.Year == y) & (q.Model == m)].iloc[0]
            rows.append([v, y, m, r.Observed, r.Predicted, r.TrainMean])
    h = pd.DataFrame(rows, columns=["Variable", "Year", "Chosen model", "Observed", "Predicted", "TrainMean"])
    return h, h.groupby("Variable").apply(score).reindex(VARS)


# ------------------------------------------------------------------ final forecast
def forecast(model, v, years=range(2026, 2031), bt=None):
    s = load(v)
    h = len(years)
    if model in A.MODELS:
        f = np.asarray(A.MODELS[model](s, h), float)
    elif model == "Combination":
        f = np.mean([A.MODELS[k](s, h) for k in A.COMBO], 0)
    else:
        raise ValueError(model)
    # prediction interval from this model's own backtest errors at each horizon (empirical, leakage-free)
    e = bt[(bt.Variable == v) & (bt.Model == model)].assign(e=lambda d: d.Observed - d.Predicted)
    lo, hi = [], []
    for k in range(1, h + 1):
        ek = e[e.h == k].e.values
        sd = np.sqrt((ek**2).mean())  # errors of this model at exactly k years ahead
        q = stats.t.ppf(0.975, len(ek) - 1)
        lo.append(-q * sd)
        hi.append(q * sd)
    return pd.DataFrame(
        {
            "Variable": v,
            "Model": model,
            "Year": list(years),
            "Forecast": f,
            "Low 95%": f + np.array(lo),
            "High 95%": f + np.array(hi),
        }
    )


# ------------------------------------------------------------------ leakage test
def leakage_test(origins=(2016, 2020), seed=0):
    """Replace every value after the origin with random numbers; no forecast may change."""
    rng = np.random.default_rng(seed)
    rows = []
    for o in origins:

        def bad(var, o=o):
            s = load(var).copy()
            f = s.index > o
            s[f] = rng.normal(0, 100, f.sum())
            return s

        c = A.backtest(origins=[o])
        b = A.backtest(origins=[o], loader=bad)
        m = c.merge(b, on=["Variable", "Model", "h", "Year"], suffixes=("", " bad"))
        for (v, k), g in m.groupby(["Variable", "Model"]):
            rows.append(["Time-series models", v, o, k, (g.Predicted - g["Predicted bad"]).abs().max()])
        # corrupt the raw sources after the origin (all variables, land cover, CO2, ENSO), then rebuild predictors
        mb = master().copy()
        f = mb.index > o
        mb.loc[f] = rng.normal(0, 100, (f.sum(), mb.shape[1]))
        ob = oni_raw().copy()
        f = ob.index > o
        ob.loc[f] = rng.normal(0, 100, (f.sum(), ob.shape[1]))
        X, Xb = predictor_table(), predictor_table(mb, ob)
        Xb[VARS] = X[VARS]  # the target column itself is only used for training rows <= origin and for scoring
        c = exog_backtest(X, [o])
        b = exog_backtest(Xb, [o])
        m = c.merge(b, on=["Variable", "Model", "Year"], suffixes=("", " bad"))
        for (v, k), g in m.groupby(["Variable", "Model"]):
            rows.append(["Supplementary-data models", v, o, k, (g.Predicted - g["Predicted bad"]).abs().max()])
    r = pd.DataFrame(rows, columns=["Test", "Variable", "Origin", "Model", "Max change in forecast"])
    r["Leakage-free"] = r["Max change in forecast"] < 1e-9
    return r
