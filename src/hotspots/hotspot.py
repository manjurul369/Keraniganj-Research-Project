"""Hotspot definitions, features and leakage-free tests from the yearly LST and air-temperature maps.

Field Z  : LST anomaly inside one year, (pixel - area mean) / area SD. Uses that year only.
Hotspot A: hottest 10% of pixels in the year.   Hotspot B: Getis-Ord Gi* (3x3 cells), p < 0.05 after FDR.
Forecast : origin o = last year seen; target year = o + h. Features come from maps <= o; training targets are <= o.
"""

import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / d) for d in ("", "yearly", "hotspots", "causes")]
from paths import *
import os
import warnings
import numpy as np
import pandas as pd
import rasterio
from scipy import ndimage, stats
from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")
RES, FIG = RES_HOTSPOTS, FIG_HOTSPOTS
YEARS = list(range(1995, 2026))
TOP = 0.10
JOBS = max(1, (os.cpu_count() or 4) // 4)
VALID, TEST = range(2008, 2016), range(2016, 2026)  # choose the model on VALID, report it on TEST


def read(kind, y, band=1):
    f = (
        RASTER
        / ("LST" if kind == "lst" else "AirTemp")
        / (f"Keraniganj_Spring_LST_{y}.tif" if kind == "lst" else f"Keraniganj_ERA5Land_2mAirTemp_{y}.tif")
    )
    with rasterio.open(f) as r:
        a = r.read(band).astype(float)
        a[a == r.nodata] = np.nan
        return a


def cell_area(n=24, total=190.8235):
    """km2 of each 120 m cell that lies inside the upazila boundary (edge cells count in part). Sums to the true area."""
    import json
    from pyproj import Transformer
    from rasterio.features import rasterize

    p, _ = grid()
    T = Transformer.from_crs(4326, p["crs"], always_xy=True)
    g = json.load(open(BOUNDARY / "Keraniganj.geojson"))["features"][0]["geometry"]
    r = {"type": "Polygon", "coordinates": [[list(T.transform(*c[:2])) for c in q] for q in g["coordinates"]]}
    f = (
        rasterize([r], (p["height"] * n, p["width"] * n), transform=p["transform"] * rasterio.Affine.scale(1 / n))
        .reshape(p["height"], n, p["width"], n)
        .mean((1, 3))
    )
    return f * total / f.sum()


def lst_stack():
    return np.array([read("lst", y) for y in YEARS])


def air_mean():
    return pd.Series([np.nanmean(read("air", y)) for y in YEARS], YEARS)


def grid():
    with rasterio.open(RASTER / "LST" / "Keraniganj_Spring_LST_2025.tif") as r:
        return r.profile, r.bounds


def zmap(L):
    return np.array([(a - np.nanmean(a)) / np.nanstd(a) for a in L])


def gi_star(a):
    ok = np.isfinite(a)
    x = np.where(ok, a, 0)
    k = np.ones((3, 3))
    n = ok.sum()
    m = a[ok].mean()
    s = a[ok].std()
    w = ndimage.convolve(ok * 1.0, k, mode="constant")
    t = ndimage.convolve(x, k, mode="constant")
    g = (t - m * w) / (s * np.sqrt((n * w - w**2) / (n - 1)))
    g[~ok] = np.nan
    return g


def fdr_hot(g, alpha=0.05):
    ok = np.isfinite(g)
    p = 2 * stats.norm.sf(abs(g[ok]))
    o = np.sort(p)
    c = o <= alpha * np.arange(1, len(o) + 1) / len(o)
    cut = o[c].max() if c.any() else -1
    h = np.zeros(g.shape, bool)
    h[ok] = (p <= cut) & (g[ok] > 0)
    return h


def top_hot(z, q=TOP):
    h = np.zeros(z.shape, bool)
    ok = np.isfinite(z)
    h[ok] = z[ok] >= np.quantile(z[ok], 1 - q)
    return h


def fields(L):
    """(score, hot) stacks for both definitions."""
    Z = zmap(L)
    G = np.array([gi_star(a) for a in L])
    return {
        "Hottest 10%": (Z, np.array([top_hot(z) for z in Z])),
        "Gi* hot spot": (G, np.array([fdr_hot(g) for g in G])),
    }


FEATS = [
    "last",
    "mean 3 yr",
    "mean 5 yr",
    "mean all",
    "trend 10 yr",
    "SD",
    "hot share all",
    "hot share 5 yr",
    "neighbours last",
    "neighbours 5 yr",
]


def features(S, HOT, o):
    """From maps up to and including year o."""
    n = o - YEARS[0] + 1
    s = S[:n]
    h = np.where(np.isfinite(s), HOT[:n], np.nan)
    m5 = np.nanmean(s[-5:], 0)
    k = min(10, n)
    t = np.arange(k) - (k - 1) / 2
    f = np.where(np.isfinite(s[-k:]), s[-k:], np.nanmean(s[-k:], 0))

    def focal(a):
        ok = np.isfinite(a)
        w = ndimage.uniform_filter(ok * 1.0, 5, mode="constant")
        return np.where(
            ok, ndimage.uniform_filter(np.where(ok, a, 0), 5, mode="constant") / np.maximum(w, 1e-9), np.nan
        )

    last = np.where(np.isfinite(s[-1]), s[-1], m5)
    return np.stack(
        [
            last,
            np.nanmean(s[-3:], 0),
            m5,
            np.nanmean(s, 0),
            (f * t[:, None, None]).sum(0) / (t**2).sum(),
            np.nanstd(s, 0),
            np.nanmean(h, 0),
            np.nanmean(h[-5:], 0),
            focal(last),
            focal(m5),
        ],
        -1,
    )


BASE = {"Last year's map": 0, "5-year mean map": 2, "Long-term mean map": 3, "Past hotspot frequency": 6}


def models():
    return {
        "Logistic regression": make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=500)),
        "Random forest": RandomForestClassifier(
            200, min_samples_leaf=20, max_features="sqrt", n_jobs=JOBS, random_state=42
        ),
        "Gradient boosting": HistGradientBoostingClassifier(
            max_iter=150,
            learning_rate=0.05,
            max_leaf_nodes=15,
            min_samples_leaf=200,
            l2_regularization=1.0,
            random_state=42,
        ),
    }


def training(S, HOT, o, h, air=None, n=40000):
    """Rows for every past target year t <= o, with features from t-h. Never touches a map after o."""
    X, y = [], []
    for t in range(YEARS[0] + 4 + h, o + 1):
        F = features(S, HOT, t - h)
        ok = np.isfinite(S[t - YEARS[0]]) & np.isfinite(F).all(-1)
        f = F[ok]
        if air is not None:
            f = np.c_[f, np.full(len(f), air[t - h])]
        X.append(f)
        y.append(HOT[t - YEARS[0]][ok])
    X, y = np.concatenate(X), np.concatenate(y)
    i = np.random.default_rng(o).permutation(len(y))[:n]
    return X[i], y[i]


def predict(S, HOT, o, h, air=None, names=None):
    """Score maps (higher = more likely hot) for year o+h, for every model."""
    F = features(S, HOT, o)
    ok = np.isfinite(F).all(-1)
    out = {}
    if air is None:
        out = {k: np.where(ok, F[..., i], np.nan) for k, i in BASE.items()}
    f = F[ok] if air is None else np.c_[F[ok], np.full(ok.sum(), air[o])]
    X, y = training(S, HOT, o, h, air)
    for k, m in models().items():
        if names and k not in names:
            continue
        p = np.full(ok.shape, np.nan)
        p[ok] = m.fit(X, y).predict_proba(f)[:, 1]
        out[k + (" + air temp" if air is not None else "")] = p
    return out


def expected_share(HOT, S, o, d):
    """Area to flag: fixed 10%, or the mean Gi* hotspot share of the last 5 known years."""
    if d == "Hottest 10%":
        return TOP
    n = o - YEARS[0] + 1
    return float(np.mean([HOT[i].sum() / np.isfinite(S[i]).sum() for i in range(n - 5, n)]))


def flag(p, share, seed=0):
    ok = np.isfinite(p)
    h = np.zeros(p.shape, bool)
    v = p[ok] + np.random.default_rng(seed).uniform(0, 1e-9, ok.sum())  # random tie-break
    h[ok] = v >= np.quantile(v, 1 - share)
    return h


def evaluate(p, obs, share, prev):
    ok = np.isfinite(p) & np.isfinite(prev[0])
    o = obs[ok]
    f = flag(np.where(ok, p, np.nan), share)[ok]
    tp = (o & f).sum()
    fp, fn = (f & ~o).sum(), (o & ~f).sum()
    tn = (~o & ~f).sum()
    new = o & ~prev[1][ok]
    return {
        "Hit rate %": 100 * tp / (tp + fn),
        "Precision %": 100 * tp / (tp + fp),
        "F1": 2 * tp / (2 * tp + fp + fn),
        "IoU": tp / (tp + fp + fn),
        "MCC": (tp * tn - fp * fn) / np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)),
        "PR-AUC": average_precision_score(o, p[ok]),
        "ROC-AUC": roc_auc_score(o, p[ok]),
        "New-hotspot hit %": 100 * (f & new).sum() / max(new.sum(), 1),
        "Observed hot %": 100 * o.mean(),
    }


def backtest(d, h, years, use_air=False):
    S, HOT = fields(lst_stack())[d]
    air = air_mean() if use_air else None
    rows = []
    for y in years:
        o = y - h
        share = expected_share(HOT, S, o, d)
        i = y - YEARS[0]
        P = predict(S, HOT, o, h)
        if use_air:
            P = predict(S, HOT, o, h, air)
        for k, p in P.items():
            rows.append(
                {
                    "Definition": d,
                    "h": h,
                    "Year": y,
                    "Model": k,
                    **evaluate(p, HOT[i], share, (S[i], HOT[o - YEARS[0]])),
                }
            )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    import sys

    d, h, a = {"A": "Hottest 10%", "B": "Gi* hot spot"}[sys.argv[1]], int(sys.argv[2]), len(sys.argv) > 3
    yrs = [y for y in [*VALID, *TEST] if y - h >= YEARS[0] + 4 + h + 1]  # at least two past target years to train on
    backtest(d, h, yrs, a).to_csv(RES / f"bt_{sys.argv[1]}_{h}{'_air' if a else ''}.csv", index=False)
