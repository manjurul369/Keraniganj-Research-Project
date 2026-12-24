"""Further statistics reported in the article: land-cover change, error-adjusted areas, LST by class, trends and CO2."""

import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / d) for d in ("", "yearly", "hotspots", "causes")]
from paths import *
from common import *
import openpyxl
from scipy import stats

OUT = RES_ARTICLE
D = load()
LST = D["LST"]
AN = LST - np.nanmean(LST, (1, 2))[:, None, None]
K = list(CLASS)
BL = blocks(LST.shape[1:])
rng = np.random.default_rng(42)


def boot(v, g, f=np.mean, n=1000):
    ub = np.unique(g)
    s = {b: v[g == b] for b in ub}
    r = [f(np.concatenate([s[b] for b in rng.choice(ub, len(ub))])) for _ in range(n)]
    return np.quantile(r, [0.025, 0.975])


# 1 from-to matrix, 30 m pixels
R = {y: lulc_raw(y)[0] for y in LY}
a, b = R[1995], R[2025]
k = np.isfinite(a) & np.isfinite(b)
M = np.array([[((a == CLASS[i]) & (b == CLASS[j]))[k].sum() for j in K] for i in K])
area = 190.8235
T = pd.DataFrame(M / M.sum() * area, K, K)
T.index.name = "1995 (rows) to 2025 (columns), km2"
T.to_csv(OUT / "transition_1995_2025_km2.csv")
print(T.round(2))
print("built 2025 from %", (100 * T["Built-up"] / T["Built-up"].sum()).round(1).to_dict())
# 2 error-adjusted areas (Olofsson et al. 2014) from the confusion matrices
A = pd.read_csv(LANDCOVER / "LULC_area_1995_2025.csv")
names = ["Waterbody", "Built-up Land", "Agricultural land/normal vegetation", "Vegetation", "Bare Soil"]
CM = {
    1995: [[13, 0, 0, 1, 0], [0, 0, 0, 0, 2], [1, 0, 23, 4, 6], [4, 0, 4, 5, 0], [1, 0, 7, 3, 34]],
    2005: [[10, 0, 0, 0, 0], [0, 1, 0, 1, 0], [0, 0, 11, 3, 3], [2, 0, 2, 16, 1], [1, 3, 5, 3, 42]],
    2015: [[26, 0, 0, 0, 0], [0, 18, 0, 1, 5], [0, 0, 27, 2, 0], [0, 0, 0, 32, 0], [0, 3, 4, 1, 35]],
    2025: [[8, 0, 0, 4, 0], [0, 12, 0, 2, 4], [0, 0, 39, 4, 12], [0, 1, 0, 17, 0], [0, 0, 0, 0, 19]],
}
rows = []
for y in LY:
    c = np.array(CM[y], float)
    m = c.sum(0)
    W = np.array([A[(A.year == y) & (A["class"] == n)].area_km2.item() for n in names])
    w = W / W.sum()
    p = np.divide(c, m, out=np.zeros_like(c), where=m > 0)
    est = p @ w
    se = np.sqrt((np.where(m > 1, w**2 * p * (1 - p) / np.maximum(m - 1, 1), 0)).sum(1))
    for i, n in enumerate(names):
        rows.append([y, n, W[i], est[i] * W.sum(), 1.96 * se[i] * W.sum()])
E = pd.DataFrame(rows, columns=["Year", "Class", "Mapped km2", "Error-adjusted km2", "+/- 95% km2"])
E.to_csv(OUT / "error_adjusted_area.csv", index=False)
print(E.round(1).to_string())
# 3 LST by class (cells at least 80% one class)
rows = []
for y in LY:
    for n in K:
        s = (D[f"{n}_{y}"] >= 80) & np.isfinite(LST[y - 1995])
        v = LST[y - 1995][s]
        q = AN[y - 1995][s]
        lo, hi = boot(q, BL[s]) if len(np.unique(BL[s])) > 2 else (np.nan, np.nan)
        rows.append([y, n, s.sum(), v.mean(), q.mean(), lo, hi])
C = pd.DataFrame(rows, columns=["Year", "Class", "Cells", "LST C", "Anomaly C", "low", "high"])
C.to_csv(OUT / "lst_by_class.csv", index=False)
print(C.round(2).to_string())
# 4 conversion effect: change in anomaly (2023-25 minus 1995-97)
ch = np.nanmean(AN[-3:], 0) - np.nanmean(AN[:3], 0)
farm = lambda y: D[f"Agriculture_{y}"] + D[f"Vegetation_{y}"]
F = (farm(1995) >= 70) & np.isfinite(ch)
G = {
    "Stayed farmland/vegetation": F & (farm(2025) >= 70),
    "Became built-up": F & (D["Built-up_2025"] >= 70),
    "Became bare soil": F & (D["Bare soil_2025"] >= 70),
}
base = ch[G["Stayed farmland/vegetation"]].mean()
rows = []
for n, s in G.items():
    lo, hi = boot(ch[s], BL[s])
    rows.append([n, s.sum(), AREA[s].sum(), ch[s].mean(), lo, hi, ch[s].mean() - base])
V = pd.DataFrame(
    rows, columns=["Path 1995-2025", "Cells", "km2", "Change in LST anomaly C", "low", "high", "Relative to stayed C"]
)
ub = np.unique(BL[F])
dd = {n: [] for n in list(G)[1:]}
for _ in range(1000):
    w = np.bincount(rng.integers(0, len(ub), len(ub)), minlength=len(ub))
    W = np.zeros(BL.shape)
    W[F] = w[np.searchsorted(ub, BL[F])]
    m = lambda s: (ch[s] * W[s]).sum() / max(W[s].sum(), 1e-9)
    for n in dd:
        dd[n].append(m(G[n]) - m(G["Stayed farmland/vegetation"]))
V["rel low"] = [np.nan] + [np.quantile(v, 0.025) for v in dd.values()]
V["rel high"] = [np.nan] + [np.quantile(v, 0.975) for v in dd.values()]
V.to_csv(OUT / "conversion_effect.csv", index=False)
print(V.round(2).to_string())
# 5 within-year spatial correlations and hot tails
Z = H.zmap(LST)
rows = []
for i, y in enumerate(YEARS):
    s = np.isfinite(LST[i]) & np.isfinite(D["NDVI"][i])
    rows.append(
        [
            y,
            np.corrcoef(LST[i][s], D["NDVI"][i][s])[0, 1],
            np.corrcoef(LST[i][s], D["NDBI"][i][s])[0, 1],
            100 * (Z[i][s] > 1).mean(),
            100 * (Z[i][s] > 2).mean(),
        ]
    )
Y = pd.DataFrame(rows, columns=["Year", "r LST-NDVI", "r LST-NDBI", "% area > +1 SD", "% area > +2 SD"])
Y.to_csv(OUT / "within_year.csv", index=False)
print(Y.describe().round(2))
print("by era", Y.groupby(Y.Year >= 2013).mean().round(2))
# 6 yearly trends
m = pd.read_csv(YEARLY / "master-data.csv").set_index("Year")
rows = []
for v in ("LST", "NDVI", "NDBI"):
    for lab, s in (
        ("1995-2025", m[v]),
        ("without 2000", m[v].drop(2000)),
        ("1995-2012", m[v].loc[:2012]),
        ("2013-2025", m[v].loc[2013:]),
    ):
        t = stats.kendalltau(s.index, s)
        q = stats.theilslopes(s, s.index)
        rows.append([v, lab, len(s), s.mean(), 10 * q[0], 10 * q[2], 10 * q[3], t.statistic, t.pvalue])
t = pd.DataFrame(
    rows, columns=["Variable", "Period", "n", "Mean", "Sen slope per decade", "low", "high", "Kendall tau", "p"]
)
t.to_csv(OUT / "trends.csv", index=False)
print(t.round(4).to_string())
# 6b air temperature: ERA5-Land March-May mean of every year (main), and at image time (March-April scenes, 24 years) as a check
S5 = H.air_mean().rename("AirTemp")
S5.index.name = "Year"
S5.round(4).to_csv(OUT / "AirTemp_MarMay.csv")
IT = pd.read_csv(YEARLY / "AirTemp_MarApr.csv").set_index("Year").iloc[:, 0]
rows = []
for lab, c in (
    ("March-May mean, 1995-2025", S5),
    ("March-May mean, same 24 years", S5[IT.index]),
    ("At image time, 24 years", IT),
):
    j = m.LST.reindex(c.index)
    r = stats.pearsonr(c, j)
    res = j - np.polyval(np.polyfit(c, j, 1), c)
    for v, s in (("LST", j), ("Air temperature", c), ("LST after air temperature", res)):
        t = stats.kendalltau(s.index, s)
        q = stats.theilslopes(s, s.index)
        rows.append([lab, v, len(s), 10 * q[0], 10 * q[2], 10 * q[3], t.statistic, t.pvalue, r.statistic, r.pvalue])
w = pd.DataFrame(
    rows,
    columns=[
        "Air temperature data",
        "Series",
        "n",
        "Sen slope per decade",
        "low",
        "high",
        "tau",
        "p",
        "r LST-Ta",
        "p of r",
    ],
)
w.to_csv(OUT / "trend_with_air_temperature.csv", index=False)
print(w.round(3).to_string())
# 7 CO2: areas x factors, with area error only
fac = {
    "Waterbody": -0.1676,
    "Built-up Land": 2.6454,
    "Agricultural land/normal vegetation": 0.1810,
    "Vegetation": -0.2352,
    "Bare Soil": -0.1825,
}
tab = {
    "Waterbody": -0.0459,
    "Built-up Land": 0.0724,
    "Agricultural land/normal vegetation": 0.0497,
    "Vegetation": -0.0645,
    "Bare Soil": -0.0005,
}
rows = []
for y in LY:
    e = E[E.Year == y]
    f = e.Class.map(fac).values
    g = e.Class.map(tab).values * 44 / 12
    sim = rng.normal(e["Error-adjusted km2"].values, e["+/- 95% km2"].values / 1.96, (20000, 5))
    rows.append(
        [
            y,
            (e["Mapped km2"] * f).sum(),
            (e["Error-adjusted km2"] * f).sum(),
            *np.quantile(sim @ f, [0.025, 0.975]),
            (e["Mapped km2"] * g).sum(),
            (e["Error-adjusted km2"] * g).sum(),
            *np.quantile(sim @ g, [0.025, 0.975]),
        ]
    )
co = pd.DataFrame(
    rows,
    columns=[
        "Year",
        "Recalculated factors, mapped area",
        "Recalculated, error-adjusted area",
        "low",
        "high",
        "Old Table 2 coefficients, mapped area",
        "Old Table 2, error-adjusted",
        "low2",
        "high2",
    ],
)
co.to_csv(OUT / "co2_uncertainty.csv", index=False)
print(co.round(2).to_string())
