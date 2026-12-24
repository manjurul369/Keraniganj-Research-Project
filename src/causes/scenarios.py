"""Cooling scenarios from 2025 land cover. Two estimates of the land-cover effect:
 (1) same-cell change: fixed effects for cell and year, 4 LULC years, 2 km block bootstrap;  (2) XGBoost on land cover, all cells.
Associations, not proof of cause. Agriculture is the reference class."""

from causes import *

T = level_table()
own = [f"{k} %" for k in COV]
nb = [f"{k} % within 300 m" for k in COV]
V = own + nb
T["id"] = T.r * 1000 + T.c
T = T[T.groupby("id").id.transform("size") == 4]


def twoway(t, cols):
    a = t[cols]
    return a - a.groupby(t.id).transform("mean") - a.groupby(t.Year).transform("mean") + a.mean()


W = twoway(T, V + ["LST"])
g = T.block.values
ub = np.unique(g)
XX = np.array([W[V].values[g == b].T @ W[V].values[g == b] for b in ub])
XY = np.array([W[V].values[g == b].T @ W.LST.values[g == b] for b in ub])
beta = np.linalg.solve(XX.sum(0), XY.sum(0))
rng = np.random.default_rng(42)
BS = []
for _ in range(1000):
    i = rng.integers(0, len(ub), len(ub))
    BS.append(np.linalg.solve(XX[i].sum(0), XY[i].sum(0)))
BS = np.array(BS)
xgbm = xgb.XGBRegressor(**XP).fit(T[V], T.LST)


def tot(b, k):
    return 0 if k == "Agriculture" else b[..., COV.index(k)] + b[..., 4 + COV.index(k)]


base = {k: D[f"{k}_2025"].copy() for k in CLASS}
A0 = np.nanmean(LA[ix(2024, 2025)], 0)
ok = np.isfinite(A0) & np.isfinite(sum(base.values()))
hot = rasterio.open(RES_HOTSPOTS / "Gi_hotspot_2026.tif").read(1) == 1
hot &= ok


def Xof(L):
    return np.stack([L[k] for k in COV] + [focal(L[k], 5) for k in COV], -1)


X0 = Xof(base)
p0 = xgbm.predict(X0[ok])
m, s, n = A0[ok].mean(), A0[ok].std(), ok.sum()
kern = np.ones((3, 3))
w = ndimage.convolve(ok * 1.0, kern, mode="constant")


def gi(a):
    t = ndimage.convolve(np.where(ok, a, 0), kern, mode="constant")
    return np.where(ok, (t - m * w) / (s * np.sqrt((n * w - w**2) / (n - 1))), np.nan)


G0 = gi(A0)
h0 = H.fdr_hot(G0)
gc = G0[h0].min()
h0 = G0 >= gc  # hot cut-off frozen at today's level


def move(frm, to, frac, where):
    L = {k: v.copy() for k, v in base.items()}
    for f in frm:
        d = np.where(where, L[f] * frac, 0)
        L[f] = L[f] - d
        L[to] = L[to] + d
    return L


def rand_mask(area, src, seed):
    r = np.random.default_rng(seed)
    c = np.argwhere(ok & ~hot & (base[src] > 5))
    r.shuffle(c)
    cum = np.cumsum((base[src] * AREA)[c[:, 0], c[:, 1]])
    k = np.searchsorted(cum, area) + 1
    M = np.zeros(ok.shape, bool)
    M[tuple(c[:k].T)] = True
    return M


both = lambda a, b: (lambda L, M: {k: L[k] + M[k] - base[k] for k in CLASS})(
    move(["Bare soil"], "Vegetation", a, hot), move(["Built-up"], "Vegetation", b, hot)
)
half = 0.5 * (base["Bare soil"] * AREA)[hot].sum()
S = {
    "1. Green 25% of bare soil in hot spots": move(["Bare soil"], "Vegetation", 0.25, hot),
    "2. Green 50% of bare soil in hot spots": move(["Bare soil"], "Vegetation", 0.5, hot),
    "3. Green 20% of built-up land in hot spots": move(["Built-up"], "Vegetation", 0.2, hot),
    "4. Scenarios 2 and 3 together": both(0.5, 0.2),
    "5. Water on 10% of bare soil in hot spots": move(["Bare soil"], "Water", 0.1, hot),
    "6. Same green area as 2, placed at random outside hot spots": move(
        ["Bare soil"], "Vegetation", 0.5, rand_mask(2 * half, "Bare soil", 1)
    ),
    "7. No action: 50% of bare soil in hot spots is built on": move(["Bare soil"], "Built-up", 0.5, hot),
}
if __name__ == "__main__":
    q = lambda x: (np.quantile(x, 0.025), np.quantile(x, 0.975))
    e = []
    for a, b in (
        ("Bare soil", "Vegetation"),
        ("Built-up", "Vegetation"),
        ("Bare soil", "Water"),
        ("Bare soil", "Agriculture"),
        ("Bare soil", "Built-up"),
    ):
        x = 10 * (tot(BS, b) - tot(BS, a)) / 1
        lo, hi = q(x)
        c = {k: v.copy() for k, v in base.items()}
        d = np.where(ok, np.minimum(10, c[a]), 0)
        c[a] -= d
        c[b] += d
        sel = ok & (base[a] >= 10) & hot
        z = np.full(ok.shape, np.nan)
        z[ok] = xgbm.predict(Xof(c)[ok]) - p0
        e.append(
            {
                "10 points of area from": a,
                "to": b,
                "Same-cell estimate C": 10 * (tot(beta, b) - tot(beta, a)),
                "95% low": lo,
                "95% high": hi,
                "XGBoost C": z[sel].mean(),
            }
        )
    e = pd.DataFrame(e)
    e.to_csv(RES / "landcover_effects.csv", index=False)
    print(e.round(3).to_string())
    print(dict(zip(V, beta.round(4))))
    print("within R2", 1 - ((W.LST - W[V] @ beta) ** 2).sum() / (W.LST**2).sum(), "blocks", len(ub))
    rows = []
    maps = {}
    print(
        "hot cells",
        AREA[hot].sum(),
        "km2; land cover in hot",
        {k: round(np.nanmean(v[hot]), 1) for k, v in base.items()},
        "baseline hot now",
        AREA[h0].sum(),
    )
    for k, L in S.items():
        X = Xof(L)
        dX = np.where(ok[..., None], X - X0, 0)
        f = dX @ beta
        x = np.zeros(ok.shape)
        x[ok] = xgbm.predict(X[ok]) - p0
        bs = dX[hot].mean(0) @ BS.T
        lo, hi = q(bs)
        ch = sum((np.abs(L[c] - base[c]) * AREA)[ok].sum() for c in CLASS) / 2 / 100
        maps[k] = f
        rows.append(
            {
                "Scenario": k,
                "Land changed km2": ch,
                "LST change in hot spots C (same-cell)": f[hot].mean(),
                "95% low": lo,
                "95% high": hi,
                "LST change in hot spots C (XGBoost)": x[hot].mean(),
                "LST change, all Keraniganj C (same-cell)": f[ok].mean(),
                "Hot area now km2": AREA[h0].sum(),
                "Hot area after km2 (same-cell)": AREA[gi(A0 + f) >= gc].sum(),
                "Hot area after km2 (XGBoost)": AREA[gi(A0 + x) >= gc].sum(),
            }
        )
    R = pd.DataFrame(rows)
    R.to_csv(RES / "cooling_scenarios.csv", index=False)
    print(R.round(2).T.to_string())
    np.savez_compressed(
        RES / "scenario_maps.npz", hot=hot, ok=ok, **{f"s{i + 1}": v for i, v in enumerate(maps.values())}
    )
    save_tif("Cooling_scenario4_LST_change.tif", np.where(ok, maps["4. Scenarios 2 and 3 together"], np.nan))
    # what new hot spots were and became
    hc = rasterio.open(RES_HOTSPOTS / "Gi_hotspot_history_class.tif").read(1)
    t = pd.DataFrame(
        {
            f"{n} {y}": {k: np.nanmean(D[f"{k}_{y}"][(hc == v) & ok]) for k in CLASS}
            for n, v in (("New", 2), ("Persistent", 1), ("Former", 3), ("Rarely hot", 0))
            for y in LY
        }
    )
    t.index.name = "Land cover %"
    t.to_csv(RES / "landcover_by_history.csv")
    print(t.round(1).T.to_string())
    nw = (hc == 2) & ok
    dom = lambda y: np.array(list(CLASS))[np.stack([D[f"{k}_{y}"] for k in CLASS]).argmax(0)[nw]]
    ct = 100 * pd.crosstab(dom(1995), dom(2025), normalize="all")
    ct.index.name = "Main cover 1995 (rows) to 2025 (columns), % of new hot spots"
    ct.to_csv(RES / "new_hotspot_transitions.csv")
    print(ct.round(1).to_string())
