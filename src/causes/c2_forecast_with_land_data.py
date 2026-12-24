"""One-year-ahead Gi* hot spot probabilities, 2008-2026, without and with NDVI/NDBI/LULC known at the origin year."""

from common import *
from sklearn.ensemble import HistGradientBoostingClassifier

D = load()
S, HOT = H.fields(D["LST"])["Gi* hot spot"]


def extra(D, o):
    n = o - YEARS[0] + 1
    out = []
    for v in ("NDVI", "NDBI"):
        z = H.zmap(D[v][:n])
        m = np.nanmean(z[-3:], 0)
        out += [z[-1], m, focal(m, 5), m - np.nanmean(z[-8:-5] if n >= 8 else z[:1], 0)]
    y = max(v for v in LY if v <= o)
    for k in ("Built-up", "Bare soil", "Vegetation", "Water"):
        out += [D[f"{k}_{y}"], focal(D[f"{k}_{y}"], 5)]
    return np.stack(out, -1)


def forecast(D, S, HOT, y, use):
    o = y - 1
    F = lambda q: np.concatenate([H.features(S, HOT, q)] + ([extra(D, q)] if use else []), -1)
    X, Y = [], []
    for t in range(YEARS[0] + 5, o + 1):
        f = F(t - 1)
        k = np.isfinite(S[t - YEARS[0]]) & np.isfinite(f[..., :10]).all(-1)
        X.append(f[k])
        Y.append(HOT[t - YEARS[0]][k])
    X, Y = np.concatenate(X), np.concatenate(Y)
    i = np.random.default_rng(o).permutation(len(Y))[:40000]
    f = F(o)
    k = np.isfinite(f[..., :10]).all(-1)
    p = np.full(k.shape, np.nan)
    p[k] = H.models()["Gradient boosting"].fit(X[i], Y[i]).predict_proba(f[k])[:, 1]
    return p


if __name__ == "__main__":
    use = sys.argv[1] == "extra"
    P = {}
    rows = []
    for y in range(2008, 2027):
        p = forecast(D, S, HOT, y, use)
        P[str(y)] = p
        if y < 2026:
            rows.append(
                {
                    "Year": y,
                    "Inputs": "LST + NDVI, NDBI, LULC" if use else "LST only",
                    **H.evaluate(
                        p, HOT[y - 1995], H.expected_share(HOT, S, y - 1, "Gi* hot spot"), (S[y - 1995], HOT[y - 1996])
                    ),
                }
            )
    np.savez_compressed(RES / f"prob_{sys.argv[1]}.npz", **P)
    pd.DataFrame(rows).to_csv(RES / f"forecast_{sys.argv[1]}.csv", index=False)
    # leakage: replace every map after the origin with noise, forecasts must not move
    bad = 0
    for y in (2012, 2016, 2021, 2025):
        E = {k: v.copy() for k, v in D.items()}
        r = np.random.default_rng(y)
        n = y - 1995
        for v in ("LST", "NDVI", "NDBI"):
            E[v][n:] = np.where(np.isfinite(E[v][n:]), r.normal(0, 5, E[v][n:].shape), np.nan)
        for q in LY:
            if q >= y:
                for k in CLASS:
                    E[f"{k}_{q}"] = np.where(np.isfinite(E[f"{k}_{q}"]), r.uniform(0, 100, E[f"{k}_{q}"].shape), np.nan)
        S2, H2 = H.fields(E["LST"])["Gi* hot spot"]
        bad += not np.allclose(forecast(E, S2, H2, y, use), P[str(y)], equal_nan=True)
    print(sys.argv[1], "leakage failures", bad, "of 4")
