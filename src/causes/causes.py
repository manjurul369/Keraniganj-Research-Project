"""What goes with heat, and with NEW heat.
levels : LST anomaly (3-yr mean around each LULC year) from land cover, NDVI, NDBI. XGBoost, spatial block CV, exact TreeSHAP.
change : 2016-25 minus 1995-2009 LST anomaly from changes in NDVI, NDBI, land cover. XGBoost + SHAP, OLS and GWR."""

from common import *
import xgboost as xgb
from sklearn.model_selection import GroupKFold
from sklearn.metrics import r2_score, mean_absolute_error
from scipy.spatial import cKDTree

D = load()
an = lambda a: a - np.nanmean(a, (1, 2))[:, None, None]
LA, NV, NB = an(D["LST"]), an(D["NDVI"]), an(D["NDBI"])
ix = lambda a, b: slice(a - 1995, b - 1994)
BL = blocks(LA.shape[1:])
near = lambda y: ix(max(1995, y - 1), min(2025, y + 1))
COV = ["Built-up", "Bare soil", "Vegetation", "Water"]  # agriculture = reference


def level_table(nbr=True):
    out = []
    for y in LY:
        d = {"LST": np.nanmean(LA[near(y)], 0), "NDVI": np.nanmean(NV[near(y)], 0), "NDBI": np.nanmean(NB[near(y)], 0)}
        for k in COV:
            d[f"{k} %"] = D[f"{k}_{y}"]
            d[f"{k} % within 300 m"] = focal(D[f"{k}_{y}"], 5)
        r, c = np.indices(BL.shape)
        t = pd.DataFrame({k: v.ravel() for k, v in d.items()})
        t["Year"], t["block"], t["r"], t["c"] = y, BL.ravel(), r.ravel(), c.ravel()
        out.append(t.dropna())
    return pd.concat(out, ignore_index=True)


def change_table():
    m = lambda a, s: np.nanmean(a[s], 0)
    e, l = ix(1995, 2009), ix(2016, 2025)
    d = {"LST": m(LA, l) - m(LA, e), "NDVI change": m(NV, l) - m(NV, e), "NDBI change": m(NB, l) - m(NB, e)}
    for k in COV:
        d[f"{k} change"] = (D[f"{k}_2015"] + D[f"{k}_2025"] - D[f"{k}_1995"] - D[f"{k}_2005"]) / 2
    r, c = np.indices(BL.shape)
    t = pd.DataFrame({k: v.ravel() for k, v in d.items()})
    t["block"], t["r"], t["c"] = BL.ravel(), r.ravel(), c.ravel()
    return t.dropna().reset_index(drop=True)


XP = dict(
    n_estimators=300,
    learning_rate=0.05,
    max_depth=5,
    min_child_weight=30,
    subsample=0.7,
    colsample_bytree=0.7,
    reg_lambda=5,
    n_jobs=6,
    random_state=42,
)


def cv(X, y, g):
    p = np.zeros(len(y))
    for a, b in GroupKFold(5).split(X, y, g):
        p[b] = xgb.XGBRegressor(**XP).fit(X.iloc[a], y.iloc[a]).predict(X.iloc[b])
    return r2_score(y, p), mean_absolute_error(y, p)


def shap(X, y):
    m = xgb.XGBRegressor(**XP).fit(X, y)
    s = m.get_booster().predict(xgb.DMatrix(X), pred_contribs=True)
    assert np.allclose(s.sum(1), m.predict(X), atol=1e-2)
    return m, s[:, :-1]


def moran(e, r, c):
    M = np.full(BL.shape, np.nan)
    M[r, c] = e - e.mean()
    f = np.isfinite(M)
    x = np.where(f, M, 0)
    k = np.ones((3, 3))
    k[1, 1] = 0
    return (
        (x * ndimage.convolve(x, k, mode="constant"))[f].sum()
        / ndimage.convolve(f * 1.0, k, mode="constant")[f].sum()
        / x[f].var()
    )


def gwr(X, y, xy, k, chunk=500):
    """Adaptive bisquare GWR. Returns local coefficients, fitted, trace(S), AICc and local condition numbers."""
    n = len(y)
    A = np.c_[np.ones(n), X]
    d, i = cKDTree(xy).query(xy, k + 1)
    B = np.zeros((n, A.shape[1]))
    h = np.zeros(n)
    cn = np.zeros(n)
    for s in range(0, n, chunk):
        j = i[s : s + chunk]
        w = (1 - (d[s : s + chunk] / d[s : s + chunk, -1:]) ** 2) ** 2
        a = A[j]
        aw = a * w[..., None]
        G = np.einsum("nkp,nkq->npq", aw, a)
        I = np.linalg.pinv(G)
        B[s : s + chunk] = np.einsum("npq,nkq,nk->np", I, aw, y[j])
        a0 = A[s : s + chunk]
        h[s : s + chunk] = np.einsum("np,npq,nq->n", a0, I, a0)
        sc = np.sqrt(np.einsum("npp->np", G))
        cn[s : s + chunk] = np.sqrt(np.linalg.cond(G / sc[:, :, None] / sc[:, None, :]))
    f = (A * B).sum(1)
    tr = h.sum()
    s2 = ((y - f) ** 2).sum() / n
    return B, f, tr, n * np.log(s2) + n * np.log(2 * np.pi) + n * (n + tr) / (n - 2 - tr), cn


if __name__ == "__main__":
    out = {}
    T = level_table()
    sets = {
        "NDVI + NDBI only": ["NDVI", "NDBI"],
        "Land cover only": [c for c in T if "%" in c],
        "All": ["NDVI", "NDBI"] + [c for c in T if "%" in c],
    }
    perf = [
        {
            "Question": "Where is it hot (4 LULC years)",
            "Inputs": k,
            **dict(zip(("Spatial CV R2", "Spatial CV MAE C"), cv(T[v], T.LST, T.block))),
        }
        for k, v in sets.items()
    ]
    X = T[sets["All"]]
    m, s = shap(X, T.LST)
    lv = pd.DataFrame(
        {
            "Factor": X.columns,
            "Mean |SHAP| C": abs(s).mean(0),
            "Direction (corr)": [np.corrcoef(X.iloc[:, j], s[:, j])[0, 1] for j in range(X.shape[1])],
        }
    ).sort_values("Mean |SHAP| C", ascending=False)
    C = change_table()
    cf = [c for c in C if "change" in c]
    v2 = {"NDVI + NDBI change": cf[:2], "Land cover change": cf[2:], "All": cf}
    perf += [
        {
            "Question": "Where did it get hotter",
            "Inputs": k,
            **dict(zip(("Spatial CV R2", "Spatial CV MAE C"), cv(C[v], C.LST, C.block))),
        }
        for k, v in v2.items()
    ]
    m2, s2 = shap(C[cf], C.LST)
    hist = np.load(RES_HOTSPOTS / "maps_for_figures.npz")
    H2 = rasterio.open(RES_HOTSPOTS / "Gi_hotspot_history_class.tif").read(1)[C.r, C.c]
    ch = pd.DataFrame(
        {
            "Factor": cf,
            "Mean |SHAP| C": abs(s2).mean(0),
            "Direction (corr)": [np.corrcoef(C[f], s2[:, j])[0, 1] for j, f in enumerate(cf)],
        }
    )
    for v in np.unique(H2):
        ch[f"Mean SHAP, history code {v}"] = s2[H2 == v].mean(0)
    ch = ch.sort_values("Mean |SHAP| C", ascending=False)
    perf = pd.DataFrame(perf)
    for n, t in (("shap_levels", lv), ("shap_change", ch), ("explain_accuracy", perf)):
        t.to_csv(RES / f"{n}.csv", index=False)
        print(t.round(3).to_string(), "\n")
    print("history codes", {int(v): int((H2 == v).sum()) for v in np.unique(H2)})
    print(C.assign(h=H2).groupby("h")[["LST"] + cf].mean().round(3).to_string())
    np.savez_compressed(
        RES / "shap_values.npz",
        Xl=X.values,
        Sl=s,
        nl=np.array(X.columns),
        Xc=C[cf].values,
        Sc=s2,
        nc=np.array(cf),
        r=C.r,
        c=C.c,
        h=H2,
    )
    # GWR on standardised predictors
    g = ["NDVI change", "Built-up change", "Bare soil change", "Water change"]
    Zs = ((C[g] - C[g].mean()) / C[g].std()).values
    xy = np.c_[C.c, C.r] * 120.0
    y = C.LST.values
    A = np.c_[np.ones(len(y)), Zs]
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    e = y - A @ b
    n = len(y)
    p = A.shape[1]
    aic0 = n * np.log((e**2).mean()) + n * np.log(2 * np.pi) + n * (n + p) / (n - 2 - p)
    R = [
        {
            "Model": "OLS",
            "Neighbours": n,
            "R2": r2_score(y, A @ b),
            "AICc": aic0,
            "Moran I of residuals": moran(e, C.r, C.c),
        }
    ]
    best = None
    print("GWR check: huge flat bandwidth ~ OLS", "VIF", np.diag(np.linalg.inv(np.corrcoef(Zs.T))).round(2))
    for k in (60, 100, 200, 400, 800):
        B, f, tr, a, cn = gwr(Zs, y, xy, k)
        R.append(
            {
                "Model": "GWR",
                "Neighbours": k,
                "R2": r2_score(y, f),
                "AICc": a,
                "Moran I of residuals": moran(y - f, C.r, C.c),
                "Effective parameters": tr,
                "Median cond. no.": np.median(cn),
                "% cells cond.>30": 100 * (cn > 30).mean(),
            }
        )
        if k == 200:
            best = (
                a,
                k,
                B,
                cn,
            )  # AICc always prefers the smallest window (overfits); 200 cells keeps coefficients stable
    R = pd.DataFrame(R)
    R.to_csv(RES / "gwr_fit.csv", index=False)
    print(R.round(3).to_string())
    B = best[2]
    q = pd.DataFrame(
        {
            "Factor (per 1 SD)": g,
            "1 SD": C[g].std().values,
            "OLS": b[1:],
            "GWR median": np.median(B[:, 1:], 0),
            "GWR 10%": np.quantile(B[:, 1:], 0.1, 0),
            "GWR 90%": np.quantile(B[:, 1:], 0.9, 0),
            "% cells warming effect": 100 * (B[:, 1:] > 0).mean(0),
        }
    )
    q.to_csv(RES / "gwr_coefficients.csv", index=False)
    print(q.round(3).to_string())
    np.savez_compressed(RES / "gwr.npz", B=B, r=C.r, c=C.c, names=np.array(g))
