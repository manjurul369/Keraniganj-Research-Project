"""Why the built-up SHAP curve (Fig. 6b) falls where built-up land grows. The full model also contains NDVI and NDBI, which already carry most of
the heat of new buildings, so its built-up curve shows only what is left. The same model with land cover alone gives the total association."""

from causes import *

C = change_table()
cf = [c for c in C if "change" in c]
lc = cf[2:]
_, a = shap(C[cf], C.LST)
_, b = shap(C[lc], C.LST)
k = "Built-up change"
t = pd.DataFrame(
    {
        "Observed change in LST anomaly C": C.LST,
        "SHAP built-up, full model C": a[:, cf.index(k)],
        "SHAP built-up, land-cover-only model C": b[:, lc.index(k)],
        "SHAP NDBI, full model C": a[:, cf.index("NDBI change")],
        "NDBI change": C["NDBI change"],
        "NDVI change": C["NDVI change"],
    }
)
g = t.groupby(pd.cut(C[k], np.arange(-85, 90, 10)), observed=True)
r = g.mean()
r.insert(0, "Cells", g.size())
r.insert(0, "Built-up change, % of cell (bin centre)", [i.mid for i in r.index])
r.to_csv(RES / "builtup_curve.csv", index=False)
print(r.round(3).to_string())
s = pd.DataFrame(
    {
        "Item": [
            "r, built-up change and NDBI change",
            "r, built-up change and LST change",
            "r, NDBI change and LST change",
            "Mean |SHAP| built-up, land-cover-only model C",
            "Cells that lost at least 5 points of built-up land",
            "Their mean change in LST anomaly C",
            "% of cells with a loss of 5 points or more",
        ],
        "Value": [
            C[k].corr(C["NDBI change"]),
            C[k].corr(C.LST),
            C["NDBI change"].corr(C.LST),
            abs(b[:, lc.index(k)]).mean(),
            (C[k] <= -5).sum(),
            C.LST[C[k] <= -5].mean(),
            100 * (C[k] <= -5).mean(),
        ],
    }
)
s.to_csv(RES / "builtup_curve_summary.csv", index=False)
print(s.round(3).to_string())
