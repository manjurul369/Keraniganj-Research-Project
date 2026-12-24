"""Hotspot history, calibration and the 2026 / 2030 hotspot maps."""

import numpy as np
import pandas as pd
import rasterio
import hotspot as H
from scipy import stats

M = "Gradient boosting"
L = H.lst_stack()
F = H.fields(L)
prof, _ = H.grid()
ok = np.isfinite(L[-1])
Y = np.array(H.YEARS)
out = {}


def tif(a, n, nod=-9999.0):
    p = {**prof, "count": 1, "dtype": "float32", "nodata": nod}
    with rasterio.open(H.RES / n, "w", **p) as w:
        w.write(np.where(np.isfinite(a) & ok, a, nod).astype("float32"), 1)


for d, tag in (("Gi* hot spot", "Gi"), ("Hottest 10%", "Top10")):
    S, HOT = F[d]
    o = 2025
    for h in (1, 5):
        p = H.predict(S, HOT, o, h, names=[M])[M]
        f = H.flag(p, H.expected_share(HOT, S, o, d))
        out[f"{tag}_p{o + h}"] = p
        out[f"{tag}_f{o + h}"] = f
        tif(p, f"{tag}_hotspot_probability_{o + h}.tif")
        tif(f * 1.0, f"{tag}_hotspot_{o + h}.tif")
G, HG = F["Gi* hot spot"]
early, late = HG[Y <= 2009].mean(0), HG[Y >= 2016].mean(0)  # 15 and 10 years
idx = np.argwhere(ok)
pv = np.ones(ok.shape)
sl = np.zeros(ok.shape)
for i, j in idx:
    x = G[:, i, j]
    m = np.isfinite(x)
    t = stats.kendalltau(Y[m], x[m])
    pv[i, j] = t.pvalue
    sl[i, j] = t.statistic
q = np.ones(ok.shape)
q[ok] = stats.false_discovery_control(pv[ok])
c = np.zeros(ok.shape, int)
c[(late >= 0.8) & (early >= 0.5)] = 1
c[(late >= 0.5) & (early < 0.2) & (q < 0.05) & (sl > 0)] = 2
c[(late < 0.2) & (early >= 0.5) & (q < 0.05) & (sl < 0)] = 3
c[(c == 0) & (late >= 0.2)] = 4
names = {1: "Persistent hot spot", 2: "New hot spot", 3: "Former hot spot", 4: "Occasional", 0: "Rarely hot"}
AR = H.cell_area()
hist = pd.DataFrame(
    [
        [
            names[k],
            int((c[ok] == k).sum()),
            AR[ok & (c == k)].sum(),
            100 * AR[ok & (c == k)].sum() / AR[ok].sum(),
            np.nanmean(out["Gi_p2026"][ok & (c == k)]),
        ]
        for k in (1, 2, 3, 4, 0)
    ],
    columns=["Class", "Cells", "Area km2", "Share %", "Mean 2026 probability"],
)
hist.to_csv(H.RES / "hotspot_history_classes.csv", index=False)
tif(c * 1.0, "Gi_hotspot_history_class.tif")
tif(100 * HG.mean(0), "Gi_hotspot_frequency_pct.tif")
yr = pd.DataFrame(
    {
        "Year": Y,
        "Gi* hot area km2": (HG * AR).sum((1, 2)),
        "Gi* hot share %": [100 * (x * AR).sum() / AR[np.isfinite(l)].sum() for x, l in zip(HG, L)],
        "Mean LST C": np.nanmean(L, (1, 2)),
        "Gi* hot-spot LST C": [np.nanmean(l[x]) for x, l in zip(HG, L)],
        "Threshold hottest 10% C": [np.nanquantile(l, 0.9) for l in L],
        "ERA5 air temp C": H.air_mean().values,
    }
)
yr["Hot spot minus rest C"] = [np.nanmean(l[x]) - np.nanmean(l[~x]) for x, l in zip(HG, L)]
yr.to_csv(H.RES / "hotspot_by_year.csv", index=False)
np.savez_compressed(H.RES / "maps_for_figures.npz", cls=c, freq=HG.mean(0), ok=ok, **out)
print(hist.round(2).to_string(index=False))
print(yr.round(2).to_string(index=False))
print({k: round((v * AR).sum(), 1) for k, v in out.items() if "_f" in k})
print("trend of hot area:", stats.kendalltau(Y, yr["Gi* hot area km2"]))
print("hot-rest trend:", stats.kendalltau(Y, yr["Hot spot minus rest C"]))
