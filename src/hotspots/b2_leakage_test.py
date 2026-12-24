"""Replace every map after the origin with noise: no forecast may change. Positive control: the origin map itself must matter."""

import numpy as np
import pandas as pd
import hotspot as H

L = H.lst_stack()
rng = np.random.default_rng(1)
rows = []
for h, o in ((1, 2015), (1, 2021), (5, 2015)):
    i = o - H.YEARS[0]
    B = L.copy()
    B[i + 1 :] = np.where(np.isfinite(L[i + 1 :]), rng.normal(30, 9, L[i + 1 :].shape), np.nan)
    C = L.copy()
    C[i] = B[-1]
    fa, fb, fc = H.fields(L), H.fields(B), H.fields(C)
    for d in fa:
        a, b, c = (H.predict(*f[d], o, h) for f in (fa, fb, fc))
        for k in a:
            rows.append([d, h, o, k, np.nanmax(abs(a[k] - b[k])), np.nanmax(abs(a[k] - c[k]))])
r = pd.DataFrame(
    rows,
    columns=[
        "Definition",
        "h",
        "Origin",
        "Model",
        "Max change, future corrupted",
        "Max change, origin corrupted (control)",
    ],
)
r["Leakage-free"] = r.iloc[:, 4] < 1e-9
r.to_csv(H.RES / "leakage_test.csv", index=False)
print("leakage-free:", r["Leakage-free"].all(), len(r), "control moved:", (r.iloc[:, 5] > 1e-6).all())
