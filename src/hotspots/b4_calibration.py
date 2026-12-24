"""Are the predicted probabilities right? One-year-ahead Gi* forecasts, test years."""

import numpy as np
import pandas as pd
import hotspot as H

S, HOT = H.fields(H.lst_stack())["Gi* hot spot"]
P, O, keep = [], [], {}
for y in H.TEST:
    p = H.predict(S, HOT, y - 1, 1, names=["Gradient boosting"])["Gradient boosting"]
    k = np.isfinite(p) & np.isfinite(S[y - 1995])
    P.append(p[k])
    O.append(HOT[y - 1995][k])
    keep[str(y)] = p
P, O = np.concatenate(P), np.concatenate(O)
b = np.minimum((P * 10).astype(int), 9)
r = (
    pd.DataFrame({"b": b, "Predicted": P, "Observed": O})
    .groupby("b")
    .agg(Predicted=("Predicted", "mean"), Observed=("Observed", "mean"), Cells=("Observed", "size"))
    .reset_index(drop=True)
)
r.to_csv(H.RES / "calibration.csv", index=False)
np.savez_compressed(H.RES / "test_forecasts.npz", **keep)
print(r.round(3))
print("Brier", ((P - O) ** 2).mean(), "climatology", ((O.mean() - O) ** 2).mean())
