"""Accuracy tables, model choice (2008-2015) and tests on 2016-2025."""

import glob
import itertools
import numpy as np
import pandas as pd
import hotspot as H
from scipy import stats


def load():
    return pd.concat(map(pd.read_csv, sorted(glob.glob(str(H.RES / "bt_*.csv")))), ignore_index=True)


def tables():
    b = load()
    b["Set"] = np.where(b.Year < 2016, "choose", "test")
    m = ["Hit rate %", "Precision %", "F1", "IoU", "MCC", "PR-AUC", "ROC-AUC", "New-hotspot hit %", "Observed hot %"]
    g = b.groupby(["Definition", "h", "Set", "Model"])[m].mean().reset_index()
    ch, tests = [], []
    for (d, h), q in g.groupby(["Definition", "h"]):
        c = q[q.Set == "choose"].sort_values("F1", ascending=False).Model.iloc[0]
        ch.append([d, h, c])
        t = b[(b.Definition == d) & (b.h == h) & (b.Set == "test")].pivot(index="Year", columns="Model", values="F1")
        for r in t.columns.drop(c):
            x = t[c] - t[r]
            tests.append([d, h, c, r, x.mean(), int((x > 0).sum()), len(x), stats.wilcoxon(x).pvalue])
    return (
        b,
        g,
        pd.DataFrame(ch, columns=["Definition", "h", "Chosen on 2008-2015"]),
        pd.DataFrame(
            tests,
            columns=[
                "Definition",
                "h",
                "Chosen",
                "Compared with",
                "Mean F1 gain",
                "Years better",
                "Years",
                "Wilcoxon p",
            ],
        ),
    )


if __name__ == "__main__":
    pd.set_option("display.width", 250)
    b, g, c, t = tables()
    print(
        g[g.Set == "test"]
        .sort_values(["Definition", "h", "F1"], ascending=[1, 1, 0])
        .drop(columns="Set")
        .round(3)
        .to_string(index=False)
    )
    print(
        g[g.Set == "choose"]
        .sort_values(["Definition", "h", "F1"], ascending=[1, 1, 0])[["Definition", "h", "Model", "F1"]]
        .groupby(["Definition", "h"])
        .head(4)
        .round(4)
        .to_string(index=False)
    )
    print(c)
    print(t.round(3).to_string())
