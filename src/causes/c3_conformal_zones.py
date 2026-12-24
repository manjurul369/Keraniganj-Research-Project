"""Class-conditional (Mondrian) split conformal prediction. For year y the cut-offs come only from forecasts of 2008..y-1,
each of which was itself made one year ahead. Output per cell: hot only / clear (not hot only) / uncertain."""

from common import *

D = load()
S, HOT = H.fields(D["LST"])["Gi* hot spot"]
P = {int(k): v for k, v in np.load(RES / "prob_extra.npz").items()}


def cut(y, a, pooled=False):
    s1, s0 = [], []
    for t in range(2008, y):
        k = np.isfinite(P[t]) & np.isfinite(S[t - 1995])
        h = HOT[t - 1995][k]
        p = P[t][k]
        s1.append(1 - p[h])
        s0.append(p[~h])
    q = lambda s: np.quantile(np.concatenate(s), min(1, (1 - a) * (1 + 1 / sum(map(len, s)))), method="higher")
    if pooled:
        q1 = q0 = q([np.r_[u, v] for u, v in zip(s1, s0)])
        return q1, q0
    return q(s1), q(s0)


def sets(p, c):
    return (1 - p) <= c[0], p <= c[1]  # hot in set, not-hot in set


if __name__ == "__main__":
    rows = []
    for a in (0.01, 0.05, 0.1, 0.2):
        for pooled in (False, True):
            for y in range(2016, 2026):
                k = np.isfinite(P[y]) & np.isfinite(S[y - 1995])
                h = HOT[y - 1995][k]
                A, B = sets(P[y][k], cut(y, a, pooled))
                sh, sn, un = A & ~B, B & ~A, A == B
                w = AREA[k] / AREA[k].sum()
                rows.append(
                    {
                        "Method": "Pooled" if pooled else "Class-conditional",
                        "Target coverage %": 100 - 100 * a,
                        "Year": y,
                        "Coverage %": 100 * np.where(h, A, B).mean(),
                        "Coverage of hot cells %": 100 * A[h].mean(),
                        "Coverage of not-hot cells %": 100 * B[~h].mean(),
                        "Hot-only zone, % of area": 100 * w[sh].sum(),
                        "Clear zone, % of area": 100 * w[sn].sum(),
                        "Uncertain, % of area": 100 * w[un].sum(),
                        "Hot-only zone: % that were hot": 100 * h[sh].mean() if sh.any() else np.nan,
                        "Clear zone: % that were not hot": 100 * (~h[sn]).mean(),
                    }
                )
    t = pd.DataFrame(rows)
    t.to_csv(RES / "conformal_by_year.csv", index=False)
    m = t.groupby(["Method", "Target coverage %"]).mean().drop(columns="Year")
    m.to_csv(RES / "conformal_summary.csv")
    print(m.round(1).T.to_string())
    print(t[(t.Method == "Class-conditional") & (t["Target coverage %"] == 90)].round(1).iloc[:, 2:].to_string())
    for a in (0.01, 0.05, 0.1, 0.2):
        A, B = sets(P[2026], cut(2026, a))
        k = np.isfinite(P[2026])
        c = np.where(A & ~B, 3, np.where(B & ~A, 1, 2)).astype(float)
        c[~k] = np.nan
        print(
            2026,
            a,
            "cutoffs",
            np.round(cut(2026, a), 3),
            {
                n: (round(AREA[c == v].sum(), 1), round(100 * AREA[c == v].sum() / AREA[k].sum(), 1))
                for n, v in (("sure hot", 3), ("uncertain", 2), ("sure not", 1))
            },
        )
        save_tif(f"Conformal_2026_{round(100 - 100 * a)}pct.tif", c, 0, "uint8")
    save_tif("Hotspot_probability_2026_with_NDVI_NDBI_LULC.tif", P[2026])
