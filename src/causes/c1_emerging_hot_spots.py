"""Emerging hot spot analysis: space-time Gi* + Mann-Kendall, with the standard (Esri) pattern rules at p < 0.05.
LST is standardised inside each year first, so a warm or cloudy year cannot create a pattern."""

from common import *
from scipy import stats

D = load()
Z = H.zmap(D["LST"])
ok = np.isfinite(D["LST"]).mean(0) > 0.9


def st_gi(Z, back=1):
    x = np.where(np.isfinite(Z), Z, 0)
    f = np.isfinite(Z) * 1.0
    k = np.ones((back + 1, 3, 3))
    org = (0 if back == 0 else 0, 0, 0)
    pad = lambda a: np.concatenate([np.zeros((back,) + a.shape[1:]), a])

    def s(a):
        p = np.array([ndimage.convolve(b, np.ones((3, 3)), mode="constant") for b in pad(a)])
        return sum(p[back - j : len(p) - j] for j in range(back + 1))

    n = f.sum()
    m = x.sum() / n
    sd = np.sqrt((x**2).sum() / n - m**2)
    w, t = s(f), s(x)
    g = (t - m * w) / (sd * np.sqrt((n * w - w**2) / (n - 1)))
    g[~np.isfinite(Z)] = np.nan
    return g


def fdr(p, a=0.05):
    v = np.sort(p[np.isfinite(p)])
    c = v <= a * np.arange(1, len(v) + 1) / len(v)
    return p <= (v[c].max() if c.any() else -1)


def mk(G):
    n = len(G)
    S = sum(np.sign(G[i + 1 :] - G[i]).sum(0) for i in range(n - 1))
    v = n * (n - 1) * (2 * n + 5) / 18
    z = np.where(S > 0, S - 1, np.where(S < 0, S + 1, 0)) / np.sqrt(v)
    return z, 2 * stats.norm.sf(abs(z))


def classify(Z):
    G = st_gi(Z)
    G = np.where(np.isfinite(G), G, np.nanmean(G, 0))
    p = 2 * stats.norm.sf(abs(G))
    sig = fdr(np.where(ok, p, np.nan))
    hot, cold = sig & (G > 0), sig & (G < 0)
    z, pt = mk(G)
    tr = fdr(np.where(ok, pt, np.nan))
    up, dn = tr & (z > 0), tr & (z < 0)
    out = np.full(ok.shape, "No pattern", object)
    for nm, a, b, inc, dec in (("hot spot", hot, cold, up, dn), ("cold spot", cold, hot, dn, up)):
        n = len(a)
        sh = a.mean(0)
        last = a[-1]
        run = np.cumprod(a[::-1], 0).sum(0)
        only = a.sum(0) == run
        big = sh >= 0.9
        for lab, c in (
            ("Sporadic", last & ~big & ~b.any(0)),
            ("Oscillating", last & ~big & b[:-1].any(0)),
            ("Consecutive", last & only & (run >= 2) & ~big),
            ("New", last & (a.sum(0) == 1)),
            ("Historical", big & ~last),
            ("Persistent", big & last),
            ("Intensifying", big & last & inc),
            ("Diminishing", big & last & dec),
        ):
            out[c] = f"{lab} {nm}"
    out[~ok] = ""
    return out, G, hot, cold, z, tr


if __name__ == "__main__":
    C, G, hot, cold, z, tr = classify(Z)
    C24, *_ = classify(Z[:-1])
    n = ok.sum()
    t = pd.Series(C[ok]).value_counts().rename("Cells").to_frame()
    t["Area km2"] = [AREA[ok & (C == k)].sum() for k in t.index]
    t["Share %"] = 100 * t["Area km2"] / AREA[ok].sum()
    late = D["LST"][-10:] - np.nanmean(D["LST"][-10:], (1, 2))[:, None, None]
    la = np.nanmean(late, 0)
    t["LST vs area mean 2016-25 (C)"] = [la[C == k].mean() for k in t.index]
    t["Share % if record ended 2024"] = [100 * (C24[ok] == k).mean() for k in t.index]
    t.index.name = "Pattern"
    t.to_csv(RES / "ehsa_patterns.csv")
    print(t.round(2).to_string())
    print(
        "same class when 2025 dropped",
        (C[ok] == C24[ok]).mean().round(3),
        "hot family kept",
        ((np.char.find(C24[ok].astype(str), "hot spot") >= 0)[np.char.find(C[ok].astype(str), "hot spot") >= 0])
        .mean()
        .round(3),
    )
    print("trend up", (tr & (z > 0))[ok].mean().round(3), "down", (tr & (z < 0))[ok].mean().round(3))
    names = sorted(set(C[ok]))
    pd.Series(names, range(1, len(names) + 1), name="Pattern").rename_axis("Code").to_csv(RES / "ehsa_codes.csv")
    save_tif(
        "EHSA_pattern_code.tif",
        np.where(ok, np.vectorize(lambda s: names.index(s) + 1 if s else 0)(C), np.nan),
        0,
        "uint8",
    )
    save_tif("EHSA_trend_z.tif", np.where(ok, z, np.nan))
    np.savez_compressed(RES / "ehsa.npz", C=C.astype(str), z=z, tr=tr, hot=hot, ok=ok)
