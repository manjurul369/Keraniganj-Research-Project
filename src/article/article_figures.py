"""Article figures 3-7. Run: article_figures.py [3|4|5|6|7]. Drawn 10 in wide, printed at 6.5 in, so 14 pt prints near 9 pt."""

import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / d) for d in ("", "yearly", "hotspots", "causes")]
from paths import *
import matplotlib

matplotlib.use("Agg")
from common import *
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, TwoSlopeNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from pyproj import Transformer

OUT, EX, HS = FIG_ARTICLE, RES_ARTICLE, RES_HOTSPOTS
B, O, A, INK, MUT, G = "#1f6fd0", "#e8590c", "#0a8f6c", "#191919", "#555555", "#e3e3e3"
plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 14,
        "axes.titlesize": 15,
        "axes.labelsize": 14,
        "xtick.labelsize": 13,
        "ytick.labelsize": 13,
        "legend.fontsize": 13,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.edgecolor": INK,
        "axes.linewidth": 1,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.08,
        "pdf.fonttype": 42,
    }
)
LC = {
    "Water": "#2f7fe0",
    "Built-up": "#e0202b",
    "Agriculture": "#9be07c",
    "Vegetation": "#1d6b1d",
    "Bare soil": "#f2b544",
}
LN = {
    "Water": "Waterbody",
    "Built-up": "Built-up land",
    "Agriculture": "Agricultural land/normal vegetation",
    "Vegetation": "Vegetation",
    "Bare soil": "Bare soil",
}
T = Transformer.from_crs(4326, 32646, always_xy=True)
ring = np.array(json.load(open(BOUNDARY / "Keraniganj.geojson"))["features"][0]["geometry"]["coordinates"][0])
ux, uy = T.transform(ring[:, 0], ring[:, 1])
b = BOUNDS
EXT = [b.left, b.right, b.bottom, b.top]
X0, X1, Y0, Y1 = ux.min() - 700, ux.max() + 700, uy.min() - 700, uy.max() + 700


def title(ax, l, t):
    ax.set_title(f"({l}) {t}", pad=9)


def frame(ax, l, t, bar=True):
    ax.plot(ux, uy, color=INK, lw=1.1)
    ax.set(xlim=(X0, X1), ylim=(Y0, Y1), aspect="equal")
    [s.set_visible(True) for s in ax.spines.values()]
    title(ax, l, t)
    lo, la = (90.25, 90.35, 90.45), (23.65, 23.70, 23.75)
    ax.set_xticks([T.transform(x, 23.62)[0] for x in lo], [f"{x:.2f}°E" for x in lo])
    ax.set_yticks([T.transform(90.23, y)[1] for y in la], [f"{y:.2f}°N" for y in la], rotation=90, va="center")
    ax.tick_params(labelsize=11.5, length=4)
    if bar:
        x, y = X0 + 1100, Y0 + 1000
        [
            ax.add_patch(plt.Rectangle((x + i * 2500, y), 2500, 330, fc=INK if i % 2 == 0 else "white", ec=INK, lw=1))
            for i in range(2)
        ]
        [
            ax.text(x + k * 1000, y + 520, s, ha="center", fontsize=11.5)
            for k, s in ((0, "0"), (2.5, "2.5"), (5, "5 km"))
        ]
        ax.annotate(
            "",
            (X1 - 1400, Y1 - 700),
            (X1 - 1400, Y1 - 3100),
            arrowprops=dict(arrowstyle="-|>,head_width=.45,head_length=.8", color=INK, lw=2),
        )
        ax.text(X1 - 1400, Y1 - 4200, "N", ha="center", fontsize=15, weight="bold")


def show(ax, a, l, t, **k):
    im = ax.imshow(a, extent=EXT, interpolation="nearest", **k)
    frame(ax, l, t)
    return im


def save(f, n):
    [f.savefig(OUT / f"{n}.{e}") for e in ("png", "pdf")]
    plt.close(f)


def key(ax, items, **k):
    return ax.legend(handles=[Patch(fc=c, ec=MUT, lw=0.6, label=l) for l, c in items], frameon=False, **k)


def lab(ax, x, y, s, **k):
    ax.annotate(s, (x, y), textcoords="offset points", **{"xytext": (4, 0), "va": "center", "fontsize": 12.5, **k})


R = lambda n: pd.read_csv(RES / f"{n}.csv")
W = lambda n: pd.read_csv(EX / f"{n}.csv")


def fig3():
    f = plt.figure(figsize=(10, 13.2), layout="constrained")
    g = f.add_gridspec(4, 1, height_ratios=[1, 1, 0.1, 1.12])
    top = [g[i].subgridspec(1, 2) for i in (0, 1)]
    bot = g[3].subgridspec(1, 3, width_ratios=[1, 0.95, 1.1])
    K = list(CLASS)
    from rasterio.warp import transform_bounds

    ar = pd.read_csv(LANDCOVER / "LULC_area_1995_2025.csv")
    fc = {
        "Waterbody": "Water",
        "Built-up Land": "Built-up",
        "Agricultural land/normal vegetation": "Agriculture",
        "Vegetation": "Vegetation",
        "Bare Soil": "Bare soil",
    }
    ar["k"] = ar["class"].map(fc)
    for i, y in enumerate(LY):
        a, tr, crs = lulc_raw(y)
        h = 30
        w_, h_ = int((b.right - b.left) / h), int((b.top - b.bottom) / h)
        o = np.full((h_, w_), np.nan, "float32")
        reproject(
            a.astype("float32"),
            o,
            src_transform=tr,
            src_crs=crs,
            dst_transform=rasterio.transform.from_origin(b.left, b.top, h, h),
            dst_crs=PROF["crs"],
            src_nodata=np.nan,
            dst_nodata=np.nan,
            resampling=Resampling.nearest,
        )
        show(
            f.add_subplot(top[i // 2][i % 2]),
            o,
            "abcd"[i],
            f"{y}",
            cmap=ListedColormap([LC[k] for k in K]),
            vmin=-0.5,
            vmax=4.5,
        )
    q = f.add_subplot(g[2])
    q.axis("off")
    key(q, [(LN[k], LC[k]) for k in K], ncols=3, loc="center", columnspacing=1.6, handlelength=1.5)
    p = ar.pivot(index="year", columns="k", values="pct" if "pct" in ar else "percent")
    a = f.add_subplot(bot[0])
    z = np.zeros(4)
    title(a, "e", "Share of area")
    for k in K:
        v = p[k].values
        a.bar(range(4), v, bottom=z, color=LC[k], width=0.78, ec="white", lw=1.2)
        for j in range(4):
            if v[j] > 4:
                a.text(
                    j,
                    z[j] + v[j] / 2,
                    f"{v[j]:.1f}",
                    ha="center",
                    va="center",
                    fontsize=12,
                    color="white" if k in ("Water", "Built-up", "Vegetation") else INK,
                )
        z += v
    a.set_xticks(range(4), LY)
    a.set(ylabel="% of Keraniganj", ylim=(0, 100))
    M = pd.read_csv(EX / "transition_1995_2025_km2.csv", index_col=0)["Built-up"].sort_values()
    a = f.add_subplot(bot[1])
    a.barh(range(5), M, color=[LC[k] for k in M.index], height=0.68)
    a.set_yticks(range(5), [k for k in M.index])
    a.set(xlabel="km² in 1995 class", xlim=(0, 20.5))
    title(a, "f", "Origin of 2025\nbuilt-up land")
    [lab(a, v, i, f"{v:.1f}\n({100 * v / M.sum():.0f}%)") for i, v in enumerate(M)]
    C = W("lst_by_class")
    a = f.add_subplot(bot[2])
    a.axhline(0, color=INK, lw=1)
    a.grid(axis="y", color=G)
    a.set_axisbelow(True)
    mk = dict(zip(K, "osD^v"))
    for j, k in enumerate(K):
        c = C[(C.Class == k) & (C.Cells >= 50)]
        x = [LY.index(y) + (j - 2) * 0.09 for y in c.Year]
        a.errorbar(
            x,
            c["Anomaly C"],
            yerr=[c["Anomaly C"] - c.low, c.high - c["Anomaly C"]],
            color=LC[k],
            marker=mk[k],
            ms=9,
            lw=2,
            capsize=3,
            mec=INK,
            mew=0.7,
        )
    a.set_xticks(range(4), LY)
    a.set(ylabel="LST minus area mean (°C)", ylim=(-6, 6))
    title(a, "g", "Surface temperature\nof each class")
    save(f, "Figure_3")


def fig4():
    t = pd.read_csv(RES_YEARLY / "backtest_time_series_models.csv")
    F = pd.read_csv(RES_YEARLY / "forecast_2026_2040.csv")
    m = pd.read_csv(YEARLY / "master-data.csv").set_index("Year")
    a1 = pd.read_csv(RES_YEARLY / "accuracy_1_year.csv")
    f = plt.figure(figsize=(10, 14), layout="constrained")
    g = f.add_gridspec(4, 2, width_ratios=[2.15, 1], height_ratios=[1, 1, 1, 1.02])
    t = pd.concat([t, pd.read_csv(RES_YEARLY / "backtest_supplementary_models.csv")])
    best = {v: a1[a1.Variable == v].Model.iloc[0] for v in ("LST", "NDVI", "NDBI")}
    future = {v: F[F.Variable == v].Model.iloc[0] for v in ("LST", "NDVI", "NDBI")}
    short = {
        "MLP": "MLP",
        "Trend + last year's values (ridge)": "Trend +\nlast values",
        "Exponential smoothing": "Exponential\nsmoothing",
    }
    print(best, future)
    L = "abcdefgh"
    n = 0
    ln = {"LST": "Land surface temperature", "NDVI": "NDVI", "NDBI": "NDBI"}
    for i, v in enumerate(best):
        a = f.add_subplot(g[i, 0])
        s = m[v]
        a.axvspan(2012.5, 2025.5, color="#f3f3f3", zorder=0)
        a.plot(s.index, s, color=INK, marker="o", ms=5, lw=1.8)
        q = t[(t.Variable == v) & (t.Model == best[v]) & (t.h == 1)].sort_values("Year")
        a.plot(q.Year, q.Predicted, color=O, marker="s", ms=6, lw=2)
        mo = future[v]
        w = F[(F.Variable == v) & (F.Model == mo)]
        a.fill_between(w.Year, w["Low 95%"], w["High 95%"], color=B, alpha=0.2, lw=0)
        a.plot(w.Year, w.Forecast, color=B, marker="D", ms=5, lw=2)
        a.set_xlim(1994, 2041)
        a.set_xticks(range(1995, 2041, 5))
        a.grid(axis="y", color=G)
        a.set_ylabel("°C" if v == "LST" else "Spring mean")
        title(a, L[n], ln[v])
        n += 1
        lo, hi = a.get_ylim()
        a.set_ylim(lo, hi + (hi - lo) * 0.12)
        a.text(2012.8, a.get_ylim()[1], "Landsat 8 onwards", va="top", fontsize=12, color=MUT)
        if i == 0:
            a.legend(
                handles=[
                    Line2D([], [], color=INK, marker="o", label="Observed"),
                    Line2D([], [], color=O, marker="s", label="One-year-ahead test"),
                    Line2D([], [], color=B, marker="D", label="Forecast, 95% band"),
                ],
                frameon=True,
                framealpha=0.95,
                edgecolor="none",
                loc="lower center",
                fontsize=12,
                bbox_to_anchor=(0.5, -0.01),
            )
        a = f.add_subplot(g[i, 1])
        d = a1[a1.Variable == v].set_index("Model").RMSE
        ks = ["Long-term mean", "Naive (last value)", "Linear trend", best[v]]
        a.barh(range(4), d[ks], color=["#b9b9b9"] * 3 + [O], height=0.62)
        a.set_yticks(range(4), ["Long-term\nmean", "Last year", "Linear\ntrend", short[best[v]]])
        a.set_xlim(0, d[ks].max() * 1.33)
        a.locator_params(axis="x", nbins=4)
        a.set_xlabel("RMSE" + (" (°C)" if v == "LST" else ""))
        title(a, L[n], "Test error")
        n += 1
        [lab(a, d[k], j, f"{d[k]:.2f}" if v == "LST" else f"{d[k]:.3f}") for j, k in enumerate(ks)]
    c = pd.read_csv(YEARLY / "AirTemp_MarMay.csv").set_index("Year").iloc[:, 0]
    y = m.LST.reindex(c.index)
    a = f.add_subplot(g[3, 0])
    im = a.scatter(c, y, c=c.index, cmap="viridis", s=90, ec=INK, lw=0.7, zorder=3)
    k = np.polyfit(c, y, 1)
    xx = np.array([c.min(), c.max()])
    a.plot(xx, np.polyval(k, xx), color=INK, lw=1.8, ls="--")
    a.grid(color=G)
    a.set(xlabel="March–May air temperature (°C)", ylabel="Mean LST (°C)")
    a.text(0.03, 0.93, f"r = {np.corrcoef(c, y)[0, 1]:.2f}, n = {len(c)} years", transform=a.transAxes, va="top")
    title(a, "g", "LST and air temperature, March–May")
    a.set_ylim(23.2, 39.5)
    cb = f.colorbar(
        im, cax=a.inset_axes([0.55, 0.13, 0.4, 0.05]), orientation="horizontal", ticks=range(1995, 2026, 10)
    )
    cb.ax.set_title("Year", fontsize=12, weight="normal", loc="center")
    w = W("trend_with_air_temperature").iloc[[0, 1, 2, 8]]
    yy = [3, 2, 1, 0]
    a = f.add_subplot(g[3, 1])
    a.axvline(0, color=INK, lw=1)
    x = w["Sen slope per decade"]
    a.errorbar(x, yy, xerr=[x - w.low, w.high - x], fmt="none", ecolor=INK, capsize=4, lw=1.8)
    a.scatter(x, yy, s=110, color=[O, B, A, "#b9b9b9"], ec=INK, zorder=3)
    a.set_yticks(yy, ["LST", "Air temp.\nMar–May", "LST after\nMar–May", "LST after\nimage time*"])
    a.set(ylim=(-0.6, 3.6), xlabel="°C per decade")
    title(a, "h", "Trends")
    save(f, "Figure_4")


def fig5():
    f = plt.figure(figsize=(10, 14.6), layout="constrained")
    g = f.add_gridspec(3, 2, height_ratios=[1.5, 1.3, 1])
    C = np.load(RES / "ehsa.npz")["C"]
    D = load()
    hot = H.fields(D["LST"])["Gi* hot spot"][1]
    grp = [
        ("Persistent", ["Persistent hot spot"], "#7a1f00"),
        ("Intensifying", ["Intensifying hot spot"], "#2b0a00"),
        ("Diminishing", ["Diminishing hot spot"], "#b9785a"),
        ("Consecutive", ["Consecutive hot spot"], "#f0590e"),
        ("New", ["New hot spot"], "#ffd23f"),
        ("Sporadic", ["Sporadic hot spot"], "#fba36f"),
        ("Oscillating", ["Oscillating hot spot"], "#fdd9c0"),
        ("Historical", ["Historical hot spot"], "#8e6fb0"),
    ]
    M = np.where(C == "No pattern", 8.0, np.nan)
    M[np.char.find(C, "cold") >= 0] = 9
    for i, (_, k, _) in enumerate(grp):
        M[np.isin(C, k)] = i
    cl = [c for *_, c in grp] + ["#ececec", "#a5cbf3"]
    ar = [AREA[M == i].sum() for i in range(10)]
    a = f.add_subplot(g[0, 0])
    show(a, M, "a", "Hot spot type, 1995–2025", cmap=ListedColormap(cl), vmin=-0.5, vmax=9.5)
    key(
        a,
        [(f"{n} ({v:.1f})", c) for n, v, c in zip([x[0] for x in grp] + ["No pattern", "Cold spots"], ar, cl)],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.09),
        ncols=2,
        fontsize=12,
        title="Area in km²",
        title_fontsize=12,
        columnspacing=1.2,
    )
    p = np.load(HS / "test_forecasts.npz")["2025"]
    ob = hot[-1]
    ok = np.isfinite(p) & np.isfinite(D["LST"][-1])
    fl = H.flag(np.where(ok, p, np.nan), H.expected_share(hot, D["LST"], 2024, "Gi* hot spot"))
    E = np.where(ok, 0.0, np.nan)
    E[ok & ob & fl] = 1
    E[ok & ob & ~fl] = 2
    E[ok & ~ob & fl] = 3
    ec = ["#ececec", O, B, "#ffd23f"]
    ev = H.evaluate(p, ob, H.expected_share(hot, D["LST"], 2024, "Gi* hot spot"), (D["LST"][-2], hot[-2]))
    print("2025 check", ev)
    a = f.add_subplot(g[0, 1])
    show(a, E, "b", "Forecast for 2025 checked", cmap=ListedColormap(ec), vmin=-0.5, vmax=3.5)
    key(
        a,
        [
            (f"{n} ({AREA[E == i].sum():.1f} km²)", ec[i])
            for i, n in ((1, "Hit"), (2, "Missed hot spot"), (3, "False alarm"), (0, "Correct, not hot"))
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.09),
        ncols=1,
        fontsize=12.5,
    )
    with rasterio.open(RES / "Conformal_2026_95pct.tif") as r:
        m = r.read(1).astype(float)
        m[m == 0] = np.nan
    cc = ["#cfe2f8", "#bdbdbd", O]
    a = f.add_subplot(g[1, 0])
    show(a, m, "c", "2026 forecast, 95% sets", cmap=ListedColormap(cc), vmin=0.5, vmax=3.5)
    key(
        a,
        [
            (f"{n} ({AREA[m == i].sum():.1f} km²)", cc[i - 1])
            for i, n in ((3, "Hot-only zone"), (2, "Uncertain zone"), (1, "Clear zone"))
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.09),
        fontsize=12.5,
    )
    z = np.load(HS / "maps_for_figures.npz")
    a = f.add_subplot(g[1, 1])
    im = show(
        a,
        np.where(z["ok"], 100 * z["Gi_p2030"], np.nan),
        "d",
        "Hot spot chance in 2030",
        cmap=LinearSegmentedColormap.from_list("p", ["#f7f7f7", "#fdc9a6", O, "#7a1f00"]),
        vmin=0,
        vmax=100,
    )
    cb = f.colorbar(im, cax=a.inset_axes([0.08, -0.17, 0.84, 0.055]), orientation="horizontal")
    cb.set_label("Modelled probability (%)")
    e = pd.read_csv(HS / "bt_B_1.csv")
    e = e[e.Year >= 2016]
    a = f.add_subplot(g[2, 0])
    a.grid(axis="y", color=G)
    for n, c, k, l in (
        ("Gradient boosting", O, "o", "Gradient boosting"),
        ("5-year mean map", B, "s", "Five-year mean map"),
        ("Last year's map", "#8a8a8a", "^", "Last year's map"),
    ):
        q = e[e.Model == n]
        a.plot(q.Year, q.F1, color=c, marker=k, ms=7, lw=2.2, label=f"{l} ({q.F1.mean():.2f})")
    a.axhline(0.19, color=INK, ls=":", lw=1.6)
    a.text(2025.2, 0.205, "Random map", fontsize=12, ha="right")
    a.set(ylim=(0, 0.9), ylabel="F1 score", xticks=range(2016, 2026, 3))
    a.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 0.235), fontsize=12, labelspacing=0.25)
    title(a, "e", "One-year-ahead skill")
    t = R("conformal_by_year")
    t = t[(t.Method == "Class-conditional") & (t["Target coverage %"] == 95)]
    a = f.add_subplot(g[2, 1])
    a.grid(axis="y", color=G)
    a.axhline(95, color=INK, ls="--", lw=1.6)
    a.text(2015.75, 95.5, "Target 95%", fontsize=12)
    a.plot(t.Year, t["Coverage of hot cells %"], color=O, marker="o", ms=7, lw=2.2, label="Hot cells")
    a.plot(t.Year, t["Coverage of not-hot cells %"], color=B, marker="s", ms=7, lw=2.2, label="Other cells")
    a.set(ylim=(75, 101), ylabel="Truth inside forecast (%)", xticks=range(2016, 2026, 3), xlim=(2015.6, 2025.4))
    a.legend(frameon=False, loc="lower right")
    title(a, "f", "Coverage by year")
    save(f, "Figure_5")


def fig6():
    f = plt.figure(figsize=(10, 13.6), layout="constrained")
    g = f.add_gridspec(3, 2, height_ratios=[1, 1.05, 1.2])
    s = R("shap_change").iloc[::-1]
    a = f.add_subplot(g[0, 0])
    a.barh(
        [x.replace(" change", "") for x in s.Factor],
        s["Mean |SHAP| C"],
        color=["#8a8a8a" if x.startswith("ND") else LC[x.replace(" change", "")] for x in s.Factor],
        height=0.66,
    )
    a.set(xlabel="Mean |SHAP| (°C)", xlim=(0, 1.35))
    title(a, "a", "What explains warming")
    [lab(a, v, i, f"{v:.2f}") for i, v in enumerate(s["Mean |SHAP| C"])]
    q = np.load(RES / "shap_values.npz", allow_pickle=True)
    nm = list(q["nc"])
    a = f.add_subplot(g[0, 1])
    a.axhline(0, color=INK, lw=1)
    a.axvline(0, color=INK, lw=1)
    a.grid(color=G)
    for k, mk in (("Built-up", "s"), ("Bare soil", "v"), ("Vegetation", "^")):
        j = nm.index(k + " change")
        x, y = q["Xc"][:, j], q["Sc"][:, j]
        bn = np.arange(-85, 90, 10)
        h = pd.Series(y).groupby(pd.cut(x, bn), observed=False)
        ct = h.count().values >= 50
        a.plot(
            ((bn[1:] + bn[:-1]) / 2)[ct],
            h.mean().values[ct],
            color=LC[k],
            marker=mk,
            ms=7,
            lw=2.4,
            mec=INK,
            mew=0.6,
            label=k,
        )
    u = R("builtup_curve")
    u = u[u.Cells >= 50]
    a.plot(
        u.iloc[:, 0],
        u["SHAP built-up, land-cover-only model C"],
        color=LC["Built-up"],
        ls="--",
        lw=2.4,
        label="Built-up, without\nNDVI and NDBI",
    )
    a.set(xlabel="Change in cover (% of cell)", ylabel="Mean SHAP effect (°C)")
    a.set_ylim(-0.6, 2.15)
    a.legend(frameon=False, loc="upper left", fontsize=12, bbox_to_anchor=(-0.01, 1))
    title(a, "b", "Effect of cover change")
    t = R("landcover_by_history").set_index("Land cover %")
    a = f.add_subplot(g[1, 0])
    z = np.zeros(4)
    for k in LC:
        v = t.loc[k, [f"New {y}" for y in LY]].values.astype(float)
        a.bar(range(4), v, bottom=z, color=LC[k], width=0.78, ec="white", lw=1.2, label=k)
        for i in range(4):
            if v[i] > 5:
                a.text(
                    i,
                    z[i] + v[i] / 2,
                    f"{v[i]:.0f}",
                    ha="center",
                    va="center",
                    fontsize=13,
                    color="white" if k in ("Water", "Built-up", "Vegetation") else INK,
                )
        z += v
    a.set_xticks(range(4), LY)
    a.set(ylabel="% of area", ylim=(0, 100))
    title(a, "c", "Cover inside new hot spots")
    a.legend(
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.1),
        ncols=3,
        columnspacing=1,
        handlelength=1.2,
        fontsize=12,
    )
    D = load()
    L_ = D["LST"]
    N = L_ - np.nanmean(L_, (1, 2))[:, None, None]
    ch = np.nanmean(N[-3:], 0) - np.nanmean(N[:3], 0)
    fm = lambda y: D[f"Agriculture_{y}"] + D[f"Vegetation_{y}"]
    F = (fm(1995) >= 70) & np.isfinite(ch)
    S = [ch[F & (fm(2025) >= 70)], ch[F & (D["Built-up_2025"] >= 70)], ch[F & (D["Bare soil_2025"] >= 70)]]
    c = W("conversion_effect")
    a = f.add_subplot(g[1, 1])
    a.axhline(0, color=INK, lw=1)
    a.grid(axis="y", color=G)
    a.set_axisbelow(True)
    vp = a.violinplot(S, showextrema=False, widths=0.85)
    for w, k in zip(vp["bodies"], ("Vegetation", "Built-up", "Bare soil")):
        w.set(facecolor=LC[k], alpha=0.55, edgecolor=INK)
    a.errorbar(
        [1, 2, 3],
        c["Change in LST anomaly C"],
        yerr=[c["Change in LST anomaly C"] - c.low, c.high - c["Change in LST anomaly C"]],
        fmt="o",
        ms=9,
        color=INK,
        capsize=5,
        lw=2,
    )
    [
        a.text(i + 1, -7.4, f"{v:+.1f} °C\nn = {n:,}", ha="center", fontsize=12.5)
        for i, (v, n) in enumerate(zip(c["Change in LST anomaly C"], c.Cells))
    ]
    a.set_xticks([1, 2, 3], ["Stayed\ngreen", "Became\nbuilt-up", "Became\nbare soil"])
    a.set(ylabel="Change in LST anomaly (°C)", ylim=(-8, 9))
    title(a, "d", "Farmland and vegetation of 1995")
    w = np.load(RES / "gwr.npz")
    sd = R("gwr_coefficients").set_index("Factor (per 1 SD)")["1 SD"]
    ax = [f.add_subplot(g[2, i]) for i in (0, 1)]
    for a, k, l in zip(ax, ("NDVI change", "Bare soil change"), "ef"):
        v = np.full((PROF["height"], PROF["width"]), np.nan)
        nd = k.startswith("ND")
        v[w["r"], w["c"]] = w["B"][:, 1 + list(w["names"]).index(k)] / sd[k] * (0.05 if nd else 10)
        c5 = np.zeros(v.shape, bool) if nd else focal(D[k.replace(" change", "") + "_2025"], 15) < 5
        v5 = np.isfinite(v)
        print(k, "grey share", (c5 & v5).sum() / v5.sum(), "warming where shown", (v[v5 & ~c5] > 0).mean())
        a.imshow(np.where(v5, 0, np.nan), extent=EXT, cmap=ListedColormap(["#c9c9c9"]))
        v[c5] = np.nan
        im = show(
            a,
            v,
            l,
            "Local effect of NDVI (+0.05)" if nd else "Local effect of bare soil (+10 points)",
            cmap=LinearSegmentedColormap.from_list("d", ["#0b3f7f", B, "#f2f2f2", O, "#7a1f00"]),
            norm=TwoSlopeNorm(0, -1, 1),
        )
    f.colorbar(im, ax=ax, orientation="horizontal", shrink=0.6, extend="both", pad=0.03).set_label("LST change (°C)")
    save(f, "Figure_6")


def fig7():
    t = R("cooling_scenarios")
    t = t[t.Scenario.str.match(r"[12346]\.")]
    nm = [
        "Green 25% of bare soil",
        "Green 50% of bare soil",
        "Green 20% of built-up land",
        "Both: 50% of bare soil and\n20% of built-up land",
        "Same area as 50% of bare\nsoil, at random outside",
    ]
    y = np.arange(5)[::-1]
    f = plt.figure(figsize=(10, 12.2), layout="constrained")
    g = f.add_gridspec(2, 1, height_ratios=[0.82, 1.5])
    u = g[0].subgridspec(1, 2, width_ratios=[1.15, 1])
    a = f.add_subplot(u[0])
    a.grid(axis="x", color=G)
    a.set_axisbelow(True)
    a.axvline(0, color=INK, lw=1)
    v = t["LST change in hot spots C (same-cell)"].values
    a.barh(y, v, color=B, height=0.58)
    a.errorbar(v, y, xerr=[v - t["95% low"], t["95% high"] - v], fmt="none", ecolor=INK, capsize=4, lw=1.6)
    a.scatter(t["LST change in hot spots C (XGBoost)"], y, color=O, s=85, ec=INK, zorder=4)
    a.set_yticks(y, nm)
    a.set(xlabel="LST change (°C)", xlim=(-1.85, 0.08))
    a.set_ylim(-0.5, 4.95)
    title(a, "a", "Cooling inside hot spots")
    a = f.add_subplot(u[1])
    a.grid(axis="x", color=G)
    a.set_axisbelow(True)
    base = t["Hot area now km2"].iloc[0]
    a.axvline(base, color=INK, ls="--", lw=1.8)
    a.barh(y, t["Hot area after km2 (same-cell)"], color=B, height=0.58)
    a.scatter(t["Hot area after km2 (XGBoost)"], y, color=O, s=85, ec=INK, zorder=4)
    a.set_yticks(y, [""] * 5)
    a.set(xlabel="km² still hot", xlim=(0, 42), ylim=(-0.5, 4.95))
    a.text(base - 0.6, 4.42, f"Now {base:.1f} km²", ha="right", va="bottom", fontsize=12.5)
    title(a, "b", "Remaining hot area")
    f.legend(
        handles=[
            Patch(fc=B, label="Same-cell estimate (line: 95% range)"),
            Line2D([], [], marker="o", ls="", mfc=O, mec=INK, ms=10, label="XGBoost estimate"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, 1.045),
        ncols=2,
        frameon=False,
    )
    z = np.load(RES / "scenario_maps.npz")
    a = f.add_subplot(g[1])
    v = np.where(z["ok"], np.where(z["hot"], z["s4"], np.nan), np.nan)
    a.imshow(np.where(z["ok"], 0, np.nan), extent=EXT, cmap=ListedColormap(["#ececec"]))
    im = show(
        a,
        v,
        "c",
        "Where the combined scenario cools, same-cell estimate",
        cmap=LinearSegmentedColormap.from_list("c", ["#08306b", "#1f6fd0", "#8fc1f5", "#e6f1fd"]),
        vmin=-3,
        vmax=0,
    )
    f.colorbar(im, ax=a, shrink=0.8, pad=0.02, extend="min").set_label("LST change (°C)")
    a.legend(
        handles=[Patch(fc="#ececec", ec=MUT, label="Outside the 2026 hot area")],
        loc="lower left",
        bbox_to_anchor=(0.02, 0.12),
        frameon=False,
        fontsize=13,
    )
    save(f, "Figure_7")


if __name__ == "__main__":
    [globals()[f"fig{k}"]() for k in (sys.argv[1:] or "34567")]
