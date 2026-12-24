import matplotlib

matplotlib.use("Agg")
import json
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import hotspot as H
import summarise as SM
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from pyproj import Transformer

B, O, A, INK, MUT, G = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "axes.edgecolor": MUT,
        "axes.labelcolor": INK,
        "xtick.color": MUT,
        "ytick.color": MUT,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "bold",
        "axes.titlesize": 10,
        "axes.titlelocation": "left",
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    }
)
_, b = H.grid()
ext = [b.left / 1e3, b.right / 1e3, b.bottom / 1e3, b.top / 1e3]
Z = np.load(H.RES / "maps_for_figures.npz")
ok = Z["ok"]
r, c = np.where(ok)
ring = np.array(json.load(open(H.BOUNDARY / "Keraniganj.geojson"))["features"][0]["geometry"]["coordinates"][0])
ux, uy = Transformer.from_crs(4326, 32646, always_xy=True).transform(ring[:, 0], ring[:, 1])
SEQ = LinearSegmentedColormap.from_list("s", ["#fdf3ec", "#f9b48d", O, "#a83c06", "#4d1a00"])


def show(ax, a, **k):
    im = ax.imshow(np.where(ok, a, np.nan), extent=ext, interpolation="nearest", **k)
    ax.plot(ux / 1e3, uy / 1e3, color=INK, lw=0.7)
    ax.set_axis_off()
    return im


def bar(ax):
    x, y = ext[0] + 1, ext[2] + 1
    ax.plot([x, x + 5], [y, y], color=INK, lw=2)
    ax.text(x + 2.5, y + 0.3, "5 km", ha="center", va="bottom", fontsize=8)
    ax.annotate(
        "N",
        (ext[1] - 1, ext[3] - 3),
        (ext[1] - 1, ext[3] - 0.8),
        ha="center",
        arrowprops=dict(arrowstyle="<-", color=INK),
        fontsize=9,
        annotation_clip=False,
    )


def save(f, n):
    [f.savefig(H.FIG / f"{n}.{e}") for e in ("png", "pdf")]
    plt.close(f)


# 1 forecast maps
f, ax = plt.subplots(1, 2, figsize=(10.5, 4.3), layout="constrained")
for a, y in zip(ax, (2026, 2030)):
    im = show(a, Z[f"Gi_p{y}"], cmap=SEQ, vmin=0, vmax=1)
    a.set_title(f"{y}: chance of being a hot spot")
    bar(a)
f.colorbar(im, ax=ax, shrink=0.75, label="Predicted probability")
save(f, "fig1_hotspot_forecast_2026_2030")
# 2 history classes
f, ax = plt.subplots(1, 2, figsize=(10.5, 4.6), layout="constrained")
im = show(ax[0], 100 * Z["freq"], cmap=SEQ, vmin=0, vmax=100)
ax[0].set_title("Share of years 1995-2025 as a hot spot")
bar(ax[0])
f.colorbar(im, ax=ax[0], shrink=0.7, label="% of years")
cm = ["#f2f2f2", O, B, A, "#c9c9c9"]
show(ax[1], Z["cls"], cmap=ListedColormap(cm), vmin=-0.5, vmax=4.5)
ax[1].set_title("How hot spots have changed")
bar(ax[1])
ax[1].legend(
    handles=[
        Patch(fc=cm[i], ec=MUT, lw=0.4, label=l)
        for i, l in ((1, "Persistent"), (2, "New"), (3, "Former"), (4, "Occasional"), (0, "Rarely hot"))
    ],
    loc="upper center",
    bbox_to_anchor=(0.5, 0),
    ncols=5,
    frameon=False,
    fontsize=8,
    columnspacing=1,
)
save(f, "fig2_hotspot_history")
# 3 observed vs forecast
S, HOT = H.fields(H.lst_stack())["Gi* hot spot"]
P = np.load(H.RES / "test_forecasts.npz")
bt, g, _, _ = SM.tables()
q = bt[(bt.Definition == "Gi* hot spot") & (bt.h == 1) & (bt.Model == "Gradient boosting")].set_index("Year")
f, ax = plt.subplots(2, 5, figsize=(13, 4.8), layout="constrained")
for a, y in zip(ax.flat, H.TEST):
    p = H.flag(P[str(y)], H.expected_share(HOT, S, y - 1, "Gi* hot spot"))
    o = HOT[y - 1995]
    show(
        a,
        np.select([p & o, ~p & o, p & ~o], [1, 2, 3], 0),
        cmap=ListedColormap(["#f2f2f2", B, O, A]),
        vmin=-0.5,
        vmax=3.5,
    )
    a.set_title(f"{y}  (hit {q.loc[y, 'Hit rate %']:.0f}%, F1 {q.loc[y, 'F1']:.2f})", fontsize=9)
f.legend(
    handles=[
        Patch(color=k, label=l)
        for k, l in ((B, "Forecast and observed"), (O, "Observed, missed"), (A, "Forecast, not observed"))
    ],
    loc="outside lower center",
    ncols=3,
    frameon=False,
)
save(f, "fig3_forecast_vs_observed")
# 4 accuracy
f, ax = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
base = list(H.BASE)
for a, d in zip(ax, ("Gi* hot spot", "Hottest 10%")):
    t = g[(g.Definition == d) & (g.h == 1) & (g.Set == "test") & ~g.Model.str.contains("air")].sort_values("F1")
    a.grid(axis="x", color=G)
    a.set_axisbelow(True)
    a.barh(t.Model, t.F1, color=[B if m in base else O for m in t.Model], height=0.6)
    for i, v in enumerate(t.F1):
        a.annotate(f"{v:.2f}", (v, i), xytext=(3, 0), textcoords="offset points", va="center", fontsize=8)
    ch = t["Observed hot %"].iloc[0] / 100
    a.axvline(ch, color=INK, ls=(0, (3, 3)), lw=1)
    a.set_xlim(0, 1)
    a.set_title(f"{d} (dashed: random guess, {ch:.2f})")
    a.set_xlabel("F1, one year ahead, mean of 2016-2025")
    a.tick_params(axis="y", length=0, labelcolor=INK)
f.legend(
    handles=[Patch(color=B, label="Simple baseline"), Patch(color=O, label="Trained model")],
    loc="outside lower center",
    ncols=2,
    frameon=False,
)
save(f, "fig4_model_accuracy")
# 5 calibration and hot spot intensity
f, ax = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
k = pd.read_csv(H.RES / "calibration.csv")
a = ax[0]
a.grid(color=G)
a.plot([0, 1], [0, 1], color=MUT, ls=(0, (3, 3)), lw=1)
a.plot(k.Predicted, k.Observed, color=O, marker="o", lw=2)
a.set(
    xlabel="Predicted probability",
    ylabel="Share that became hot spots",
    title="Predicted chance vs what happened, 2016-2025",
)
y = pd.read_csv(H.RES / "hotspot_by_year.csv")
a = ax[1]
a.grid(axis="y", color=G)
a.plot(y.Year, y["Gi* hot-spot LST C"], color=O, lw=2, marker="o", ms=4)
a.plot(y.Year, y["Mean LST C"], color=B, lw=2, marker="o", ms=4)
a.plot(y.Year, y["ERA5 air temp C"], color=A, lw=2, marker="o", ms=4)
a.set_xlim(1994, 2033)
for n, l in (
    ("Gi* hot-spot LST C", "Hot-spot LST"),
    ("Mean LST C", "Area-mean LST"),
    ("ERA5 air temp C", "Air temperature"),
):
    a.annotate(l, (2025, y[n].iloc[-1]), xytext=(6, 0), textcoords="offset points", va="center", color=INK, fontsize=8)
a.set(ylabel="°C", title="Hot spots, area mean and air temperature")
save(f, "fig5_calibration_and_temperature")
with pd.ExcelWriter(H.RES / "Hotspot_results.xlsx") as w:
    bt, g, ch, t = SM.tables()
    for n, d in (
        ("Accuracy (mean)", g),
        ("Accuracy by year", bt),
        ("Model choice", ch),
        ("Significance", t),
        ("Leakage test", pd.read_csv(H.RES / "leakage_test.csv")),
        ("Calibration", k),
        ("Hotspots by year", y),
        ("History classes", pd.read_csv(H.RES / "hotspot_history_classes.csv")),
    ):
        d.to_excel(w, sheet_name=n, index=False)
        s = w.book[n]
        for col in s.columns:
            s.column_dimensions[col[0].column_letter].width = min(
                40, max(len(str(x.value)[:40]) if isinstance(x.value, str) else 8 for x in col) + 2
            )
        for row in s.iter_rows(min_row=2):
            for x in row:
                if isinstance(x.value, float):
                    x.number_format = "0.000"
print(q[["Hit rate %", "Precision %", "F1", "ROC-AUC"]].round(2).to_string())
