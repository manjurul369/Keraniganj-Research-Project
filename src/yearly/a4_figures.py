"""Figures of the yearly analysis (run after a2)."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
import yearly_models as M

BLUE, ORANGE, AQUA, YELLOW, INK, MUTED, GRID = (
    "#257de0",
    "#f47230",
    "#00b894",
    "#f2a600",
    "#191919",
    "#666666",
    "#e6e6e6",
)
plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "axes.edgecolor": MUTED,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "bold",
        "axes.titlesize": 10,
        "axes.titlelocation": "left",
        "figure.facecolor": "white",
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    }
)
UNIT = {"LST": "Mean LST (°C), March-May", "NDVI": "Mean NDVI", "NDBI": "Mean NDBI"}
TYPE = {"Baseline": BLUE, "Statistical": ORANGE, "Machine learning": AQUA, "Supplementary data": YELLOW}


def save(fig, n):
    for e in ("png", "pdf"):
        fig.savefig(M.FIG / f"{n}.{e}")
    plt.close(fig)


def grid(a, axis="y"):
    a.grid(axis=axis, color=GRID, lw=0.8)
    a.set_axisbelow(True)


a1 = pd.read_csv(M.RES / "accuracy_1_year.csv")
a5 = pd.read_csv(M.RES / "accuracy_1_5_years.csv")
fc = pd.read_csv(M.RES / "forecast_2026_2030.csv")
bt = pd.concat(
    [pd.read_csv(M.RES / "backtest_time_series_models.csv"), pd.read_csv(M.RES / "backtest_supplementary_models.csv")]
)

# fig1: observed series and 2026-2030 forecast
fig, ax = plt.subplots(3, 1, figsize=(7.2, 8), sharex=True, layout="constrained")
for a, v in zip(ax, M.VARS):
    s = M.load(v)
    grid(a)
    a.axvline(2012.5, color=MUTED, lw=1, ls=(0, (3, 3)))
    a.plot(s.index, s, color=BLUE, lw=2)
    a.plot(s.index, s, "o", color=BLUE, ms=5, mec="white", mew=1)
    q = fc[(fc.Variable == v) & fc.Role.str.startswith("Best")]
    a.fill_between(q.Year, q["Low 95%"], q["High 95%"], color=ORANGE, alpha=0.2, lw=0)
    a.plot([s.index[-1]] + list(q.Year), [s.iloc[-1]] + list(q.Forecast), color=ORANGE, lw=2)
    a.annotate(
        q.Model.iloc[0],
        (q.Year.iloc[-1], q.Forecast.iloc[-1]),
        xytext=(4, 0),
        textcoords="offset points",
        va="center",
        color=INK,
        fontsize=8,
    )
    if v == "LST":
        r = fc[fc.Role.str.startswith("Reference")]
        a.plot([s.index[-1]] + list(r.Year), [s.iloc[-1]] + list(r.Forecast), color=MUTED, lw=1.5, ls=(0, (4, 2)))
        a.annotate(
            "Theil-Sen trend",
            (r.Year.iloc[-1], r.Forecast.iloc[-1]),
            xytext=(4, 0),
            textcoords="offset points",
            va="center",
            color=MUTED,
            fontsize=8,
        )
    a.set_ylabel(UNIT[v])
    a.set_title(v)
    a.set_xlim(1994, 2034)
ax[0].annotate(
    "Landsat 8 begins",
    (2012.5, ax[0].get_ylim()[1]),
    xytext=(-4, -2),
    textcoords="offset points",
    ha="right",
    va="top",
    color=MUTED,
)
fig.legend(
    handles=[
        Line2D([], [], color=BLUE, marker="o", lw=2, label="Observed"),
        Line2D([], [], color=ORANGE, lw=2, label="Forecast, best model 1-5 years ahead"),
        plt.Rectangle((0, 0), 1, 1, color=ORANGE, alpha=0.2, lw=0, label="95% interval from past forecast errors"),
    ],
    loc="outside lower center",
    ncols=3,
    frameon=False,
)
save(fig, "fig1_series_and_forecast")

# fig2: RMSE of every model, one year ahead
fig, ax = plt.subplots(1, 3, figsize=(11, 7.5), layout="constrained")
for a, v in zip(ax, M.VARS):
    q = a1[a1.Variable == v].iloc[::-1].reset_index(drop=True)
    grid(a, "x")
    for i, r in q.iterrows():
        a.plot([0, r.RMSE], [i, i], color=GRID, lw=1.5, zorder=1)
        a.plot(r.RMSE, i, "o", color=TYPE[r.Type], ms=7, mec="white", zorder=2)
    a.set_yticks(range(len(q)), q.Model, color=INK, fontsize=7.5)
    a.set_xlim(0, q.RMSE.max() * 1.08)
    b = q.iloc[-1]
    a.get_yticklabels()[-1].set_fontweight("bold")
    a.set_title(f"{v}  (best: {b.Model})", fontsize=9.5)
    a.set_xlabel("RMSE, one year ahead" + (" (°C)" if v == "LST" else ""))
    a.spines["left"].set_visible(False)
    a.tick_params(length=0)
fig.legend(
    handles=[Line2D([], [], marker="o", lw=0, color=c, label=k) for k, c in TYPE.items()],
    loc="outside lower center",
    ncols=4,
    frameon=False,
)
save(fig, "fig2_model_ranking_RMSE")

# fig3: MAE, RMSE and R2 of the top 5 models
fig, ax = plt.subplots(3, 3, figsize=(11, 8), layout="constrained")
for j, v in enumerate(M.VARS):
    q = a1[a1.Variable == v].head(5).iloc[::-1]
    for i, (m, lab) in enumerate((("MAE", "MAE"), ("RMSE", "RMSE"), ("R2 (out-of-sample)", "Out-of-sample R²"))):
        a = ax[i, j]
        grid(a, "x")
        a.barh(range(5), q[m], color=[TYPE[t] for t in q.Type], height=0.6)
        for k, x in enumerate(q[m]):
            a.annotate(
                f"{x:.3f}" if v == "LST" or m.startswith("R2") else f"{x:.4f}",
                (x, k),
                xytext=(3, 0),
                textcoords="offset points",
                va="center",
                fontsize=7.5,
                color=INK,
            )
        a.set_yticks(range(5), q.Model, fontsize=7.5, color=INK)
        a.tick_params(length=0)
        a.spines["left"].set_visible(False)
        a.set_xlim(0, q[m].max() * 1.3)
        a.xaxis.set_major_locator(plt.MaxNLocator(4))
        a.set_xlabel(lab + (" (°C)" if v == "LST" and not m.startswith("R2") else ""))
        if i == 0:
            a.set_title(f"{v}: top 5 models, one year ahead", fontsize=9.5)
fig.legend(
    handles=[plt.Rectangle((0, 0), 1, 1, color=c, label=k) for k, c in TYPE.items()],
    loc="outside lower center",
    ncols=4,
    frameon=False,
)
save(fig, "fig3_top5_accuracy")

# fig4: forecasts made one year ahead vs what happened, top 3 models
fig, ax = plt.subplots(3, 1, figsize=(7.2, 8), sharex=True, layout="constrained")
cols = [ORANGE, AQUA, YELLOW]
for a, v in zip(ax, M.VARS):
    s = M.load(v)
    s = s[s.index >= 2008]
    grid(a)
    a.plot(s.index, s, color=INK, lw=2, marker="o", ms=4, label="Observed")
    for c, m in zip(cols, a1[a1.Variable == v].Model.head(3)):
        q = bt[(bt.Variable == v) & (bt.Model == m) & (bt.h == 1)].sort_values("Year")
        a.plot(q.Year, q.Predicted, color=c, lw=1.6, marker="o", ms=4, mec="white", label=m)
    a.axvspan(2015.5, 2025.5, color=GRID, alpha=0.4, lw=0)
    a.set_ylabel(UNIT[v])
    a.set_title(v)
    a.legend(frameon=False, fontsize=7.5, ncols=4, loc="lower right", bbox_to_anchor=(1, 1.0))
    a.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
ax[-1].set_xlabel("Year (shaded: test years; each forecast made with data up to the year before)")
save(fig, "fig4_forecast_vs_observed")

# fig5: supplementary data
m = M.master()
sc = pd.read_csv(M.YEARLY / "AirTemp_MarApr.csv").set_index("Year").AirTemp
L = M.load("LST")
fig, ax = plt.subplots(1, 3, figsize=(11, 3.6), layout="constrained")
a = ax[0]
d = pd.concat([sc, L], axis=1, keys=["ta", "lst"]).dropna()
grid(a)
grid(a, "x")
a.plot(d.ta, d.lst, "o", color=BLUE, ms=6, mec="white")
b = np.polyfit(d.ta, d.lst, 1)
xs = np.linspace(d.ta.min(), d.ta.max(), 10)
r = np.corrcoef(d.ta, d.lst)[0, 1]
a.plot(xs, np.polyval(b, xs), color=ORANGE, lw=1.5)
a.set_xlabel("Air temperature on image days (°C)")
a.set_ylabel("Mean LST (°C)")
a.set_title(f"LST and same-season air temperature (r = {r:.2f}, n = {len(d)})", fontsize=9)
a = ax[1]
mm = m.dropna(subset=["LULC_BuiltUp_pct"])
grid(a)
a.plot(mm.index, mm.LULC_BuiltUp_pct, color=BLUE, marker="o", lw=2, label="Built-up %")
a.plot(mm.index, mm.LULC_Vegetation_pct, color=AQUA, marker="o", lw=2, label="Vegetation %")
a.set_ylabel("Share of area (%)")
a.set_title("Land cover (4 maps)", fontsize=9)
a.legend(frameon=False, fontsize=8)
a = ax[2]
grid(a)
a.bar(mm.index, mm.CO2, width=5, color=[ORANGE if x > 0 else BLUE for x in mm.CO2])
for x, y in zip(mm.index, mm.CO2):
    a.annotate(
        f"{y:.1f}",
        (x, y),
        xytext=(0, 3 if y > 0 else -10),
        textcoords="offset points",
        ha="center",
        fontsize=8,
        color=INK,
    )
a.axhline(0, color=MUTED, lw=0.8)
a.set_xticks(mm.index)
a.set_ylabel("CO2 (recalculated)")
a.set_title("CO2 from land cover", fontsize=9)
save(fig, "fig5_supplementary_data")
print(sorted(p.name for p in M.FIG.glob("*.png")), round(r, 3), len(d))
