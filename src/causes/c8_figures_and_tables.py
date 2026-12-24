import matplotlib

matplotlib.use("Agg")
from common import *
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, TwoSlopeNorm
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
b = BOUNDS
ext = [b.left / 1e3, b.right / 1e3, b.bottom / 1e3, b.top / 1e3]
ring = np.array(json.load(open(BOUNDARY / "Keraniganj.geojson"))["features"][0]["geometry"]["coordinates"][0])
ux, uy = Transformer.from_crs(4326, 32646, always_xy=True).transform(ring[:, 0], ring[:, 1])
DIV = LinearSegmentedColormap.from_list("d", ["#0b3f7f", B, "#f2f2f2", O, "#8a2f04"])
COOL = LinearSegmentedColormap.from_list("c", ["#0b3f7f", B, "#cfe2f8", "#f7f7f7"])


def show(ax, a, **k):
    im = ax.imshow(a, extent=ext, interpolation="nearest", **k)
    ax.plot(ux / 1e3, uy / 1e3, color=INK, lw=0.7)
    ax.set_axis_off()
    x, y = ext[0] + 1, ext[2] + 1
    ax.plot([x, x + 5], [y, y], color=INK, lw=2)
    ax.text(x + 2.5, y + 0.3, "5 km", ha="center", va="bottom", fontsize=8)
    ax.annotate(
        "N",
        (ext[1] - 1, ext[3] - 3),
        (ext[1] - 1, ext[3] - 0.8),
        ha="center",
        arrowprops=dict(arrowstyle="<-", color=INK),
        annotation_clip=False,
    )
    return im


def save(f, n):
    [f.savefig(FIG / f"{n}.{e}") for e in ("png", "pdf")]
    plt.close(f)


def grid(vals, r, c):
    M = np.full((PROF["height"], PROF["width"]), np.nan)
    M[r, c] = vals
    return M


R = lambda n: pd.read_csv(RES / n)
# 1 EHSA
E = np.load(RES / "ehsa.npz")
C = E["C"]
col = {
    "Intensifying hot spot": "#5c1a00",
    "Persistent hot spot": "#a83c06",
    "Diminishing hot spot": "#d9825a",
    "Consecutive hot spot": O,
    "New hot spot": "#ffd23f",
    "Sporadic hot spot": "#f9b48d",
    "Oscillating hot spot": "#fbd9c4",
    "Historical hot spot": "#8e6fb0",
    "No pattern": "#ededed",
    "Any cold spot": "#a9cbf2",
}
M = np.full(C.shape, np.nan)
for i, k in enumerate(col):
    M[(np.char.find(C, "cold") >= 0) if k == "Any cold spot" else C == k] = i
f, ax = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained", width_ratios=[1.35, 1])
show(ax[0], M, cmap=ListedColormap(list(col.values())), vmin=-0.5, vmax=len(col) - 0.5)
ax[0].set_title("Emerging hot spot patterns, 1995-2025")
t = R("ehsa_patterns.csv").set_index("Pattern")
sh = {
    k: t.loc[[i for i in t.index if "cold" in i], "Area km2"].sum() if k == "Any cold spot" else t.loc[k, "Area km2"]
    for k in col
}
a = ax[1]
ks = [k for k in col][::-1]
a.barh(ks, [sh[k] for k in ks], color=[col[k] for k in ks], ec=MUT, lw=0.4, height=0.65)
a.set_title("Area of each pattern (also the map key)")
a.set_xlabel("km²")
a.tick_params(axis="y", length=0, labelcolor=INK)
a.set_xlim(0, 98)
for i, k in enumerate(ks):
    a.annotate(f"{sh[k]:.1f}", (sh[k], i), xytext=(3, 0), textcoords="offset points", va="center", fontsize=8)
save(f, "fig1_emerging_hot_spots")
# 2 conformal
with rasterio.open(RES / "Conformal_2026_95pct.tif") as r:
    m = r.read(1).astype(float)
    m[m == 0] = np.nan
cm = ["#d9e8fa", "#c4c4c4", O]
f, ax = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained", width_ratios=[1.35, 1])
show(ax[0], m, cmap=ListedColormap(cm), vmin=0.5, vmax=3.5)
ax[0].set_title("2026 forecast with 95% target coverage")
ax[0].legend(
    handles=[
        Patch(fc=cm[i], ec=MUT, lw=0.4, label=l) for i, l in ((2, "Hot spot"), (1, "Uncertain"), (0, "Not a hot spot"))
    ],
    loc="upper center",
    bbox_to_anchor=(0.5, 0),
    ncols=3,
    frameon=False,
)
t = R("conformal_by_year.csv")
t = t[(t.Method == "Class-conditional") & (t["Target coverage %"] == 95)]
a = ax[1]
a.grid(axis="y", color=G)
a.axhline(95, color=INK, ls=(0, (3, 3)), lw=1)
for c, k, l in ((O, "Coverage of hot cells %", "Hot cells"), (B, "Coverage of not-hot cells %", "Other cells")):
    a.plot(t.Year, t[k], color=c, marker="o", lw=2, label=l)
a.set(ylim=(75, 100), title="How often the truth was inside the forecast (dashed: target)", ylabel="Coverage, %")
a.legend(frameon=False, loc="lower right")
save(f, "fig2_conformal_forecast")
# 3 causes
f, ax = plt.subplots(1, 3, figsize=(14, 4), layout="constrained", width_ratios=[1, 1, 1.15])
s = R("shap_change.csv").iloc[::-1]
a = ax[0]
a.grid(axis="x", color=G)
a.set_axisbelow(True)
a.barh(s.Factor, s["Mean |SHAP| C"], color=B, height=0.6)
a.set_title("What the model uses to explain warming")
a.set_xlabel("Mean |SHAP|, °C")
a.tick_params(axis="y", length=0, labelcolor=INK)
a.set_xlim(0, 1.3)
for i, v in enumerate(s["Mean |SHAP| C"]):
    a.annotate(f"{v:.2f}", (v, i), xytext=(3, 0), textcoords="offset points", va="center", fontsize=8)
q = np.load(RES / "shap_values.npz")
nm = list(q["nc"])
a = ax[1]
a.axhline(0, color=MUT, lw=0.8)
a.axvline(0, color=MUT, lw=0.8)
a.grid(color=G)
for k, c, l in (
    ("Built-up change", O, "Built-up"),
    ("Bare soil change", B, "Bare soil"),
    ("Vegetation change", A, "Vegetation"),
):
    j = nm.index(k)
    x, y = q["Xc"][:, j], q["Sc"][:, j]
    bins = np.arange(-85, 90, 10)
    g = pd.Series(y).groupby(pd.cut(x, bins), observed=False)
    ct = g.count().values
    a.plot(((bins[1:] + bins[:-1]) / 2)[ct >= 50], g.mean().values[ct >= 50], color=c, lw=2, marker="o", ms=4, label=l)
a.set(
    title="Effect of land-cover change on LST",
    xlabel="Change in land cover, points of cell area",
    ylabel="Mean SHAP effect, °C",
)
a.legend(frameon=False)
t = R("landcover_by_history.csv").set_index("Land cover %")
a = ax[2]
cols = {"Built-up": O, "Bare soil": "#c9a27a", "Agriculture": "#ffd23f", "Vegetation": A, "Water": B}
bt = np.zeros(4)
for k, c in cols.items():
    v = t.loc[k, [f"New {y}" for y in LY]].values
    a.bar([str(y) for y in LY], v, bottom=bt, color=c, width=0.65, ec="white", lw=1.5, label=k)
    for i, (h, z) in enumerate(zip(v, bt)):
        if h > 6:
            a.text(i, z + h / 2, f"{h:.0f}", ha="center", va="center", fontsize=8, color=INK)
    bt += v
a.set(title="Land cover inside today's new hot spots", ylabel="% of area")
a.legend(frameon=False, loc="center left", bbox_to_anchor=(1, 0.5))
save(f, "fig3_causes_of_new_hot_spots")
# 4 GWR
g = np.load(RES / "gwr.npz")
sd = R("gwr_coefficients.csv").set_index("Factor (per 1 SD)")["1 SD"]
f, ax = plt.subplots(1, 2, figsize=(10.5, 4.3), layout="constrained")
for a, k in zip(ax, ("Built-up change", "Bare soil change")):
    im = show(
        a,
        grid(g["B"][:, 1 + list(g["names"]).index(k)] / sd[k] * 10, g["r"], g["c"]),
        cmap=DIV,
        norm=TwoSlopeNorm(0, -1, 1),
    )
    a.set_title(f"Local effect of +10 points {k.replace(' change', '').lower()}")
f.colorbar(im, ax=ax, shrink=0.75, label="LST change, °C", extend="both")
save(f, "fig4_gwr_local_effects")
# 5 scenarios
t = R("cooling_scenarios.csv").iloc[::-1]
f, ax = plt.subplots(1, 2, figsize=(13, 4.4), layout="constrained", width_ratios=[1.1, 1])
a = ax[0]
y = np.arange(len(t))
v = t["LST change in hot spots C (same-cell)"].values
a.grid(axis="x", color=G)
a.set_axisbelow(True)
a.axvline(0, color=INK, lw=0.8)
a.barh(y, v, color=B, height=0.55, label="Same-cell estimate (95% range)")
a.errorbar(v, y, xerr=[v - t["95% low"], t["95% high"] - v], fmt="none", ecolor=INK, lw=1, capsize=2)
a.scatter(t["LST change in hot spots C (XGBoost)"], y, color=O, zorder=3, s=36, ec="white", label="XGBoost estimate")
a.set_yticks(y, [s.replace(" in hot spots", "\nin hot spots", 1).replace(", placed", ",\nplaced") for s in t.Scenario])
a.tick_params(axis="y", length=0, labelcolor=INK)
a.set(title="LST change inside the 2026 hot spots", xlabel="°C")
a.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncols=2)
z = np.load(RES / "scenario_maps.npz")
im = show(ax[1], np.where(z["ok"], z["s4"], np.nan), cmap=COOL, vmin=-3, vmax=0)
ax[1].set_title("Scenario 4: greening bare and built-up land in hot spots")
f.colorbar(im, ax=ax[1], shrink=0.75, label="LST change, °C (same-cell estimate)")
save(f, "fig5_cooling_scenarios")
# workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

sheets = {
    "EHSA patterns": "ehsa_patterns",
    "Conformal summary": "conformal_summary",
    "Conformal by year": "conformal_by_year",
    "SHAP where hot": "shap_levels",
    "SHAP where hotter": "shap_change",
    "Explanation accuracy": "explain_accuracy",
    "GWR fit": "gwr_fit",
    "GWR coefficients": "gwr_coefficients",
    "Land cover by history": "landcover_by_history",
    "New hot spot transitions": "new_hotspot_transitions",
    "Land cover effects": "landcover_effects",
    "Cooling scenarios": "cooling_scenarios",
    "Scenario holdout": "scenario_holdout",
    "Forecast LST only": "forecast_base",
    "Forecast with NDVI NDBI LULC": "forecast_extra",
}
with pd.ExcelWriter(RES / "Advanced_results.xlsx", engine="openpyxl") as w:
    for n, s in sheets.items():
        R(f"{s}.csv").round(4).to_excel(w, sheet_name=n, index=False)
        ws = w.sheets[n]
        ws.freeze_panes = "B2"
        for i, c in enumerate(ws.columns, 1):
            ws.column_dimensions[get_column_letter(i)].width = min(60, max(len(str(x.value or "")) for x in c) + 2)
            [setattr(x, "font", Font(name="Arial", size=10, bold=x.row == 1)) for x in c]
