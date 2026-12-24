"""Figure 2, workflow. Thumbnails are the study's own maps."""

from article_figures import *
from matplotlib.patches import FancyBboxPatch

D = load()
f = plt.figure(figsize=(10, 12.6))
ax = f.add_axes([0, 0, 1, 1])
ax.set(xlim=(0, 100), ylim=(0, 126))
ax.axis("off")
COL = {
    "d": ("#1f4e79", "#eef4fa"),
    "p": ("#4a4a4a", "#f4f4f4"),
    "y": ("#1f6fd0", "#edf4fd"),
    "h": ("#c94a08", "#fef2eb"),
    "c": ("#0a7a5c", "#ebf7f3"),
    "o": ("#5b3a8c", "#f4f0fa"),
}


def box(x, y, w, h, k, head, lines=(), fs=13.2, hh=4.6):
    e, bg = COL[k]
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1", fc=bg, ec=e, lw=1.6))
    ax.add_patch(FancyBboxPatch((x, y + h - hh), w, hh, boxstyle="round,pad=0,rounding_size=1", fc=e, ec=e, lw=1.6))
    ax.text(
        x + w / 2, y + h - hh / 2 - 0.1, head, color="white", weight="bold", ha="center", va="center", fontsize=14.2
    )
    for i, s in enumerate(lines):
        ax.text(x + 1.6, y + h - hh - 2.3 - i * 2.95, s, fontsize=fs, va="center", color=INK)


def arr(x0, y0, x1, y1):
    ax.annotate(
        "",
        (x1, y1),
        (x0, y0),
        arrowprops=dict(arrowstyle="-|>,head_width=.4,head_length=.7", color=INK, lw=2, shrinkA=0, shrinkB=0),
    )


def thumb(a, x, t, s, **k):
    q = f.add_axes([(x - 1.6) / 100, 101.4 / 126, 0.235, 16.6 / 126])
    q.imshow(a, extent=EXT, interpolation="nearest", **k)
    q.plot(ux, uy, color=INK, lw=0.8)
    q.set(xlim=(X0, X1), ylim=(Y0, Y1))
    q.axis("off")
    ax.text(x + 10.2, 99.2, t, ha="center", fontsize=14, weight="bold")
    ax.text(x + 10.2, 96.6, s, ha="center", fontsize=12.4)


box(2, 94.5, 96, 30, "d", "1  Data: Landsat 5, 7, 8 and 9, Keraniganj, 1995–2025")
a, tr, crs = lulc_raw(2025)
o = np.full((646 * 2, 859 * 2)[:1] + (859 * 2,), np.nan, "float32")
o = np.full((int((b.top - b.bottom) / 30), int((b.right - b.left) / 30)), np.nan, "float32")
reproject(
    a.astype("float32"),
    o,
    src_transform=tr,
    src_crs=crs,
    dst_transform=rasterio.transform.from_origin(b.left, b.top, 30, 30),
    dst_crs=PROF["crs"],
    src_nodata=np.nan,
    dst_nodata=np.nan,
    resampling=Resampling.nearest,
)
thumb(o, 4, "Land cover", "4 maps, 30 m", cmap=ListedColormap([LC[k] for k in CLASS]), vmin=-0.5, vmax=4.5)
thumb(D["LST"][-1], 27.5, "Surface temp. (LST)", "31 springs, 120 m", cmap="inferno")
thumb(D["NDVI"][-1], 51.5, "NDVI", "31 springs, 30 m", cmap="YlGn", vmin=0, vmax=0.75)
thumb(D["NDBI"][-1], 75, "NDBI", "31 springs, 30 m", cmap="PuOr_r", vmin=-0.45, vmax=0.25)
arr(50, 94.5, 50, 91.6)
box(2, 73.6, 96, 17.8, "p", "2  Preparation")
[
    [ax.text(x, 84.6 - i * 2.85, s, fontsize=13.2, va="center") for i, s in enumerate(L)]
    for x, L in (
        (
            4,
            (
                "Cloud, shadow and saturation masks",
                "March–May medians (LST, NDVI, NDBI)",
                "Random forest land-cover maps,",
                "tested on held-out spatial blocks",
            ),
        ),
        (53, ("NDVI and NDBI harmonised", "across Landsat sensors", "All layers on one 120 m grid", "(13,672 cells)")),
    )
]
for x in (17, 50, 83):
    arr(x, 73.6, x, 70.9)
box(
    2,
    40.5,
    30.5,
    30.2,
    "y",
    "3  Yearly means",
    (
        "LST, NDVI and NDBI",
        "17 time-series models and",
        "12 with extra predictors",
        "Forecast to 2040",
        "Compared with last year",
        "and long-term mean",
        "LST trend checked against",
        "March–May air temperature",
    ),
)
box(
    34.7,
    40.5,
    30.5,
    30.2,
    "h",
    "4  Hot spots",
    (
        "Getis-Ord Gi* hot spots",
        "Emerging hot spot types",
        "(space-time trend)",
        "Logistic regression, random",
        "forest, gradient boosting",
        "Compared with simple maps",
        "Conformal prediction:",
        "hot, uncertain or clear",
    ),
)
box(
    67.4,
    40.5,
    30.6,
    30.2,
    "c",
    "5  Causes and cooling",
    (
        "Land-cover change matrix",
        "LST before and after",
        "conversion",
        "XGBoost with SHAP",
        "Geographically weighted",
        "regression",
        "Same-cell fixed effects",
        "Greening scenarios",
    ),
)
for x in (17, 50, 83):
    arr(x, 40.5, x, 37.4)
box(
    2,
    21.5,
    96,
    15.7,
    "p",
    "6  Checks",
    (
        "Rolling origin: every forecast uses only earlier years; test years 2016–2025",
        "Leakage test: later data replaced by noise, forecasts must not change",
        "Causes: 2 km spatial-block cross-validation; scenarios tested on 2015–2025 change",
    ),
)
arr(50, 21.5, 50, 18.5)
box(2, 5.5, 96, 12.8, "o", "7  Outputs")
[
    [ax.text(x, 10.8 - i * 3.15, s, fontsize=13.2, va="center") for i, s in enumerate(L)]
    for x, L in (
        (4, ("Yearly outlook to 2040", "with 95% bands")),
        (33, ("Hot spot maps for 2026 and 2030", "with stated uncertainty")),
        (68, ("Why hot spots appear, and", "how much greening cools")),
    )
]
f.savefig(OUT / "Figure_2.png", dpi=300, bbox_inches="tight")
f.savefig(OUT / "Figure_2.pdf", bbox_inches="tight")
