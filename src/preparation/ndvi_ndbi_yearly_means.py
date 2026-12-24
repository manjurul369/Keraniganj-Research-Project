"""Yearly March-May NDVI and NDBI from the 30 m TIFs: area-weighted mean inside the Keraniganj boundary.
The input data are not changed: the table is written to results/ and compared with data/yearly/."""

import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / d) for d in ("", "yearly", "hotspots", "causes")]
from paths import *
import json
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from rasterio.warp import transform_geom

Y = range(1995, 2026)
g = [transform_geom(4326, 32646, f["geometry"]) for f in json.load(open(BOUNDARY / "Keraniganj.geojson"))["features"]]
r = {}
for v in ("NDVI", "NDBI"):
    for y in Y:
        with rasterio.open(RASTER / v / f"Keraniganj_{v}_{y}_MAR_MAY_ROY_ON.tif") as f:
            a, t = f.read(1).astype(float), f.transform
        k = 10
        W = (
            rasterize(g, (a.shape[0] * k, a.shape[1] * k), transform=t * t.scale(1 / k), dtype="uint8")
            .reshape(a.shape[0], k, a.shape[1], k)
            .mean((1, 3))
        )
        s = np.isfinite(a)
        w = W[s] / W[s].sum()
        m = (a[s] * w).sum()
        q = s & (W > 0)
        r.setdefault(y, {"year": y, "season": "March-May"}).update(
            {
                f"{v}_mean": m,
                f"{v}_sd": np.sqrt(((a[s] - m) ** 2 * w).sum()),
                f"{v}_min": a[q].min(),
                f"{v}_max": a[q].max(),
                "valid_area_pct": 100 * W[s].sum() / W.sum(),
            }
        )
T = pd.DataFrame(r.values())
T["flag"] = np.where(T.valid_area_pct < 99, "part of the area has no clear observation", "")
T.round(6).to_csv(RES_YEARLY / "NDVI_NDBI_MarMay_1995_2025.csv", index=False)
print(T.round(4).to_string())
old = pd.read_csv(YEARLY / "NDVI_NDBI_MarMay_1995_2025.csv")
c = old.select_dtypes("number").columns
print("largest difference from data/yearly:", (T[c] - old[c]).abs().max().max())
