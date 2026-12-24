"""Shared data for the advanced hot spot analyses. Everything is put on the 120 m LST grid."""

import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / d) for d in ("", "yearly", "hotspots", "causes")]
from paths import *
import json
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import reproject, Resampling
from rasterio.features import geometry_mask
from scipy import ndimage
import hotspot as H

RES, FIG, YEARS = RES_CAUSES, FIG_CAUSES, H.YEARS
PROF, BOUNDS = H.grid()
LY = [1995, 2005, 2015, 2025]
CLASS = {
    "Water": 0,
    "Built-up": 1,
    "Agriculture": 2,
    "Vegetation": 3,
    "Bare soil": 4,
}  # codes matched to the area table


def to_grid(a, tr, crs):
    out = np.full((PROF["height"], PROF["width"]), np.nan, "float32")
    reproject(
        a.astype("float32"),
        out,
        src_transform=tr,
        src_crs=crs,
        dst_transform=PROF["transform"],
        dst_crs=PROF["crs"],
        src_nodata=np.nan,
        dst_nodata=np.nan,
        resampling=Resampling.average,
    )
    return out.astype(float)


def index(v, y):
    with rasterio.open(RASTER / v / f"Keraniganj_{v}_{y}_MAR_MAY_ROY_ON.tif") as r:
        return to_grid(r.read(1), r.transform, r.crs)


def lulc_raw(y):
    """30 m class map; water (0) separated from outside (also 0) with the boundary polygon."""
    g = [f["geometry"] for f in json.load(open(BOUNDARY / "Keraniganj.geojson"))["features"]]
    with rasterio.open(RASTER / "LULC" / f"Keraniganj_LULC_{y}_Final.tif") as r:
        a = r.read(1).astype(float)
        a[(a == 0) & geometry_mask(g, a.shape, r.transform)] = np.nan
        return a, r.transform, r.crs


def lulc(y):
    a, tr, crs = lulc_raw(y)
    return {k: 100 * to_grid(np.where(np.isfinite(a), a == c, np.nan), tr, crs) for k, c in CLASS.items()}


def focal(a, size):
    ok = np.isfinite(a)
    w = ndimage.uniform_filter(ok * 1.0, size, mode="constant")
    return np.where(ok, ndimage.uniform_filter(np.where(ok, a, 0), size, mode="constant") / np.maximum(w, 1e-9), np.nan)


def load():
    f = RES / "grid_data.npz"
    if not f.exists():
        d = {
            "LST": H.lst_stack(),
            "NDVI": np.array([index("NDVI", y) for y in YEARS]),
            "NDBI": np.array([index("NDBI", y) for y in YEARS]),
        }
        for y in LY:
            for k, v in lulc(y).items():
                d[f"{k}_{y}"] = v
        np.savez_compressed(f, **d)
    return dict(np.load(f))


def save_tif(name, a, nodata=-9999, dtype="float32"):
    p = PROF.copy()
    p.update(count=1, dtype=dtype, nodata=nodata, compress="deflate")
    with rasterio.open(RES / name, "w", **p) as r:
        r.write(np.where(np.isfinite(a), a, nodata).astype(dtype), 1)


def blocks(shape, m=2000):
    n = round(m / 120)
    r, c = np.indices(shape)
    return r // n * 1000 + c // n


AREA = H.cell_area()  # km2 inside the boundary for each cell; sums to 190.8
