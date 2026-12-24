"""All input and output locations, relative to the repository root.

Set the environment variable KERANIGANJ_RESULTS to write the results somewhere else (used by the tests).
"""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
YEARLY, LANDCOVER, BOUNDARY, RASTER = (DATA / d for d in ("yearly", "landcover", "boundary", "raster"))

RESULTS = Path(os.environ.get("KERANIGANJ_RESULTS", ROOT / "results"))
RES_YEARLY, RES_HOTSPOTS, RES_CAUSES, RES_ARTICLE = (RESULTS / d for d in ("yearly", "hotspots", "causes", "article"))
FIG_YEARLY, FIG_HOTSPOTS, FIG_CAUSES, FIG_ARTICLE = (
    RESULTS / d / "figures" for d in ("yearly", "hotspots", "causes", "article")
)
for _d in (FIG_YEARLY, FIG_HOTSPOTS, FIG_CAUSES, FIG_ARTICLE):
    _d.mkdir(parents=True, exist_ok=True)
