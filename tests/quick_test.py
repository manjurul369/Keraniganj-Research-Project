"""Quick test (under a minute). Writes only to a temporary folder. Exit code 0 means that all checks passed.

The code checks use made-up numbers and need no data. The data checks run only if data/ and reference_results/ are there.

python tests/quick_test.py
"""

import os
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TMP = tempfile.TemporaryDirectory()
os.environ["KERANIGANJ_RESULTS"] = TMP.name
sys.path[:0] = [str(ROOT / "src" / d) for d in ("", "yearly", "hotspots")] + [str(ROOT)]

import ast

import numpy as np
import pandas as pd

import hotspot as H
import yearly_models as M

REF = ROOT / "reference_results"
FAST = ("Naive (last value)", "Long-term mean", "Linear trend", "Theil-Sen trend", "MLP")
BOOST, SPOT = "Gradient boosting", "Gi* hot spot"
checks = []


def check(name, ok, detail=""):
    checks.append(bool(ok))
    print(f"{'ok  ' if ok else 'FAIL'} {name}{'  ' + detail if detail else ''}", flush=True)


def code_checks():
    """Checks on made-up numbers, so that the code can be tested without the study data."""
    import run_all

    steps = [c.split()[0] for part in run_all.STEPS.values() for c, _ in part.values()]
    check("All scripts named in run_all.py exist", all((ROOT / "src" / s).is_file() for s in steps))
    files = sorted((ROOT / "src").rglob("*.py"))
    for f in files:
        ast.parse(f.read_text(encoding="utf-8"))
    check("All scripts can be read by Python", len(files) > 0, f"{len(files)} files")

    models = {k: M.A.MODELS[k] for k in FAST}
    rng = np.random.default_rng(0)
    years = np.arange(1995, 2026)
    line = pd.Series(30 + 0.05 * (years - 1995), years)
    trend = {k: models[k] for k in ("Linear trend", "Theil-Sen trend")}
    b = M.A.backtest(origins=[2018], models=trend, loader=lambda v: line)
    truth = 30 + 0.05 * (b.Origin + b.h - 1995)
    check("Trend models continue a straight line", len(b) > 0 and np.allclose(b.Predicted, truth, atol=1e-6))

    noisy = line + rng.normal(0, 0.5, len(line))
    changed = noisy.copy()
    changed[changed.index > 2018] = rng.normal(0, 100, (changed.index > 2018).sum())
    p, q = (M.A.backtest(origins=[2018], models=models, loader=lambda v, s=s: s) for s in (noisy, changed))
    check("Yearly leakage test on made-up data", len(p) > 0 and np.array_equal(p.Predicted, q.Predicted))

    base = H.ndimage.gaussian_filter(rng.normal(0, 1, (60, 60)), 4) * 20
    L = np.array([33 + base + rng.normal(0, 0.5, base.shape) for _ in H.YEARS])
    B = L.copy()
    B[-1] = rng.normal(30, 9, base.shape)
    S, HOT = H.fields(L)[SPOT]
    check("Made-up warm areas are found as hot spots", HOT[-1].any() and base[HOT[-1]].mean() > base[~HOT[-1]].mean())
    p, q = (H.predict(*H.fields(x)[SPOT], 2024, 1, names=[BOOST])[BOOST] for x in (L, B))
    check("Hot spot leakage test on made-up data", np.isfinite(p).any() and np.array_equal(p, q, equal_nan=True))


def input_data():
    for v in M.VARS:
        s = M.load(v)
        check(f"{v}: 31 years, no gaps", list(s.index) == list(range(1995, 2026)) and s.notna().all())
    L = H.lst_stack()
    check("LST maps: 31 years on a 162 x 216 grid", L.shape == (31, 162, 216))
    yearly = np.nanmean(L, (1, 2))
    check("LST maps agree with the yearly table", np.abs(yearly - M.load("LST").to_numpy()).max() < 0.1)
    area = H.cell_area()
    check("Cell areas add up to 190.8 km2", abs(area.sum() - 190.8235) < 1e-6)
    share = pd.read_csv(ROOT / "data/landcover/LULC_area_1995_2025.csv").groupby("year").percent.sum()
    check("Land-cover shares add up to 100%", len(share) == 4 and (share - 100).abs().max() < 0.01)
    return L


def yearly_forecasts():
    fast = {k: M.A.MODELS[k] for k in FAST}
    ref = pd.read_csv(REF / "yearly/backtest_time_series_models.csv")
    keys = ["Variable", "Model", "Origin", "h"]
    new = M.A.backtest(models=fast).merge(ref, on=keys, suffixes=("", " ref"))
    for k in fast:
        g = new[new.Model == k]
        gap = (g.Predicted - g["Predicted ref"]).abs().max()
        check(
            f"Yearly backtest, {k}", len(g) == 120 and gap < 0.01, f"{len(g)} forecasts, largest difference {gap:.1e}"
        )

    rng = np.random.default_rng(0)

    def corrupted(v):
        s = M.load(v).copy()
        s[s.index > 2018] = rng.normal(0, 100, (s.index > 2018).sum())
        return s

    a, b = (M.A.backtest(origins=[2018], models=fast, loader=f) for f in (M.load, corrupted))
    check("Yearly leakage test: random numbers after 2018 change no forecast", np.array_equal(a.Predicted, b.Predicted))


def hot_spot_forecast(L):
    model, d, y = BOOST, SPOT, 2025
    S, HOT = H.fields(L)[d]
    p = H.predict(S, HOT, y - 1, 1, names=[model])[model]
    e = H.evaluate(p, HOT[y - 1995], H.expected_share(HOT, S, y - 1, d), (S[y - 1995], HOT[y - 1996]))
    r = pd.read_csv(REF / "hotspots/bt_B_1.csv")
    f1 = r[(r.Year == y) & (r.Model == model)].F1.iloc[0]
    check("Hot spot forecast for 2025, F1", abs(e["F1"] - f1) < 0.01, f"{e['F1']:.3f}, published {f1:.3f}")

    B = L.copy()
    B[-1] = np.where(np.isfinite(L[-1]), np.random.default_rng(1).normal(30, 9, L[-1].shape), np.nan)
    q = H.predict(*H.fields(B)[d], y - 1, 1, names=[model])[model]
    check("Hot spot leakage test: a random 2025 map changes no forecast for 2025", np.array_equal(p, q, equal_nan=True))


if __name__ == "__main__":
    t = time.time()
    code_checks()
    if (ROOT / "data/yearly/LST.csv").exists() and REF.exists():
        maps = input_data()
        yearly_forecasts()
        hot_spot_forecast(maps)
    else:
        print("The study data are not in this folder, so the data checks were skipped (see data/README.md).")
    print(f"\n{sum(checks)}/{len(checks)} checks passed in {time.time() - t:.0f} s.")
    TMP.cleanup()
    sys.exit(0 if all(checks) else 1)
