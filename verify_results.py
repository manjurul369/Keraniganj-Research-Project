"""Compare the regenerated tables in results/ with the published ones in reference_results/.

The published tables are not in the repository. The authors can place them in reference_results/.

    python verify_results.py                 all tables
    python verify_results.py --part causes   one part
    python verify_results.py --tolerance 0   ask for exact equality (up to 1e-9)

A number passes if it differs by no more than the tolerance times the typical size of its column.
Exit code 0 means that every table agrees.
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
RESULTS = Path(os.environ.get("KERANIGANJ_RESULTS", ROOT / "results"))


def compare(ref, new, tol):
    """Return (numbers compared, numbers outside the tolerance, largest relative difference, where)."""
    a, b = pd.read_csv(ref), pd.read_csv(new)
    if list(a.columns) != list(b.columns) or len(a) != len(b):
        return 0, 1, np.inf, "different rows or columns"
    n = bad = 0
    worst, where = 0.0, ""
    for c in a.columns:
        if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]) and a[c].dtype != bool:
            x, y = a[c].to_numpy(float), b[c].to_numpy(float)
            size = np.nanmean(np.abs(x)) if np.isfinite(x).any() else 1.0
            d = np.abs(x - y) / (size or 1.0)
            d[np.abs(x - y) < 1e-12] = 0  # rounding error around zero
            d[np.isnan(x) & np.isnan(y)] = 0
            d = np.where(np.isnan(d), np.inf, d)
        else:
            d = np.where(a[c].fillna("").astype(str) == b[c].fillna("").astype(str), 0, np.inf)
        n += len(d)
        bad += int((d > tol + 1e-9).sum())
        if len(d) and d.max() > worst:
            worst, where = float(d.max()), c
    return n, bad, worst, where


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--part", choices=["yearly", "hotspots", "causes", "article"])
    p.add_argument("--tolerance", type=float, default=0.01)
    a = p.parse_args()
    if not (ROOT / "reference_results").exists():
        print("reference_results/ is missing. The published tables are not part of this repository.")
        return 1
    total = wrong = tables = 0
    for ref in sorted((ROOT / "reference_results" / (a.part or "")).rglob("*.csv")):
        name = ref.relative_to(ROOT / "reference_results")
        new = RESULTS / name
        if new.exists():
            n, bad, worst, where = compare(ref, new, a.tolerance)
        else:
            n, bad, worst, where = 0, 1, np.inf, "not found: run run_all.py first"
        total, wrong, tables = total + n, wrong + bad, tables + 1
        note = f"largest difference {100 * worst:.4f}% ({where})" if worst else "identical"
        print(f"{'ok  ' if not bad else 'FAIL'} {str(name):48} {n:6} values  {note}")
    print(
        f"\n{total - wrong if wrong <= total else 0}/{total} values in {tables} tables agree (tolerance {100 * a.tolerance:g}%)."
    )
    return 1 if wrong or not tables else 0


if __name__ == "__main__":
    sys.exit(main())
