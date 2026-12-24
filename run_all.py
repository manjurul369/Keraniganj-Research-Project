"""Run the whole analysis in the right order.

    python run_all.py                      everything
    python run_all.py --part yearly        one part: yearly, hotspots, causes or article
    python run_all.py --jobs 1             one step at a time (default: up to 3 at once)
    python run_all.py --list               show the steps and what each one needs

The input data are not in the repository. data/README.md lists the files that must be in data/.
The parts build on each other: causes needs hotspots, and article needs all of the others.
Each step writes a log to results/logs/.
"""

import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTS = Path(os.environ.get("KERANIGANJ_RESULTS", ROOT / "results"))

# name: (script and arguments, steps that must finish first)
STEPS = {
    "yearly": {
        "a0": ("preparation/ndvi_ndbi_yearly_means.py", []),
        "a1": ("yearly/a1_backtests.py", []),
        "a2": ("yearly/a2_accuracy_and_forecast.py", ["a1"]),
        "a3": ("yearly/a3_forecast_2040.py", ["a2"]),
        "a4": ("yearly/a4_figures.py", ["a2"]),
    },
    "hotspots": {
        "b1_A1": ("hotspots/hotspot.py A 1", []),
        "b1_A5": ("hotspots/hotspot.py A 5", []),
        "b1_B1": ("hotspots/hotspot.py B 1", []),
        "b1_B5": ("hotspots/hotspot.py B 5", []),
        "b1_A1_air": ("hotspots/hotspot.py A 1 air", []),
        "b1_B1_air": ("hotspots/hotspot.py B 1 air", []),
        "b2": ("hotspots/b2_leakage_test.py", []),
        "b3": ("hotspots/b3_maps_2026_2030.py", []),
        "b4": ("hotspots/b4_calibration.py", []),
        "b5": (
            "hotspots/b5_figures_and_tables.py",
            ["b1_A1", "b1_A5", "b1_B1", "b1_B5", "b1_A1_air", "b1_B1_air", "b2", "b3", "b4"],
        ),
    },
    "causes": {
        "c1": ("causes/c1_emerging_hot_spots.py", []),
        "c2_base": ("causes/c2_forecast_with_land_data.py base", ["c1"]),
        "c2_extra": ("causes/c2_forecast_with_land_data.py extra", ["c1"]),
        "c3": ("causes/c3_conformal_zones.py", ["c2_extra"]),
        "c4": ("causes/causes.py", ["c1", "b3"]),
        "c5": ("causes/scenarios.py", ["c1", "b3"]),
        "c6": ("causes/c6_scenario_holdout.py", ["c1", "b3"]),
        "c7": ("causes/c7_builtup_curve.py", ["c1"]),
        "c8": ("causes/c8_figures_and_tables.py", ["c2_base", "c3", "c4", "c5", "c6", "c7"]),
    },
    "article": {
        "d1": ("article/d1_article_statistics.py", ["c1"]),
        "d2": ("article/article_figures.py", ["d1", "a3", "b5", "c8"]),
        "d3": ("article/figure2_workflow.py", ["c1"]),
        "d4": ("article/figureS1.py", ["b5"]),
    },
}


def run(name, command):
    log = RESULTS / "logs" / f"{name}.log"
    t = time.time()
    with open(log, "w") as f:
        code = subprocess.run(
            [sys.executable, *command.split()], cwd=ROOT / "src", stdout=f, stderr=subprocess.STDOUT
        ).returncode
    return name, code, time.time() - t, log


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--part", choices=STEPS)
    p.add_argument("--jobs", type=int, default=min(3, max(1, (os.cpu_count() or 4) // 3)))
    p.add_argument("--list", action="store_true")
    a = p.parse_args()
    todo = {k: v for part, steps in STEPS.items() if a.part in (None, part) for k, v in steps.items()}
    if a.list:
        for k, (c, need) in todo.items():
            print(f"{k:10} src/{c:48} needs: {', '.join(need) or '-'}")
        return 0
    if not (ROOT / "data/yearly/LST.csv").exists():
        print("The input data are missing. data/README.md lists the files that are needed.")
        return 1
    (RESULTS / "logs").mkdir(parents=True, exist_ok=True)
    start, done, failed, running, total = time.time(), set(), [], set(), len(todo)
    with ThreadPoolExecutor(a.jobs) as pool:
        while todo or running:
            for k in [
                k
                for k, (_, need) in todo.items()
                if not failed and all(n in done or n not in todo and n not in {r.step for r in running} for n in need)
            ]:
                if len(running) >= a.jobs:
                    break
                f = pool.submit(run, k, todo.pop(k)[0])
                f.step = k
                running.add(f)
            if not running:
                break
            finished, running = wait(running, return_when=FIRST_COMPLETED)
            for f in finished:
                name, code, sec, log = f.result()
                done.add(name) if code == 0 else failed.append(name)
                print(
                    f"[{len(done):2}/{total}] {name:10} {'done' if code == 0 else 'FAILED, see ' + str(log)} ({sec:.0f} s)",
                    flush=True,
                )
    print(
        f"{'Failed: ' + ', '.join(failed) if failed else 'All steps finished'} in {(time.time() - start) / 60:.1f} min"
    )
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
