"""One entry point for paper figures, a small audit smoke run, or full rerun."""

import argparse, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(*args):
    subprocess.run([sys.executable, *map(str, args)], cwd=ROOT, check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode", choices=["figures", "smoke", "full"], default="figures")
    a = p.parse_args()
    if a.mode == "figures":
        run(ROOT / "experiments/analysis/run_paper.py")
    elif a.mode == "smoke":
        run("-m", "pytest", "-q", ROOT / "experiments/tests")
    else:
        run(ROOT / "experiments/data/download_sources.py")
        run(ROOT / "experiments/data/prepare.py", "--sample")
        run(
            ROOT / "experiments/run_census.py",
            "--collection",
            ROOT / "outputs/data/subelections",
        )
        run(
            ROOT / "experiments/analysis/compare_census.py",
            "--census",
            ROOT / "outputs/census",
            "--output",
            ROOT / "outputs/paper-count-comparison.json",
        )
        run(
            ROOT / "experiments/analysis/run_paper.py",
            "--census",
            ROOT / "outputs/census",
            "--catalog",
            ROOT / "outputs/data/subelections/catalog.csv",
        )


if __name__ == "__main__":
    main()
