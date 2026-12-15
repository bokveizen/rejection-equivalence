"""Regenerate all current paper/Appendix F artifacts from saved exact counts."""

import argparse, gzip, hashlib, json, math, shutil, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def unpack_reference(dest):
    ref = ROOT / "experiments/results/reference"
    dest.mkdir(parents=True, exist_ok=True)
    for name in ["rates.csv", "comparisons.csv", "cells.csv"]:
        with (
            gzip.open(ref / (name + ".gz"), "rb") as src,
            (dest / name).open("wb") as out,
        ):
            shutil.copyfileobj(src, out)
    for name in ["theory.json", "validation.json", "summary.json"]:
        shutil.copy2(ref / name, dest / name)
    return dest


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=ROOT / "outputs/paper")
    p.add_argument("--census", type=Path)
    p.add_argument("--catalog", type=Path)
    a = p.parse_args()
    output = a.output.resolve()
    art = output / "empirical_data"
    fig = output / "figures"
    art.mkdir(parents=True, exist_ok=True)
    fig.mkdir(exist_ok=True)
    census = a.census.resolve() if a.census else unpack_reference(output / "census")
    ref = ROOT / "experiments/results/reference"
    catalog = a.catalog or ref / "catalog.csv"
    # Scripts share the output context and retain the established statistical definitions.
    for name in [
        "build_summary.py",
        "build_density_summary.py",
        "build_appendix_summary.py",
        "plot_summary.py",
        "summary.json",
        "density_summary.json",
    ]:
        shutil.copy2(Path(__file__).parent / name, art / name)
    stats = json.loads((ref / "supporting-statistics.json").read_text())
    if a.census:
        stats["source_hashes"] = {
            n: hashlib.sha256((census / n).read_bytes()).hexdigest()
            for n in stats["source_hashes"]
        }
    stats_path = art / "supporting-statistics.json"
    stats_path.write_text(json.dumps(stats, indent=2) + "\n")

    def run(name, *args):
        subprocess.run([sys.executable, str(art / name), *map(str, args)], check=True)

    run(
        "build_summary.py",
        "--census",
        census,
        "--statistics",
        stats_path,
        "--output",
        art,
    )
    run("build_density_summary.py", "--census", census, "--output", art)
    run("plot_summary.py")
    run(
        "build_appendix_summary.py",
        "--census",
        census,
        "--catalog",
        catalog,
        "--output",
        art,
        "--figures",
        fig,
        "--bootstrap-replicates",
        20000,
        "--seed",
        20261013,
    )
    expected = ROOT / "experiments/results/expected"
    checked = []
    for name in ["summary.json", "density_summary.json", "appendix_summary.json"]:
        actual = json.loads((art / name).read_text())
        target = json.loads((expected / name).read_text())

        # Generated provenance describes actual paths/hashes; numerical outcomes remain the test target.
        def clean(x):
            if isinstance(x, dict):
                return {
                    k: clean(v)
                    for k, v in x.items()
                    if k
                    not in [
                        "catalog",
                        "census",
                        "output",
                        "source_paths",
                        "source_hashes",
                        "source_sha256",
                        "catalog_sha256",
                        "statistics_sha256",
                    ]
                }
            if isinstance(x, list):
                return [clean(v) for v in x]
            return x

        def same(x, y):
            if isinstance(x, dict) and isinstance(y, dict):
                return x.keys() == y.keys() and all(same(x[k], y[k]) for k in x)
            if isinstance(x, list) and isinstance(y, list):
                return len(x) == len(y) and all(same(u, v) for u, v in zip(x, y))
            if isinstance(x, float) and isinstance(y, (float, int)):
                return math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-14)
            return x == y

        if not same(clean(actual), clean(target)):
            raise ValueError("Paper numerical summary differs from reference: " + name)
        checked.append(name)
    (output / "reproduction-validation.json").write_text(
        json.dumps(
            {
                "status": "PASS",
                "numerical_summaries_matched": checked,
                "mode": "new-census" if a.census else "saved-counts",
            },
            indent=2,
        )
        + "\n"
    )
    print("Paper artifacts:", art, "Figures:", fig)


if __name__ == "__main__":
    main()
