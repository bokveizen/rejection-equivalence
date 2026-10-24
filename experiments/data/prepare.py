"""Convert pinned approval sources, create the parent catalog and sample profiles."""

import argparse, csv, subprocess, sys
from pathlib import Path
from import_approval_sources import build_preflib, build_pabulib

ROOT = Path(__file__).resolve().parents[2]


def prepare(sources, data):
    data.mkdir(parents=True, exist_ok=True)
    for kind, folder, fn in [
        ("preflib", "preflib-approval-full-v2", build_preflib),
        ("pabulib", "pabulib-approval-v2", build_pabulib),
    ]:
        fn(sources / kind, data / folder)
    rows = []
    for folder in ["preflib-approval-full-v2", "pabulib-approval-v2"]:
        with (data / folder / "catalog.csv").open() as f:
            for row in csv.DictReader(f):
                for key in [
                    "profile_path",
                    "matrix_path",
                    "categories_path",
                    "metadata_path",
                ]:
                    if row.get(key):
                        row[key] = folder + "/" + row[key]
                rows.append(row)
    expected = list(
        csv.DictReader(
            (ROOT / "experiments/data/sources/expected-parent-catalog.csv").open()
        )
    )
    lookup = {(r["dataset"], r["profile_id"]): r for r in rows}
    assert len(lookup) == len(expected), (len(lookup), len(expected))
    canonical = []
    for e in expected:
        r = lookup[e["dataset"], e["profile_id"]]
        for key in ("n", "m", "approval_incidences", "approval_code"):
            if key in e and e[key] != "":
                assert str(r[key]) == e[key], (e["profile_id"], key)
        canonical.append({key: r.get(key, e[key]) for key in e})
    with (data / "current-catalog.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(expected[0]))
        w.writeheader()
        w.writerows(canonical)
    return len(canonical)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources", type=Path, default=ROOT / "outputs/sources")
    p.add_argument("--data", type=Path, default=ROOT / "outputs/data")
    p.add_argument("--sample", action="store_true")
    a = p.parse_args()
    print("Converted", prepare(a.sources, a.data), "parent profiles")
    if a.sample:
        subprocess.run(
            [
                sys.executable,
                str(Path(__file__).with_name("sample_real_subelections.py")),
                "--data",
                str(a.data),
                "--output",
                str(a.data / "subelections"),
                "--n",
                "200",
                "--m",
                "12",
                "--replicates",
                "3",
                "--seed",
                "20261008",
            ],
            check=True,
        )


if __name__ == "__main__":
    main()
