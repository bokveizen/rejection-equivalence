"""Compare fresh acceptance and pairwise rejection counts with the paper snapshot."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path
import time

ROOT = Path(__file__).resolve().parents[2]
RATE_FIELDS = ("committees", "passed", "failed", "unknown")
PAIR_FIELDS = (
    "samples",
    "common_failures",
    "right_failures",
    "left_failures",
    "right_only_failures",
    "left_only_failures",
    "union_failures",
    "unresolved_pairs",
)


def load_reference(reference):
    rates, pairs, cells = {}, {}, {}
    with gzip.open(reference / "rates.csv.gz", "rt") as stream:
        for row in csv.DictReader(stream):
            key = row["subelection_id"], int(row["k"]), row["notion"]
            rates[key] = tuple(int(row[field]) for field in RATE_FIELDS)
    with gzip.open(reference / "comparisons.csv.gz", "rt") as stream:
        for row in csv.DictReader(stream):
            if row["epsilon"] != "0.05":
                continue
            key = row["subelection_id"], int(row["k"]), row["left"], row["right"]
            pairs[key] = tuple(int(row[field]) for field in PAIR_FIELDS)
    with gzip.open(reference / "cells.csv.gz", "rt") as stream:
        for row in csv.DictReader(stream):
            cells[row["subelection_id"], int(row["k"])] = int(row["committees"])
    return rates, pairs, cells


class Comparison:
    def __init__(self, reference):
        self.rates, self.pairs, self.cells = load_reference(reference)
        self.expected_rates, self.expected_pairs = {}, {}
        for key in self.rates:
            self.expected_rates.setdefault(key[:2], set()).add(key)
        for key in self.pairs:
            self.expected_pairs.setdefault(key[:2], set()).add(key)
        self.seen, self.matched_cells = set(), set()
        self.cell_tables = {}
        self.mismatches = []
        self.audits = self.rate_rows = self.pair_rows = self.unknown = 0

    def check_cell(self, data):
        cell = data["cell"]
        key = cell["subelection_id"], int(cell["k"])
        tables = (
            int(cell["committees"]),
            tuple(sorted(
                (r["subelection_id"], int(r["k"]), r["notion"],
                 tuple(int(r[f]) for f in RATE_FIELDS))
                for r in data["rates"]
            )),
            tuple(sorted(
                (r["subelection_id"], int(r["k"]), r["left"], r["right"],
                 tuple(int(r[f]) for f in PAIR_FIELDS))
                for r in data["comparisons"] if float(r["epsilon"]) == 0.05
            )),
        )
        if key in self.seen:
            if tables != self.cell_tables[key]:
                self.mismatches.append({"kind": "conflicting-cell", "key": key})
            return
        self.cell_tables[key] = tables
        self.seen.add(key)
        initial = len(self.mismatches)
        if self.cells.get(key) != int(cell["committees"]):
            self.mismatches.append({"kind": "cell", "key": key})
        self.audits += int(cell["committees"])
        rate_keys = set()
        for row in data["rates"]:
            rkey = row["subelection_id"], int(row["k"]), row["notion"]
            if rkey[:2] != key or rkey in rate_keys:
                self.mismatches.append({"kind": "rate-ownership-or-duplicate", "key": rkey})
            rate_keys.add(rkey)
            actual = tuple(int(row[f]) for f in RATE_FIELDS)
            expected = self.rates.get(rkey)
            if actual != expected:
                self.mismatches.append(
                    {
                        "kind": "rate",
                        "key": rkey,
                        "expected": expected,
                        "actual": actual,
                    }
                )
            self.unknown += int(row["unknown"])
            self.rate_rows += 1
        pair_keys = set()
        for row in data["comparisons"]:
            if float(row["epsilon"]) != 0.05:
                continue
            pkey = row["subelection_id"], int(row["k"]), row["left"], row["right"]
            if pkey[:2] != key or pkey in pair_keys:
                self.mismatches.append({"kind": "pair-ownership-or-duplicate", "key": pkey})
            actual = tuple(int(row[f]) for f in PAIR_FIELDS)
            expected = self.pairs.get(pkey)
            if actual != expected:
                self.mismatches.append(
                    {
                        "kind": "pair",
                        "key": pkey,
                        "expected": expected,
                        "actual": actual,
                    }
                )
            self.pair_rows += 1
            pair_keys.add(pkey)
        if (
            key not in self.cells
            or rate_keys != self.expected_rates.get(key, set())
            or pair_keys != self.expected_pairs.get(key, set())
            or len(rate_keys) != 10
            or len(pair_keys) != 45
        ):
            self.mismatches.append({"kind": "incomplete-cell", "key": key})
        if len(self.mismatches) == initial:
            self.matched_cells.add(key)

    def summary(self, complete):
        if self.mismatches:
            status = "MISMATCH"
        elif complete and self.seen == self.cells.keys() and self.unknown == 0:
            status = "PASS"
        else:
            status = "IN_PROGRESS" if not complete else "INCOMPLETE"
        return {
            "status": status,
            "complete": complete,
            "expected_cells": len(self.cells),
            "completed_cells": len(self.seen),
            "matched_cells": len(self.matched_cells),
            "committees_checked": self.audits,
            "rate_rows_checked": self.rate_rows,
            "pair_rows_checked": self.pair_rows,
            "unknown_answers": self.unknown,
            "mismatch_count": len(self.mismatches),
            "mismatches": self.mismatches[:100],
            "scope": "all ten per-axiom counts and all 45 pair outcome counts",
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--census", type=Path, required=True)
    parser.add_argument(
        "--reference", type=Path, default=ROOT / "experiments/results/reference"
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--watch", action="store_true")
    args = parser.parse_args()
    comparison = Comparison(args.reference)
    seen_files = set()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    while True:
        for path in sorted((args.census / "cells").glob("*.json")):
            if path in seen_files:
                continue
            comparison.check_cell(json.loads(path.read_text()))
            seen_files.add(path)
        complete = (args.census / "validation.json").exists()
        report = comparison.summary(complete)
        tmp = args.output.with_suffix(".tmp")
        tmp.write_text(json.dumps(report, indent=2) + "\n")
        tmp.replace(args.output)
        print(
            json.dumps({k: v for k, v in report.items() if k != "mismatches"}),
            flush=True,
        )
        if not args.watch or complete:
            if report["status"] == "MISMATCH" or (complete and report["status"] != "PASS"):
                raise SystemExit(1)
            return
        time.sleep(30)


if __name__ == "__main__":
    main()
