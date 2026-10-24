"""Recompute comparison labels from existing counts and record field preservation."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

from census_math import classification


DERIVED_FIELDS = {"empirical", "mismatch"}
KEY_FIELDS = ("subelection_id", "k", "left", "right", "epsilon")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def csv_digest(path):
    total = hashlib.sha256()
    with gzip.open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            total.update(block)
    return total.hexdigest()


def refresh(source, output):
    """Write a fresh gzip CSV, changing only empirical and mismatch fields."""
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    unchanged = hashlib.sha256()
    changes = []
    rows = 0
    with gzip.open(source, "rt", newline="") as incoming, output.open("wb") as raw:
        reader = csv.DictReader(incoming)
        fields = reader.fieldnames
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as outgoing:
                writer = csv.DictWriter(outgoing, fieldnames=fields)
                writer.writeheader()
                for row in reader:
                    preserved = [row[name] for name in fields if name not in DERIVED_FIELDS]
                    unchanged.update((json.dumps(preserved, separators=(",", ":")) + "\n").encode())
                    pair = {name: int(row[name]) for name in (
                        "denominator_lower", "denominator_upper", "unresolved_pairs",
                        "right_only_failures", "left_only_failures",
                    )}
                    pair.update({name: float(row[name]) if row[name] else None for name in (
                        "disagreement_lower", "disagreement_upper",
                    )})
                    label = classification(pair, float(row["epsilon"]))
                    mismatch = (
                        str(label != row["ic_prediction"])
                        if label in ("AGREEMENT", "SEPARATION")
                        and row["ic_prediction"] in ("AGREEMENT", "SEPARATION")
                        else ""
                    )
                    before = {name: row[name] for name in sorted(DERIVED_FIELDS)}
                    row.update(empirical=label, mismatch=mismatch)
                    after = {name: row[name] for name in sorted(DERIVED_FIELDS)}
                    if before != after:
                        changes.append({"key": {name: row[name] for name in KEY_FIELDS},
                                        "before": before, "after": after})
                    assert preserved == [row[name] for name in fields if name not in DERIVED_FIELDS]
                    writer.writerow(row)
                    rows += 1
    return {
        "schema": "comparison-label-validation-v1",
        "status": "PASS",
        "rule": "Exact inclusive comparison for resolved integer counts; conservative bounds for unresolved outcomes.",
        "rows": rows,
        "changed_rows": len(changes),
        "changed_fields": sorted(DERIVED_FIELDS),
        "preserved_fields": [name for name in fields if name not in DERIVED_FIELDS],
        "preserved_fields_sha256": unchanged.hexdigest(),
        "input_sha256": digest(source),
        "output_sha256": digest(output),
        "input_csv_sha256": csv_digest(source),
        "output_csv_sha256": csv_digest(output),
        "classifier_sha256": digest(Path(__file__).with_name("census_math.py")),
        "changes": changes,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    report = refresh(args.input, args.output)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({key: report[key] for key in ("status", "rows", "changed_rows")}))


if __name__ == "__main__":
    main()
