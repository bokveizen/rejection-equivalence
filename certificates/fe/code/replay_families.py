"""Replay exactly the certificate families required by the round-two FJR/EJR certificate domains.

All primary inequalities are checked. The independent bridge audit checks all
structure and selected arithmetic, or every inequality with --all-independent.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys
import time

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "code"))


def required_exclusions():
    return [
        (k, r)
        for r, upper in [(3, 79), (4, 19), (5, 12), (6, 10), (7, 8)]
        for k in range(max(4, r), upper + 1)
    ]


def integrity():
    sys.path.insert(0, str(BASE.parent))
    from common.integrity import verify_manifest
    checked=verify_manifest(BASE, comparison='fe')
    expected={f"k{k:03d}.json" for k in range(8,256)}
    if {p.name for p in (BASE/'data/fe_1').glob('*.json')} != expected:
        raise ValueError('Missing or extra bridge dimension')
    expected={f"exclusion_k{k}_M{r}.json" for k,r in required_exclusions()}
    if {p.name for p in (BASE/'data/fe_4').glob('*.json')} != expected:
        raise ValueError('Missing or extra nonseparating dimension')
    return len(checked)

def bridge(k):
    import finite_bridge as primary

    stats = primary.verify(k)
    for name in [
        "point",
        "atoms",
        "peak",
        "partial_upper",
        "full_lower",
        "jr_upper",
        "quota_entropy",
    ]:
        getattr(primary, name).cache_clear()
    return {"k": k, "pairs": k - primary.rmin(k) + 1, "stats": stats}


def exclusion_coverage(pair, data):
    """Independent sorted-interval tiling, separate from primary Kraft coverage."""
    k, r = pair
    if data["kind"] != "rational-interval-cover-v1" or (data["k"], data["M"]) != pair:
        raise ValueError("Wrong exclusion metadata")
    if data["domain"] != [str(Fraction(1, k + 1)), str(1 - Fraction(1, k))]:
        raise ValueError("Wrong exclusion density domain")
    types = {(t, b): [] for t in range(3, k + 1) for b in range(2, t)}
    prefixes = {""}
    for record in data["records"]:
        if set(record) != {"t", "beta", "path", "reference"}:
            raise ValueError("Wrong exclusion record fields")
        path = record["path"]
        if type(path) is not str or set(path) - set("01"):
            raise ValueError("Wrong binary interval path")
        typ = record["t"], record["beta"]
        if typ not in types or record["reference"] not in (1, k):
            raise ValueError("Wrong exclusion witness/reference")
        a = int(path or "0", 2)
        types[typ].append(
            (Fraction(a, 2 ** len(path)), Fraction(a + 1, 2 ** len(path)))
        )
        prefixes.update(path[:j] for j in range(len(path) + 1))
    for intervals in types.values():
        cursor = Fraction(0)
        for lo, hi in sorted(intervals):
            if lo != cursor or lo >= hi:
                raise ValueError("Gap or overlap in exclusion cover")
            cursor = hi
        if cursor != 1:
            raise ValueError("Incomplete exclusion cover")
    if data["nodes"] != len(prefixes):
        raise ValueError("Wrong exclusion prefix-node count")
    return len(data["records"])


def exclusion(pair):
    sys.path.insert(0, str(BASE / "code/fe_4"))
    import interval_covers

    k, r = pair
    path = BASE / f"data/fe_4/exclusion_k{k}_M{r}.json"
    data = json.loads(path.read_text())
    if (data["k"], data["M"]) != pair:
        raise ValueError("Wrong exclusion dimension")
    exclusion_coverage(pair, data)
    interval_covers.verify(data)
    return {"k": k, "r": r, "records": len(data["records"])}


def independent_bridge(all_leaves):
    import independent_bridge as alternate

    total = checked = 0
    for k in range(8, 256):
        data = json.loads((BASE / f"data/fe_1/k{k:03d}.json").read_text())
        chosen, first, last, deepest = {}, {}, {}, {}
        for record in alternate.leaves(k, data):
            index, box, method, depth = record
            total += 1
            if all_leaves or k <= 12:
                chosen[index] = record
            else:
                first.setdefault(method, record)
                last[method] = record
                if method not in deepest or depth > deepest[method][3]:
                    deepest[method] = record
        for record in [*first.values(), *last.values(), *deepest.values()]:
            chosen[record[0]] = record
        for index, box, method, depth in sorted(chosen.values()):
            alternate.inequality(k, box, method)
        checked += len(chosen)
        for name in ["binomial", "atom_interval", "partial", "full"]:
            getattr(alternate, name).cache_clear()
    return {
        "trees": 248,
        "coverage_leaves": total,
        "independent_arithmetic_leaves": checked,
        "all_inequalities_independent": all_leaves,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--report-dir", type=Path, required=True)
    parser.add_argument("--all-independent", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled; do not use python -O")
    if args.workers < 1:
        raise ValueError("Positive worker count required")
    out = args.report_dir.resolve()
    if out == BASE or BASE in out.parents:
        raise ValueError("Reports must be outside the immutable proof package")
    out.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()
    summary = {
        "status": "RUNNING",
        "scope": "F/E-1 cutoff 256 plus complete F/E-2, F/E-3 and F/E-4",
        "certificate_ids": ["F/E-1", "F/E-2", "F/E-3", "F/E-4"],
        "steps": [],
    }

    def run(name, *command):
        tick = time.perf_counter()
        with (out / (name + ".log")).open("w") as log:
            subprocess.run(
                [sys.executable, "-B", *command],
                cwd=BASE,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
        summary["steps"].append({"name": name, "seconds": time.perf_counter() - tick})
        print(name, "PASS", flush=True)

    try:
        summary["supplied_files_checked"] = integrity()
        import validate_new

        scalar_report = {
            "scalar_arithmetic": validate_new.scalar_checks(),
            "binomial_regressions": validate_new.finite_binomial_regressions(),
            "model_regressions": validate_new.exact_model_regressions(),
            "counts": validate_new.COUNTS,
            "status": "PASS",
            "scope": "printed scalar arithmetic and finite formula regressions",
        }
        (out / "analytical-scalars.json").write_text(
            json.dumps(scalar_report, indent=2) + "\n"
        )
        print("analytical_scalar_regressions PASS", flush=True)
        run("kernel_primary", "code/kernel.py")
        run("kernel_independent", "code/independent_kernel.py")
        primary_kernel=[json.loads(line) for line in (out/'kernel_primary.log').read_text().splitlines() if line.strip()]
        independent_kernel_report=json.loads((out/'kernel_independent.log').read_text())
        finite=primary_kernel[0]['finite_kernel'];bessel=primary_kernel[1]['bessel_replay']
        if finite!={'polynomials':207,'coefficients':3072} or (independent_kernel_report['finite_polynomials'],independent_kernel_report['finite_coefficients'])!=(207,3072):
            raise ValueError('Incomplete F/E-2 kernel counts')
        if (bessel['leaves'],bessel['outside'])!=(12223,121) or any(independent_kernel_report['bessel'][key]!=bessel[key] for key in ('leaves','outside','depth')):
            raise ValueError('Incomplete F/E-3 kernel counts')
        summary['finite_kernel']={**finite,'complete_independent_arithmetic':True}
        summary['bessel_kernel']={**bessel,'complete_independent_stored_arithmetic':True,'infinite_range_requires_written_reductions':True}
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            records = list(pool.map(bridge, range(8, 256)))
            summary["bridge"] = {
                "trees": len(records),
                "pairs": sum(x["pairs"] for x in records),
                "leaves": sum(x["stats"]["leaves"] for x in records),
            }
            if summary["bridge"] != {"trees": 248, "pairs": 32023, "leaves": 1194723}:
                raise ValueError("Current partial bridge coverage count mismatch")
            print("all_required_bridge_inequalities PASS", flush=True)
            exclusions = list(pool.map(exclusion, required_exclusions()))
        summary["nonseparation"] = {
            "pairs": len(exclusions),
            "records": sum(x["records"] for x in exclusions),
        }
        if summary["nonseparation"] != {"pairs": 107, "records": 124390}:
            raise ValueError("Current complementary coverage count mismatch")
        print("all_required_nonseparation_inequalities PASS", flush=True)
        summary["independent_bridge"] = independent_bridge(args.all_independent)
        if summary["independent_bridge"]["coverage_leaves"] != 1194723:
            raise ValueError("Independent structural coverage count mismatch")
        expected_independent=1194723 if args.all_independent else 4016
        if summary['independent_bridge']['independent_arithmetic_leaves']!=expected_independent:
            raise ValueError('Independent arithmetic scope mismatch')
        print("independent_bridge_audit PASS", flush=True)
        summary["status"] = "PASS"
    except Exception as exc:
        summary["status"] = "FAIL"
        summary["error"] = str(exc)
        raise
    finally:
        summary["seconds"] = time.perf_counter() - start
        (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
