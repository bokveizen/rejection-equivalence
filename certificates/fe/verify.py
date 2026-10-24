"""Replay F/E-1 through F/E-5 with separate primary/independent engines."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

BASE = Path(__file__).resolve().parent


def terminal_integrity():
    sys.path.insert(0,str(BASE.parent))
    from common.integrity import verify_manifest
    files=verify_manifest(BASE,comparison='fe')
    expected={'code/fe_5/construct_terminal.py','code/fe_5/verify_terminal.py',
              'code/fe_5/audit_terminal.py','tests/test_terminal.py','data/fe_5.json'}
    if not expected <= set(files):raise ValueError('Missing F/E-5 input')
    return len(expected)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--report-dir", type=Path, required=True)
    parser.add_argument("--all-independent", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled; do not use python -O")
    if args.workers < 1:
        parser.error("Positive worker count required")
    out = args.report_dir.resolve()
    if out == BASE.parent or BASE.parent in out.parents:
        raise ValueError("Reports must be outside the immutable proof package")
    out.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    summary = {"status": "RUNNING", "scope": "F/E-1 through F/E-5", "comparison": "fe", "certificate_ids": [f"F/E-{i}" for i in range(1,6)], "steps": []}

    def run(name, *command):
        tick = time.perf_counter()
        with (out / (name + ".log")).open("w") as log:
            subprocess.run([sys.executable, "-B", *map(str, command)], cwd=BASE,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        summary["steps"].append({"name": name, "seconds": time.perf_counter() - tick})
        print(name, "PASS", flush=True)

    try:
        summary["terminal_files_checked"] = terminal_integrity()
        run("terminal_primary", "code/fe_5/verify_terminal.py",
            "--report", out / "terminal-primary.json")
        run("terminal_independent", "code/fe_5/audit_terminal.py",
            "--report", out / "terminal-independent.json")
        run("terminal_regressions", "tests/test_terminal.py")
        run("bridge_regressions", "tests/test_extension.py")
        primary = json.loads((out / "terminal-primary.json").read_text())
        independent = json.loads((out / "terminal-independent.json").read_text())
        for report in (primary, independent):
            if (report.get("status") != "PASS" or report.get("pairs") != 32023
                    or report.get("root_signs") != 64046
                    or report.get("strict_terminal_bounds") != 32023):
                raise ValueError("Incomplete F/E-5 terminal replay")
        if independent.get("all_F5_arithmetic_rechecked") is not True:
            raise ValueError("Incomplete independent F5 arithmetic")
        summary["terminal"] = {
            "pairs": primary["pairs"],
            "root_signs_per_implementation": primary["root_signs"],
            "strict_bounds_per_implementation": primary["strict_terminal_bounds"],
            "all_arithmetic_independently_rechecked": True,
            "smallest_margin_pair": primary["smallest_margin_pair"],
            "uniform_certified_margin": primary["uniform_certified_margin"],
        }
        command = ["code/replay_families.py", "--workers", str(args.workers),
                   "--report-dir", out / "fe_1_through_fe_4"]
        if args.all_independent:
            command.append("--all-independent")
        run("fe_1_through_fe_4", *command)
        inherited = json.loads((out / "fe_1_through_fe_4/summary.json").read_text())
        if inherited.get("status") != "PASS":
            raise ValueError("F/E-1 through F/E-4 replay did not pass")
        summary["inherited_report"] = "fe_1_through_fe_4/summary.json"
        summary["families"] = {"F/E-1": inherited["bridge"], "F/E-2": inherited["finite_kernel"], "F/E-3": inherited["bessel_kernel"], "F/E-4": inherited["nonseparation"], "F/E-5":summary["terminal"]}
        summary["independent_bridge"] = inherited["independent_bridge"]
        summary["status"] = "PASS"
    except Exception as exc:
        summary.update(status="FAIL", error=str(exc))
        raise
    finally:
        summary["seconds"] = time.perf_counter() - started
        (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
