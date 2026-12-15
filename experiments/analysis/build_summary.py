#!/usr/bin/env python3
"""Rebuild descriptive tables from the completed real-profile census.

No verifier or new experiment is run. Raw census paths are CLI inputs; outputs
are small, portable manuscript tables and an evidence/provenance summary.
"""

import argparse
import collections
import csv
from fractions import Fraction
import hashlib
import json
import math
import statistics
from pathlib import Path

PAIRS = [
    ("jr", "pjr"),
    ("jr", "pjr+"),
    ("jr", "fpjr"),
    ("ejr+", "fjr+"),
    ("ejr", "fjr"),
]
LABELS = {
    ("jr", "pjr"): r"$\PJR/\JR$",
    ("jr", "pjr+"): r"$\Pp/\JR$",
    ("jr", "fpjr"): r"$\FPJR/\JR$",
    ("ejr+", "fjr+"): r"$\Fp/\Ep$",
    ("ejr", "fjr"): r"$\FJR/\EJR$",
}
KS = [2, 5, 8, 10]
EPS = [Fraction(1, 100), Fraction(1, 20), Fraction(1, 10)]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def percentile(values, probability):
    """Descriptive quantile using linear interpolation at (N-1)*probability."""
    ordered = sorted(values)
    position = (len(ordered) - 1) * probability
    lower = math.floor(position)
    upper = math.ceil(position)
    return ordered[lower] + (position - lower) * (ordered[upper] - ordered[lower])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--census", type=Path, required=True)
    parser.add_argument("--statistics", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    report = json.loads(args.statistics.read_text())
    for name, expected in report["source_hashes"].items():
        if digest(args.census / name) != expected:
            raise ValueError("Source hash differs: " + name)
    validation = json.loads((args.census / "validation.json").read_text())
    assert (
        validation["status"] == "PASS" and validation["counts"]["unknown_answers"] == 0
    )
    rates = {}
    with (args.census / "rates.csv").open() as f:
        for r in csv.DictReader(f):
            assert int(r["unknown"]) == 0
            rates[(r["subelection_id"], int(r["k"]), r["notion"])] = r
    assert len(rates) == 1569 * 4 * 10
    count = collections.defaultdict(collections.Counter)
    values = collections.defaultdict(list)
    sum_extras = collections.Counter()
    coreplus_separations = collections.Counter()
    common_core_plus = {}
    density_comparisons = collections.defaultdict(collections.Counter)
    separation_values = collections.defaultdict(list)
    with (args.census / "comparisons.csv").open() as f:
        for r in csv.DictReader(f):
            # Counts are identical across the three tolerance records.
            if r["epsilon"] != "0.05":
                continue
            assert int(r["unresolved_pairs"]) == 0
            k = int(r["k"])
            sid = r["subelection_id"]
            pair = (r["left"], r["right"])
            if pair in PAIRS:
                key = (k, *pair)
                denominator = int(r["right_failures"])
                extra = int(r["right_only_failures"])
                assert int(r["left_only_failures"]) == 0
                sum_extras[pair] += extra
                count[key]["total"] += 1
                if denominator == 0:
                    count[key]["undefined"] += 1
                else:
                    share = Fraction(extra, denominator)
                    values[key].append(float(share))
                    count[key]["defined"] += 1
                    for epsilon in EPS:
                        state = "agree" if share <= epsilon else "separate"
                        count[key][f"{state}_{epsilon}"] += 1
                        if share == epsilon:
                            count[key][f"at_tolerance_{epsilon}"] += 1
            if (
                pair in [("jr", "ejr+"), ("jr", "core")]
                and int(r["right_failures"]) > 0
            ):
                d = density_comparisons[(k, *pair)]
                share = Fraction(
                    int(r["right_only_failures"]), int(r["right_failures"])
                )
                assert r["ic_prediction"] in ["AGREEMENT", "SEPARATION"]
                d["classified"] += 1
                d["at_tolerance"] += share == Fraction(1, 20)
                d["mismatches"] += (share <= Fraction(1, 20)) != (
                    r["ic_prediction"] == "AGREEMENT"
                )
            if (
                r["left"] == "jr"
                and r["right"] in ["core+", "fjr+", "core"]
                and int(r["right_failures"]) > 0
            ):
                separation_values[(k, r["right"])].append(
                    Fraction(int(r["right_only_failures"]), int(r["right_failures"]))
                )
            if r["right"] == "core+" and int(r["right_failures"]) > 0:
                if Fraction(
                    int(r["right_only_failures"]), int(r["right_failures"])
                ) > Fraction(1, 20):
                    coreplus_separations[(sid, k)] += 1
            if set(pair) == {"core", "fjr+"}:
                common_core_plus[(sid, k)] = int(r["common_failures"])
    assert sum_extras[("ejr+", "fjr+")] == 7
    agreement = []
    for k in KS:
        for pair in PAIRS:
            key = (k, *pair)
            c = count[key]
            assert c["total"] == 1569 and c["defined"] + c["undefined"] == 1569
            for eps in EPS:
                assert (
                    sum(c[f"{state}_{eps}"] for state in ["agree", "separate"])
                    == c["defined"]
                )
            agreement.append(
                {
                    "k": k,
                    "weaker": pair[0],
                    "stronger": pair[1],
                    **dict(c),
                    "mean_additional_share": sum(values[key]) / len(values[key]),
                    "std_additional_share": statistics.pstdev(values[key]),
                    "median_additional_share": statistics.median(values[key]),
                    "p95_additional_share": percentile(values[key], 0.95),
                    "max_additional_share": max(values[key]),
                }
            )
    layers = {}
    for k in KS:
        ids = sorted({sid for sid, kk, notion in rates if kk == k})
        mass = {notion: [] for notion in ["core+", "fjr+", "core"]}
        union_capture = []
        simultaneous = 0
        for sid in ids:
            jr = int(rates[(sid, k, "jr")]["failed"])
            for notion in mass:
                row = rates[(sid, k, notion)]
                mass[notion].append((int(row["failed"]) - jr) / int(row["committees"]))
            cp = int(rates[(sid, k, "core+")]["failed"])
            if cp:
                union = (
                    int(rates[(sid, k, "core")]["failed"])
                    + int(rates[(sid, k, "fjr+")]["failed"])
                    - common_core_plus[(sid, k)]
                )
                union_capture.append(union / cp)
                simultaneous += coreplus_separations[(sid, k)] == 9
        expected = report["coreplus"][str(k)]
        assert len(union_capture) == expected["defined"]
        assert simultaneous == expected["all_nine_separated"]
        assert math.isclose(
            sum(union_capture) / len(union_capture),
            expected["mean_union_capture"],
            abs_tol=1e-12,
        )
        means = [sum(mass[n]) / len(mass[n]) for n in ["core+", "fjr+", "core"]]
        for got, want in zip(means, report["additional_mass"][str(k)]["means"]):
            assert math.isclose(got, want, abs_tol=1e-12)
        layers[str(k)] = {
            "defined": len(union_capture),
            "all_nine_separated": simultaneous,
            "mean_union_capture": sum(union_capture) / len(union_capture),
            "mean_additional_mass": dict(zip(["core+", "fjr+", "core"], means)),
            "ci95": report["additional_mass"][str(k)]["ci95"],
        }
    args.output.mkdir(parents=True, exist_ok=True)
    mainrows = ["% Generated from complete census by build_summary.py."]
    for pair in PAIRS:
        for k in KS:
            key = (k, *pair)
            c = count[key]
            vals = values[key]
            mean = 100 * statistics.mean(vals)
            std = 100 * statistics.pstdev(vals)
            frequencies = [100 * c[f"agree_{eps}"] / c["defined"] for eps in EPS]
            mainrows.append(
                LABELS[pair]
                + f" & {k} & {c['defined']:,} & "
                + f"${mean:.3f}\\pm{std:.3f}$ & "
                + " & ".join(f"{v:.1f}" for v in frequencies)
                + r" \\"
            )
        mainrows.append(r"\addlinespace")
    detail = [
        "% Percentages condition on positive stronger-axiom rejection denominators."
    ]
    for pair in PAIRS:
        for k in KS:
            c = count[(k, *pair)]
            cells = [f"{100*c[f'agree_{eps}']/c['defined']:.1f}" for eps in EPS]
            detail.append(
                LABELS[pair]
                + f" & {k} & {c['defined']:,} & "
                + " & ".join(cells)
                + r" \\"
            )
        detail.append(r"\addlinespace")
    core = []
    for k in KS:
        d = layers[str(k)]
        core.append(
            f"{k} & {d['defined']:,} & {d['all_nine_separated']:,} & {100*d['all_nine_separated']/d['defined']:.1f} & {100*(1-d['mean_union_capture']):.1f}"
            + r" \\"
        )
    masses = []
    for k in KS:
        d = layers[str(k)]["mean_additional_mass"]
        masses.append(
            str(k)
            + " & "
            + " & ".join(f"{100*d[n]:.2f}" for n in ["core+", "fjr+", "core"])
            + r" \\"
        )

    # Include whole table environments: this avoids LaTeX alignment cleanup
    # after an \\input whose final token is a row terminator.
    def table_file(filename, spec, header, rows):
        text = r"\begin{tabular}{" + spec + "}\n"
        text += r"\toprule" + "\n" + header + r"\\" + "\n" + r"\midrule" + "\n"
        text += "\n".join(rows) + "\n" + r"\bottomrule" + "\n" + r"\end{tabular}" + "\n"
        (args.output / filename).write_text(text)

    table_file(
        "agreement_table.tex",
        "@{}lrrrrrr@{}",
        r"Comparison & $k$ & $N$ & Mean $\pm$ SD & $\Delta\le1\%$ & $\Delta\le5\%$ & $\Delta\le10\%$",
        mainrows,
    )
    agreement_table = args.output / "agreement_table.tex"
    agreement_table.write_text(
        r"""\begin{table}[t!]
\centering
\color{black}
\small
\setlength{\tabcolsep}{4pt}
"""
        + agreement_table.read_text()
        + r"""\caption{\textbf{Additional rejection ratios on informative real profiles: our theoretical results well predict empirical agreement between axioms.}
Means and standard deviations (SD) are reported in percent. $N$ is the number of informative profiles.
The final three columns give the percentage of these profiles with ratio at most 1\%, 5\%, and 10\%, respectively. Lower ratios indicate greater rejection overlap.}
\label{tab:real-agreement}
\end{table}
"""
    )
    table_file(
        "coreplus_table.tex",
        "@{}rrrrr@{}",
        r"$k$ & Informative & All nine separated & Frequency (\%) & Mean missed by all (\%)",
        core,
    )
    table_file(
        "additional_mass_table.tex", "@{}rrrr@{}", r"$k$ & core+ & FJR+ & core", masses
    )
    longhead = r"""\begin{longtable}{@{}lrrrrr@{}}
\caption{\red{Informative-profile counts and percentage with additional
rejection ratio at most each tolerance. Each row has 1,569
profiles in total; $N$ is the number with a positive stronger-axiom
rejection count. Zero denominators account for the remaining profiles.}}
\label{tab:real-agreement-details}\\
\toprule
Comparison & $k$ & $N$ & $\le1\%$ & $\le5\%$ & $\le10\%$\\
\midrule
\endfirsthead
\toprule
Comparison & $k$ & $N$ & $\le1\%$ & $\le5\%$ & $\le10\%$\\
\midrule
\endhead
"""
    (args.output / "agreement_details_table.tex").write_text(
        longhead
        + "\n".join(detail)
        + "\n"
        + r"\bottomrule"
        + "\n"
        + r"\end{longtable}"
        + "\n"
    )
    result = {
        "source_hashes": report["source_hashes"],
        "statistics_sha256": digest(args.statistics),
        "method": "complete committee census; exact rational tolerance comparisons; no new experiments",
        "audit_count": validation["counts"]["audits"],
        "notion_outcomes": validation["notion_answers"],
        "agreement": agreement,
        "layers": layers,
        "density_comparisons": [
            {"k": k, "weaker": left, "stronger": right, **dict(c)}
            for (k, left, right), c in sorted(density_comparisons.items())
        ],
        "agreement_convention": "additional rejection share <= tolerance; separation > tolerance",
        "separation_from_jr": [
            {
                "k": k,
                "stronger": notion,
                "informative": len(vals),
                "mean_additional_share": float(statistics.mean(vals)),
                "separation_counts": {
                    str(eps): sum(v > eps for v in vals) for eps in EPS
                },
            }
            for (k, notion), vals in sorted(separation_values.items())
        ],
        "plus_pair_additional_committees": sum_extras[("ejr+", "fjr+")],
        "interpretation": "Agreement percentages count informative profile-k cells, not committee-weighted or pooled conditional shares.",
    }
    (args.output / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(
        json.dumps(
            {
                "status": "PASS",
                "profile_k_cells": 1569 * 4,
                "table_rows": len(agreement),
                "plus_extra_committees": 7,
                "source_hashes_match": True,
                "layers_match_supporting_report": True,
                "output": str(args.output),
            }
        )
    )


if __name__ == "__main__":
    main()
