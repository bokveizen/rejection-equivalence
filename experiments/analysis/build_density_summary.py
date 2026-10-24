#!/usr/bin/env python3
"""Descriptive density trends from existing real-profile committee counts."""

import argparse
import collections
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import numpy as np

NOTIONS = ["core+", "fjr+", "core"]
KS = [5, 8, 10]
LABELS = {"core+": r"$\Cp/\JR$", "fjr+": r"$\Fp/\JR$", "core": r"$\Core/\JR$"}


def rank_average(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = np.empty(len(values), dtype=float)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        ranks[order[i:j]] = (i + j - 1) / 2 + 1
        i = j
    return ranks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--census", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path(__file__).parent)
    args = parser.parse_args()
    provenance = json.loads((Path(__file__).parent / "summary.json").read_text())
    path = args.census / "comparisons.csv"
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == provenance["source_hashes"]["comparisons.csv"]
    )
    densities = {}
    rows = collections.defaultdict(list)
    with path.open() as stream:
        for r in csv.DictReader(stream):
            if r["epsilon"] != "0.05":
                continue
            sid = r["subelection_id"]
            density = float(r["density"])
            assert sid not in densities or densities[sid] == density
            densities[sid] = density
            if r["left"] != "jr" or r["right"] not in NOTIONS or int(r["k"]) not in KS:
                continue
            assert int(r["unresolved_pairs"]) == 0
            if not int(r["right_failures"]):
                continue
            share = Fraction(int(r["right_only_failures"]), int(r["right_failures"]))
            rows[(int(r["k"]), r["right"])].append((sid, density, share))
    assert len(densities) == 1569
    results = []
    for notion in NOTIONS:
        for k in KS:
            data = rows[(k, notion)]
            density = [d for sid, d, share in data]
            shares = [share for sid, d, share in data]
            rx = rank_average(density)
            ry = rank_average(shares)
            rho = float(np.corrcoef(rx, ry)[0, 1])
            positive = np.array([s > Fraction(1, 20) for s in shares])
            n1 = int(sum(positive))
            n0 = len(data) - n1
            auc = float((rx[positive].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))
            cutoffs = np.quantile(density, [1 / 3, 2 / 3])
            groups = np.digitize(density, cutoffs, right=True)
            summaries = []
            for i, name in enumerate(["low", "middle", "high"]):
                selected = [s for s, group in zip(shares, groups) if group == i]
                summaries.append(
                    {
                        "group": name,
                        "informative": len(selected),
                        "mean_additional_share": float(sum(selected) / len(selected)),
                        "separation_count": sum(s > Fraction(1, 20) for s in selected),
                    }
                )
            results.append(
                {
                    "stronger": notion,
                    "weaker": "jr",
                    "k": k,
                    "informative": len(data),
                    "spearman": rho,
                    "auroc": auc,
                    "positive": n1,
                    "negative": n0,
                    "density_cutoffs": cutoffs.tolist(),
                    "density_groups": summaries,
                }
            )
    args.output.mkdir(parents=True, exist_ok=True)
    result = {
        "source_sha256": provenance["source_hashes"]["comparisons.csv"],
        "full_catalog_profiles": len(densities),
        "agreement_convention": "share <= 0.05; separation > 0.05",
        "groups": "Separate interpolated one-third and two-thirds quantiles of informative profiles for each comparison-k setting; low <= first; middle <= second; ties retained together",
        "rank_convention": "Average ranks for ties; AUROC credits density ties by one half",
        "scope": "Equal-profile descriptive summaries, separately by notion and k; no new elections or verifier jobs",
        "results": results,
    }
    (args.output / "density_summary.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    tex = [
        r"\begin{table}[t!]",
        r"\centering",
        r"\color{black}",
        r"\small",
        r"\setlength{\tabcolsep}{5pt}",
        r"\begin{tabular}{@{}lrrrrrr@{}}",
        r"\toprule",
        r"Comparison & $k$ & Spearman $\rho$ & AUROC & Low & Middle & High\\",
        r"\midrule",
    ]
    for index, r in enumerate(results):
        if index and index % len(KS) == 0:
            tex.append(r"\addlinespace")
        group_means = " & ".join(
            f"{100*g['mean_additional_share']:.1f}" for g in r["density_groups"]
        )
        tex.append(
            LABELS[r["stronger"]]
            + f" & {r['k']} & {r['spearman']:.2f} & {r['auroc']:.2f} & "
            + group_means
            + r" \\"
        )
    tex += [
        r"\bottomrule",
        r"\end{tabular}",
        r"""\caption{\textbf{Density and additional rejection shares over JR: our theoretical results support empirical correlation between density and additional rejection shares.}
Spearman correlation measures the association between approval density and additional rejection share.
AUROC evaluates density as a score for identifying profiles with additional rejection share above 5\%.
The last three columns report mean additional rejection shares (\%) in low-, middle-, and high-density groups, formed separately for each comparison and committee size by dividing
informative profiles into approximately equal groups, keeping density ties together.
See \cref{app:empirical-density} for details.}""",
        r"\label{tab:real-density-trends}",
        r"\end{table}",
    ]
    (args.output / "density_trends_table.tex").write_text("\n".join(tex) + "\n")
    details = [
        r"\begin{tabular}{@{}lrrrrrrr@{}}",
        r"\toprule",
        r"Comparison & $k$ & $N$ & $N_{\rm low}$ & $N_{\rm middle}$ & $N_{\rm high}$ & Separated & Agreeing\\",
        r"\midrule",
    ]
    for r in results:
        ns = " & ".join(str(g["informative"]) for g in r["density_groups"])
        details.append(
            LABELS[r["stronger"]]
            + f" & {r['k']} & {r['informative']} & "
            + ns
            + f" & {r['positive']} & {r['negative']}"
            + r" \\"
        )
    details += [r"\bottomrule", r"\end{tabular}"]
    (args.output / "density_counts_table.tex").write_text("\n".join(details) + "\n")
    print(
        json.dumps(
            {
                "status": "PASS",
                "settings": len(results),
                "group_sizes": [
                    [g["informative"] for g in r["density_groups"]] for r in results
                ],
                "all_tertile_means_increase": all(
                    all(
                        r["density_groups"][i]["mean_additional_share"]
                        < r["density_groups"][i + 1]["mean_additional_share"]
                        for i in range(2)
                    )
                    for r in results
                ),
                "source_hash_match": True,
            }
        )
    )


if __name__ == "__main__":
    main()
