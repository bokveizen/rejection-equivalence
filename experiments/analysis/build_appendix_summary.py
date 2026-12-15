#!/usr/bin/env python3
"""Build focused Appendix F from the completed census; no new elections or audits."""

import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

KS = [2, 5, 8, 10]
BASELINE = [
    ("pjr", "jr"),
    ("pjr+", "jr"),
    ("fpjr", "jr"),
    ("pjr+", "pjr"),
    ("fpjr", "pjr"),
    ("pjr+", "fpjr"),
    ("fpjr", "pjr+"),
]
AGREEMENT = BASELINE + [("fjr+", "ejr+"), ("fjr", "ejr")]
SEPARATION = [("core+", "jr"), ("fjr+", "jr"), ("core", "jr")]
THRESHOLDS = [("ejr+", "jr"), ("fjr+", "jr"), ("core", "jr")]
AX = {
    "jr": r"\JR",
    "pjr": r"\PJR",
    "pjr+": r"\Pp",
    "fpjr": r"\FPJR",
    "ejr+": r"\Ep",
    "fjr+": r"\Fp",
    "ejr": r"\EJR",
    "fjr": r"\FJR",
    "core": r"\Core",
    "core+": r"\Cp",
}
EPS = [Fraction(1, 100), Fraction(1, 20), Fraction(1, 10)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def label(pair):
    return "$" + AX[pair[0]] + "/" + AX[pair[1]] + "$"


def table(path, header, rows, spec):
    path.write_text(
        r"\begin{tabular}{"
        + spec
        + "}\n"
        + r"\toprule"
        + "\n"
        + header
        + r"\\"
        + "\n"
        + r"\midrule"
        + "\n"
        + "\n".join(rows)
        + "\n"
        + r"\bottomrule"
        + "\n"
        + r"\end{tabular}"
        + "\n"
    )


def interval(ci, scale=100, digits=2):
    return f"[{ci[0]*scale:.{digits}f}, {ci[1]*scale:.{digits}f}]"


def ptext(p):
    return "$<10^{-4}$" if p < 1e-4 else (f"{p:.2g}" if p < 0.001 else f"{p:.4f}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--census", type=Path, required=True)
    cli.add_argument("--catalog", type=Path, required=True)
    cli.add_argument("--output", type=Path, default=Path(__file__).parent)
    cli.add_argument(
        "--figures", type=Path, default=Path(__file__).parent.parent / "figures"
    )
    cli.add_argument("--bootstrap-replicates", type=int, default=20000)
    cli.add_argument("--seed", type=int, default=20261013)
    args = cli.parse_args()
    reference = json.loads((Path(__file__).parent / "summary.json").read_text())
    for name, expected in reference["source_hashes"].items():
        assert sha(args.census / name) == expected, name
    validation = json.loads((args.census / "validation.json").read_text())
    assert (
        validation["status"] == "PASS" and validation["counts"]["unknown_answers"] == 0
    )
    with args.catalog.open() as f:
        catalog = list(csv.DictReader(f))
    assert len(catalog) == 1569
    by_sid = {r["subelection_id"]: r for r in catalog}
    assert len(by_sid) == 1569
    parent_keys = sorted(
        {(r["parent_dataset"], r["parent_profile_id"]) for r in catalog}
    )
    assert len(parent_keys) == 523
    parent_index = {parent: i for i, parent in enumerate(parent_keys)}
    assert all(
        c == 3
        for c in Counter(
            (r["parent_dataset"], r["parent_profile_id"]) for r in catalog
        ).values()
    )
    for r in catalog:
        assert int(r["n"]) == 200 and int(r["m"]) == 12
        assert abs(float(r["density"]) - int(r["approval_incidences"]) / 2400) < 1e-12
    wanted = set(AGREEMENT + SEPARATION + THRESHOLDS)
    shares = defaultdict(dict)
    seen = set()
    with (args.census / "comparisons.csv").open() as f:
        for r in csv.DictReader(f):
            if r["epsilon"] != "0.05":
                continue
            sid = r["subelection_id"]
            k = int(r["k"])
            assert abs(float(r["density"]) - float(by_sid[sid]["density"])) < 1e-12
            assert int(r["unresolved_pairs"]) == 0
            for pair, side in [
                ((r["left"], r["right"]), "left"),
                ((r["right"], r["left"]), "right"),
            ]:
                if pair not in wanted:
                    continue
                key = (pair, k, sid)
                assert key not in seen
                seen.add(key)
                denominator = int(r[side + "_failures"])
                extra = int(r[side + "_only_failures"])
                assert 0 <= extra <= denominator
                if denominator:
                    shares[(pair, k)][sid] = Fraction(extra, denominator)
    assert len(seen) == len(wanted) * len(KS) * 1569
    args.output.mkdir(parents=True, exist_ok=True)
    args.figures.mkdir(parents=True, exist_ok=True)
    summaries = []
    for pair in sorted(wanted):
        for k in KS:
            data = shares[(pair, k)]
            vals = np.array([float(x) for x in data.values()])
            assert len(vals) > 0
            atoms = Counter(data.values())
            summaries.append(
                {
                    "first": pair[0],
                    "second": pair[1],
                    "k": k,
                    "informative": len(vals),
                    "undefined": 1569 - len(vals),
                    "mean": float(vals.mean()),
                    "population_sd": float(vals.std(ddof=0)),
                    "agreement_counts": {
                        str(eps): sum(v <= eps for v in data.values()) for eps in EPS
                    },
                    "cdf_atoms": [
                        {
                            "numerator": v.numerator,
                            "denominator": v.denominator,
                            "count": n,
                        }
                        for v, n in sorted(atoms.items())
                    ],
                }
            )
    stats = {((r["first"], r["second"]), r["k"]): r for r in summaries}
    for r in reference["agreement"]:
        pair = (r["stronger"], r["weaker"])
        new = stats[(pair, r["k"])]
        assert new["informative"] == r["defined"]
        assert abs(new["mean"] - r["mean_additional_share"]) < 1e-12
        for eps in EPS:
            assert new["agreement_counts"][str(eps)] == r.get("agree_" + str(eps), 0)
    source_stats = []
    for name, kind in [
        ("PrefLib", "preflib"),
        ("Pabulib", "pabulib_unit_cost_projection"),
        ("All", None),
    ]:
        rs = [r for r in catalog if kind is None or r["source_kind"] == kind]
        vals = np.array([float(r["density"]) for r in rs])
        source_stats.append(
            {
                "source": name,
                "parents": len(
                    {(r["parent_dataset"], r["parent_profile_id"]) for r in rs}
                ),
                "profiles": len(rs),
                "mean": float(vals.mean()),
                "sd": float(vals.std(ddof=0)),
                "min": float(vals.min()),
                "max": float(vals.max()),
                "q1": float(np.quantile(vals, 0.25)),
                "median": float(np.median(vals)),
                "q3": float(np.quantile(vals, 0.75)),
            }
        )
    rows = []
    for r in source_stats:
        rows.append(
            f"{r['source']} & {r['parents']} & {r['profiles']:,} & "
            + f"${r['mean']:.3f}\\pm{r['sd']:.3f}$ & {r['q1']:.3f} & {r['median']:.3f} & {r['q3']:.3f}"
            + r" \\"
        )
    table(
        args.output / "profile_density_table.tex",
        r"Source & Parents & Profiles & Mean $\pm$ SD & Q1 & Median & Q3",
        rows,
        "@{}lrrrrrr@{}",
    )
    base_tex = [
        r"\begin{tabular}{@{}lrrrrrr@{}}",
        r"\toprule",
        r"Comparison & $k$ & $N$ & Mean $\pm$ SD & $\le1\%$ & $\le5\%$ & $\le10\%$\\",
        r"\midrule",
    ]
    for pair in BASELINE:
        for k in KS:
            r = stats[(pair, k)]
            rates = " & ".join(
                f"{100*r['agreement_counts'][str(eps)]/r['informative']:.1f}"
                for eps in EPS
            )
            base_tex.append(
                label(pair)
                + f" & {k} & {r['informative']:,} & "
                + f"${100*r['mean']:.3f}\\pm{100*r['population_sd']:.3f}$ & "
                + rates
                + r" \\"
            )
        base_tex.append(r"\addlinespace")
    base_tex += [
        r"\bottomrule",
        r"\end{tabular}",
        r"""\caption{\textbf{All baseline-block comparisons.}
Each directional ratio conditions on rejections by the first axiom.
$N$ counts informative profiles. Means and population standard deviations
are percentages; the last columns give the percentage of profiles with
ratio at most the indicated tolerance. Both directions are shown for
PJR+/FPJR, which are logically incomparable.}
\label{tab:baseline-all-pairs}""",
    ]
    (args.output / "baseline_pair_table.tex").write_text("\n".join(base_tex) + "\n")
    # Paired parent-cluster resampling preserves the informative-profile mean.
    sums = np.zeros((523, len(KS) * 3))
    counts = np.zeros_like(sums)
    for ki, k in enumerate(KS):
        for j, pair in enumerate(SEPARATION):
            col = ki * 3 + j
            for sid, v in shares[(pair, k)].items():
                row = by_sid[sid]
                pi = parent_index[(row["parent_dataset"], row["parent_profile_id"])]
                sums[pi, col] += float(v)
                counts[pi, col] += 1
    rng = np.random.default_rng(args.seed)
    bootstrap = np.full((args.bootstrap_replicates, len(KS) * 3), np.nan)
    first_multiplicities = None
    for start in range(0, args.bootstrap_replicates, 1000):
        size = min(1000, args.bootstrap_replicates - start)
        multiplicities = rng.multinomial(523, np.full(523, 1 / 523), size=size)
        if first_multiplicities is None:
            first_multiplicities = multiplicities[0].tolist()
        nums = multiplicities @ sums
        dens = multiplicities @ counts
        np.divide(nums, dens, out=bootstrap[start : start + size], where=dens > 0)
    separation_rows = []
    tests = []
    for ki, k in enumerate(KS):
        for j, pair in enumerate(SEPARATION):
            r = stats[(pair, k)]
            b = bootstrap[:, ki * 3 + j]
            b = b[np.isfinite(b)]
            assert len(b) >= 0.99 * args.bootstrap_replicates
            ci = np.quantile(b, [0.025, 0.975]).tolist()
            separation_rows.append(
                {
                    "first": pair[0],
                    "second": "jr",
                    "k": k,
                    "informative": r["informative"],
                    "mean": r["mean"],
                    "population_sd": r["population_sd"],
                    "ci95": ci,
                    "valid_resamples": len(b),
                    "separation_frequency": 1
                    - r["agreement_counts"]["1/20"] / r["informative"],
                }
            )
        if k == 2:
            continue
        observed = (
            stats[(("fjr+", "jr"), k)]["mean"] - stats[(("core", "jr"), k)]["mean"]
        )
        differences = bootstrap[:, ki * 3 + 1] - bootstrap[:, ki * 3 + 2]
        differences = differences[np.isfinite(differences)]
        exceed = int(np.count_nonzero(differences - observed >= observed))
        p = (1 + exceed) / (len(differences) + 1)
        tests.append(
            {
                "k": k,
                "mean_difference": observed,
                "ci95": np.quantile(differences, [0.025, 0.975]).tolist(),
                "raw_p": p,
                "valid_resamples": len(differences),
                "null_tail_count": exceed,
            }
        )
    order = np.argsort([r["raw_p"] for r in tests])
    last = 0
    for rank, index in enumerate(order):
        last = max(last, min(1, (len(tests) - rank) * tests[int(index)]["raw_p"]))
        tests[int(index)]["holm_p"] = last
    rows = []
    for r in separation_rows:
        rows.append(
            label((r["first"], "jr"))
            + f" & {r['k']} & {r['informative']:,} & "
            + f"${100*r['mean']:.3f}\\pm{100*r['population_sd']:.3f}$ & "
            + interval(r["ci95"])
            + f" & {100*r['separation_frequency']:.1f}"
            + r" \\"
        )
    table(
        args.output / "separation_share_table.tex",
        r"Comparison & $k$ & $N$ & Mean $\pm$ SD & 95\% CI & $\Delta>5\%$",
        rows,
        "@{}lrrrrr@{}",
    )
    rows = [
        f"{r['k']} & {100*r['mean_difference']:.2f} & "
        + interval(r["ci95"])
        + f" & {ptext(r['raw_p'])} & {ptext(r['holm_p'])}"
        + r" \\"
        for r in tests
    ]
    table(
        args.output / "separation_tests_table.tex",
        r"$k$ & Mean difference (pp) & 95\% CI (pp) & Raw $p$ & Holm $p$",
        rows,
        "@{}rrrrr@{}",
    )
    theory = json.loads((args.census / "theory.json").read_text())["thresholds"]
    classification = []
    rows = []
    for pair in THRESHOLDS:
        for k in [5, 8, 10]:
            threshold = theory[str(k)]["CB" if pair[0] == "core" else "QB"]
            mismatch = 0
            n = len(shares[(pair, k)])
            for sid, share in shares[(pair, k)].items():
                density = float(by_sid[sid]["density"])
                assert not threshold["lower"] <= density <= threshold["upper"]
                predicted_agreement = density < threshold["value"]
                mismatch += (share <= Fraction(1, 20)) != predicted_agreement
            classification.append(
                {
                    "first": pair[0],
                    "second": "jr",
                    "k": k,
                    "M": 12 - k,
                    "threshold": threshold,
                    "informative": n,
                    "mismatches": int(mismatch),
                    "mismatch_fraction": mismatch / n,
                }
            )
            rows.append(
                label(pair)
                + f" & {k} & {12-k} & {threshold['value']:.6f} & {n:,} & {mismatch} & {100*mismatch/n:.1f}"
                + r" \\"
            )
    table(
        args.output / "threshold_classification_table.tex",
        r"Comparison & $k$ & $M$ & IC threshold & $N$ & Mismatches & (\%)",
        rows,
        "@{}lrrrrrr@{}",
    )
    density_summary = json.loads(
        (Path(__file__).parent / "density_summary.json").read_text()
    )
    protocol_rows = []
    for r in density_summary["results"]:
        sizes = " & ".join(str(g["informative"]) for g in r["density_groups"])
        cutoffs = r["density_cutoffs"]
        protocol_rows.append(
            label((r["stronger"], "jr"))
            + f" & {r['k']} & {cutoffs[0]:.5f} & {cutoffs[1]:.5f} & "
            + sizes
            + r" \\"
        )
    table(
        args.output / "density_protocol_table.tex",
        r"Comparison & $k$ & $c_1$ & $c_2$ & Low $N$ & Middle $N$ & High $N$",
        protocol_rows,
        "@{}lrrrrrr@{}",
    )
    result = {
        "source_hashes": reference["source_hashes"],
        "catalog_sha256": sha(args.catalog),
        "bootstrap": {
            "replicates": args.bootstrap_replicates,
            "seed": args.seed,
            "unit": "parent profile",
            "means": "equal informative-profile weight, recomputed in each paired parent resample",
            "parent_order": "lexicographic (parent_dataset, parent_profile_id)",
            "first_resample_parent_multiplicities": first_multiplicities,
            "first_resample_means": bootstrap[0].tolist(),
            "test": "one-sided null-centered bootstrap mean-difference test; Holm correction across k=5,8,10",
        },
        "sources": source_stats,
        "agreement": summaries,
        "separation": separation_rows,
        "tests": tests,
        "thresholds": classification,
    }
    (args.output / "appendix_summary.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans"],
            "mathtext.fontset": "dejavusans",
            "font.size": 9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    density = np.array([float(r["density"]) for r in catalog])
    fig, ax = plt.subplots(figsize=(6.4, 2.7), layout="constrained")
    ax.hist(
        density,
        bins=np.arange(0, 0.7001, 0.025),
        weights=np.full(len(density), 100 / len(density)),
        color="#1F4E79",
        edgecolor="white",
        linewidth=0.5,
    )
    ax.set_xlabel(r"Empirical approval density $\widehat p(A)$")
    ax.set_ylabel("Profiles (%)")
    ax.set_xlim(0, 0.7)
    ax.set_xticks(np.arange(0, 0.71, 0.1))
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(
        args.figures / "real_profile_density.pdf",
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)
    styles = [
        ("#A0522D", "-"),
        ("#D17A22", "-"),
        ("#6B4D36", "--"),
        ("#C79F72", "--"),
        ("#9A6A4C", ":"),
        ("#8C564B", "-."),
        ("#E4B777", (0, (5, 1))),
        ("#356854", "-"),
        ("#A63D57", "-"),
    ]
    display = {
        "pjr": "PJR",
        "jr": "JR",
        "pjr+": r"PJR$^{+}$",
        "fpjr": "FPJR",
        "fjr+": r"FJR$^{+}$",
        "ejr+": r"EJR$^{+}$",
        "fjr": "FJR",
        "ejr": "EJR",
    }
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.6), sharex=True, sharey=True)
    for ax, k in zip(axes.flat, KS):
        zoom = inset_axes(
            ax, width="43%", height="40%", loc="lower right", borderpad=1.6
        )
        for pair, (color, linestyle) in zip(AGREEMENT, styles):
            atoms = stats[(pair, k)]["cdf_atoms"]
            n = stats[(pair, k)]["informative"]
            xs = [0.0]
            ys = [sum(a["count"] for a in atoms if a["numerator"] == 0) / n]
            total = 0
            for a in atoms:
                total += a["count"]
                delta = a["numerator"] / a["denominator"]
                if delta:
                    xs.append(delta * 100)
                    ys.append(total / n)
            if xs[-1] < 100:
                xs.append(100.0)
                ys.append(1.0)
            assert ys[-1] == 1 and min(ys) >= 0.85
            name = display[pair[0]] + "/" + display[pair[1]]
            ax.step(
                xs,
                np.array(ys) * 100,
                where="post",
                color=color,
                linestyle=linestyle,
                label=name,
                linewidth=1.2,
            )
            zoom.step(
                xs,
                np.array(ys) * 100,
                where="post",
                color=color,
                linestyle=linestyle,
                linewidth=1,
            )
        ax.set_title(f"$k={k}$")
        ax.set_xlim(0, 100)
        ax.set_ylim(85, 100.5)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_yticks([85, 90, 95, 100])
        ax.grid(alpha=0.15)
        ax.spines[["top", "right"]].set_visible(False)
        zoom.set_xlim(0, 10)
        zoom.set_ylim(85, 100.5)
        zoom.set_xticks([0, 5, 10])
        zoom.set_yticks([90, 100])
        zoom.tick_params(labelsize=6)
        zoom.set_title(r"$\delta\leq10\%$", fontsize=7, pad=2)
        zoom.grid(alpha=0.15)
    handles, names = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        names,
        loc="upper center",
        bbox_to_anchor=(0.5, 1),
        ncol=3,
        frameon=False,
        fontsize=8,
    )
    fig.supxlabel(r"Additional rejection ratio threshold $\delta$ (%)", fontsize=10)
    fig.supylabel(r"Informative profiles with $\Delta\leq\delta$ (%)", fontsize=10)
    fig.subplots_adjust(
        top=0.83, bottom=0.11, left=0.09, right=0.98, hspace=0.25, wspace=0.16
    )
    fig.savefig(
        args.figures / "real_agreement_cdfs.pdf",
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)
    print(
        json.dumps(
            {
                "status": "PASS",
                "baseline_directions": 7,
                "cdf_comparisons": 9,
                "bootstrap_replicates": args.bootstrap_replicates,
                "source_hashes_match": True,
                "tests": tests,
                "minimum_density": density.min(),
                "maximum_density": density.max(),
            }
        )
    )


if __name__ == "__main__":
    main()
