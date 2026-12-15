# From the paper to the code

The numbering follows *When Do Stronger Representation Axioms Reject More Committees?* Use the result descriptions if numbering changes between versions.

## Section 8 and Appendix F

Run `python experiments/reproduce.py --mode figures` once from the repository root after [installation](../README.md#quick-start). The [driver](../experiments/analysis/run_paper.py) expands the [saved census](../experiments/results/reference) into `outputs/paper/census/`. It uses the catalog and supporting statistics from the same reference directory. The [full workflow](reproduction.md) can substitute freshly computed counts and a sampled catalog.

Tables are under `outputs/paper/empirical_data/` and plots under `outputs/paper/figures/`. The term “additional rejection ratio” corresponds to legacy `share` names in paths, fields and code. Those names remain stable for existing users.

| Paper | Result | Producer | Output |
|---|---|---|---|
| Table 3 | Agreement between axioms | [Summary](../experiments/analysis/build_summary.py) | `agreement_table.tex` |
| Figure 3 | Mean additional rejection ratio over JR | [Plot](../experiments/analysis/plot_summary.py) from generated `summary.json` | `real_additional_share.pdf` |
| Table 4 | Density trends | [Density](../experiments/analysis/build_density_summary.py) | `density_trends_table.tex` |
| Table 5 | Sample composition | [Appendix](../experiments/analysis/build_appendix_summary.py) | `profile_density_table.tex` |
| Figure 4 | Profile density | [Appendix](../experiments/analysis/build_appendix_summary.py) | `real_profile_density.pdf` |
| Table 6 | Baseline comparisons | [Appendix](../experiments/analysis/build_appendix_summary.py) | `baseline_pair_table.tex` |
| Figure 5 | Empirical CDFs | [Appendix](../experiments/analysis/build_appendix_summary.py) | `real_agreement_cdfs.pdf` |
| Table 7 | Additional rejection ratios over JR | [Appendix](../experiments/analysis/build_appendix_summary.py) | `separation_share_table.tex` |
| Table 8 | Bootstrap comparisons | [Appendix](../experiments/analysis/build_appendix_summary.py) | `separation_tests_table.tex` |
| Table 9 | Density groups | [Appendix](../experiments/analysis/build_appendix_summary.py) | `density_protocol_table.tex` |
| Table 10 | Theoretical thresholds and mismatches | [Appendix](../experiments/analysis/build_appendix_summary.py) | `threshold_classification_table.tex` |

Four supporting tables are available for further analysis. The summary script produces `agreement_details_table.tex`, `coreplus_table.tex` and `additional_mass_table.tex`. The density script produces `density_counts_table.tex`. The plot script also exports `real_additional_share.png` for the README.

## Appendix G

The [registry](../certificates/CERTIFICATE_MAP.json) connects each ID to its statement label, domain, inputs, checkers and analytical reduction. Run the following commands independently from the repository root, choosing fresh output directories.

```bash
python -B certificates/verify.py --family cb --workers 4 --output outputs/cb
python -B certificates/verify.py --family eb --workers 4 --output outputs/eb
python -B certificates/verify.py --family fe --workers 4 --output outputs/fe
```

Read `outputs/<family>/summary.json` for each run. The [certificate guide](../certificates/README.md) explains coverage, independent checks and the optional `--all-independent` flag for a second arithmetic evaluation of every F/E-1 leaf.

| IDs | Comparison | Input | Primary checker |
|---|---|---|---|
| C/B-1 | core vs baseline | [Bounds](../certificates/cb/data/cb_1.json) | [Lower](../certificates/cb/code/verify_bounds.py) |
| C/B-2 | core vs baseline | [High](../certificates/cb/data/cb_2.json) | [High](../certificates/cb/code/verify_high.py) |
| C/B-3 | core vs baseline | [Small](../certificates/cb/data/cb_3.json) | [Small](../certificates/cb/code/verify_small.py) |
| E/B-1, E/B-2, E/B-3 | EJR vs baseline | [Shared](../certificates/eb/data/eb_shared.json) | [Verifier](../certificates/eb/code/verify_certificate.py) |
| F/E-1 | FJR vs EJR | [Bridge trees](../certificates/fe/data/fe_1) | [Bridge](../certificates/fe/code/finite_bridge.py) |
| F/E-2, F/E-3 | FJR vs EJR | [Kernel 2](../certificates/fe/data/fe_2.json), [kernel 3](../certificates/fe/data/fe_3.json) | [Kernel](../certificates/fe/code/kernel.py) |
| F/E-4 | FJR vs EJR | [Covers](../certificates/fe/data/fe_4) | [Intervals](../certificates/fe/code/fe_4/interval_covers.py) |
| F/E-5 | FJR vs EJR | [Terminal](../certificates/fe/data/fe_5.json) | [Terminal](../certificates/fe/code/fe_5/verify_terminal.py) |
