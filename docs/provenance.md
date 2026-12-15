# Data integrity and validation

## Implementation

The verifier evaluates ten representation axioms using integer counts, a PJR+ mincut formulation, assignment LPs, and complete witness MILPs. Resolved answers propagate through logical implications. Integral rejection witnesses and fractional rational bounds are checked independently. See [verification details](verification.md) for solver evidence and unresolved results.

`FILE_SHA256.json` records repository content hashes, excluding itself. Certificate source manifests record proof inputs and their hashes. Replays run in scratch copies so packaged inputs remain intact.

## Data and reference results

The data workflow downloads pinned PrefLib and Pabulib sources, converts approval profiles, and samples subelections deterministically. Conversion covers 1,061 parent profiles; 523 meet the sampling criteria, producing 1,569 subelections. Every sampled matrix-content hash matches the reference catalog. See [data sources](data-sources.md) for transformations and sampling.

Three compressed reference CSVs contain the paper's census results: 6,276 profile–k cells, 2,226,411 committees, and 22,264,110 axiom decisions. They support pairwise ratios, informative subsets, density groups, and parent-cluster bootstrap analyses.

`experiments/results/expected/` contains expected manuscript artifacts. Numerical reproduction checks all three principal JSON summaries with relative tolerance 1e-12 and absolute tolerance 1e-14. Input hashes and numerical summaries are checked separately.

## Full census validation

The full census uses `n=200`, `m=12`, and `k=2,5,8,10`, with three samples per eligible parent. Validation used 32 worker processes and one Gurobi thread per process, with the voting settings and per-check budgets in the paper configuration. It produced **zero UNKNOWN answers** and required **zero retries**.

All 62,760 per-axiom count rows and 282,420 pairwise outcome tables matched the reference. The raw count fields in the reference tables are the census outcomes used for reproduction. Comparison labels and mismatch flags are derived from those counts using inclusive tolerances. Main summary, density summary, and empirical appendix numerical results—including 20,000 bootstrap resamples with seed 20261013—were regenerated from the census and matched the expected results.

[full-census-validation.json](../experiments/results/validation/full-census-validation.json) records the solver census, including its settings, verifier source hashes, output checksums, software versions, and numerical-summary validation. [comparison-label-validation.json](../experiments/results/validation/comparison-label-validation.json) records the exact classification rule, the 59 boundary labels and applicable mismatch flags, input/output hashes, and an independent check that every other CSV field is identical. The classification refresh leaves all raw counts and numerical paper results unchanged. `experiments/analysis/compare_census.py` checks the count tables and can monitor an active census. Full reproduction runs this check before rebuilding the paper artifacts.

## Tests and proof checks

The test suite covers independent small-election definition checks, comparison with an uncompressed assignment LP, hierarchy/direct agreement, timeout behavior, certificate integrity and coverage checks, and census-comparison regressions. HiGHS/Gurobi fractional-backend smoke checks also agree.

The certificate suite checks eleven families: C/B-1–3, E/B-1–3 and F/E-1–5. F/E-1 covers 248 bridge trees with 1,194,723 primary leaf inequalities; its independent checker reconstructs the complete structure and evaluates 4,016 selected arithmetic leaves by default. The `--all-independent` option checks every leaf arithmetically with the second implementation. F/E-4 covers 107 complementary dimension pairs and 124,390 records. The two kernel families and the 32,023 F/E-5 terminal comparisons each have two complete checking implementations. See [certificate documentation](../certificates/README.md) for the data, analytical domains and verification scope of every family.

Certificate checks verify their declared exact proof obligations. Empirical MILP acceptance relies on standard solver infeasibility, as documented in [verification details](verification.md).

## Historical verifier snapshot

The full-census report records the source hashes used for that run. Ten of the eleven verifier modules match the current checkout. The recorded `api.py` (SHA-256 prefix `39a4d346`) propagated implications only to unanswered axioms. The current module (`791f42e0`) also allows a later implication to resolve a previous `UNKNOWN`. This change predates the release preparation. The historical run reported zero unresolved answers and zero retries. Its report describes that run, while the saved-count workflow validates the analysis independently of the solver. Use a fresh output directory to run the current verifier.

See the [paper map](paper-map.md) for individual tables, figures and certificates.
