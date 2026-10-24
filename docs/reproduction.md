# Reproduction guide

Run from the repository root after installation.

## Acquire and prepare data

```bash
python experiments/data/download_sources.py
python experiments/data/prepare.py --sample
```

Downloads are cached in `outputs/sources/` and checked against immutable SHA-256 manifests. Conversion creates 1,061 parent profiles and deterministic sampling creates 1,569 subelections. Preparation expects a fresh conversion output directory. To resume an interrupted census, skip preparation once it has completed; do not regenerate sampled files mid-run.

Download one source file to test network access:

```bash
python experiments/data/download_sources.py --limit 1 --output outputs/download-smoke
```

A limited download creates a partial source cache. Run the unrestricted download command to obtain the complete source index.

## Audit committees

```bash
python experiments/run_census.py --collection outputs/data/subelections
```

The paper configuration is `experiments/configs/paper.json`: four worker processes, one Gurobi thread per process, hierarchy certificates, HiGHS LPs, 60-second direct-check budgets and 120-second retries. Modify a copy for your machine; store the copy with your outputs. A smaller first run can use `--profile-limit 1`, but it still enumerates every configured committee size for that profile. Reducing `ks` in a copied configuration is useful for a smoke run.

Checkpoints are written atomically for each completed profile–k cell. Before scheduling or reusing cells, the census validates the ballot JSON against the catalog's hashed binary matrix. Workers receive that validated profile. Resume identity includes profile payload hashes, the catalog, verifier and census/statistics sources, theory thresholds, and settings. Resuming requires matching metadata; use a fresh output directory for changed inputs or code. Summary CSVs contain unresolved bounds explicitly. The paper IC prediction layer uses the paper's `m=12`, `k=2,5,8,10` settings.

## Compare all counts with the paper snapshot

```bash
python experiments/analysis/compare_census.py \
  --census outputs/census --output outputs/paper-count-comparison.json
```

This checks the ten acceptance/rejection count tables and all 45 pairwise outcome tables for every profile–k cell. Row keys must belong to the enclosing cell and match the exact expected sets; duplicate rows and conflicting checkpoints fail the comparison. A complete run must have all 6,276 cells, zero unresolved answers, and no count differences. Add `--watch` to compare checkpoints during an active census. A known mismatch produces a nonzero exit even during a partial run. Full reproduction runs this check automatically before rebuilding the paper artifacts.

## Analyze

```bash
python experiments/analysis/run_paper.py \
  --census outputs/census --catalog outputs/data/subelections/catalog.csv
```

This checks the complete census against the paper's reference statistics. To reproduce the paper artifacts from the supplied census tables, omit both arguments.

Outputs in `outputs/paper/empirical_data/` include summary JSONs and TeX tables. Figures are in `outputs/paper/figures/`. Statistics retain comparison-specific informative subsets, parent-cluster resampling, inclusive additional-share tolerances, and tie-preserving density groups. Informative sets include profiles with a positive rejection denominator. Fully resolved agreement classifications use exact integer ratios and include equality at the tolerance. Unresolved outcomes use conservative bounds. The reference results correspond to the paper snapshot pinned by the source manifests.
