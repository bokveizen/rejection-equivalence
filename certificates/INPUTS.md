# Certificate inputs and regression checks

The suite verifies eleven certificate families. The paper gives their
mathematical statements and analytical reductions; `CERTIFICATE_MAP.json`
records the data and checkers for each family.

## Theorem data

| Families | Data | Verified comparisons |
|---|---|---|
| C/B-1–3 | `cb/data/cb_1.json`, `cb_2.json`, `cb_3.json` | Low-density positivity, positive prefixes through the full-size root, and first departures with penultimate continuation |
| E/B-1–3 | `eb/data/eb_shared.json` | Smaller-size exclusion, penultimate positivity at full-size roots, and attachment comparisons |
| F/E-1 | `fe/data/fe_1/` | Partial-size rates compared with JR and full-size FJR |
| F/E-2 | `fe/data/fe_2.json` | Polynomial kernel bound for r=3..20 |
| F/E-3 | `fe/data/fe_3.json` | Normalized central Fourier kernel bound |
| F/E-4 | `fe/data/fe_4/` | All-density agreement in complementary dimensions |
| F/E-5 | `fe/data/fe_5.json` | Full-size EJR/JR gap at the reunion density |

## Regression fixtures

- `cb/tests/data/compact.json`: bounded-mean and large-mean arithmetic checks.
- `cb/tests/data/m2_positive_covers.json`: two-outsider polynomial covers,
  checked by `cb/tests/support/verify_core_support.py`.
- C/B auxiliary plus comparisons and scalar checks: exact regression tests
  run by the C/B verification entrypoint.
- `eb/tests/data/counterexample.json`: the rejection test for a failed
  monotonicity condition.
- F/E test fixtures and mutations: packing, arithmetic, parameter coverage
  and strict root-gap acceptance conditions.
- `fe/tests/check_analytical.py`: optional symbolic checks using SymPy.

## Reports and integrity

Each replay creates fresh logs and JSON summaries in its external output
directory. The root and comparison manifests check the complete input
inventories before the mathematical verification runs.
`PROVENANCE.json` records source commits and hashes.
