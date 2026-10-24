# Exact-arithmetic certificates

The certificate suite verifies eleven families from the paper: C/B-1–3,
E/B-1–3 and F/E-1–5. `CERTIFICATE_MAP.json` records each statement,
parameter domain, data file, checker and analytical reduction.
The checkers recompute the required finite inequalities and parameter
coverage. The paper gives the analytical arguments for the infinite ranges.

## Replay

From the repository root, choose a fresh output directory:

```sh
python -B certificates/verify.py --family all --workers 4 --output /tmp/certificate-replay
```

`all` checks **cb, eb and fe**. Select one comparison with `--family cb`,
`--family eb` or `--family fe`. The dispatcher also accepts `core_baseline`,
`ejr_baseline` and `ejr_fjr` as aliases for cb, eb and fe respectively.
Reports use the comparison names and certificate IDs shown in the paper.
An absolute script path also works from another directory:

```sh
python -B /path/to/certificates/verify.py --family eb --output /tmp/eb-replay
```

Replay uses Python's standard library. Inputs are checked against SHA-256
inventories and copied to `OUTPUT/inputs/certificates/`. Logs and JSON
summaries are written beside that copy. The output directory must be fresh
and outside `certificates/`. Run with assertions enabled and a positive
`--workers` value. A failure in any child checker fails the replay.
Verification evaluates the certificate predicates independently of construction.

## Primary and independent checks

Every primary arithmetic check is replayed. For F/E-1, the independent
checker reconstructs all **1,194,723 leaves** and evaluates **4,016 selected
arithmetic leaves** by default. To run the independent arithmetic on every leaf:

```sh
python -B certificates/verify.py --family fe --all-independent --workers 4 --output /tmp/fe-full-second
```

| Comparison | Independent checking coverage |
|---|---|
| C/B | Exact endpoint reconstructions and arithmetic regression checks |
| E/B | Construction-independent reconstruction of index sets, root signs and interval partitions; additional independently coded arithmetic tests |
| F/E-1 | Complete structural reconstruction; selected arithmetic by default or every leaf with `--all-independent` |
| F/E-2, F/E-3 | Two complete arithmetic implementations |
| F/E-4 | Exact Fraction arithmetic and a separate reconstruction of interval coverage |
| F/E-5 | Two complete implementations, using integer and Fraction arithmetic |

## Data and checkers

| Comparison | Exact data | Checking code |
|---|---|---|
| C/B | `cb/data/cb_1.json`, `cb_2.json`, `cb_3.json` | `cb/code/verify_bounds.py`, `verify_high.py`, `verify_small.py` |
| E/B | `eb/data/eb_shared.json`, shared by all three families | `eb/code/verify_certificate.py`, `predicates.py`, `rigorous.py` |
| F/E-1 | `fe/data/fe_1/k008.json`–`k255.json` | `fe/code/finite_bridge.py`, `independent_bridge.py` |
| F/E-2, F/E-3 | `fe/data/fe_2.json`, `fe_3.json` | `fe/code/kernel.py`, `independent_kernel.py` |
| F/E-4 | `fe/data/fe_4/` | `fe/code/fe_4/interval_covers.py`, `fe/code/replay_families.py` |
| F/E-5 | `fe/data/fe_5.json` | `fe/code/fe_5/verify_terminal.py`, `audit_terminal.py` |

Arithmetic precision is 384 bits for C/B, 128 bits for E/B and primary
F/E dyadics, 192 bits for independent F/E-1, and 96 bits for independent
F/E kernels. F/E-4 uses exact Fractions. F/E-5 has separate integer and
Fraction logarithm series. `common/` provides the input-integrity utilities;
each arithmetic implementation supplies its own mathematical routines.

## Tests and certificate construction

Normal replay includes C/B's 15 rejection tests and auxiliary regressions,
E/B's six support tests, F/E's 14 bridge/packing tests and 24 terminal tests.
Run the additional release and coverage tests with:

```sh
python -B certificates/tests/test_release.py
python -B certificates/fe/tests/test_coverage.py
python -B certificates/eb/tests/test_guards.py
```

These test scripts also support invocation from another directory.
[Certificate inputs](INPUTS.md) lists the theorem data and regression fixtures.
The comparison READMEs describe the schemas and construction commands.

Generate proposed certificates in a disposable copy. Review the changes,
rebuild the inventories with `python -B certificates/common/write_manifests.py --reviewed`,
and run the complete replay. Construction proposes values; verification
establishes the exact inequalities and coverage.

## Input integrity

`MANIFEST.json` and the three comparison manifests record the complete
input inventories, including code, data, tests, documentation and the
certificate registry. Inventories exclude their own manifest and Python
caches. Missing, additional or modified inputs fail the integrity check.
`PROVENANCE.json` records source commits and input hashes.
