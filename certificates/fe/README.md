# FJR versus EJR: F/E-1 through F/E-5

Run the repository dispatcher with `--family fe`, or use
`fe/verify.py --workers 4 --report-dir /tmp/fresh-fe` from the certificate directory.

## Data and verification coverage

- **F/E-1**, `data/fe_1/`: 248 trees, 32,023 reduced dimension pairs and
  1,194,723 primary leaves, including beta=t. The certified density cover joins the
  paper's sparse-density comparison and extends to densities approaching one. Primary `finite_bridge.py`
  uses 128-bit dyadics; `independent_bridge.py` uses separately implemented
  192-bit Fraction-rounded arithmetic. The packing digit is 34 bytes,
  with carry guard 256*S^2 < 2^272.
- **F/E-2**, `data/fe_2.json`: 207 polynomials and 3,072 integer coefficients
  for r=3..20. `kernel.py` and `independent_kernel.py` both recompute every
  coefficient using separate constructions.
- **F/E-3**, `data/fe_3.json`: 12,223 normalized boxes, including 121 strictly
  exterior boxes. Primary 128-bit and independent 96-bit Fraction-rounded
  checks traverse the complete tree, checking positive denominators and
  constrained boundaries. The paper's small-mean, Fourier-normalization
  and outer-region arguments extend the result to every r>=21.
- **F/E-4**, `data/fe_4/`: 107 complementary dimension pairs and 124,390
  records. `code/fe_4/interval_covers.py` checks the inequalities with exact
  Fractions; `code/replay_families.py` separately reconstructs interval coverage.
- **F/E-5**, `data/fe_5.json`: each implementation checks 32,023 dimension
  pairs, 64,046 exact root signs and 32,023 strict terminal bounds.
  The integer and Horner/Fraction implementations are under `code/fe_5/`.
  Roots have denominator 2^48 and width at most four grid units.
  Primary logs use 24 terms at scale 2^128. The Fraction checker uses 24
  terms normally and 16 for log(1+root_upper). Both certify the strict
  terminal margin 1/10000. The paper proves the k>=256 range analytically.

The F/E-1 independent checker reconstructs every tree. By default it
checks 4,016 arithmetic leaves: every leaf for k=8..12, followed by the
first, last and deepest leaf of each method for each larger k, deduplicated.
Use `--all-independent` to check every leaf with the second arithmetic implementation.

The data schemas are `fjr-partial-bridge-v1`, `full-weight-bessel-v1` and
`fe-g4-terminal-v1`. Reports use IDs F/E-1 through F/E-5.
The separable dimension domain has thresholds 80, 20, 13, 11, 9 and 8;
the analytical committee-size cutoff is 256.

## Tests

Normal replay runs `tests/test_extension.py` (14 arithmetic, packing and
domain tests), `tests/test_terminal.py` (24 terminal tests), and the scalar
and model regressions in `validate_new.py`. Run normalized-kernel and
exclusion-cover rejection tests with:

```sh
python -B fe/tests/test_coverage.py
```

These tests use the standard library and write reports to external directories.
`tests/check_analytical.py` provides an additional symbolic transcription
audit using SymPy. Run it separately from the standard-library certificate replay.

## Certificate construction

In a disposable copy, run from the certificate directory:

```sh
python -B fe/code/finite_bridge.py --k 255 --generate
python -B fe/code/kernel.py --generate
python -B fe/code/fe_4/interval_covers.py --k 4 --M 3 --output /tmp/exclusion-proposal.json
python -B fe/code/fe_4/interval_covers.py --check /tmp/exclusion-proposal.json
python -B fe/code/fe_5/construct_terminal.py --output /tmp/terminal-proposal.json --report /tmp/terminal-proposal-report.json
python -B fe/code/fe_5/audit_terminal.py --data /tmp/terminal-proposal.json --report /tmp/terminal-proposal-independent.json
```

The first two commands write data into the disposable copy. Repeat the
first for k=8..255 to generate all bridge trees. Constructors may propose
splits and root brackets numerically; verification checks exact inequalities
and interval bounds. Review proposed changes, rebuild the inventories,
and replay all comparisons before publishing the generated certificates.
