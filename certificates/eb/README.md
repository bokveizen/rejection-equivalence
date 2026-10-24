# EJR versus Baseline: E/B-1, E/B-2, E/B-3

The three families share `data/eb_shared.json`, with schema `EB-prefix-v1`:

- `global`, `intermediate` and `roots` support E/B-1.
- `penultimate` and `roots` support E/B-2.
- `attachment` and `roots` support E/B-3.

Run the repository dispatcher with `--family eb`, or use
`eb/verify.py --report-dir /tmp/fresh-eb` from the certificate directory.
The verifier reconstructs 31,626 intermediate pairs (30,741 entropy
exclusions and 885 interval pairs), 30,700 penultimate root comparisons,
and 256 attachment pairs in 252 rows. Prefix checks cover 1,689 outsider
blocks and 20,128 closed density cells. All 30,787 stored root brackets
are checked. The paper supplies the analytical size-two and M=2 comparisons,
saturation, and the k>=256 bound.

Roots use denominator 2^44. Arithmetic uses 128-bit outward dyadics and
46 atanh terms with an exact directed remainder. The verifier checks the
1/(k+1) sparse endpoint, moving-root upper endpoint and consecutive
integer outsider blocks.

## Verification and tests

`code/verify_certificate.py`, `predicates.py` and `rigorous.py` reconstruct
the parameter cover and evaluate the sufficient inequalities independently
of the builder. Six tests in `tests/test_certificate_support.py` compare
directed arithmetic against Fractions, use independently coded rational
log bounds, check analytical scalar identities, replay a counterexample,
and reject malformed covers. `tests/test_guards.py` adds precision, root,
strict-margin and overlap checks. Fixture paths are relative to the script.

## Certificate construction

In a disposable copy, run from the certificate directory:

```sh
python -B eb/code/build_certificate.py --output /tmp/eb-proposal.json
python -B eb/code/verify_certificate.py /tmp/eb-proposal.json --report /tmp/eb-proposal-report.json
python -B eb/tests/test_certificate_support.py
python -B eb/tests/test_guards.py
```

The builder uses floating-point proposals. The checker verifies them with
exact outward arithmetic. Publishing changed data requires review,
updated inventories and a complete replay.
