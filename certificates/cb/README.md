# Core versus Baseline: C/B-1, C/B-2, C/B-3

Run the repository dispatcher with `--family cb`, or use
`cb/verify.py --report-dir /tmp/fresh-cb` from the certificate directory.
Run with assertions enabled and a fresh external report directory.
The verifier checks the data using exact arithmetic and interval coverage.

## Certificate data

- `data/cb_1.json`: the initial region is integer k=3..255, required fraction
  a in [0,1], and p in [1/256,1/2]. All 9,712 leaves are reconstructed.
  Each leaf proves a positive gap, applies the sparse-density result,
  or contains an empty integer-size range. Size two, M=2, and the
  preceding sparse interval are covered by analytical results.
- `data/cb_2.json`: 30,888 (k,s) records for k=48..255 and s=3..k-1,
  including deficit bounds, 959 moving-root brackets and 1,806 positive
  density leaves.
- `data/cb_3.json`: 1,035 dimensions with k=3..47, 35,641 positive leaves,
  2,663 negative leaves and 161 derivative-isolated penultimate crossings.

The finite domains use saturation of reduced qualifying probabilities.
Event multiplicities use the actual outsider count M.
The checkers use 384-bit arithmetic. Root brackets have denominator 2^32
for C/B-2 and 2^26 for C/B-3; exact rational endpoint signs enclose each root.
`code/verify_all.py` runs the checks and verifies the input inventory.

## Regression checks

`tests/support/verify_core_support.py` reads
`tests/data/m2_positive_covers.json` (16 polynomials and 37 leaves).
`tests/data/compact.json` supplies 450 bounded-mean and 12 large-mean
regression leaves. Normal replay also runs 45 auxiliary plus comparisons,
18 scalar regressions, arithmetic checks and the 15 rejection tests in
`tests/test_rejections.py`.

## Certificate construction

Use a disposable copy of the certificate directory. The C/B search requires
NumPy and SciPy; verification uses the standard library.

```sh
python -B cb/code/generate_all.py
python -B cb/code/regenerate_m2.py --output /tmp/m2-reconstructed.json
```

The first command writes proposed data into the disposable copy.
The second reconstructs the M=2 regression cover and checks its structure.
Review the proposed data, rebuild the inventories with
`python -B common/write_manifests.py --reviewed`, then run the complete replay.
