# Version 1.0.0 release notes

This snapshot accompanies *When Do Stronger Representation Axioms Reject More Committees?* ([arXiv:2612.40360](https://arxiv.org/abs/2612.40360)). It covers ten representation axioms and 45 pairwise comparisons.

- Reproduce Section 8 and Appendix F from the saved census with 20,000 parent-cluster bootstrap resamples.
- Replay eleven exact-arithmetic certificate families from Appendix G with the Python standard library.
- Audit new elections using the Python API or command line. The complete census requires Gurobi.

The snapshot aligns table captions and figure labels with the paper, adds a [paper-to-code map](paper-map.md) and checks saved-count reproduction in CI. It preserves the existing solver implementations, numerical reference results and proof inputs. See [validation and provenance](provenance.md) for the scope of the historical census and [data terms](data-sources.md#licensing-and-attribution) for attribution.

## Checking a checkout

Use Python 3.11 and Git from the repository root.

```bash
python -m pip install -e '.[test]'
python experiments/reproduce.py --mode smoke
python tools/inventory.py
python experiments/reproduce.py --mode figures
python tools/check_paper.py
```

The smoke command runs the empirical test suite. Solver tests may skip without Gurobi. The paper check requires Poppler's `pdftotext`. Run the [arithmetic checks](../certificates/README.md) separately.

The root inventory covers tracked files except itself. To update it after reviewing changes, stage intended files first, run `python tools/inventory.py --write`, inspect the diff and stage `FILE_SHA256.json`. Use an LF checkout on Linux for release checks. Certificate inventories have their own [review procedure](../certificates/README.md#input-integrity).
