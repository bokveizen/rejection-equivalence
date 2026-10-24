# Rejection equivalence

Code and exact proof certificates for **When Do Stronger Representation Axioms Reject More Committees?**

The repository separates empirical reproduction (`experiments/`) from exact proof certificates (`certificates/`). It verifies JR, PJR, PJR+, FPJR, EJR, EJR+, FJR, FJR+, core, and core+ using the Hare quota. Candidate IDs are zero-based.

## Install and try

Python 3.11 or newer is required. Install the package in a dedicated virtual environment. The Python module is named `representation_audits`.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[gurobi,test]'
rejection-equivalence audit experiments/examples/profile.json
python experiments/reproduce.py --mode smoke
```

A working Gurobi license is needed for direct verification of the five ordinary hard axioms. Activate your own license with Gurobi's tools; no license or credentials are included. HiGHS is the default LP backend for FJR+ and core+; `--lp-backend gurobi` selects Gurobi instead. Without Gurobi, count/mincut and HiGHS checks remain available, and hierarchy propagation may resolve some other axioms. Unresolved results remain `UNKNOWN`.

```python
from representation_audits import Election, Options, audit
profile = Election([[0, 2], [2], [1, 3], []], m=4, committee=[0, 1])
answers = audit(profile, options=Options(lp_backend="highs", use_hierarchy=True))
print({axiom: answer["status"] for axiom, answer in answers.items()})
```

## Reproduce the paper

**Saved-count reproduction** needs no Gurobi license and downloads no raw election data:

```bash
python experiments/reproduce.py --mode figures
```

This rebuilds the real-election tables, figures, density analyses, and empirical appendix statistics in `outputs/paper/`. It validates numerical summaries against the reference results, allowing only small floating-point differences. It uses 20,000 parent-cluster bootstrap resamples with seed 20261013. This mode uses the provided census tables.

**Full reproduction** downloads pinned source files, verifies their hashes, converts and samples the elections, exhaustively audits committees, then regenerates paper artifacts:

```bash
python experiments/reproduce.py --mode full
```

The scope is 523 eligible parent elections, three samples per parent with `n=200, m=12`, and `k=2,5,8,10`: 1,569 sampled profiles and 2,226,411 committees. The regenerated numerical summaries and 20,000-resample bootstrap results also match. See the [full validation report](experiments/results/validation/full-census-validation.json). The full census is a substantial solver run. Start with the staged commands in [the reproduction guide](docs/reproduction.md).

The full census resumes completed profile–k cells when its inputs, verifier source hashes, and settings match. `UNKNOWN` is recorded explicitly and causes an unresolved run to exit with status 3. It is never counted as acceptance or rejection. All inputs and generated outputs are kept under `outputs/`, outside Git.

## Verification and proof certificates

The verifier contains standard count checks, the polynomial PJR+ mincut formulation, assignment LPs, and complete witness MILPs. It reuses resolved answers through logical implications. See [verification details](docs/verification.md) for formulations, solver trust, and timeout behavior.

```bash
python -B certificates/verify.py --family all --workers 4 --output /tmp/certificate-replay
```

This replays C/B, E/B and F/E in scratch copies using Python's standard library. Select one comparison with `--family cb`, `--family eb` or `--family fe`. The paper's certificate appendix states the mathematical comparisons and their analytical reductions; the [certificate documentation](certificates/README.md) describes the data, checkers and reproduction commands.

## Provenance and scope

[Data sources](docs/data-sources.md) describes PrefLib and Pabulib acquisition, transformations, and sampling. [Validation documentation](docs/provenance.md) describes data integrity, solver checks, and paper reproduction. The experiment workflow covers the manuscript's real-subelection analysis.

Original software and documentation are available under the [MIT License](LICENSE). Third-party election data and source metadata retain their upstream terms; see [data licensing and attribution](docs/data-sources.md#licensing-and-attribution).
