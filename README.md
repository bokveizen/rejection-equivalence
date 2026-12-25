# When Do Stronger Representation Axioms Reject More Committees?

**Complete Characterization of Rejection Equivalence and Evidence from Real Elections**

Fanchen Bu · Anastasios Karakoulakis · Aristides Gionis

[![arXiv](https://img.shields.io/badge/arXiv-2612.40360-b31b1b.svg)](https://arxiv.org/abs/2612.40360)
[![Tests](https://github.com/bokveizen/rejection-equivalence/actions/workflows/tests.yml/badge.svg)](https://github.com/bokveizen/rejection-equivalence/actions/workflows/tests.yml)
![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue)
[![MIT license](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Two representation axioms can differ in strength yet reject nearly the same committees. Our paper completely characterizes relative rejection-equivalence among ten representation axioms under homogeneous impartial culture and evaluates their behavior on 523 real elections.

This repository provides the exact-arithmetic proof certificates, verification routines, and experimental code and results accompanying the paper.

[Paper-to-code map](docs/paper-map.md) · [Reproduction guide](docs/reproduction.md) · [Proof certificates](certificates/README.md) · [Citation](#citation)

![Figure 3. Mean additional rejection ratio over JR for core+, FJR+ and core at committee sizes 2, 5, 8 and 10.](docs/assets/figure-3.png)

*Figure 3. How often does a stronger axiom reject a committee that JR accepts, among committees the stronger axiom rejects? Bars average the ratio over informative profiles for each comparison.*

## Choose a workflow

Run commands from the repository root. The first two workflows require no Gurobi license or raw election downloads.

| Goal | Requirements | Command |
|---|---|---|
| Rebuild tables and figures from saved counts | Python with project dependencies | `python experiments/reproduce.py --mode figures` |
| Replay all eleven certificate families | Python standard library only | `python -B certificates/verify.py --output outputs/replay` |
| Recompute all committee decisions | Project dependencies, Gurobi license and network | `python experiments/reproduce.py --mode full` |

## Quick start

With Python 3.11 on Linux or macOS, run

```bash
git clone https://github.com/bokveizen/rejection-equivalence.git
cd rejection-equivalence

python -m venv .venv
source .venv/bin/activate
python -m pip install -e .
python experiments/reproduce.py --mode figures
```

Open `outputs/paper/figures/` for the plots and `outputs/paper/empirical_data/` for LaTeX tables. A successful run writes `"status": "PASS"` to `outputs/paper/reproduction-validation.json` after comparing all three numerical summaries with the reference results.

For the full census, install `python -m pip install -e '.[gurobi]'` and activate your own Gurobi license. Read the [staged instructions](docs/reproduction.md) before starting. Resume a partial census with the census command directly. The full workflow starts with data preparation.

## Check the proofs

The [certificate suite](certificates/README.md) verifies the finite arithmetic claims in Appendix G. The paper provides the analytical reductions and infinite-range arguments.

To verify all eleven certificate families, run

```bash
python -B certificates/verify.py --output outputs/replay
```

To verify a single comparison, specify one of the following options.

| Option | Comparison |
|---|---|
| `--family cb` | Core vs. baseline |
| `--family eb` | EJR vs. baseline |
| `--family fe` | FJR vs. EJR |

Use a fresh output directory for each replay. Check `summary.json` there for the overall status and individual reports.

## Audit a committee

Consider an election with four candidates, four voters with approval ballots $\{0,1\}, \{0,2\}, \varnothing, \{3\}$, and committee $\{1,2\}$. This committee satisfies all ten representation axioms.

```bash
rejection-equivalence audit experiments/examples/profile.json
```

The Python module is `representation_audits`. Candidate IDs start at zero.

```python
from representation_audits import Election, Options, audit

profile = Election([[0, 1], [0, 2], [], [3]], m=4, committee=[1, 2])
answers = audit(profile, options=Options(lp_backend="highs", use_hierarchy=True))
print({name: result["status"] for name, result in answers.items()})
```

The verifier checks JR, PJR, PJR+, FPJR, EJR, EJR+, FJR, FJR+, core and core+ with the Hare quota. `PASS` means acceptance and `FAIL` means rejection. `UNKNOWN` means unresolved and counts as neither. Direct checks of PJR, EJR, FJR, FPJR and core require Gurobi. Logical implications can resolve some of these without it. HiGHS is the default LP backend for FJR+ and core+. See [verification methods](docs/verification.md).

## Repository guide

| Directory | Contents |
|---|---|
| [experiments/data](experiments/data) | Pinned sources, conversion and sampling |
| [experiments/verification](experiments/verification) | Python library and command line |
| [experiments/analysis](experiments/analysis) | Analysis, tables and plots |
| [experiments/results](experiments/results) | Reference counts, expected outputs and validation reports |
| [experiments/tests](experiments/tests) | Automated tests for experimental and verification code |
| [certificates](certificates) | Exact arithmetic inputs and checkers |
| [tools](tools) | Repository integrity checks and reproduction validation |
| [docs](docs) | [Data sources](docs/data-sources.md), [validation](docs/provenance.md) and [release notes](docs/release.md) |

## Data and license

The [MIT license](LICENSE) covers original software and documentation. The repository ships source manifests and derived counts. Raw PrefLib and Pabulib elections are fetched separately. See [upstream terms and attribution](docs/data-sources.md#licensing-and-attribution) before using the data.

## Citation

To cite the [paper](https://arxiv.org/abs/2612.40360), use the BibTeX entry from arXiv.

```bibtex
@misc{bu2026strongerrepresentationaxiomsreject,
      title={When Do Stronger Representation Axioms Reject More Committees? Complete Characterization of Rejection Equivalence and Evidence from Real Elections},
      author={Fanchen Bu and Anastasios Karakoulakis and Aristides Gionis},
      year={2026},
      eprint={2612.40360},
      archivePrefix={arXiv},
      primaryClass={cs.GT},
      url={https://arxiv.org/abs/2612.40360},
}
```

To cite the software and proof certificates, use [CITATION.cff](CITATION.cff) or the following BibTeX.

```bibtex
@misc{bu2026rejectionequivalence,
  author = {Bu, Fanchen and Karakoulakis, Anastasios and Gionis, Aristides},
  title = {{When Do Stronger Representation Axioms Reject More Committees?} Code and Proof Certificates},
  year = {2026},
  note = {Version 1.0.0},
  url = {https://github.com/bokveizen/rejection-equivalence}
}
```
