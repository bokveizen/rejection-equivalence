# Verification

A result is `PASS`, `FAIL`, or `UNKNOWN`. `PASS` means the axiom accepts the profile–committee pair; `FAIL` means it rejects. `UNKNOWN` means the available solver/budget/certificate did not determine the result.

| Axiom | Direct route |
|---|---|
| JR | Integer common-outsider / unrepresented-voter counts |
| EJR+ | Integer common-outsider / representation-level counts |
| PJR+ | Integer minimum-cut closure formulation, NetworkX |
| FJR+, core+ | Normalized assignment LP, HiGHS or Gurobi |
| PJR, EJR, FJR, FPJR, core | Complete witness MILP, Gurobi |

All formulations use the Hare quota `n/k`, including integer ceiling effects through scaled integer inequalities. Empty approval sets and candidate multiplicities are preserved. Ordinary coalition compression combines identical voter approval sets; all such voters can be included together without changing a qualifying coalition's utility conditions or approved-winner union.

## Solver evidence

JR/EJR+ and PJR+ use integer checks. Ordinary `FAIL` answers have a coalition/alternative witness checked independently using integer arithmetic. Ordinary `PASS` answers rely on Gurobi's numerical infeasibility report for the complete witness MILP. Solver feasibility tolerances are tightened, and optimality gaps are zero.

Fractional LP answers use reconstructed rational primal/dual bounds. `FAIL` requires a certified lower bound at least `n/k`; `PASS` requires a certified upper bound strictly below `n/k` for every applicable level. If numerical solutions cannot give decisive rational bounds, the answer remains `UNKNOWN`. Assignment caps involving voter weights apply to elected candidates, as required by the FJR+ and core+ definitions.

A positive LP time limit is shared across the levels of one FJR+ check. MILP budgets apply separately to each direct axiom check. Count checks are direct. Min-cut budgets are checked between cuts. The census retries unresolved pairs with a larger budget.

## Hierarchy certificates

Resolved acceptance propagates from stronger to weaker axioms; resolved rejection propagates in the reverse direction. The returned answer records the source and implication path. Only resolved answers serve as implication premises. A later decisive implication can resolve an earlier `UNKNOWN`; resolved answers are preserved. `--no-hierarchy` / `Options(use_hierarchy=False)` evaluates each axiom directly.

Edges: core → FJR → EJR → PJR → JR; FJR → FPJR → PJR; core+ → FJR+ and core; FJR+ → EJR+ and FJR; EJR+ → PJR+ and EJR; PJR+ → PJR and JR. Ordinary core and FJR+ each propagate acceptance to their weaker axioms.

Tests enumerate definitions independently for small profiles, compare the fractional formulation to an uncompressed LP, check hierarchy/direct agreement, and exercise budget exhaustion. Licensed MILP tests skip when Gurobi is unavailable, with the skip visible in pytest's output.
