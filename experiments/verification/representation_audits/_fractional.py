"""Polynomial-size assignment LPs for FJR+ and core+, with rational certificates.

No subsets of winners are enumerated. HiGHS interior point with crossover
supplies candidates; exact primal/dual checks determine every PASS/FAIL.
Borderline candidates use rational linear algebra, never exhaustive search or
exact simplex. Failure to certify a solver candidate remains UNKNOWN.
Source: technical/failure_equivalence.tex, Section 2.3.
"""

from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction as F
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


@dataclass
class Bound:
    level: int | None
    lower: F
    upper: F
    method: str


@dataclass
class Answer:
    status: str
    target: str
    route: str
    bounds: list[Bound] = field(default_factory=list)
    lp_calls: int = 0
    seconds: float = 0.0
    reason: str = ""


@dataclass
class Model:
    groups: list
    a: object
    objective: object
    eq: object
    requirement_rows: list
    assignments: list


def build(e, level):
    """One z per ballot type, one x per approved type/candidate pair.

    Empty ballots have z=0 and can be omitted. Identical ballots may share
    variables with objective multiplicity. Constraints are
      r*z <= sum(x), x_c <= y_c, and x_w <= z for winners only.
    Replacing the first inequality by equality preserves feasible y,z:
    surplus assignments can always be decreased without violating any cap.
    """
    types = Counter(
        tuple(sorted(b))
        for b, u in zip(e.ballots, e.u)
        if b and (level is None or u < level)
    )
    groups = [
        (ballot, count, sum(c in e.W for c in ballot) + 1 if level is None else level)
        for ballot, count in sorted(types.items())
    ]
    width = e.m + len(groups) + sum(len(ballot) for ballot, _, _ in groups)
    ri, ci, values = [], [], []
    assignments, requirement_rows = [], []
    row = 0
    x_index = e.m + len(groups)
    for g, (ballot, count, required) in enumerate(groups):
        z_index = e.m + g
        requirement_rows.append(row)
        ri.append(row)
        ci.append(z_index)
        values.append(required)
        for c in ballot:
            ri.append(row)
            ci.append(x_index)
            values.append(-1)
            assignments.append((g, c, x_index, None, None))
            x_index += 1
        row += 1
    for j, (g, c, x, _, _) in enumerate(assignments):
        cap_row = row
        ri.extend([row, row])
        ci.extend([x, c])
        values.extend([1, -1])
        row += 1
        winner_row = None
        if c in e.W:
            winner_row = row
            ri.extend([row, row])
            ci.extend([x, e.m + g])
            values.extend([1, -1])
            row += 1
        assignments[j] = (g, c, x, cap_row, winner_row)
    a = coo_matrix((values, (ri, ci)), shape=(row, width), dtype=np.int64).tocsr()
    objective = np.zeros(width)
    for g, (_, count, _) in enumerate(groups):
        objective[e.m + g] = -count
    eq = coo_matrix(
        ([1] * e.m, ([0] * e.m, list(range(e.m)))), shape=(1, width), dtype=np.int64
    ).tocsr()
    return Model(groups, a, objective, eq, requirement_rows, assignments)


def _max_weight(e, ballot, required, y):
    """Water filling: solve r*z=sum_out(y)+sum_win(min(y,z)) exactly.

    Since required exceeds the number of approved winners, the left-minus-right
    expression is strictly increasing. Sorting its breakpoints suffices; no
    subset constraints are constructed or inspected.
    """
    total = sum((y[c] for c in ballot if c not in e.W), F())
    winners = sorted(y[c] for c in ballot if c in e.W)
    denominator = required - len(winners)
    for capacity in winners:
        z = total / denominator
        if z <= capacity:
            return z
        total += capacity
        denominator += 1
    return total / denominator


def rational_bounds(e, model, y_values, dual_values, denominator):
    y = [max(F(), F(float(v)).limit_denominator(denominator)) for v in y_values]
    total = sum(y)
    y = [v / total for v in y] if total else [F(1, e.m)] * e.m
    z = [_max_weight(e, b, r, y) for b, _, r in model.groups]
    lower = sum((count * weight for (_, count, _), weight in zip(model.groups, z)), F())
    multipliers = [
        max(F(), F(float(v)).limit_denominator(denominator)) for v in dual_values
    ]
    winner_sum = [F() for _ in model.groups]
    for g, c, x, cap_row, winner_row in model.assignments:
        if winner_row is not None:
            winner_sum[g] += multipliers[winner_row]
    # Repair dual z columns, then x columns. Increasing a candidate-cap
    # multiplier affects only its candidate-column upper bound.
    for g, (_, count, required) in enumerate(model.groups):
        j = model.requirement_rows[g]
        multipliers[j] = max(multipliers[j], (count + winner_sum[g]) / required)
    support = [F() for _ in range(e.m)]
    for g, c, x, cap_row, winner_row in model.assignments:
        lam = multipliers[model.requirement_rows[g]]
        nu = F() if winner_row is None else multipliers[winner_row]
        multipliers[cap_row] = max(multipliers[cap_row], lam - nu)
        support[c] += multipliers[cap_row]
    upper = max(support, default=F())
    # Independent feasibility checks for the reconstructed original primal
    # and the repaired dual. All arithmetic below is rational.
    assert sum(y) == 1 and all(v >= 0 for v in y + z + multipliers)
    for g, (ballot, count, required) in enumerate(model.groups):
        received = sum((min(y[c], z[g]) if c in e.W else y[c] for c in ballot), F())
        assert received == required * z[g]
        assert (
            required * multipliers[model.requirement_rows[g]] - winner_sum[g] >= count
        )
    for g, c, x, cap_row, winner_row in model.assignments:
        nu = F() if winner_row is None else multipliers[winner_row]
        assert multipliers[cap_row] + nu >= multipliers[model.requirement_rows[g]]
    assert lower <= upper
    return lower, upper


def _exact_vertex(e, model, result):
    """Recover a crossover vertex by rational Gaussian elimination.

    Active rows and zero columns are proposed numerically, but every returned
    point is checked against the complete LP exactly. This is linear algebra,
    not an exact-simplex optimisation fallback. Ambiguous bases may fail.
    """
    from sympy import Matrix

    for tolerance in (1e-9, 1e-7, 1e-5):
        free = [j for j, v in enumerate(result.x) if v > tolerance]
        if not free:
            continue
        active = np.flatnonzero(np.abs(result.ineqlin.residual) <= tolerance)
        rows = model.a[active][:, free].toarray().tolist()
        rows.insert(0, model.eq[:, free].toarray()[0].tolist())
        try:
            point, parameters = Matrix(rows).gauss_jordan_solve(
                Matrix([1] + [0] * len(active))
            )
        except ValueError:
            continue
        if parameters.rows:
            continue
        full = [F()] * len(model.objective)
        for j, v in zip(free, point):
            full[j] = F(v)
        if any(v < 0 for v in full) or sum(full[: e.m]) != 1:
            continue
        valid = True
        for row in range(model.a.shape[0]):
            start, end = model.a.indptr[row : row + 2]
            lhs = sum(
                (
                    int(v) * full[j]
                    for j, v in zip(model.a.indices[start:end], model.a.data[start:end])
                ),
                F(),
            )
            if lhs > 0:
                valid = False
                break
        if valid:
            return sum(
                (count * full[e.m + g] for g, (_, count, _) in enumerate(model.groups)),
                F(),
            )
    return None


def solve_level(
    e, level, time_limit=30, force_exact=False, backend="gurobi", gurobi_threads=1
):
    if backend not in ("highs", "gurobi"):
        raise ValueError("Expected highs or gurobi LP backend")
    model = build(e, level)
    if not model.groups:
        return Bound(level, F(), F(), "empty"), 0
    if backend == "gurobi":
        from ._gurobi import solve_assignment

        result = solve_assignment(model, time_limit, gurobi_threads=gurobi_threads)
        method = "gurobi-barrier"
    else:
        result = linprog(
            model.objective,
            A_ub=model.a,
            b_ub=np.zeros(model.a.shape[0]),
            A_eq=model.eq,
            b_eq=[1],
            bounds=(0, None),
            method="highs-ipm",
            options={} if time_limit is None else {"time_limit": time_limit},
        )
        method = "highs-ipm"
    quota = F(e.n, e.k)
    lower, upper = F(), F(e.n)
    if not result.success or not np.isfinite(result.x).all():
        return Bound(level, lower, upper, method + "-unresolved"), 1
    for denominator in (1000, 1_000_000, 1_000_000_000):
        lo, hi = rational_bounds(
            e, model, result.x[: e.m], -result.ineqlin.marginals, denominator
        )
        lower, upper = max(lower, lo), min(upper, hi)
        if not force_exact and (lower >= quota or upper < quota):
            return Bound(level, lower, upper, method + "+rational-certificates"), 1
    exact = _exact_vertex(e, model, result)
    if exact is not None:
        lower = max(lower, exact)
    assert lower <= upper
    return Bound(level, lower, upper, method + "+rational-vertex-certificates"), 1


def verify_fractional(e, target, time_limit=30, backend="highs", gurobi_threads=1):
    """Solve the complete assignment LP(s); no bound screens are used."""
    if target not in ("fjr+", "core+"):
        raise ValueError("Expected fjr+ or core+")
    if backend not in ("highs", "gurobi"):
        raise ValueError("Expected highs or gurobi LP backend")
    started = time.perf_counter()
    answer = Answer("UNKNOWN", target, "lp")
    quota = F(e.n, e.k)
    levels = [None] if target == "core+" else range(1, e.k + 1)
    try:
        for level in levels:
            remaining = (
                None
                if time_limit is None
                else max(0, time_limit - (time.perf_counter() - started))
            )
            if remaining == 0:
                answer.reason = "Assignment LP budget exhausted"
                break
            bound, calls = solve_level(
                e, level, remaining, backend=backend, gurobi_threads=gurobi_threads
            )
            answer.bounds.append(bound)
            answer.lp_calls += calls
            if bound.lower >= quota:
                answer.status = "FAIL"
                break
            if not bound.upper < quota:
                answer.reason = "Exact rational bounds leave this level unresolved"
                break
        else:
            answer.status = "PASS"
    except Exception as exc:
        answer.reason = f"Backend did not certify a decision ({type(exc).__name__})"
    answer.seconds = time.perf_counter() - started
    return answer
