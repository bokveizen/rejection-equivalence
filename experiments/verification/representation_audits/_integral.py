"""Complete standard witness MILPs; no custom screens, cuts, or size pruning.

Witnesses are checked independently. PASS relies on Gurobi infeasibility.
"""

from collections import defaultdict
from dataclasses import dataclass, asdict, field
from math import gcd
import time
from ._gurobi import get_environment, configure_threads

TARGETS = ("pjr", "ejr", "fjr", "fpjr", "core")


@dataclass
class Answer:
    status: str
    target: str
    route: str
    reason: str = ""
    witness: object = None
    models: int = 0
    nodes: float = 0
    seconds: float = 0
    solver_status: int | None = None
    acceptance_basis: str = ""
    size_results: list = field(default_factory=list)
    lp_models: int = 0

    def to_dict(self):
        return asdict(self)


def _groups(e, target):
    """Sound preprocessing; duplicates share a binary coalition decision.

    Any violating coalition can be expanded to every voter of each selected
    ballot type without changing its utilities, intersection, or winner union.
    """
    types = defaultdict(list)
    for i, (ballot, utility) in enumerate(zip(e.ballots, e.u)):
        if not ballot or utility >= e.k:
            continue
        if target in ("core", "ejr", "fjr") and len(ballot) <= utility:
            continue
        types[tuple(sorted(ballot))].append(i)
    return [
        (ballot, ids, len(set(ballot) & e.W)) for ballot, ids in sorted(types.items())
    ]


def verify_integral(e, target, audit, time_limit=30, node_limit=None, gurobi_threads=1):
    if target not in TARGETS:
        raise ValueError("Expected an ordinary integral axiom")
    started = time.perf_counter()
    answer = Answer("UNKNOWN", target, "gurobi-milp")
    groups = _groups(e, target)
    if not groups:
        answer.status = "PASS"
        answer.reason = "No voter can belong to a violating coalition"
        answer.acceptance_basis = "definition-preprocessing"
        return answer
    try:
        import gurobipy as gp

        with gp.Model("integral_representation_audit", env=get_environment()) as model:
            configure_threads(model, gurobi_threads)
            if time_limit is not None:
                model.Params.TimeLimit = time_limit
            model.Params.IntFeasTol = 1e-09
            model.Params.FeasibilityTol = 1e-09
            model.Params.MIPGap = 0
            model.Params.MIPGapAbs = 0
            if node_limit is not None:
                model.Params.NodeLimit = node_limit
            candidates = sorted(set().union(*(set(b) for b, _, _ in groups)))
            y = model.addVars(candidates, vtype=gp.GRB.BINARY, name="alternative")
            z = model.addVars(len(groups), vtype=gp.GRB.BINARY, name="coalition")
            t = model.addVar(
                lb=1,
                ub=min(e.k, len(candidates)),
                vtype=gp.GRB.INTEGER,
                name="alternative_size",
            )
            model.addConstr(y.sum() == t)
            divisor = gcd(e.n, e.k)
            model.addConstr(
                e.k
                // divisor
                * gp.quicksum((len(ids) * z[g] for g, (_, ids, _) in enumerate(groups)))
                >= e.n // divisor * t
            )
            beta = None
            if target in ("fjr", "fpjr"):
                beta = model.addVar(lb=1, ub=e.k, vtype=gp.GRB.INTEGER, name="level")
                model.addConstr(beta <= t)
            h = None
            if target in ("pjr", "fpjr"):
                h = model.addVars(sorted(e.W), vtype=gp.GRB.BINARY, name="winner_union")
                model.addConstr(h.sum() <= (t if target == "pjr" else beta) - 1)
            for g, (ballot, ids, utility) in enumerate(groups):
                gain = gp.quicksum((y[c] for c in ballot))
                if target == "core":
                    model.addConstr(gain >= (utility + 1) * z[g])
                else:
                    required = t if target in ("pjr", "ejr") else beta
                    model.addConstr(gain >= required - e.k * (1 - z[g]))
                    if target in ("ejr", "fjr"):
                        model.addConstr(utility * z[g] <= required - 1)
                if h is not None:
                    for w in set(ballot) & e.W:
                        model.addConstr(z[g] <= h[w])
            model.setObjective(0)
            answer.models = 1
            model.optimize()
            answer.solver_status = int(model.Status)
            answer.nodes = float(model.NodeCount)
            if model.SolCount:
                chosen = tuple((c for c in candidates if y[c].X > 0.5))
                voters = tuple(
                    sorted(
                        (
                            i
                            for g, (_, ids, _) in enumerate(groups)
                            if z[g].X > 0.5
                            for i in ids
                        )
                    )
                )
                level = (
                    None
                    if target == "core"
                    else len(chosen) if beta is None else int(round(beta.X))
                )
                witness = audit.Witness(chosen, voters, level, "integral-milp")
                if audit.check_witness(e, target, witness):
                    answer.status, answer.witness = ("FAIL", witness)
                    answer.reason = (
                        "Gurobi returned an independently integer-checked violation"
                    )
                else:
                    answer.reason = (
                        "Solver candidate failed the independent witness check"
                    )
            elif model.Status == gp.GRB.INFEASIBLE:
                answer.status = "PASS"
                answer.reason = "Gurobi reports the complete witness model infeasible"
                answer.acceptance_basis = "gurobi-infeasibility"
            else:
                answer.reason = f"Gurobi stopped without a checked witness or infeasibility (status {model.Status})"
    except ImportError:
        answer.reason = (
            "Install the optional dependency: pip install rejection-equivalence[gurobi]"
        )
    except Exception as exc:
        code = getattr(exc, "errno", None)
        answer.reason = (
            f"Gurobi backend did not resolve the audit ({type(exc).__name__}"
            + (f", error {code})" if code is not None else ")")
        )
    answer.seconds = time.perf_counter() - started
    return answer
