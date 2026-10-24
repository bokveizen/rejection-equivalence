"""Ten standard verifiers and optional logical certificate reuse."""

from dataclasses import dataclass, asdict
import math
import time
from . import _audit
from ._joint import PATHS

Election = _audit.Election
NOTIONS = ("jr", "pjr+", "ejr+", "fjr+", "core+", "pjr", "ejr", "fjr", "fpjr", "core")
ORDER = ("jr", "ejr+", "pjr+", "core+", "fjr+", "core", "fjr", "ejr", "fpjr", "pjr")


@dataclass(frozen=True)
class Options:
    lp_backend: str = "highs"
    mip_backend: str = "gurobi"
    time_limit: float | None = 60
    max_nodes: int | None = None
    gurobi_threads: int = 1
    use_hierarchy: bool = True

    def __post_init__(self):
        if self.lp_backend not in ("highs", "gurobi") or self.mip_backend != "gurobi":
            raise ValueError(
                "LP backend must be highs/gurobi; integer backend must be gurobi"
            )
        if self.time_limit is not None and (
            isinstance(self.time_limit, bool)
            or not math.isfinite(self.time_limit)
            or self.time_limit < 0
        ):
            raise ValueError("Time limit must be nonnegative finite or None")
        if self.max_nodes is not None and (
            type(self.max_nodes) != int or self.max_nodes < 0
        ):
            raise ValueError("Invalid node limit")
        if type(self.gurobi_threads) != int or self.gurobi_threads < 1:
            raise ValueError("Invalid Gurobi thread count")
        if type(self.use_hierarchy) != bool:
            raise ValueError("use_hierarchy must be bool")


def normalize_notion(name):
    value = name.lower().replace(" ", "")
    if value not in NOTIONS:
        raise ValueError("Unknown axiom: " + name)
    return value


def verify(election, notion, *, options=None):
    o = options or Options()
    target = normalize_notion(notion)
    started = time.perf_counter()
    if target == "jr":
        answer = (
            _audit.jr_witness(election)
            or _audit.Result("PASS", target, "No JR count overload")
        ).to_dict()
        answer["route"] = "counts"
        answer["backend"] = "counts"
    elif target == "ejr+":
        answer = _audit.ejr_plus(election).to_dict()
        answer["route"] = "counts"
        answer["backend"] = "counts"
    elif target == "pjr+":
        from ._pjrplus import verify_pjr_plus

        answer = verify_pjr_plus(
            election, _audit, max_nodes=o.max_nodes, seconds=o.time_limit
        ).to_dict()
        answer["route"] = "mincut"
        answer["backend"] = "networkx"
    elif target in ("fjr+", "core+"):
        from ._fractional import verify_fractional

        answer = asdict(
            verify_fractional(
                election,
                target,
                time_limit=o.time_limit,
                backend=o.lp_backend,
                gurobi_threads=o.gurobi_threads,
            )
        )
        answer["backend"] = o.lp_backend
        answer["acceptance_basis"] = (
            "rational-lp-bounds" if answer["status"] == "PASS" else ""
        )
    else:
        from ._integral import verify_integral

        if o.time_limit == 0:
            answer = dict(
                status="UNKNOWN",
                target=target,
                route="gurobi-milp",
                reason="Time budget exhausted",
            )
        else:
            answer = verify_integral(
                election,
                target,
                _audit,
                time_limit=o.time_limit,
                node_limit=o.max_nodes,
                gurobi_threads=o.gurobi_threads,
            ).to_dict()
        answer["backend"] = "gurobi"
    answer["elapsed_seconds"] = time.perf_counter() - started
    return answer


def audit(election, notions=None, *, options=None):
    o = options or Options()
    names = (
        NOTIONS
        if notions is None
        else ([notions] if isinstance(notions, str) else notions)
    )
    requested = {normalize_notion(n) for n in names}
    if not requested:
        raise ValueError("At least one axiom required")
    answers = {}
    for target in ORDER:
        if target not in requested or target in answers:
            continue
        answer = verify(election, target, options=o)
        answers[target] = answer
        if not o.use_hierarchy or answer["status"] == "UNKNOWN":
            continue
        unresolved = {
            n for n in requested
            if n not in answers or answers[n]["status"] == "UNKNOWN"
        }
        for inferred in unresolved:
            path = PATHS.get(
                (target, inferred) if answer["status"] == "PASS" else (inferred, target)
            )
            if path:
                answers[inferred] = dict(
                    status=answer["status"],
                    target=inferred,
                    route="implication",
                    source=target,
                    implication_path=list(path),
                    source_evidence_basis=answer.get(
                        "acceptance_basis", answer["route"]
                    ),
                    propagation=(
                        "acceptance" if answer["status"] == "PASS" else "contrapositive"
                    ),
                    elapsed_seconds=0.0,
                )
    return {n: answers[n] for n in NOTIONS if n in requested}
