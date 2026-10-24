from __future__ import annotations
from itertools import combinations


def brute(e: Election, target: str) -> bool:
    """Return validity using definition enumeration, not the pruning routines."""
    if target in {"core", "fjr", "ejr"}:
        for t in range(1, e.k + 1):
            for tpl in combinations(range(e.m), t):
                T = set(tpl)
                gain = [len(b & T) for b in e.ballots]
                if (
                    target == "core"
                    and sum(v > u for v, u in zip(gain, e.u)) * e.k >= t * e.n
                ):
                    return False
                if target == "fjr":
                    for beta in range(1, t + 1):
                        if (
                            sum(u < beta <= v for v, u in zip(gain, e.u)) * e.k
                            >= t * e.n
                        ):
                            return False
                if (
                    target == "ejr"
                    and sum(v == t and u < t for v, u in zip(gain, e.u)) * e.k
                    >= t * e.n
                ):
                    return False
        return True
    # Independent coalition enumeration avoids reusing the winner-mask reduction.
    for mask in range(1, 1 << e.n):
        S = [i for i in range(e.n) if mask & (1 << i)]
        union = set().union(*(e.ballots[i] & e.W for i in S))
        if target in {"pjr", "pjr+"}:
            intersection = set.intersection(*(set(e.ballots[i]) for i in S))
            ell = len(union) + 1
            common = (
                len(intersection) >= ell
                if target == "pjr"
                else bool(intersection - set(e.W))
            )
            if ell <= e.k and common and len(S) * e.k >= ell * e.n:
                return False
        else:
            beta = len(union) + 1
            for t in range(beta, min(e.k, len(S) * e.k // e.n) + 1):
                for tpl in combinations(range(e.m), t):
                    T = set(tpl)
                    if all(len(e.ballots[i] & T) >= beta for i in S):
                        return False
    return True
