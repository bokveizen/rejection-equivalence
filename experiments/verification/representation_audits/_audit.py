"""Direct count verifiers, validated elections, and independent integral witnesses.

No custom representation screens or pruned searches are included.
"""

from __future__ import annotations
from dataclasses import dataclass, asdict
from fractions import Fraction
from math import lcm
from typing import Iterable, Iterator


def bits(mask: int) -> Iterator[int]:
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


@dataclass(frozen=True)
class Witness:
    candidates: tuple[int, ...]
    voters: tuple[int, ...]
    level: int | None = None
    kind: str = "integral"


@dataclass(frozen=True)
class Result:
    status: str
    target: str
    reason: str
    witness: Witness | None = None
    nodes: int = 0
    fallback_used: bool = False

    def to_dict(self) -> dict:
        return asdict(self)


class Election:
    """Validated profile plus a reusable residual-support index for one committee.

    Ballots and candidate support use Python integer bitsets. The D[c][r]
    histogram counts approvers of c having exactly r approved winners.
    No compression merges distinct candidates (multiplicity matters).
    """

    def __init__(
        self, ballots: Iterable[Iterable[int]], m: int, committee: Iterable[int]
    ) -> None:
        if type(m) is not int or m < 1:
            raise ValueError("m must be a positive integer")
        raw = tuple(tuple(b) for b in ballots)
        winners = tuple(committee)
        if not raw or not winners:
            raise ValueError("n and k must be positive")
        if len(winners) != len(set(winners)):
            raise ValueError("Committee contains duplicate candidates")
        if any(
            type(c) is not int or c < 0 or c >= m for b in raw + (winners,) for c in b
        ):
            raise ValueError("Candidate IDs must be integers in range(m)")
        self.ballots = tuple(frozenset(b) for b in raw)
        self.W = frozenset(winners)
        self.m, self.n, self.k = m, len(raw), len(self.W)
        self.Wmask = sum(1 << c for c in self.W)
        self.ballot_masks = tuple(sum(1 << c for c in b) for b in self.ballots)
        self.u = tuple((a & self.Wmask).bit_count() for a in self.ballot_masks)
        self.outside = tuple(c for c in range(m) if c not in self.W)
        support = [0] * m
        hist = [[0] * (self.k + 1) for _ in range(m)]
        for i, b in enumerate(self.ballots):
            for c in b:
                support[c] |= 1 << i
                hist[c][self.u[i]] += 1
        self.support = tuple(support)
        self.hist = tuple(tuple(row) for row in hist)
        residual = []
        for row in self.hist:
            counts, running = [], 0
            for r in range(self.k):
                running += row[r]
                counts.append(running)
            residual.append(tuple(counts))
        self.residual = tuple(residual)
        self.all_voters = (1 << self.n) - 1
        self.scale = lcm(*range(1, self.k + 2))

    def quota(self, size: int) -> int:
        if not 1 <= size <= self.k:
            raise ValueError("size must be in 1,...,k")
        return (size * self.n + self.k - 1) // self.k

    def eligible(self, level: int) -> int:
        return sum(1 << i for i, u in enumerate(self.u) if u < level)

    def mask_voters(self, winner_mask: int) -> int:
        return sum(
            1 << i
            for i, a in enumerate(self.ballot_masks)
            if not (a & self.Wmask & ~winner_mask)
        )


def _fail(
    e: Election,
    target: str,
    candidates: Iterable[int],
    voters: Iterable[int],
    level: int | None,
    reason: str,
    kind: str = "integral",
) -> Result:
    w = Witness(tuple(sorted(candidates)), tuple(sorted(voters)), level, kind)
    if not check_witness(e, target, w):
        raise AssertionError("Internal error: invalid failure certificate")
    return Result("FAIL", target, reason, w)


def check_witness(e: Election, target: str, w: Witness) -> bool:
    """Independent check of every returned rejection certificate."""
    try:
        if len(set(w.candidates)) != len(w.candidates) or len(set(w.voters)) != len(
            w.voters
        ):
            return False
        if not w.voters or not w.candidates:
            return False
        if any(type(i) is not int or not 0 <= i < e.n for i in w.voters):
            return False
        if any(type(c) is not int or not 0 <= c < e.m for c in w.candidates):
            return False
        T, S, beta = set(w.candidates), w.voters, w.level
        if target == "pjr+":
            union = set().union(*(e.ballots[i] & e.W for i in S))
            return (
                len(T) == 1
                and not T & e.W
                and type(beta) is int
                and 1 <= beta <= e.k
                and len(S) * e.k >= beta * e.n
                and len(union) < beta
                and all(T <= e.ballots[i] for i in S)
            )
        if target in {"ejr+", "fjr+"}:
            return (
                len(T) == 1
                and not T & e.W
                and type(beta) is int
                and 1 <= beta <= e.k
                and len(S) * e.k >= beta * e.n
                and all(e.u[i] < beta and T <= e.ballots[i] for i in S)
            )
        if target == "core+":
            if len(T) != 1 or T & e.W or not all(T <= e.ballots[i] for i in S):
                return False
            return sum((Fraction(1, e.u[i] + 1) for i in S), Fraction()) >= Fraction(
                e.n, e.k
            )
        if not 1 <= len(T) <= e.k or len(S) * e.k < len(T) * e.n:
            return False
        gains = [len(e.ballots[i] & T) for i in S]
        union = set().union(*(e.ballots[i] & e.W for i in S))
        if target == "core":
            return all(g > e.u[i] for i, g in zip(S, gains))
        if target == "jr":
            return len(T) == 1 and all(g == 1 and e.u[i] == 0 for i, g in zip(S, gains))
        if type(beta) is not int or not 1 <= beta <= len(T):
            return False
        if target == "fjr":
            return all(e.u[i] < beta <= g for i, g in zip(S, gains))
        if target == "ejr":
            return beta == len(T) and all(
                e.u[i] < beta and g == beta for i, g in zip(S, gains)
            )
        if target == "pjr":
            return (
                beta == len(T) and len(union) < beta and all(g == beta for g in gains)
            )
        if target == "fpjr":
            return len(union) < beta and all(g >= beta for g in gains)
        return False
    except (TypeError, ValueError, IndexError):
        return False


def jr_witness(e: Election, target: str = "jr") -> Result | None:
    eligible = e.eligible(1)
    for c in e.outside:
        S = eligible & e.support[c]
        if S.bit_count() >= e.quota(1):
            return _fail(e, target, (c,), bits(S), 1, "Exact singleton JR witness")
    return None


def ejr_plus(e: Election, target: str = "ejr+") -> Result:
    for level in range(1, e.k + 1):
        eligible = e.eligible(level)
        for c in e.outside:
            if e.residual[c][level - 1] >= e.quota(level):
                return _fail(
                    e,
                    target,
                    (c,),
                    bits(eligible & e.support[c]),
                    level,
                    "Outside residual-count witness",
                    "outside-residual",
                )
    return Result("PASS", target, "No outside residual-count overload at any level")
