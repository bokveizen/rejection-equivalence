"""Exact census summaries and numerical evaluations of proved IC rate formulas."""

from collections import Counter
from itertools import combinations, product
from functools import lru_cache
from fractions import Fraction
import math
import numpy as np
from scipy.optimize import brentq
from scipy.special import xlogy
from scipy.stats import binom
from representation_audits.api import NOTIONS
from representation_audits._joint import PATHS

B = ("jr", "pjr", "pjr+", "fpjr")


def orientation(left, right):
    if (left, right) in PATHS:
        return (right, left, True)
    return (left, right, (right, left) in PATHS)


def pair_summary(counts, nested):
    """Sharp pairwise completion ranges, respecting nested failure inclusion."""
    choices = []
    for (a, b), count in counts.items():
        if not count:
            continue
        possibilities = [
            (x, y)
            for x, y in product((0, 1), repeat=2)
            if (a == "UNKNOWN" or x == (a == "FAIL"))
            and (b == "UNKNOWN" or y == (b == "FAIL"))
            and (not nested or x <= y)
        ]
        if not possibilities:
            raise ValueError("Outcomes violate a logical implication")
        choices.append((count, possibilities))
    N = sum(counts.values())

    def linear_bounds(fn):
        return (
            sum((c * min((fn(x, y) for x, y in ps)) for c, ps in choices)),
            sum((c * max((fn(x, y) for x, y in ps)) for c, ps in choices)),
        )

    def ratio_bounds(num, den):
        dmin, dmax = linear_bounds(den)
        if not dmax:
            return (None, None, dmin, dmax)
        lo, hi = (0.0, 1.0)
        for _ in range(48):
            mid = (lo + hi) / 2
            value = sum(
                (
                    c * min((num(x, y) - mid * den(x, y) for x, y in ps))
                    for c, ps in choices
                )
            )
            if value < -1e-12:
                hi = mid
            else:
                lo = mid
        lower = (lo + hi) / 2
        lo, hi = (0.0, 1.0)
        for _ in range(48):
            mid = (lo + hi) / 2
            value = sum(
                (
                    c * max((num(x, y) - mid * den(x, y) for x, y in ps))
                    for c, ps in choices
                )
            )
            if value > 1e-12:
                lo = mid
            else:
                hi = mid
        return (max(0.0, lower - 1e-10), min(1.0, (lo + hi) / 2 + 1e-10), dmin, dmax)

    unresolved = sum((c for (a, b), c in counts.items() if "UNKNOWN" in (a, b)))
    common = counts["FAIL", "FAIL"]
    right = sum((c for (a, b), c in counts.items() if b == "FAIL"))
    left = sum((c for (a, b), c in counts.items() if a == "FAIL"))
    right_only, left_only = (counts["PASS", "FAIL"], counts["FAIL", "PASS"])
    union = common + right_only + left_only
    if not unresolved:
        capture = common / right if right else None
        reverse = common / left if left else None
        d = (
            right_only / right
            if nested and right
            else (right_only + left_only) / union if not nested and union else None
        )
        return dict(
            samples=N,
            common_failures=common,
            right_failures=right,
            left_failures=left,
            right_only_failures=right_only,
            left_only_failures=left_only,
            union_failures=union,
            unresolved_pairs=0,
            capture=capture,
            capture_lower=capture,
            capture_upper=capture,
            reverse_capture=reverse,
            reverse_capture_lower=reverse,
            reverse_capture_upper=reverse,
            disagreement=d,
            disagreement_lower=d,
            disagreement_upper=d,
            denominator_lower=right if nested else union,
            denominator_upper=right if nested else union,
            additional_right_mass=right_only / N,
            additional_right_lower=right_only / N,
            additional_right_upper=right_only / N,
            additional_left_mass=left_only / N,
            additional_left_lower=left_only / N,
            additional_left_upper=left_only / N,
        )
    cl, cu, _, _ = ratio_bounds(lambda x, y: x * y, lambda x, y: y)
    rl, ru, _, _ = ratio_bounds(lambda x, y: x * y, lambda x, y: x)
    dl, du, dmin, dmax = ratio_bounds(
        (lambda x, y: y * (1 - x)) if nested else lambda x, y: int(x != y),
        (lambda x, y: y) if nested else lambda x, y: max(x, y),
    )
    arl, aru = linear_bounds(lambda x, y: y * (1 - x))
    all_, alu = linear_bounds(lambda x, y: x * (1 - y))
    return dict(
        samples=N,
        common_failures=common,
        right_failures=right,
        left_failures=left,
        right_only_failures=right_only,
        left_only_failures=left_only,
        union_failures=union,
        unresolved_pairs=unresolved,
        capture=None,
        capture_lower=cl,
        capture_upper=cu,
        reverse_capture=None,
        reverse_capture_lower=rl,
        reverse_capture_upper=ru,
        disagreement=None,
        disagreement_lower=dl,
        disagreement_upper=du,
        denominator_lower=dmin,
        denominator_upper=dmax,
        additional_right_mass=None,
        additional_right_lower=arl / N,
        additional_right_upper=aru / N,
        additional_left_mass=None,
        additional_left_lower=all_ / N,
        additional_left_upper=alu / N,
    )


def classification(pair, eps):
    if pair["denominator_upper"] == 0:
        return "UNDEFINED"
    if pair["denominator_lower"] == 0:
        return "INSUFFICIENT"
    if pair["unresolved_pairs"] == 0:
        # For nested pairs left_only_failures is zero; for incomparable pairs
        # both directional differences contribute to the disagreement share.
        numerator = pair["right_only_failures"] + pair["left_only_failures"]
        share = Fraction(numerator, pair["denominator_lower"])
        return "AGREEMENT" if share <= Fraction(str(eps)) else "SEPARATION"
    if pair["disagreement_lower"] > eps:
        return "SEPARATION"
    if pair["disagreement_upper"] <= eps:
        return "AGREEMENT"
    return "INSUFFICIENT"


def kl(x, q):
    if not 0 < q < 1:
        return float("inf")
    return float(xlogy(x, x / q) + xlogy(1 - x, (1 - x) / (1 - q)))


def first_root(fn):
    grid = np.linspace(0.001, 0.99999, 1800)
    previous = fn(grid[0])
    for lo, hi in zip(grid[:-1], grid[1:]):
        value = fn(hi)
        if previous > 0 and value <= 0:
            root = brentq(fn, lo, hi, xtol=1e-13)
            width = 1e-08
            if not fn(root - width) > 0 or not fn(root + width) < 0:
                raise ValueError("Root could not be numerically bracketed")
            return dict(value=root, lower=root - width, upper=root + width)
        previous = value
    raise ValueError("No density departure found")


def theory(m, ks):
    result = {}
    for k in ks:
        M = m - k
        if k == 2:
            result[str(k)] = dict(QB=None, CB=None, EB=None, EF="all-density agreement")
            continue

        def ij(p):
            return kl(1 / k, p * (1 - p) ** k)

        qb = first_root(
            lambda p: kl(2 / k, p * (1 - p) ** (k - 1) * (1 + (k - 1) * p)) - ij(p)
        )

        def gap(p, notion):
            values = []
            for t in range(2, k + 1):
                a = min(t, M)
                b = k - t + a
                if notion == "core":
                    q = sum(
                        (
                            binom.pmf(x, a, p) * binom.cdf(x - 1, b, p)
                            for x in range(1, a + 1)
                        )
                    )
                else:
                    q = p**t * binom.cdf(a - 1, b, p)
                values.append(kl(t / k, q) - ij(p))
            return min(values)

        cb = first_root(lambda p: gap(p, "core")) if M > 1 else None
        eb = first_root(lambda p: gap(p, "ejr")) if M > 1 else None
        K = math.inf if M <= 2 else {3: 80, 4: 20, 5: 13, 6: 11, 7: 9}.get(M, 8)
        if k >= K:
            raise ValueError(
                "This study supports only all-density EJR/FJR agreement dimensions"
            )
        result[str(k)] = dict(QB=qb, CB=cb, EB=eb, EF="all-density agreement")
    return result


def prediction(left, right, p, k, thresholds):
    t = thresholds[str(k)]

    def block(r):
        if r == "core+":
            return "core+"
        if r in B:
            return "B"
        key = "QB" if r in ("ejr+", "fjr+") else "CB" if r == "core" else "EB"
        boundary = t[key]
        if boundary and boundary["lower"] <= p <= boundary["upper"]:
            return None
        if boundary is None or p < boundary["lower"]:
            return "B"
        return "Q" if key == "QB" else "core" if key == "CB" else "EF"

    l, r = (block(left), block(right))
    if l is None or r is None:
        return "BOUNDARY_UNCERTAIN"
    return "AGREEMENT" if l == r else "SEPARATION"
