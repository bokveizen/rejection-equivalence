import itertools
import random
import pytest
from representation_audits import Election, Options, audit, verify
from representation_audits._joint import PATHS
from oracles import brute
from fractional_oracle import original_optimum


@pytest.fixture(scope="module")
def gurobi():
    pytest.importorskip("gurobipy")
    from representation_audits._gurobi import get_environment

    try:
        get_environment()
    except Exception:
        pytest.skip("A working Gurobi license is required for MILP tests")


def profiles():
    rng = random.Random(261013)
    yield Election([[2]] * 6, 4, [0, 1])
    yield Election([[0, 1, 2, 3]] * 6, 4, [0, 1])
    for _ in range(24):
        yield Election(
            [[c for c in range(5) if rng.random() < 0.4] for i in range(6)],
            5,
            [0, 1, 2],
        )


def count_oracle(e, target):
    for c in e.outside:
        for level in ([1] if target == "jr" else range(1, e.k + 1)):
            if (
                sum(c in b and u < level for b, u in zip(e.ballots, e.u)) * e.k
                >= level * e.n
            ):
                return False
    return True


@pytest.mark.parametrize("target", ["jr", "ejr+", "pjr+"])
def test_polynomial_verifiers(target):
    for e in profiles():
        expected = brute(e, target) if target == "pjr+" else count_oracle(e, target)
        assert verify(e, target)["status"] == ("PASS" if expected else "FAIL")


@pytest.mark.parametrize("target", ["pjr", "ejr", "fjr", "fpjr", "core"])
def test_milp_against_definitions(gurobi, target):
    for e in profiles():
        answer = verify(e, target)
        assert answer["status"] == ("PASS" if brute(e, target) else "FAIL"), answer


@pytest.mark.parametrize("target", ["fjr+", "core+"])
def test_assignment_against_uncompressed_lp(target):
    for e in profiles():
        levels = range(1, e.k + 1) if target == "fjr+" else [None]
        optimum = max(original_optimum(e, l) for l in levels)
        expected = "FAIL" if optimum >= e.n / e.k - 1e-8 else "PASS"
        assert verify(e, target)["status"] == expected


def test_hierarchy_matches_direct(gurobi):
    for e in profiles():
        a = audit(e)
        b = audit(e, options=Options(use_hierarchy=False))
        assert {k: v["status"] for k, v in a.items()} == {
            k: v["status"] for k, v in b.items()
        }
    assert ("core", "fjr+") not in PATHS
    assert ("fjr+", "core") not in PATHS


def test_unknown_never_becomes_pass():
    e = Election([[0, 3], [1, 4], [], [2]], 5, [0, 1, 2])
    for target in ["pjr", "ejr", "fjr", "fpjr", "core", "fjr+", "core+"]:
        assert verify(e, target, options=Options(time_limit=0))["status"] == "UNKNOWN"
    answer = audit(e, ["core", "fjr"], options=Options(time_limit=0))
    assert all(v["status"] == "UNKNOWN" for v in answer.values())


def test_invalid_input():
    with pytest.raises(ValueError):
        Election([[1]], 2, [0, 0])
    with pytest.raises(ValueError):
        Options(time_limit=-1)
