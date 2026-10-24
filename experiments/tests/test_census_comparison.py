"""The full-rerun checker must catch disagreements and missing outcome tables."""

import importlib.util
from pathlib import Path


def module():
    p = Path(__file__).resolve().parents[1] / "analysis/compare_census.py"
    s = importlib.util.spec_from_file_location("compare_census_test", p)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def fixture(monkeypatch):
    m = module()
    notions = [str(i) for i in range(10)]
    pairs = [(str(i), str(j)) for i in range(10) for j in range(i + 1, 10)]
    rates = {("a", 2, n): (66, 66, 0, 0) for n in notions}
    counts = {("a", 2, l, r): (66, 0, 0, 0, 0, 0, 0, 0) for l, r in pairs}
    monkeypatch.setattr(m, "load_reference", lambda _: (rates, counts, {("a", 2): 66}))
    c = m.Comparison(None)
    data = {
        "cell": {"subelection_id": "a", "k": 2, "committees": 66},
        "rates": [
            dict(
                subelection_id="a",
                k=2,
                notion=n,
                committees=66,
                passed=66,
                failed=0,
                unknown=0,
            )
            for n in notions
        ],
        "comparisons": [
            dict(
                subelection_id="a",
                k=2,
                left=l,
                right=r,
                epsilon=0.05,
                **dict(zip(m.PAIR_FIELDS, [66, 0, 0, 0, 0, 0, 0, 0])),
            )
            for l, r in pairs
        ],
    }
    return c, data


def test_complete_comparison_and_duplicate_checkpoint(monkeypatch):
    c, d = fixture(monkeypatch)
    c.check_cell(d)
    c.check_cell(d)
    s = c.summary(True)
    assert s["status"] == "PASS"
    assert (
        s["completed_cells"] == 1
        and s["rate_rows_checked"] == 10
        and s["pair_rows_checked"] == 45
    )


def test_rejection_count_difference_is_not_pass(monkeypatch):
    c, d = fixture(monkeypatch)
    d["rates"][0].update(passed=65, failed=1)
    c.check_cell(d)
    assert c.summary(True)["status"] == "MISMATCH"


def test_missing_pair_table_is_not_pass(monkeypatch):
    c, d = fixture(monkeypatch)
    d["comparisons"].pop()
    c.check_cell(d)
    assert c.summary(True)["status"] == "MISMATCH"
