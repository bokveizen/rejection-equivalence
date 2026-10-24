"""Census input binding, comparison ownership and classification regressions."""
from collections import Counter
from copy import deepcopy
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
import pytest

from representation_audits import Election, Options, audit
from test_census_comparison import fixture


def load_script(relative, monkeypatch):
    experiments = Path(__file__).resolve().parents[1]
    monkeypatch.syspath_prepend(str(experiments))
    path = experiments / relative
    spec = importlib.util.spec_from_file_location("integrity_" + path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("denominator,epsilon", [(100, .01), (20, .05), (10, .1)])
def test_tolerance_is_inclusive(denominator, epsilon, monkeypatch):
    m = load_script("analysis/census_math.py", monkeypatch)
    p = m.pair_summary(Counter({("FAIL", "FAIL"): denominator - 1,
                               ("PASS", "FAIL"): 1}), True)
    assert m.classification(p, epsilon) == "AGREEMENT"


def test_later_resolved_implication_replaces_unknown():
    e = Election([[0, 2], [0, 2], []], 3, [0, 1])
    a = audit(e, ["pjr+", "core+"], options=Options(max_nodes=0, time_limit=60))
    assert a["core+"]["status"] == "PASS"
    assert a["pjr+"]["status"] == "PASS"
    assert a["pjr+"]["route"] == "implication"
    assert a["pjr+"]["source"] == "core+"


def profile_fixture(tmp_path):
    matrix = np.array([[1, 0, 0], [1, 0, 0]], dtype=np.uint8)
    np.savez_compressed(tmp_path / "profile.npz", matrix)
    (tmp_path / "profile.json").write_text(json.dumps({"m": 3, "ballots": [[0], [0]]}))
    row = dict(n=2, m=3, matrix_path="profile.npz", profile_path="profile.json",
               matrix_sha256=hashlib.sha256(matrix.tobytes()).hexdigest())
    return row, matrix


@pytest.mark.parametrize("compressed", [False, True])
def test_profile_hash_binds_actual_payload(tmp_path, monkeypatch, compressed):
    m = load_script("run_census.py", monkeypatch)
    row, _ = profile_fixture(tmp_path)
    if compressed:
        row["profile_path"] += ".gz"
        (tmp_path / row["profile_path"]).write_bytes(gzip.compress(
            (tmp_path / "profile.json").read_bytes()))
    profile, digest, matrix_digest = m.validated_profile(row, tmp_path)
    assert profile == {"m": 3, "ballots": [[0], [0]]}
    assert digest == hashlib.sha256((tmp_path / row["profile_path"]).read_bytes()).hexdigest()
    assert matrix_digest == row["matrix_sha256"]


@pytest.mark.parametrize("change", ["ballots", "dimensions", "shape", "binary", "hash", "id"])
def test_profile_changes_are_rejected(tmp_path, monkeypatch, change):
    m = load_script("run_census.py", monkeypatch)
    row, matrix = profile_fixture(tmp_path)
    if change == "ballots":
        (tmp_path / "profile.json").write_text(json.dumps({"m": 3, "ballots": [[], []]}))
    elif change == "dimensions":
        row["n"] = 3
    elif change in ("shape", "binary"):
        matrix = matrix[:, :2] if change == "shape" else matrix * 2
        np.savez_compressed(tmp_path / "profile.npz", matrix)
        row["matrix_sha256"] = hashlib.sha256(matrix.tobytes()).hexdigest()
    elif change == "hash":
        row["matrix_sha256"] = "0" * 64
    elif change == "id":
        (tmp_path / "profile.json").write_text(json.dumps({"m": 3, "ballots": [[3], [0]]}))
    with pytest.raises(ValueError):
        m.validated_profile(row, tmp_path)


@pytest.mark.parametrize("table", ["rates", "comparisons"])
def test_duplicate_rows_are_not_a_complete_cell(monkeypatch, table):
    c, data = fixture(monkeypatch)
    data[table].append(deepcopy(data[table][0]))
    c.check_cell(data)
    assert c.summary(True)["status"] == "MISMATCH"


def test_tables_cannot_belong_to_another_cell(monkeypatch):
    c, data = fixture(monkeypatch)
    # Add another otherwise valid reference table. A foreign table must still
    # fail even though every individual row matches that foreign reference.
    c.rates.update({("b", *key[1:]): value for key, value in list(c.rates.items())})
    c.pairs.update({("b", *key[1:]): value for key, value in list(c.pairs.items())})
    for row in data["rates"] + data["comparisons"]:
        row["subelection_id"] = "b"
    c.check_cell(data)
    assert c.summary(True)["status"] == "MISMATCH"


def test_incomplete_known_mismatch_has_nonzero_exit(tmp_path, monkeypatch):
    m = load_script("analysis/compare_census.py", monkeypatch)
    c, data = fixture(monkeypatch)
    data["rates"][0].update(passed=65, failed=1)
    monkeypatch.setattr(m, "load_reference", lambda _: (c.rates, c.pairs, c.cells))
    (tmp_path / "cells").mkdir()
    (tmp_path / "cells" / "a.json").write_text(json.dumps(data))
    monkeypatch.setattr(sys, "argv", ["compare_census", "--census", str(tmp_path),
                                     "--output", str(tmp_path / "report.json")])
    with pytest.raises(SystemExit) as exc:
        m.main()
    assert exc.value.code == 1


@pytest.mark.parametrize("offset", [-1, 0, 1])
def test_resolved_tolerance_uses_exact_counts(offset, monkeypatch):
    m = load_script("analysis/census_math.py", monkeypatch)
    denominator = 10**30
    extra = denominator // 20 + offset
    pair = m.pair_summary(Counter({("FAIL", "FAIL"): denominator - extra,
                                   ("PASS", "FAIL"): extra}), True)
    assert m.classification(pair, .05) == (
        "SEPARATION" if offset > 0 else "AGREEMENT"
    )


def test_conflicting_repeat_checkpoint_is_rejected(monkeypatch):
    c, data = fixture(monkeypatch)
    c.check_cell(data)
    changed = deepcopy(data)
    changed["rates"][0].update(passed=65, failed=1)
    c.check_cell(changed)
    assert c.summary(True)["status"] == "MISMATCH"
    assert c.mismatches[-1]["kind"] == "conflicting-cell"


def test_repeat_checkpoint_ignores_table_order(monkeypatch):
    c, data = fixture(monkeypatch)
    c.check_cell(data)
    reordered = deepcopy(data)
    reordered["rates"].reverse()
    reordered["comparisons"].reverse()
    c.check_cell(reordered)
    assert c.summary(True)["status"] == "PASS"


@pytest.mark.parametrize("hierarchy", [False, True])
def test_later_failure_resolves_earlier_unknown(monkeypatch, hierarchy):
    from representation_audits import api

    def direct(election, target, *, options):
        return dict(status="UNKNOWN" if target == "core" else "FAIL",
                    target=target, route="direct-test")

    monkeypatch.setattr(api, "verify", direct)
    answers = api.audit(Election([[2]], 3, [0, 1]), ["core", "pjr"],
                        options=Options(use_hierarchy=hierarchy))
    assert answers["core"]["status"] == ("FAIL" if hierarchy else "UNKNOWN")
    if hierarchy:
        assert answers["core"]["source"] == "pjr"
        assert answers["core"]["propagation"] == "contrapositive"


def test_hierarchy_preserves_resolved_answers(monkeypatch):
    from representation_audits import api

    def direct(election, target, *, options):
        return dict(status="FAIL", target=target, route="direct-test")

    monkeypatch.setattr(api, "verify", direct)
    answers = api.audit(Election([[2]], 3, [0, 1]), ["core", "pjr"])
    assert answers["core"]["route"] == "direct-test"


def test_resume_accepts_identical_validated_inputs(tmp_path, monkeypatch):
    m = load_script("run_census.py", monkeypatch)
    identity = {"schema": "census-inputs-v2", "profile_payload_sha256": {"a": "hash"}}
    (tmp_path / "metadata.json").write_text(json.dumps(identity))
    m.check_resume(tmp_path, identity)


def test_resume_rejects_cells_without_metadata(tmp_path, monkeypatch):
    m = load_script("run_census.py", monkeypatch)
    (tmp_path / "cells").mkdir()
    (tmp_path / "cells/a.json").write_text("{}")
    with pytest.raises(ValueError, match="without matching metadata"):
        m.check_resume(tmp_path, {"schema": "census-inputs-v2"})


@pytest.mark.parametrize("changed", ["verifier", "driver", "statistics", "theory",
                                     "catalog", "profile", "config", "selection"])
def test_resume_binds_every_computational_input(tmp_path, monkeypatch, changed):
    m = load_script("run_census.py", monkeypatch)
    source_paths = {
        "verifier": "experiments/verification/representation_audits/api.py",
        "driver": "experiments/run_census.py",
        "statistics": "experiments/analysis/census_math.py",
        "theory": "experiments/results/reference/theory.json",
    }
    for relative in source_paths.values():
        p = tmp_path / relative
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("baseline")
    collection = tmp_path / "collection"
    collection.mkdir()
    (collection / "catalog.csv").write_text("catalog")
    monkeypatch.setattr(m, "ROOT", tmp_path)
    config, catalog, hashes = {"ks": [2]}, [{"subelection_id": "a"}], {"a": "payload"}
    original = m.resume_identity(config, catalog, collection, hashes)
    (tmp_path / "metadata.json").write_text(json.dumps(original))
    if changed in source_paths:
        (tmp_path / source_paths[changed]).write_text("modified")
    elif changed == "catalog":
        (collection / "catalog.csv").write_text("modified")
    elif changed == "profile":
        hashes = {"a": "changed-payload"}
    elif changed == "config":
        config = {"ks": [3]}
    else:
        catalog = [{"subelection_id": "b"}]
    identity = m.resume_identity(config, catalog, collection, hashes)
    with pytest.raises(ValueError, match="changed inputs/code/settings"):
        m.check_resume(tmp_path, identity)


def test_duplicate_catalog_ids_are_rejected(tmp_path, monkeypatch):
    import csv
    m = load_script("run_census.py", monkeypatch)
    row = {"subelection_id": "a", "n": "2", "m": "3"}
    with (tmp_path / "catalog.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(row))
        writer.writeheader()
        writer.writerows([row, row])
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"n": 2, "m": 3}))
    monkeypatch.setattr(m, "validated_profile", lambda row, path: (
        {"m": 3, "ballots": [[0], [0]]}, "payload-hash", "matrix-hash"))
    monkeypatch.setattr(sys, "argv", ["run_census", "--collection", str(tmp_path),
                                     "--config", str(config), "--output", str(tmp_path / "out")])
    with pytest.raises(ValueError, match="Duplicate subelection ID"):
        m.main()


def test_label_refresh_changes_only_derived_fields(tmp_path, monkeypatch):
    import csv
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "analysis"))
    m = load_script("analysis/refresh_comparison_labels.py", monkeypatch)
    source = tmp_path / "input.csv.gz"
    row = dict(subelection_id="a", k="2", left="jr", right="ejr+", epsilon="0.05",
               denominator_lower="20", denominator_upper="20", unresolved_pairs="0",
               right_only_failures="1", left_only_failures="0",
               disagreement_lower="0.05", disagreement_upper="0.05",
               empirical="INSUFFICIENT", ic_prediction="SEPARATION", mismatch="")
    with gzip.open(source, "wt", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    outputs = [tmp_path / "first.csv.gz", tmp_path / "second.csv.gz"]
    for output in outputs:
        report = m.refresh(source, output)
        assert report["changed_rows"] == 1
        with gzip.open(output, "rt", newline="") as stream:
            actual = next(csv.DictReader(stream))
        assert actual == dict(row, empirical="AGREEMENT", mismatch="True")
    assert outputs[0].read_bytes() == outputs[1].read_bytes()
    with pytest.raises(FileExistsError):
        m.refresh(source, outputs[0])
