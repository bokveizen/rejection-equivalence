"""Fast integrity/scope regressions; full arithmetic replay is a separate command."""

import copy
import importlib.util
import json
import shutil
from pathlib import Path

import pytest


@pytest.fixture
def proof(monkeypatch):
    certificates = Path(__file__).resolve().parents[2] / "certificates"
    monkeypatch.syspath_prepend(str(certificates))
    path = certificates / "fe/code/replay_families.py"
    spec = importlib.util.spec_from_file_location("current_fjr_ejr_certificates", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_certificate_inventory_and_source_hashes(proof):
    assert proof.integrity() > 0
    assert len(proof.required_exclusions()) == 107
    assert (3, 3) not in proof.required_exclusions()


def test_malformed_bridge_rejected(proof):
    import finite_bridge
    import independent_bridge

    data = json.loads((proof.BASE / "data/fe_1/k008.json").read_text())
    bad = copy.deepcopy(data)
    bad["tokens"][0] = 999
    with pytest.raises(ValueError):
        finite_bridge.verify(8, bad)
    with pytest.raises(ValueError):
        list(independent_bridge.leaves(8, bad))


def test_missing_dimension_rejected(proof, tmp_path, monkeypatch):
    release = tmp_path / "fe"
    shutil.copytree(proof.BASE, release)
    (release / "data/fe_1/k008.json").unlink()
    monkeypatch.setattr(proof, "BASE", release)
    with pytest.raises(ValueError, match="input manifest mismatch"):
        proof.integrity()

    # Even an inventory rewritten to hide the deletion cannot narrow the domain.
    manifest_path = release / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text())
    del manifest["files"]["data/fe_1/k008.json"]
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="Missing or extra bridge dimension"):
        proof.integrity()


def test_nonseparation_domain_and_coverage(proof):
    data = json.loads(
        (proof.BASE / "data/fe_4/exclusion_k4_M3.json").read_text()
    )
    assert proof.exclusion_coverage((4, 3), data) == len(data["records"])
    bad = copy.deepcopy(data)
    bad["domain"][0] = "0"
    with pytest.raises(ValueError, match="density domain"):
        proof.exclusion_coverage((4, 3), bad)
    bad = copy.deepcopy(data)
    bad["records"].append(bad["records"][0])
    with pytest.raises(ValueError, match="overlap"):
        proof.exclusion_coverage((4, 3), bad)


def test_unified_dispatcher_includes_every_comparison(proof):
    path = proof.BASE.parent / "verify.py"
    spec = importlib.util.spec_from_file_location("unified_certificates", path)
    dispatcher = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dispatcher)
    assert dispatcher.selected("all") == ["cb", "eb", "fe"]
    assert dispatcher.selected("core_baseline") == ["cb"]
    assert dispatcher.selected("ejr_baseline") == ["eb"]
    assert dispatcher.selected("ejr_fjr") == ["fe"]
    assert dispatcher.verify_manifest(proof.BASE.parent)
