from pathlib import Path
import hashlib
import runpy
import pytest

fetch = runpy.run_path(str(Path(__file__).parents[1] / "data/download_sources.py"))["fetch"]


def test_cached_download_pins(tmp_path):
    dest = tmp_path / "source"
    original = {"sha256": hashlib.sha256(b"first").hexdigest(), "url": "test"}
    alternate = {"sha256": hashlib.sha256(b"second").hexdigest(), "asset_id": 2}
    record = original.copy()
    dest.write_bytes(b"first")
    fetch(record, dest, alternate)
    assert record == original
    dest.write_bytes(b"second")
    with pytest.raises(ValueError):
        fetch(record, dest)
    fetch(record, dest, alternate)
    assert record == {**original, **alternate}
    dest.write_bytes(b"third")
    with pytest.raises(ValueError):
        fetch(original, dest, alternate)
