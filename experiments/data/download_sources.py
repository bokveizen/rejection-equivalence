"""Fetch the immutable source selection used by the paper and verify bytes."""

import argparse, hashlib, json, time, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def fetch(record, dest, repacked=None):
    expected = record["sha256"]
    def verify(payload):
        actual = hashlib.sha256(payload).hexdigest()
        if actual == expected:
            return
        if repacked and actual == repacked["sha256"]:
            record.update(repacked)
            return
        raise ValueError("Source checksum mismatch: " + record["url"])

    if dest.exists():
        verify(dest.read_bytes())
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(
        record["url"], headers={"User-Agent": "rejection-equivalence-reproduction/0.1"}
    )
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=90) as stream:
                payload = stream.read()
            verify(payload)
            tmp = dest.with_suffix(dest.suffix + ".tmp")
            tmp.write_bytes(payload)
            tmp.replace(dest)
            return
        except OSError:
            if attempt == 2:
                raise
            time.sleep(attempt + 1)


def download(kind, output, limit=None):
    source = (
        ROOT
        / "experiments/data/sources"
        / ("preflib-full" if kind == "preflib" else "pabulib-expanded")
    )
    index = json.loads((source / "source-index.json").read_text())
    records = index["archives"] if kind == "preflib" else index["files"]
    alternatives = {}
    if kind == "preflib":
        alternatives = json.loads((source / "repacked.json").read_text())
    for record in records[:limit]:
        fetch(
            record, output / (record["name"] if kind == "preflib" else record["file"]),
            alternatives.get(record.get("name")),
        )
    output.mkdir(parents=True, exist_ok=True)
    # Never imply that a limited download is a complete snapshot.
    if limit is None:
        (output / "source-index.json").write_text(json.dumps(index, indent=2, ensure_ascii=False) + "\n")
    return len(records[:limit])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kind", choices=["preflib", "pabulib", "all"], default="all")
    p.add_argument("--output", type=Path, default=ROOT / "outputs/sources")
    p.add_argument("--limit", type=int)
    a = p.parse_args()
    if a.limit is not None and a.limit < 1:
        p.error("limit must be positive")
    for kind in ("preflib", "pabulib") if a.kind == "all" else (a.kind,):
        count = download(kind, a.output / kind, a.limit)
        print(kind, count, "source files verified")


if __name__ == "__main__":
    main()
