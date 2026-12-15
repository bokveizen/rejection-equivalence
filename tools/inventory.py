"""Check tracked files and local documentation links from a Git checkout."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "FILE_SHA256.json"


def broken_links(files):
    targets = {ROOT / name for name in files}
    targets.update(p for f in list(targets) for p in f.parents if p.is_relative_to(ROOT))
    for page in sorted(targets):
        if page.suffix != ".md":
            continue
        for href in re.findall(r"\]\(([^)\s]+)\)", page.read_text(encoding="utf8")):
            url = urlsplit(href)
            if url.scheme or url.netloc:
                continue
            dest = (page.parent / unquote(url.path)).resolve() if url.path else page
            if dest not in targets:
                yield f"{page.name}: missing {href}"
            elif url.fragment and dest.suffix == ".md":
                headings = re.findall(r"^#+ (.+)$", dest.read_text(encoding="utf8"), re.M)
                anchors = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}
                if unquote(url.fragment) not in anchors:
                    yield f"{page.name}: missing heading {href}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh hashes for reviewed tracked files")
    args = parser.parse_args()
    names = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT).decode().split("\0")
    files = sorted(set(names) - {"", MANIFEST.name})
    errors = list(broken_links(files))
    if errors:
        raise SystemExit("\n".join(errors))
    current = {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in files}
    if args.write:
        MANIFEST.write_bytes((json.dumps(current, indent=2) + "\n").encode())
    expected = json.loads(MANIFEST.read_bytes())
    changed = sorted(k for k in expected.keys() | current.keys() if current.get(k) != expected.get(k))
    if changed:
        raise SystemExit("Inventory mismatch:\n" + "\n".join(changed))
    print(f"PASS: {len(files)} tracked file hashes and local links")


if __name__ == "__main__":
    main()
