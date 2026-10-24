"""Convert the Phase 1 PrefLib archive, preserving counts and source semantics.

Run `python scripts/convert_preflib.py --help` for conversion and CLI input export.
"""

import argparse
import collections
import csv
import hashlib
import gzip
import io
import json
from pathlib import Path, PurePosixPath
import re
import shutil
import tempfile
import zipfile

import numpy as np

ROLES = {
    "00026": ("Experimental participant approval ballot", "Presidential candidate"),
    "00033": ("Poster competition voter ballot", "Poster"),
    "00059": ("Camper survey response", "Song"),
    "00063": ("Student scheduling survey response", "Tutorial slot"),
    "00071": (
        "In situ experimental participant approval ballot",
        "Presidential candidate",
    ),
    "00073": (
        "Online experimental participant approval ballot",
        "Presidential candidate",
    ),
    "00074": (
        "Online experimental participant approval ballot",
        "Presidential candidate",
    ),
    "00075": (
        "Court opinion (all opinions or majority opinions, as specified by title)",
        "Justice",
    ),
    "00076": ("Platform participant policy responses", "Policy proposal"),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    data = (json.dumps(value, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
    path = Path(path)
    path.write_bytes(
        gzip.compress(data, compresslevel=6, mtime=0) if path.suffix == ".gz" else data
    )


def parse_cat(text):
    """Validate records; retain duplicate records and warn about unique headers."""
    headers, records = {}, []
    token = re.compile(r"\{[^{}]*\}|\d+")
    for line_number, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        if line.startswith("#"):
            key, separator, value = line[1:].partition(":")
            if separator:
                key = key.strip()
                require(key not in headers, f"Duplicate header: {key}")
                headers[key] = value.strip()
            continue
        weight, separator, body = line.partition(":")
        require(
            separator and weight.strip().isdigit(), f"Bad record at line {line_number}"
        )
        weight = int(weight)
        require(weight > 0, f"Nonpositive multiplicity at line {line_number}")
        # Split only at commas outside braces; enforce all delimiters.
        matches = list(token.finditer(body))
        require(bool(matches), f"Missing categories at line {line_number}")
        require(not body[: matches[0].start()].strip(), "Unexpected category prefix")
        require(not body[matches[-1].end() :].strip(), "Unexpected category suffix")
        for left, right in zip(matches, matches[1:]):
            require(
                body[left.end() : right.start()].strip() == ",",
                "Invalid category separator",
            )
        categories = []
        for match in matches:
            content = match.group().strip("{}").strip()
            if not content:
                categories.append([])
            else:
                parts = content.split(",")
                require(
                    all(p.strip().isdigit() for p in parts), "Invalid category member"
                )
                categories.append(sorted(int(p) for p in parts))
        flat = [candidate for category in categories for candidate in category]
        require(
            len(flat) == len(set(flat)), f"Repeated candidate at line {line_number}"
        )
        records.append(
            dict(line_number=line_number, multiplicity=weight, categories=categories)
        )
    require(headers.get("DATA TYPE") == "cat", "Expected CAT data")
    m, n, category_count = (
        int(headers[k])
        for k in ("NUMBER ALTERNATIVES", "NUMBER VOTERS", "NUMBER CATEGORIES")
    )
    require(m > 0 and n > 0 and 0 < category_count < 256, "Invalid dimensions")
    items = sorted(
        (int(k.removeprefix("ALTERNATIVE NAME ")), v)
        for k, v in headers.items()
        if k.startswith("ALTERNATIVE NAME ")
    )
    require(
        len(items) == m and len({i for i, _ in items}) == m,
        "Incorrect alternative headers",
    )
    ids = {i for i, _ in items}
    category_names = [
        headers[f"CATEGORY NAME {i}"] for i in range(1, category_count + 1)
    ]
    require(
        category_names[0] in ("Yes", "Approved", "Joined"),
        "Unrecognized approval category",
    )
    for record in records:
        require(
            len(record["categories"]) == category_count,
            "Incorrect number of categories",
        )
        require(
            all(i in ids for cat in record["categories"] for i in cat),
            "Unknown alternative ID",
        )
    require(
        sum(r["multiplicity"] for r in records) == n,
        "Voter count does not match multiplicities",
    )
    unique = len({tuple(tuple(cat) for cat in r["categories"]) for r in records})
    warnings = []
    declared = int(headers["NUMBER UNIQUE PREFERENCES"])
    if declared != unique:
        warnings.append(
            f"Header declares {declared} unique preferences; records contain {unique}."
        )
    if unique != len(records):
        warnings.append(
            "Duplicate categorical records retained with their full multiplicities."
        )
    return headers, items, category_names, records, unique, warnings


def build_profile(text):
    headers, items, category_names, records, unique, warnings = parse_cat(text)
    n, m = int(headers["NUMBER VOTERS"]), len(items)
    columns = {source_id: column for column, (source_id, _) in enumerate(items)}
    categories = np.zeros((n, m), dtype=np.uint8)
    ballots, spans = [], []
    offset = 0
    for index, record in enumerate(records):
        weight = record["multiplicity"]
        for category_id, members in enumerate(record["categories"], 1):
            categories[offset : offset + weight, [columns[i] for i in members]] = (
                category_id
            )
        approved = sorted(columns[i] for i in record["categories"][0])
        ballots.extend([approved.copy() for _ in range(weight)])
        spans.append(
            dict(
                record_index=index,
                source_line_number=record["line_number"],
                row_start=offset,
                row_stop=offset + weight,
                multiplicity=weight,
            )
        )
        offset += weight
    A = (categories == 1).astype(np.uint8)
    profile = dict(m=m, ballots=ballots)
    metadata = dict(
        schema_version=1,
        title=headers["TITLE"],
        source_headers=headers,
        n=n,
        m=m,
        matrix=dict(
            shape=[n, m],
            dtype="uint8",
            rows="Anonymous voter instances",
            columns="Zero-based candidate IDs",
            one_means="First source category",
        ),
        items=[
            dict(column=j, candidate_id=j, source_alternative_id=i, name=name)
            for j, (i, name) in enumerate(items)
        ],
        category_codes=[dict(code=0, name="Uncategorized / no recorded response")]
        + [dict(code=i, name=name) for i, name in enumerate(category_names, 1)],
        row_provenance=dict(
            file="row-provenance.json",
            index_base=0,
            range_convention="row_start inclusive; row_stop exclusive",
            identities_available=False,
            demographics_available=False,
            order="Source record order, then multiplicity expansion",
        ),
        conversion=dict(
            approval_category=1,
            other_categories_become_zero=True,
            uncategorized_becomes_zero=True,
            empty_ballots_retained=True,
            multiplicities_expanded=True,
            committee=None,
            committee_note="Supply a committee separately; no committee inferred.",
        ),
        statistics=dict(
            record_lines=len(records),
            unique_categorical_preferences=unique,
            unique_approval_ballots=len({tuple(b) for b in ballots}),
            empty_ballots=sum(not b for b in ballots),
            approval_entries=int(A.sum()),
            approval_density=float(A.mean()),
            uncategorized_entries=int((categories == 0).sum()),
            category_entries={
                str(i): int((categories == i).sum())
                for i in range(len(category_names) + 1)
            },
        ),
        warnings=warnings,
    )
    if len(category_names) == 3:
        metadata["conversion"]["interpretation"] = (
            "Recorded approval only. Zero includes explicit unknown, disapproval, and missing responses. "
            "Use categories.npy to distinguish these; observed mask = categories != 0."
        )
    return profile, A, categories, metadata, spans


README = """PrefLib approval profiles, schema version 1

profiles/<dataset>/<file-stem>/ contains:
  profile.json         {m, ballots}; one ballot per voter, zero-based IDs.
  A.npy                uint8 binary matrix, shape (n, m).
  categories.npy       uint8 source categories; 0=unrecorded, 1=approval.
  metadata.json        Item names, row/item meanings, counts, semantics, sources.
  row-provenance.json  Source record and physical line for each expanded row range.

All source archive members are preserved verbatim under raw/. The original info.txt
provides collection descriptions and citations. metadata.csv is semicolon-delimited
and may list source files not included in this selection. Original descriptions and
headers are retained even when inconsistent; computed counts govern conversion.

Use in Python (committee W must use zero-based candidate IDs):
  import json
  from representation_audits import Election
  profile = json.loads(profile_path.read_text())
  election = Election(**profile, committee=W)

For the existing audit CLI, first materialize your chosen committee:
  python scripts/convert_preflib.py committee PROFILE_JSON --committee 0 2 --output AUDIT_JSON
  rejection-equivalence audit AUDIT_JSON --notions jr

The committee command produces exactly {m, ballots, committee}. W is an experimental
choice; the conversion does not infer winners. Do not send profile.json by itself
to the audit CLI, which requires a nonempty committee.

np.load(path, allow_pickle=False) loads either matrix. A == (categories == 1).
For policy data, observed_mask = categories != 0. A zero is not evidence of explicit
disapproval. Missing answers and explicit unknown answers are retained in categories.

Voter row indices are local anonymous instances, not original participant IDs.
Rows do not link people across profiles. Supreme Court rows represent opinions,
not individual human voters. Item labels are preserved without external enrichment.

catalog.csv inventories normalized profiles. manifest.json contains collection
provenance and SHA-256 checksums for every generated and copied artifact. The original
MANIFEST.csv committee counts are source experiment metadata, not results of this run.
Conversion and input validation do not execute the full proportionality experiments.
"""


def convert(archive, output):
    archive, output = Path(archive).resolve(), Path(output).resolve()
    require(not output.exists(), f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=output.name + ".tmp-", dir=output.parent))
    try:
        catalog = []
        with zipfile.ZipFile(archive) as z:
            require(z.testzip() is None, "ZIP integrity failure")
            names = z.namelist()
            require(len(names) == len(set(names)), "Duplicate archive members")
            for name in names:
                parts = PurePosixPath(name)
                require(
                    not parts.is_absolute()
                    and ".." not in parts.parts
                    and "\\" not in name,
                    f"Unsafe archive path: {name}",
                )
                require(
                    parts.parts
                    and parts.parts[0] == "phase1_preflib_approval_datasets",
                    "Unexpected archive root",
                )
                if name.endswith("/"):
                    continue
                relative = Path(*parts.parts[1:])
                destination = staging / "raw" / relative
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_bytes(z.read(name))
            raw = staging / "raw"
            source_manifest = list(
                csv.DictReader(io.StringIO((raw / "MANIFEST.csv").read_text()))
            )
            lookup = {(r["dataset"], r["file"]): r for r in source_manifest}
            require(len(lookup) == len(source_manifest), "Duplicate manifest rows")
            source_files = sorted(raw.glob("*/*.cat"))
            require(
                {(p.parent.name, p.name) for p in source_files} == set(lookup),
                "Manifest and CAT file selection differ",
            )
            for source in source_files:
                dataset, stem = source.parent.name, source.stem
                expected = lookup[(dataset, source.name)]
                require(
                    digest(source) == expected["sha256"], f"Checksum mismatch: {source}"
                )
                profile, A, categories, metadata, spans = build_profile(
                    source.read_text(encoding="utf-8")
                )
                require(
                    int(expected["n_voters"]) == len(profile["ballots"])
                    and int(expected["m_candidates"]) == profile["m"],
                    "Manifest dimensions differ",
                )
                if expected["title"] != metadata["title"]:
                    metadata["warnings"].append(
                        "Manifest title differs from source header."
                    )
                voter_role, item_role = ROLES[dataset[:5]]
                source_info = f"raw/{dataset}/info.txt"
                metadata.update(
                    dataset=dataset,
                    profile_id=stem,
                    voter_meaning=voter_role,
                    item_meaning=item_role,
                    source=dict(
                        file=f"raw/{dataset}/{source.name}",
                        sha256=digest(source),
                        collection_info=source_info,
                        collection_metadata=f"raw/{dataset}/metadata.csv",
                        experiment_manifest_record=expected,
                    ),
                )
                metadata["source"]["collection_description_and_citations"] = (
                    raw / dataset / "info.txt"
                ).read_text(encoding="utf-8")
                relative_dir = Path("profiles") / dataset / stem
                destination = staging / relative_dir
                destination.mkdir(parents=True)
                write_json(destination / "profile.json", profile)
                np.save(destination / "A.npy", A, allow_pickle=False)
                np.save(destination / "categories.npy", categories, allow_pickle=False)
                write_json(destination / "metadata.json", metadata)
                write_json(destination / "row-provenance.json", spans)
                catalog.append(
                    dict(
                        dataset=dataset,
                        profile_id=stem,
                        title=metadata["title"],
                        n=metadata["n"],
                        m=metadata["m"],
                        voter_meaning=voter_role,
                        item_meaning=item_role,
                        profile_path=str(relative_dir / "profile.json"),
                        metadata_path=str(relative_dir / "metadata.json"),
                        matrix_path=str(relative_dir / "A.npy"),
                        categories_path=str(relative_dir / "categories.npy"),
                        empty_ballots=metadata["statistics"]["empty_ballots"],
                        uncategorized_entries=metadata["statistics"][
                            "uncategorized_entries"
                        ],
                        warnings="; ".join(metadata["warnings"]),
                    )
                )
        with (staging / "catalog.csv").open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(catalog[0]))
            writer.writeheader()
            writer.writerows(catalog)
        (staging / "README.txt").write_text(README, encoding="utf-8")
        # Keep the exact converter inside the collection for standalone reproduction.
        shutil.copyfile(__file__, staging / "convert_preflib.py")
        checksums = {
            str(p.relative_to(staging)): digest(p)
            for p in sorted(staging.rglob("*"))
            if p.is_file()
        }
        write_json(
            staging / "manifest.json",
            dict(
                schema_version=1,
                source_archive=archive.name,
                source_archive_sha256=digest(archive),
                converter_sha256=digest(__file__),
                profile_count=len(catalog),
                dataset_count=len({r["dataset"] for r in catalog}),
                artifact_sha256=checksums,
            ),
        )
        staging.rename(output)
        return dict(
            output=str(output),
            profiles=len(catalog),
            warnings=[
                dict(profile_id=r["profile_id"], warning=r["warnings"])
                for r in catalog
                if r["warnings"]
            ],
        )
    finally:
        if staging.exists():
            shutil.rmtree(staging)


def committee_input(profile_path, committee, output):
    from representation_audits import Election
    from representation_audits.datasets import read_json

    profile = read_json(profile_path)
    require(
        set(profile) == {"m", "ballots"}, "Expected committee-free profile {m, ballots}"
    )
    Election(**profile, committee=committee)
    require(not Path(output).exists(), f"Output already exists: {output}")
    write_json(output, dict(**profile, committee=committee))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    c = sub.add_parser("convert", help="Convert archive into a new output directory")
    c.add_argument("archive", type=Path)
    c.add_argument("--output", type=Path, required=True)
    c = sub.add_parser(
        "committee", help="Prepare an existing audit CLI input with chosen winners"
    )
    c.add_argument("profile", type=Path)
    c.add_argument("--committee", type=int, nargs="+", required=True)
    c.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "convert":
        print(json.dumps(convert(args.archive, args.output), indent=2))
    else:
        committee_input(args.profile, args.committee, args.output)
        print(args.output)


if __name__ == "__main__":
    main()
