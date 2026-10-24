"""Rebuild the full relevant PrefLib snapshot and selected Pabulib projections.

Source downloads and their checksums are pinned in datasets/sources/*/source-index.json.
This command reads those local snapshots; it never replaces an existing output.
"""

import argparse
import collections
import csv
import io
import json
from pathlib import Path
import re
import shutil
import tempfile
import zipfile

import numpy as np

from convert_preflib import ROLES, digest, require, write_json

APPROVAL_LABELS = {"yes", "approved", "joined"}


def headers_and_lines(text):
    headers, records = {}, []
    for line_number, line in enumerate(text.splitlines(), 1):
        if line.startswith("#"):
            key, separator, value = line[1:].partition(":")
            if separator:
                require(key.strip() not in headers, f"Duplicate header: {key}")
                headers[key.strip()] = value.strip()
        elif line.strip():
            records.append((line_number, line))
    return headers, records


def numbered_headers(headers, prefix):
    return sorted(
        (int(k[len(prefix) :]), v) for k, v in headers.items() if k.startswith(prefix)
    )


def approval_position(headers):
    names = numbered_headers(headers, "CATEGORY NAME ")
    indices = [
        i for i, (_, name) in enumerate(names) if name.casefold() in APPROVAL_LABELS
    ]
    require(len(indices) <= 1, "Ambiguous approval category")
    return indices[0] if indices else None


def convert_cat(text):
    h, lines = headers_and_lines(text)
    require(h.get("DATA TYPE") == "cat", "Expected CAT file")
    approval = approval_position(h)
    require(
        approval is not None, "No explicit approval category; threshold not inferred"
    )
    items = numbered_headers(h, "ALTERNATIVE NAME ")
    names = numbered_headers(h, "CATEGORY NAME ")
    n, m = int(h["NUMBER VOTERS"]), int(h["NUMBER ALTERNATIVES"])
    require(
        m == len(items) and int(h["NUMBER CATEGORIES"]) == len(names), "Bad dimensions"
    )
    require(n > 0 and m > 0 and len(names) < 256, "Invalid dimensions")
    columns = {source_id: column for column, (source_id, _) in enumerate(items)}
    categories = np.zeros((n, m), dtype=np.uint8)
    ballots, spans, categorical_keys = [], [], []
    offset = 0
    for index, (line_number, line) in enumerate(lines):
        count, separator, body = line.partition(":")
        require(
            separator and count.strip().isdigit() and int(count) > 0, "Bad multiplicity"
        )
        count = int(count)
        matches = list(re.finditer(r"\{[^{}]*\}|\d+", body))
        require(len(matches) == len(names), "Wrong category count")
        require(
            not body[: matches[0].start()].strip()
            and not body[matches[-1].end() :].strip(),
            "Unexpected category text",
        )
        require(
            all(
                body[a.end() : b.start()].strip() == ","
                for a, b in zip(matches, matches[1:])
            ),
            "Bad category separator",
        )
        cats = []
        for match in matches:
            content = match.group().strip("{}").strip()
            parts = content.split(",") if content else []
            require(all(p.strip().isdigit() for p in parts), "Bad category member")
            cats.append(sorted(int(p) for p in parts))
        flat = [i for cat in cats for i in cat]
        require(
            len(flat) == len(set(flat)) and all(i in columns for i in flat),
            "Invalid item IDs",
        )
        require(offset + count <= n, "Too many voters")
        for code, members in enumerate(cats, 1):
            categories[offset : offset + count, [columns[i] for i in members]] = code
        approved = sorted(columns[i] for i in cats[approval])
        ballots.extend([approved.copy() for _ in range(count)])
        spans.append(
            dict(
                record_index=index,
                source_line_number=line_number,
                row_start=offset,
                row_stop=offset + count,
                multiplicity=count,
            )
        )
        categorical_keys.append(tuple(tuple(cat) for cat in cats))
        offset += count
    require(offset == n, "Voter total differs from source header")
    unique = len(set(categorical_keys))
    warnings = []
    if unique != int(h["NUMBER UNIQUE PREFERENCES"]):
        warnings.append(
            f"Unique-count header={h['NUMBER UNIQUE PREFERENCES']}; actual={unique}."
        )
    if unique != len(lines):
        warnings.append(
            "Duplicate categorical records preserved with full multiplicities."
        )
    meta = dict(
        title=h["TITLE"],
        source_headers=h,
        items=[
            dict(column=j, candidate_id=j, source_alternative_id=i, name=name)
            for j, (i, name) in enumerate(items)
        ],
        approval_code=approval + 1,
        category_codes=[
            dict(code=0, source_category_id=None, name="Uncategorized / unrecorded")
        ]
        + [
            dict(code=j + 1, source_category_id=i, name=name)
            for j, (i, name) in enumerate(names)
        ],
        row_provenance=dict(
            identities_available=False,
            demographics_available=False,
            order="Source records, expanded by multiplicity",
            file="row-provenance.json.gz",
            range_convention="row_start inclusive; row_stop exclusive",
        ),
        unique_categorical_preferences=unique,
        warnings=warnings,
    )
    return (
        dict(m=m, ballots=ballots),
        (categories == approval + 1).astype(np.uint8),
        categories,
        meta,
        spans,
    )


def parse_pb(text):
    """Use CSV quoting within META / PROJECTS / VOTES sections."""
    sections = {}
    active = None
    for record in csv.reader(io.StringIO(text), delimiter=";"):
        if not record or not any(field.strip() for field in record):
            continue
        if len(record) == 1 and record[0].strip() in {"META", "PROJECTS", "VOTES"}:
            active = record[0].strip()
            require(active not in sections, "Repeated PB section")
            sections[active] = []
        else:
            require(active is not None, "Data outside PB sections")
            sections[active].append(record)
    require(set(sections) == {"META", "PROJECTS", "VOTES"}, "Missing PB section")
    tables = {}
    for section, records in sections.items():
        header = [v.strip() for v in records[0]]
        require(len(set(header)) == len(header), "Duplicate PB field")
        require(
            all(len(r) == len(header) for r in records[1:]), "Incorrect PB row length"
        )
        tables[section] = [
            dict(zip(header, (v.strip() for v in r))) for r in records[1:]
        ]
    meta = {r["key"]: r["value"] for r in tables["META"]}
    require(len(meta) == len(tables["META"]), "Duplicate META key")
    return meta, tables["PROJECTS"], tables["VOTES"]


def convert_pb(text):
    h, projects, votes = parse_pb(text)
    require(
        h["vote_type"].casefold() == "approval", "Only approval PB ballots supported"
    )
    n, m = int(h["num_votes"]), int(h["num_projects"])
    require(
        n == len(votes) and m == len(projects) and n > 0 and m > 0, "PB count mismatch"
    )
    ids = [p["project_id"] for p in projects]
    require(len(ids) == len(set(ids)), "Duplicate PB project ID")
    columns = {source_id: j for j, source_id in enumerate(ids)}
    voter_ids = [v["voter_id"] for v in votes]
    require(len(voter_ids) == len(set(voter_ids)), "Duplicate PB voter ID")
    require(
        all(v.get("weight", "1") in ("", "1", "1.0") for v in votes),
        "Weighted PB voters unsupported",
    )
    ballots, duplicate_rows = [], []
    repeated_entries = 0
    for row, v in enumerate(votes):
        approved = [i.strip() for i in v["vote"].split(",") if i.strip()]
        require(all(i in columns for i in approved), "Unknown PB project in ballot")
        if len(approved) != len(set(approved)):
            duplicate_rows.append(row)
            repeated_entries += len(approved) - len(set(approved))
        # Binary approval is set membership, matching Election's repeated-ID semantics.
        ballots.append(sorted({columns[i] for i in approved}))
    A = np.zeros((n, m), dtype=np.uint8)
    for i, ballot in enumerate(ballots):
        A[i, ballot] = 1
    # PB approval ballots enumerate selected approvals; nonselected projects are nonapproval.
    categories = np.where(A, 1, 2).astype(np.uint8)
    meta = dict(
        title=h.get("description", h.get("unit", "Participatory budgeting")),
        source_headers=h,
        approval_code=1,
        items=[
            dict(
                column=j,
                candidate_id=j,
                source_project_id=p["project_id"],
                name=p.get("name", p["project_id"]),
                cost=p["cost"],
                source_fields=p,
            )
            for j, p in enumerate(projects)
        ],
        category_codes=[
            dict(code=0, name="Uncategorized / unrecorded"),
            dict(code=1, name="Approved"),
            dict(code=2, name="Not approved"),
        ],
        row_provenance=dict(
            identities_available="File-local source voter IDs only",
            demographics_available=any(set(v) - {"vote", "voter_id"} for v in votes),
            order="Source VOTES record order",
            file="row-provenance.json.gz",
        ),
        original_budget=h["budget"],
        original_rule=h.get("rule"),
        recorded_selection=[
            dict(
                candidate_id=j,
                source_project_id=p["project_id"],
                selected=p.get("selected"),
            )
            for j, p in enumerate(projects)
            if p.get("selected") not in (None, "", "0")
        ],
        duplicate_approval_entries_collapsed=repeated_entries,
        rows_with_duplicate_approval_ids=duplicate_rows,
        warnings=[
            "Unit-cost projection for fixed-size committee analysis; original costs and budget retained. "
            "No budget-derived k or winning committee inferred."
        ],
    )
    if duplicate_rows:
        meta["warnings"].append(
            f"{repeated_entries} repeated approval IDs in {len(duplicate_rows)} "
            "source ballots treated as single approvals; original ballot strings retained."
        )
    provenance = [
        dict(
            row=i,
            source_vote_record_index=i,
            source_voter_id=v["voter_id"],
            source_fields=v,
        )
        for i, v in enumerate(votes)
    ]
    return dict(m=m, ballots=ballots), A, categories, meta, provenance


def write_profile(root, family, profile_id, converted, source, roles):
    profile, A, categories, meta, provenance = converted
    directory = Path("profiles") / family / profile_id
    target = root / directory
    target.mkdir(parents=True)
    write_json(target / "profile.json.gz", profile)
    np.savez_compressed(target / "A.npz", A=A)
    np.savez_compressed(target / "categories.npz", categories=categories)
    write_json(target / "row-provenance.json.gz", provenance)
    meta.update(
        schema_version=2,
        profile_id=profile_id,
        dataset=family,
        n=len(profile["ballots"]),
        m=profile["m"],
        source=source,
        voter_meaning=roles[0],
        item_meaning=roles[1],
        conversion=dict(
            committee=None,
            k=None,
            approval_code=meta["approval_code"],
            multiplicities_expanded=True,
            empty_ballots_retained=True,
            missing_responses_become_zero=True,
            note="A == (categories == approval_code). Source numeric IDs are explicitly mapped.",
        ),
        statistics=dict(
            approval_entries=int(A.sum()),
            approval_density=float(A.mean()),
            empty_ballots=sum(not b for b in profile["ballots"]),
            uncategorized_entries=int((categories == 0).sum()),
            category_entries={
                str(c["code"]): int((categories == c["code"]).sum())
                for c in meta["category_codes"]
            },
        ),
    )
    write_json(target / "metadata.json.gz", meta)
    return dict(
        dataset=family,
        profile_id=profile_id,
        n=meta["n"],
        m=meta["m"],
        profile_path=str(directory / "profile.json.gz"),
        matrix_path=str(directory / "A.npz"),
        metadata_path=str(directory / "metadata.json.gz"),
        approval_code=meta["approval_code"],
        empty_ballots=meta["statistics"]["empty_ballots"],
        uncategorized_entries=meta["statistics"]["uncategorized_entries"],
    )


def finish(root, catalog, scope, inventory=None):
    with (root / "catalog.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(catalog[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(catalog)
    if inventory is not None:
        write_json(root / "source-inventory.json", inventory)
    (root / "README.txt").write_text(
        scope + "\n\n"
        "profile.json.gz has {m, ballots}; load with Election(**profile, committee=W).\n"
        "A.npz and categories.npz contain compressed dense uint8 arrays with shape (n, m).\n"
        "Use representation_audits.datasets.read_json and load_matrix to read artifacts.\n"
        "JSON artifacts use deterministic gzip; matrix archives each contain one named array.\n"
        'A == (categories == metadata["approval_code"]). Category code 0 means unrecorded.\n'
        "Columns use the explicit source ID mapping in metadata; IDs need not start at one.\n"
        "No committee or k is inferred. Empty ballots and multiplicities are retained.\n"
        "Item labels and raw data preserve source context. See source-inventory.json when present.\n"
        "manifest.json covers every artifact except itself using SHA-256.\n",
        encoding="utf-8",
    )
    shutil.copyfile(__file__, root / "import_approval_sources.py")
    shutil.copyfile(
        Path(__file__).with_name("convert_preflib.py"), root / "convert_preflib.py"
    )
    write_json(
        root / "manifest.json",
        dict(
            schema_version=2,
            profile_count=len(catalog),
            voter_instances=sum(r["n"] for r in catalog),
            datasets=dict(collections.Counter(r["dataset"] for r in catalog)),
            artifact_sha256={
                str(p.relative_to(root)): digest(p)
                for p in sorted(root.rglob("*"))
                if p.is_file()
            },
        ),
    )


def build_preflib(source_dir, output):
    index = json.loads((source_dir / "source-index.json").read_text())
    require(not output.exists(), "Output exists")
    output.mkdir(parents=True)
    catalog, inventory = [], []
    for archive in index["archives"]:
        path = source_dir / archive["name"]
        require(digest(path) == archive["sha256"], "Source archive checksum mismatch")
        family = path.stem
        with zipfile.ZipFile(path) as z:
            require(z.testzip() is None, "Corrupt ZIP")
            for name in z.namelist():
                require(Path(name).name == name, "Unexpected archive member path")
                raw = output / "raw" / family / name
                raw.parent.mkdir(parents=True, exist_ok=True)
                raw.write_bytes(z.read(name))
                decision = (
                    "source_metadata"
                    if name.endswith((".txt", ".csv"))
                    else "ranked_or_original_variant"
                )
                record = dict(
                    dataset=family, file=name, sha256=digest(raw), action=decision
                )
                if name.endswith(".cat"):
                    text = raw.read_text(encoding="utf-8")
                    h, _ = headers_and_lines(text)
                    record["categories"] = [
                        v for _, v in numbered_headers(h, "CATEGORY NAME ")
                    ]
                    if approval_position(h) is None:
                        record["action"] = "raw_only_nonapproval_categories"
                        record["reason"] = (
                            "No explicit approval category; no arbitrary score threshold applied."
                        )
                    else:
                        record["action"] = "converted"
                        roles = ROLES.get(
                            family[:5],
                            ("Polis poll participant response", "Statement/comment"),
                        )
                        converted = convert_cat(text)
                        converted[3]["collection_description_and_citations"] = (
                            (raw.parent / "info.txt").read_text(encoding="utf-8")
                            if (raw.parent / "info.txt").exists()
                            else z.read("info.txt").decode()
                        )
                        source = dict(
                            file=str(raw.relative_to(output)),
                            sha256=digest(raw),
                            archive=archive,
                            upstream_commit=index["upstream_commit"],
                        )
                        catalog.append(
                            write_profile(
                                output,
                                family,
                                Path(name).stem,
                                converted,
                                source,
                                roles,
                            )
                        )
                inventory.append(record)
    write_json(output / "source-index.json", index)
    finish(
        output,
        catalog,
        "Full raw archives for the nine original PrefLib dataset families plus Pol.is.\n"
        "Every explicitly labelled approval CAT profile is converted, without n/m filtering.\n"
        "Scored and ranked variants remain archived and inventoried; they are not silently thresholded.\n"
        "This scope does not claim to cover every ranked or weighted dataset in the entire PrefLib library.",
        inventory,
    )
    return catalog


def build_pabulib(source_dir, output):
    index = json.loads((source_dir / "source-index.json").read_text())
    require(not output.exists(), "Output exists")
    output.mkdir(parents=True)
    catalog = []
    for record in index["files"]:
        source = source_dir / record["file"]
        require(digest(source) == record["sha256"], "PB checksum mismatch")
        raw = output / "raw" / source.name
        raw.parent.mkdir(exist_ok=True)
        shutil.copyfile(source, raw)
        converted = convert_pb(raw.read_text(encoding="utf-8-sig"))
        converted[3]["catalogue_record"] = record["catalogue_record"]
        converted[3][
            "interpretation"
        ] = "Unit-cost projection of original approval ballots. Costs affect original PB outcomes; our verifier uses a separately chosen size-k committee."
        source_meta = dict(
            file=str(raw.relative_to(output)), sha256=digest(raw), url=record["url"]
        )
        catalog.append(
            write_profile(
                output,
                "pabulib",
                source.stem,
                converted,
                source_meta,
                ("PB participant approval ballot", "Proposed budgeting project"),
            )
        )
    write_json(output / "source-index.json", index)
    finish(
        output,
        catalog,
        f"{len(catalog)} Pabulib approval elections selected by the stored source-index.json policy.\n"
        "These are unit-cost projections for ordinary size-k committee analysis. Original costs,\n"
        "budget, selected flags, project fields, and available file-local voter metadata are retained.\n"
        "A zero means not listed in the approval ballot, not a separately recorded disapproval.\n"
        "No original cost-aware proportionality claim or budget-derived committee size is made.",
    )
    return catalog


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=["preflib", "pabulib"])
    parser.add_argument("--sources", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    require(not args.output.exists(), "Output exists")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    builder = build_preflib if args.kind == "preflib" else build_pabulib
    with tempfile.TemporaryDirectory(
        prefix="approval-import-", dir=args.output.parent
    ) as temporary:
        staging = Path(temporary) / "collection"
        rows = builder(args.sources, staging)
        staging.rename(args.output)
    print(
        json.dumps(
            dict(
                output=str(args.output),
                profiles=len(rows),
                voter_instances=sum(r["n"] for r in rows),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
