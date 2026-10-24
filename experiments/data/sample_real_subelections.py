"""Create and independently validate fixed-dimension real-profile restrictions.

Run from any directory. No representation verifiers or committee draws are used.
"""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import platform

import numpy as np

DATA = Path(__file__).resolve().parents[2] / "outputs" / "data"
FIELDS = (
    "subelection_id",
    "parent_dataset",
    "parent_profile_id",
    "replicate",
    "n",
    "m",
    "approval_incidences",
    "density",
    "parent_n",
    "parent_m",
    "parent_density",
    "empty_ballots",
    "zero_support_candidates",
    "distinct_ballot_types",
    "source_kind",
    "profile_path",
    "matrix_path",
    "categories_path",
    "metadata_path",
    "matrix_sha256",
)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def write_json(path, value):
    payload = (json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode()
    if str(path).endswith(".gz"):
        payload = gzip.compress(payload, compresslevel=6, mtime=0)
    Path(path).write_bytes(payload)


def load_matrix(path):
    with np.load(path, allow_pickle=False) as archive:
        assert len(archive.files) == 1
        return archive[archive.files[0]]


def seed_words(seed, dataset, profile_id, n, m, replicate):
    # Hash identity rather than catalogue position, so adding parents does not
    # change existing subsets. Explicit little endian makes this portable.
    key = json.dumps([dataset, profile_id, n, m, replicate], separators=(",", ":"))
    digest = hashlib.sha256(key.encode()).digest()
    return [seed] + [
        int.from_bytes(digest[i : i + 4], "little") for i in range(0, 32, 4)
    ]


def draw(words, parent_n, parent_m, n, m):
    voter_seed, candidate_seed = np.random.SeedSequence(words).spawn(2)
    voters = np.sort(
        np.random.Generator(np.random.PCG64(voter_seed)).choice(
            parent_n, n, replace=False
        )
    )
    candidates = np.sort(
        np.random.Generator(np.random.PCG64(candidate_seed)).choice(
            parent_m, m, replace=False
        )
    )
    return voters, candidates


def stats(A):
    return dict(
        approval_incidences=int(A.sum()),
        density=float(A.mean()),
        empty_ballots=int(np.count_nonzero(A.sum(axis=1) == 0)),
        zero_support_candidates=int(np.count_nonzero(A.sum(axis=0) == 0)),
        distinct_ballot_types=len({row.tobytes() for row in A}),
    )


def validate(output, data):
    metadata = read_json(output / "collection.json")
    assert sha(data / "current-catalog.csv") == metadata["parent_catalog_sha256"]
    manifest = read_json(output / "manifest.json")["artifact_sha256"]
    for rel, expected in manifest.items():
        assert sha(output / rel) == expected, rel
    catalog = list(csv.DictReader((output / "catalog.csv").open()))
    parents = list(csv.DictReader((data / "current-catalog.csv").open()))
    eligible = {
        (r["dataset"], r["profile_id"]): r
        for r in parents
        if int(r["n"]) >= metadata["n"] and int(r["m"]) >= metadata["m"]
    }
    assert len(eligible) == metadata["parent_count"]
    expected = {
        (d, p, rep)
        for d, p in eligible
        for rep in range(1, metadata["replicates_per_parent"] + 1)
    }
    actual = {
        (r["parent_dataset"], r["parent_profile_id"], int(r["replicate"]))
        for r in catalog
    }
    assert actual == expected and len(actual) == len(catalog)
    cache = {}
    empty = zero = 0
    for row in catalog:
        key = row["parent_dataset"], row["parent_profile_id"]
        if key not in cache:
            r = eligible[key]
            cache.clear()  # Catalogue groups parents; keep memory bounded.
            cache[key] = (
                r,
                load_matrix(data / r["matrix_path"]),
                load_matrix((data / r["matrix_path"]).with_name("categories.npz")),
                read_json(data / r["profile_path"]),
            )
        parent, A, categories, parent_profile = cache[key]
        assert A.shape == (int(parent["n"]), int(parent["m"]))
        assert len(parent_profile["ballots"]) == A.shape[0]
        assert parent_profile["m"] == A.shape[1]
        meta = read_json(output / row["metadata_path"])
        for name, path in meta["parent_artifacts"].items():
            assert sha(data / path) == meta["parent_artifact_sha256"][name]
        words = seed_words(
            metadata["seed"], *key, metadata["n"], metadata["m"], int(row["replicate"])
        )
        voters, candidates = draw(words, *A.shape, metadata["n"], metadata["m"])
        assert words == meta["seed_sequence_entropy"]
        assert voters.tolist() == meta["parent_voter_indices"]
        assert candidates.tolist() == meta["parent_candidate_indices"]
        B = load_matrix(output / row["matrix_path"])
        C = load_matrix(output / row["categories_path"])
        assert B.shape == (metadata["n"], metadata["m"])
        assert np.isin(B, [0, 1]).all()
        assert np.array_equal(B, A[np.ix_(voters, candidates)])
        assert np.array_equal(C, categories[np.ix_(voters, candidates)])
        assert np.array_equal(B, C == meta["approval_code"])
        profile = read_json(output / row["profile_path"])
        assert set(profile) == {"m", "ballots"}
        mapping = {int(c): j for j, c in enumerate(candidates)}
        # Validate JSON against original ballots, independently of matrix slicing.
        expected_ballots = [
            sorted({mapping[c] for c in parent_profile["ballots"][i] if c in mapping})
            for i in voters
        ]
        assert profile == dict(m=metadata["m"], ballots=expected_ballots)
        assert profile["ballots"] == [np.flatnonzero(b).tolist() for b in B]
        s = stats(B)
        for field, value in s.items():
            assert float(row[field]) == value, (row["subelection_id"], field)
        assert float(row["parent_density"]) == float(A.mean())
        assert row["matrix_sha256"] == hashlib.sha256(B.tobytes()).hexdigest()
        empty += s["empty_ballots"]
        zero += s["zero_support_candidates"]
    return dict(
        status="PASS",
        subelections_checked=len(catalog),
        parents_checked=len(eligible),
        n=metadata["n"],
        m=metadata["m"],
        empty_ballots_retained=empty,
        zero_support_columns_retained=zero,
        checks=[
            "artifact hashes",
            "complete eligible parent coverage",
            "independent voter/candidate seed replay",
            "original ballot restriction equals saved JSON",
            "matrix restriction and categories",
            "density and counts",
        ],
    )


def create(args):
    output, data = args.output.resolve(), args.data.resolve()
    output.mkdir(parents=True, exist_ok=False)
    parents = list(csv.DictReader((data / "current-catalog.csv").open()))
    parents = sorted(
        (r for r in parents if int(r["n"]) >= args.n and int(r["m"]) >= args.m),
        key=lambda r: (r["dataset"], r["profile_id"]),
    )
    assert parents, "No eligible parent profiles"
    catalog = []
    for parent in parents:
        A = load_matrix(data / parent["matrix_path"])
        assert A.shape == (int(parent["n"]), int(parent["m"]))
        parent_meta = read_json(data / parent["metadata_path"])
        categories_path = str(Path(parent["matrix_path"]).with_name("categories.npz"))
        categories = load_matrix(data / categories_path)
        assert np.array_equal(A, categories == int(parent["approval_code"]))
        artifacts = dict(
            profile=parent["profile_path"],
            matrix=parent["matrix_path"],
            metadata=parent["metadata_path"],
            categories=categories_path,
        )
        provenance = Path(parent["matrix_path"]).with_name("row-provenance.json.gz")
        if (data / provenance).exists():
            artifacts["row_provenance"] = str(provenance)
        hashes = {key: sha(data / path) for key, path in artifacts.items()}
        for replicate in range(1, args.replicates + 1):
            words = seed_words(
                args.seed,
                parent["dataset"],
                parent["profile_id"],
                args.n,
                args.m,
                replicate,
            )
            voters, candidates = draw(words, *A.shape, args.n, args.m)
            B = A[np.ix_(voters, candidates)]
            C = categories[np.ix_(voters, candidates)]
            sub_id = f"{parent['dataset']}/{parent['profile_id']}/r{replicate:02d}"
            directory = output / "profiles" / sub_id
            directory.mkdir(parents=True)
            write_json(
                directory / "profile.json.gz",
                dict(m=args.m, ballots=[np.flatnonzero(b).tolist() for b in B]),
            )
            np.savez_compressed(directory / "A.npz", A=B)
            np.savez_compressed(directory / "categories.npz", categories=C)
            s = stats(B)
            write_json(
                directory / "metadata.json.gz",
                dict(
                    schema_version=1,
                    subelection_id=sub_id,
                    n=args.n,
                    m=args.m,
                    parent_dataset=parent["dataset"],
                    parent_profile_id=parent["profile_id"],
                    parent_n=A.shape[0],
                    parent_m=A.shape[1],
                    parent_density=float(A.mean()),
                    source_kind=parent["source_kind"],
                    replicate=replicate,
                    approval_code=int(parent["approval_code"]),
                    parent_artifacts=artifacts,
                    parent_artifact_sha256=hashes,
                    parent_data_relative_to_collection="..",
                    parent_voter_indices=voters.tolist(),
                    parent_candidate_indices=candidates.tolist(),
                    candidate_mapping="Local candidate j is parent column parent_candidate_indices[j].",
                    voter_mapping="Local row i is parent voter instance parent_voter_indices[i].",
                    parent_title=parent_meta.get("title"),
                    seed_sequence_entropy=words,
                    bit_generator="PCG64",
                    statistics=s,
                ),
            )
            catalog.append(
                dict(
                    subelection_id=sub_id,
                    parent_dataset=parent["dataset"],
                    parent_profile_id=parent["profile_id"],
                    replicate=replicate,
                    n=args.n,
                    m=args.m,
                    parent_n=A.shape[0],
                    parent_m=A.shape[1],
                    parent_density=float(A.mean()),
                    **s,
                    source_kind=parent["source_kind"],
                    profile_path=str(
                        (directory / "profile.json.gz").relative_to(output)
                    ),
                    matrix_path=str((directory / "A.npz").relative_to(output)),
                    categories_path=str(
                        (directory / "categories.npz").relative_to(output)
                    ),
                    metadata_path=str(
                        (directory / "metadata.json.gz").relative_to(output)
                    ),
                    matrix_sha256=hashlib.sha256(B.tobytes()).hexdigest(),
                )
            )
    with (output / "catalog.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(catalog)
    densities = [r["density"] for r in catalog]
    summary = dict(
        subelections=len(catalog),
        parents=len(parents),
        density_quantiles={
            str(q): float(np.quantile(densities, q))
            for q in (0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)
        },
        empty_ballots=sum(r["empty_ballots"] for r in catalog),
        subelections_with_empty_ballots=sum(r["empty_ballots"] > 0 for r in catalog),
        zero_support_candidates=sum(r["zero_support_candidates"] for r in catalog),
        subelections_with_zero_support_candidates=sum(
            r["zero_support_candidates"] > 0 for r in catalog
        ),
        unique_matrices=len({r["matrix_sha256"] for r in catalog}),
    )
    write_json(output / "summary.json", summary)
    write_json(
        output / "collection.json",
        dict(
            schema_version=1,
            n=args.n,
            m=args.m,
            replicates_per_parent=args.replicates,
            seed=args.seed,
            parent_count=len(parents),
            subelection_count=len(catalog),
            parent_catalog_sha256=sha(data / "current-catalog.csv"),
            generator_sha256=sha(__file__),
            python=platform.python_version(),
            numpy=np.__version__,
            sampling="Independent uniform voter-instance and candidate subsets without replacement; sorted original indices; independent replicate draws may overlap.",
            seed_derivation="SHA256 of JSON [dataset,profile_id,n,m,replicate], 8 little-endian uint32 words after master seed; SeedSequence.spawn(2) for voter and candidate PCG64 streams.",
            preserve="All sampled rows and columns, including empty ballots, duplicate voter instances, and zero-support candidates. No density targeting.",
            statistical_unit="Parent profile; repeated subelections are not independent real-world elections.",
            committee_policy="No committees drawn and no representation notions evaluated.",
        ),
    )
    (output / "README.txt").write_text(
        f"Uniform real-profile subelections: n={args.n}, m={args.m}\n\n"
        f"{len(catalog)} subelections: {args.replicates} independent restrictions of each of "
        f"{len(parents)} eligible current-catalog parents. Master seed: {args.seed}.\n"
        "Each restriction independently samples voter instances and candidates uniformly\n"
        "without replacement. Original indices are sorted for storage. Replicates can\n"
        "overlap; repeated subsets are nested within their parent, not new elections.\n"
        "Empty ballots, duplicate voter instances and zero-support candidates remain.\n"
        "No approval editing, density targeting, committee sampling or audits occurred.\n\n"
        "catalog.csv contains realized density, dimensions, support counts, parent IDs,\n"
        "source families and relative artifact paths. summary.json summarizes coverage.\n"
        "profile.json.gz has exactly {m, ballots}, ready for Election(**profile, committee=W).\n"
        "A.npz and categories.npz preserve restricted approvals and original categories.\n"
        "metadata.json.gz gives zero-based parent voter/candidate indices, seeds, parent\n"
        "artifact paths/hashes and interpretation. Local column j maps to parent column\n"
        "parent_candidate_indices[j]; local row i maps to parent voter instance\n"
        "parent_voter_indices[i]. Parent row-provenance and item metadata resolve original\n"
        "source rows and candidate IDs/names. Parent paths are relative to ../ (datasets).\n"
        "Pabulib uses the existing unit-cost projection; missing-response semantics and\n"
        "Supreme Court opinion-row semantics are inherited from the parents.\n\n"
        "Reproduce from workspace root into a NEW output directory:\n"
        f"python experiments/data/sample_real_subelections.py --n {args.n} "
        f"--m {args.m} --replicates {args.replicates} --seed {args.seed} --output NEW_DIRECTORY\n"
        "Validate the saved collection without drawing committees:\n"
        "python experiments/data/sample_real_subelections.py --validate "
        f"{output.relative_to(data.parent.parent) if output.is_relative_to(data.parent.parent) else output}\n",
        encoding="utf-8",
    )
    write_json(
        output / "manifest.json",
        dict(
            schema_version=1,
            artifact_sha256={
                str(p.relative_to(output)): sha(p)
                for p in sorted(output.rglob("*"))
                if p.is_file()
            },
        ),
    )
    result = validate(output, data)
    write_json(output / "validation.json", result)
    manifest = read_json(output / "manifest.json")
    manifest["artifact_sha256"]["validation.json"] = sha(output / "validation.json")
    write_json(output / "manifest.json", manifest)
    print(
        json.dumps(
            dict(output=str(output), summary=summary, validation=result), indent=2
        )
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--n", type=int, default=200)
    parser.add_argument("--m", type=int, default=12)
    parser.add_argument("--replicates", type=int, default=3)
    parser.add_argument("--seed", type=int, default=20261008)
    parser.add_argument("--validate", type=Path)
    args = parser.parse_args()
    if args.validate:
        print(
            json.dumps(validate(args.validate.resolve(), args.data.resolve()), indent=2)
        )
    else:
        if (
            args.output is None
            or min(args.n, args.m, args.replicates) < 1
            or args.seed < 0
        ):
            parser.error(
                "Provide --output, positive dimensions/replicates, and a nonnegative seed"
            )
        create(args)


if __name__ == "__main__":
    main()
