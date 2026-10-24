"""Resumable exhaustive committee census using the ten-axiom verifier."""

import argparse, csv, gzip, hashlib, json, math, sys, time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
from itertools import combinations
from pathlib import Path
import multiprocessing
from representation_audits import Election, Options, NOTIONS, audit
from representation_audits.parallel import _initialize_worker
from analysis.census_math import orientation, pair_summary, classification, prediction

ROOT = Path(__file__).resolve().parents[1]
PAIRS = tuple(combinations(NOTIONS, 2))
B = ("jr", "pjr", "pjr+", "fpjr")
PRIMARY = (
    {frozenset(p) for p in combinations(B, 2)}
    | {
        frozenset(p)
        for p in [
            ("ejr+", "fjr+"),
            ("jr", "ejr+"),
            ("jr", "core"),
            ("jr", "ejr"),
            ("ejr", "fjr"),
        ]
    }
    | {frozenset(("core+", r)) for r in NOTIONS if r != "core+"}
)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    with gzip.open(path, "rt") if str(path).endswith(".gz") else open(path) as f:
        return json.load(f)


def write_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def write_csv(path, rows):
    with Path(path).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def cell_name(row, k):
    return (
        hashlib.sha256((row["subelection_id"] + ":" + str(k)).encode()).hexdigest()[:24]
        + ".json"
    )


def validated_profile(row, collection):
    """Bind the ballots actually evaluated to the catalog's hashed matrix."""
    import numpy as np

    payload = (collection / row["profile_path"]).read_bytes()
    decoded = gzip.decompress(payload) if row["profile_path"].endswith(".gz") else payload
    profile = json.loads(decoded)
    if not isinstance(profile, dict) or set(profile) != {"m", "ballots"}:
        raise ValueError("Profile must contain exactly m and ballots")
    # Reuse the verifier's candidate-ID and dimension validation.
    election = Election(**profile, committee=[0])
    if (election.n, election.m) != (int(row["n"]), int(row["m"])):
        raise ValueError("Profile JSON dimensions differ from catalog")
    with np.load(collection / row["matrix_path"], allow_pickle=False) as z:
        if len(z.files) != 1:
            raise ValueError("Expected exactly one profile matrix")
        matrix = z[z.files[0]]
    if matrix.shape != (election.n, election.m) or not np.all(
        (matrix == 0) | (matrix == 1)
    ):
        raise ValueError("Profile matrix must be binary with catalog dimensions")
    actual = hashlib.sha256(matrix.tobytes()).hexdigest()
    if actual != row["matrix_sha256"]:
        raise ValueError("Profile matrix changed")
    for ballot, matrix_row in zip(election.ballots, matrix):
        if ballot != frozenset(np.flatnonzero(matrix_row).tolist()):
            raise ValueError("Profile JSON ballots differ from hashed matrix")
    return profile, hashlib.sha256(payload).hexdigest(), actual


def resume_identity(config, catalog, collection, profile_hashes):
    """Identify the evaluated inputs, settings and result-producing sources."""
    package = ROOT / "experiments/verification/representation_audits"
    sources = {p.name: digest(p) for p in package.glob("*.py")}
    for relative in (
        "experiments/run_census.py",
        "experiments/analysis/census_math.py",
        "experiments/results/reference/theory.json",
    ):
        sources[relative] = digest(ROOT / relative)
    return {
        "schema": "census-inputs-v2",
        "config": config,
        "source_hashes": sources,
        "input_catalog_sha256": digest(collection / "catalog.csv"),
        "profile_payload_sha256": profile_hashes,
        "selected_profile_ids": [r["subelection_id"] for r in catalog],
    }


def check_resume(out, identity):
    """Reuse checkpoints only with their matching input identity."""
    metadata = out / "metadata.json"
    if metadata.exists():
        if read_json(metadata) != identity:
            raise ValueError("Cannot resume with changed inputs/code/settings")
    elif any((out / "cells").glob("*.json")):
        raise ValueError("Cannot resume checkpoints without matching metadata")


def evaluate(job):
    # The parent passes the validated payload, not a path that can change later.
    row, k, profile, options, retry_limit, thresholds = job
    m = profile["m"]
    n = len(profile["ballots"])
    counts = {r: Counter() for r in NOTIONS}
    pairs = {p: Counter() for p in PAIRS}
    retried = 0
    started = time.perf_counter()
    for W in combinations(range(m), k):
        e = Election(**profile, committee=W)
        answers = audit(e, options=options)
        if any(r["status"] == "UNKNOWN" for r in answers.values()):
            retried += 1
            new = audit(
                e, options=Options(**dict(asdict(options), time_limit=retry_limit))
            )
            for notion, answer in answers.items():
                if (
                    answer["status"] != "UNKNOWN"
                    and new[notion]["status"] != "UNKNOWN"
                    and answer["status"] != new[notion]["status"]
                ):
                    raise AssertionError("Contradictory retry")
                if new[notion]["status"] == "UNKNOWN" and answer["status"] != "UNKNOWN":
                    new[notion] = answer
            answers = new
        statuses = {r: a["status"] for r, a in answers.items()}
        for r, status in statuses.items():
            counts[r][status] += 1
        for left, right in PAIRS:
            pairs[left, right][statuses[left], statuses[right]] += 1
    base = dict(
        subelection_id=row["subelection_id"],
        parent_dataset=row["parent_dataset"],
        parent_profile_id=row["parent_profile_id"],
        replicate=int(row["replicate"]),
        n=n,
        m=m,
        k=k,
        density=float(row["density"]),
    )
    N = math.comb(m, k)
    rates = []
    comparisons = []
    for notion, c in counts.items():
        F, U = c["FAIL"], c["UNKNOWN"]
        rates.append(
            dict(
                **base,
                notion=notion,
                committees=N,
                passed=c["PASS"],
                failed=F,
                unknown=U,
                rejection=F / N if U == 0 else None,
                rejection_lower=F / N,
                rejection_upper=(F + U) / N,
            )
        )
    for (l, r), c in pairs.items():
        left, right, nested = orientation(l, r)
        if left != l:
            c = Counter({(b, a): v for (a, b), v in c.items()})
        summary = pair_summary(c, nested)
        pred = prediction(left, right, base["density"], k, thresholds)
        for eps in (0.05, 0.01, 0.10):
            label = classification(summary, eps)
            comparisons.append(
                dict(
                    **base,
                    left=left,
                    right=right,
                    nested=nested,
                    primary=frozenset((left, right)) in PRIMARY,
                    epsilon=eps,
                    **summary,
                    empirical=label,
                    ic_prediction=pred,
                    mismatch=(
                        (label != pred)
                        if label in ("AGREEMENT", "SEPARATION")
                        and pred in ("AGREEMENT", "SEPARATION")
                        else None
                    ),
                )
            )
    return {
        "rates": rates,
        "comparisons": comparisons,
        "cell": dict(**base, committees=N, retried=retried),
        "seconds": time.perf_counter() - started,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--collection", type=Path, required=True)
    p.add_argument("--output", type=Path, default=ROOT / "outputs/census")
    p.add_argument(
        "--config", type=Path, default=ROOT / "experiments/configs/paper.json"
    )
    p.add_argument("--profile-limit", type=int)
    a = p.parse_args()
    config = json.loads(a.config.read_text())
    catalog = list(csv.DictReader((a.collection / "catalog.csv").open()))
    catalog = catalog[: a.profile_limit] if a.profile_limit else catalog
    if not catalog:
        raise ValueError("Empty catalog")
    if any((int(r["n"]), int(r["m"])) != (config["n"], config["m"]) for r in catalog):
        raise ValueError("Profile dimensions differ from configuration")
    expected = {
        r["subelection_id"]: r
        for r in csv.DictReader(
            (ROOT / "experiments/results/reference/catalog.csv").open()
        )
    }
    profiles, profile_hashes = {}, {}
    for row in catalog:
        sid = row["subelection_id"]
        if sid in profiles:
            raise ValueError("Duplicate subelection ID")
        profile, profile_hash, actual = validated_profile(row, a.collection)
        profiles[sid] = profile
        profile_hashes[sid] = profile_hash
        if sid in expected and actual != expected[sid]["matrix_sha256"]:
            raise ValueError("Paper sampling does not reproduce reference matrix")
    options = Options(
        lp_backend=config["lp_backend"],
        time_limit=config["time_limit"],
        gurobi_threads=config["gurobi_threads"],
        use_hierarchy=config["hierarchy"],
    )
    out = a.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    identity = resume_identity(config, catalog, a.collection, profile_hashes)
    check_resume(out, identity)
    write_json(out / "metadata.json", identity)
    thresholds = read_json(ROOT / "experiments/results/reference/theory.json")[
        "thresholds"
    ]
    jobs = [
        (
            row,
            k,
            profiles[row["subelection_id"]],
            options,
            config["retry_time_limit"],
            thresholds,
        )
        for row in catalog
        for k in config["ks"]
        if not (out / "cells" / cell_name(row, k)).exists()
    ]
    if jobs:
        with ProcessPoolExecutor(
            max_workers=config["workers"],
            mp_context=multiprocessing.get_context("spawn"),
            initializer=_initialize_worker,
        ) as pool:
            futures = {pool.submit(evaluate, job): job for job in jobs}
            for f in as_completed(futures):
                job = futures[f]
                result = f.result()
                write_json(out / "cells" / cell_name(job[0], job[1]), result)
                print(
                    "Finished",
                    result["cell"]["subelection_id"],
                    "k",
                    job[1],
                    flush=True,
                )
    rates = []
    comparisons = []
    cells = []
    for row in catalog:
        for k in config["ks"]:
            result = read_json(out / "cells" / cell_name(row, k))
            rates += result["rates"]
            comparisons += result["comparisons"]
            cells.append(result["cell"])
    write_csv(out / "rates.csv", rates)
    write_csv(out / "comparisons.csv", comparisons)
    write_csv(out / "cells.csv", cells)
    shutil_source = ROOT / "experiments/results/reference/theory.json"
    (out / "theory.json").write_bytes(shutil_source.read_bytes())
    unknown = sum(r["unknown"] for r in rates)
    total = sum(c["committees"] for c in cells)
    write_json(
        out / "validation.json",
        {
            "status": "PASS" if unknown == 0 else "UNRESOLVED",
            "counts": {"unknown_answers": unknown, "audits": total},
            "notion_answers": total * len(NOTIONS),
            "scope": "Independent witness/rational LP checks and logical propagation; MILP PASS trusts infeasibility",
        },
    )
    write_json(
        out / "summary.json",
        {"audits": total, "notion_answers": total * 10, "unknown_answers": unknown},
    )
    print("Census audits:", total, "UNKNOWN answers:", unknown)
    if unknown:
        raise SystemExit(3)


if __name__ == "__main__":
    main()
