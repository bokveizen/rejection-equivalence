"""Portable single profile/committee audit."""

import argparse, json, gzip
from fractions import Fraction
from .api import Election, Options, audit


def json_default(value):
    if isinstance(value, Fraction):
        return str(value)
    raise TypeError(type(value).__name__)


def entrypoint():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=["audit"])
    p.add_argument("profile")
    p.add_argument("--lp-backend", choices=["highs", "gurobi"], default="highs")
    p.add_argument("--time-limit", type=float, default=60)
    p.add_argument("--gurobi-threads", type=int, default=1)
    p.add_argument("--no-hierarchy", action="store_true")
    a = p.parse_args()
    try:
        opener = gzip.open if a.profile.endswith(".gz") else open
        with opener(a.profile, "rt") as f:
            e = Election(**json.load(f))
        answer = audit(
            e,
            options=Options(
                lp_backend=a.lp_backend,
                time_limit=a.time_limit,
                gurobi_threads=a.gurobi_threads,
                use_hierarchy=not a.no_hierarchy,
            ),
        )
        print(json.dumps(answer, indent=2, default=json_default))
        return 3 if any(r["status"] == "UNKNOWN" for r in answer.values()) else 0
    except (ValueError, OSError, json.JSONDecodeError) as exc:
        p.exit(2, str(exc) + "\n")
