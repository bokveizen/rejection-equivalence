"""Bounded process-based auditing of independent profile/committee inputs."""

from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from itertools import islice
import multiprocessing
from multiprocessing.util import Finalize
import os
import time

from .api import Election, Options, NOTIONS, audit, normalize_notion

_BLAS_LIMITER = None


def _validate_workers(workers):
    if type(workers) is not int or workers < 1:
        raise ValueError("workers must be a positive integer")


def _initialize_worker():
    # Keep BLAS from creating another pool underneath each solver process.
    # Gurobi's explicitly configured thread count is independent of this limit.
    global _BLAS_LIMITER
    from threadpoolctl import threadpool_limits
    from ._gurobi import close_environment

    _BLAS_LIMITER = threadpool_limits(limits=1, user_api="blas")
    # multiprocessing workers do not necessarily run ordinary atexit handlers.
    Finalize(None, close_environment, exitpriority=10)


def _audit_job(job):
    sample, profile, options, notions = job
    started_at = time.time()
    tick = time.perf_counter()
    election = Election(**profile)
    ready = time.perf_counter()
    results = audit(election, notions, options=options)
    end = time.perf_counter()
    return dict(
        sample=sample,
        profile=profile,
        results=results,
        setup_seconds=ready - tick,
        audit_seconds=end - ready,
        total_seconds=end - tick,
        worker_pid=os.getpid(),
        started_at=started_at,
        completed_at=time.time(),
    )


def iter_audits(profiles, *, notions=None, options=None, workers=1):
    """Yield audits of JSON-style {m, ballots, committee} inputs.

    Parallel results arrive in completion order; sample is the input index.
    Each spawned worker owns one reusable Gurobi environment. At most 2*workers
    jobs are pending, so a large sweep need not be materialized in memory.
    Each committee retains its own verifier budgets. Use a main guard when
    calling with workers>1 from a script. No Gurobi objects cross processes.
    """
    _validate_workers(workers)
    options = options or Options()
    requested = (
        NOTIONS
        if notions is None
        else ([notions] if isinstance(notions, str) else notions)
    )
    selected = {normalize_notion(t) for t in requested}
    names = tuple(t for t in NOTIONS if t in selected)
    if not names:
        raise ValueError("At least one notion is required")
    jobs = ((index, profile, options, names) for index, profile in enumerate(profiles))
    if workers == 1:
        for job in jobs:
            yield _audit_job(job)
        return
    with ProcessPoolExecutor(
        max_workers=workers,
        mp_context=multiprocessing.get_context("spawn"),
        initializer=_initialize_worker,
    ) as pool:
        pending = {
            pool.submit(_audit_job, job): job[0] for job in islice(jobs, 2 * workers)
        }
        while pending:
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in sorted(done, key=pending.get):
                pending.pop(future)
                row = future.result()
                next_job = next(jobs, None)
                if next_job is not None:
                    pending[pool.submit(_audit_job, next_job)] = next_job[0]
                yield row
