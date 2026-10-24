"""Optional Gurobi continuous-LP adapter; credentials stay in license files.

Return the same primal/dual candidate interface as scipy.optimize.linprog.
No Gurobi objective or status alone is used as a mathematical certificate.
"""

from types import SimpleNamespace
import atexit
import os
from pathlib import Path

import numpy as np

_ENVIRONMENT = None


def close_environment():
    global _ENVIRONMENT
    if _ENVIRONMENT is not None:
        _ENVIRONMENT.dispose()
        _ENVIRONMENT = None


atexit.register(close_environment)


def get_environment():
    """Reuse one serial environment per process (important for WLS sessions).

    An explicit GRB_LICENSE_FILE takes precedence. Otherwise also look in the
    user's config directory, in addition to Gurobi's normal license discovery.
    No license contents are read, logged, or copied into the repository.
    """
    global _ENVIRONMENT
    import gurobipy as gp

    if _ENVIRONMENT is None:
        if not os.environ.get("GRB_LICENSE_FILE"):
            candidates = [Path.home() / ".config/gurobi/gurobi.lic"]
            for path in candidates:
                if path.is_file():
                    os.environ["GRB_LICENSE_FILE"] = str(path)
                    break
        environment = gp.Env(empty=True)
        environment.setParam("OutputFlag", 0)
        try:
            environment.start()
        except gp.GurobiError:
            environment.dispose()
            raise
        _ENVIRONMENT = environment
    return _ENVIRONMENT


def configure_threads(program, threads):
    program.Params.Threads = threads
    if program.Params.Threads != threads:
        raise RuntimeError("Gurobi environment refused the requested thread count")


def solve_assignment(model, time_limit, gurobi_threads=1):
    try:
        import gurobipy as gp
    except ImportError as exc:
        raise RuntimeError(
            "Install the optional dependency: pip install rejection-equivalence[gurobi]"
        ) from exc
    try:
        # Configure logging before startup so license credentials and startup
        # messages are not written to the audit JSON or application logs.
        environment = get_environment()
        with gp.Model("fractional_representation_audit", env=environment) as program:
            program.Params.Method = 2  # Barrier / interior point.
            program.Params.Crossover = 1  # Basic solution for rational recovery.
            configure_threads(program, gurobi_threads)
            if time_limit is not None:
                program.Params.TimeLimit = time_limit
            variables = program.addMVar(len(model.objective), lb=0.0)
            program.setObjective(model.objective @ variables, gp.GRB.MINIMIZE)
            inequalities = program.addMConstr(
                model.a, variables, "<", np.zeros(model.a.shape[0])
            )
            program.addMConstr(model.eq, variables, "=", np.array([1.0]))
            program.optimize()
            if program.Status != gp.GRB.OPTIMAL:
                return SimpleNamespace(
                    success=False, x=None, status=int(program.Status)
                )
            point = np.asarray(variables.X)
            dual = np.asarray(inequalities.Pi)
            residual = np.asarray(inequalities.Slack)
            return SimpleNamespace(
                success=True,
                x=point,
                status=int(program.Status),
                ineqlin=SimpleNamespace(marginals=dual, residual=residual),
            )
    except gp.GurobiError as exc:
        # Avoid copying a license-service response or credential-bearing
        # configuration into the caller's persistent result files.
        raise RuntimeError(
            f"Gurobi initialization/solve failed (error {exc.errno}); "
            "check the license configuration and model size"
        ) from None
