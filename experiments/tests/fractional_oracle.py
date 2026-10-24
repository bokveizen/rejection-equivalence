"""Independent uncompressed assignment formulation; numerical test oracle."""

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def original_optimum(e, level):
    voters = [i for i, u in enumerate(e.u) if level is None or u < level]
    z = {i: e.m + j for j, i in enumerate(voters)}
    assignments = {
        (i, c): e.m + len(voters) + j
        for j, (i, c) in enumerate((i, c) for i in voters for c in sorted(e.ballots[i]))
    }
    width = e.m + len(voters) + len(assignments)
    obj = np.zeros(width)
    for index in z.values():
        obj[index] = -1
    eqrows = []
    eqcols = []
    eqvals = []
    for c in range(e.m):
        eqrows.append(0)
        eqcols.append(c)
        eqvals.append(1)
    rows = []
    cols = []
    vals = []
    row = 0
    for j, i in enumerate(voters, 1):
        required = e.u[i] + 1 if level is None else level
        eqrows.append(j)
        eqcols.append(z[i])
        eqvals.append(-required)
        for c in sorted(e.ballots[i]):
            x = assignments[i, c]
            eqrows.append(j)
            eqcols.append(x)
            eqvals.append(1)
            rows.extend([row, row])
            cols.extend([x, c])
            vals.extend([1, -1])
            row += 1
            if c in e.W:
                rows.extend([row, row])
                cols.extend([x, z[i]])
                vals.extend([1, -1])
                row += 1
    eq = coo_matrix((eqvals, (eqrows, eqcols)), shape=(len(voters) + 1, width)).tocsr()
    a = coo_matrix((vals, (rows, cols)), shape=(row, width)).tocsr()
    rhs = np.zeros(len(voters) + 1)
    rhs[0] = 1
    result = linprog(
        obj,
        A_ub=a if row else None,
        b_ub=np.zeros(row) if row else None,
        A_eq=eq,
        b_eq=rhs,
        bounds=(0, None),
        method="highs",
    )
    assert result.success, result.message
    return -result.fun
