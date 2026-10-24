"""Exact polynomial PJR+ verification by maximum closure / minimum cut.

Source: Drew Springham, Faster Verification of PJR+ via Mincuts,
arXiv:2609.20579v1, Section 4.1 (alpha=1). We use standard closure
edges of capacity n*k+1 instead of the paper's finite middle capacities.
NetworkX's integer preflow-push implementation has polynomial worst-case
complexity; this does not implement the theoretical almost-linear solver.
"""

from collections import deque
import time

import networkx as nx


def _closure_cut(e, candidate):
    """Return the exact minimum of n*|union winners|-k*|selected voters|.

    Excluding a supporter costs k; including a winner costs n. A middle
    edge larger than the empty-group cut forces every selected voter's
    approved winners to be selected. Thus cut = k*|supporters| + objective.
    Flow feasibility and equality to the cut are checked with integers.
    """
    voters = tuple(i for i in range(e.n) if candidate in e.ballots[i])
    source, sink = ("source",), ("sink",)
    graph = nx.DiGraph()
    graph.add_nodes_from((source, sink))
    big = e.n * e.k + 1
    for i in voters:
        graph.add_edge(source, ("v", i), capacity=e.k)
        for w in e.ballots[i] & e.W:
            graph.add_edge(("v", i), ("w", w), capacity=big)
    for w in e.W:
        graph.add_edge(("w", w), sink, capacity=e.n)
    residual = nx.algorithms.flow.preflow_push(graph, source, sink)
    value = residual.graph["flow_value"]
    balance = dict.fromkeys(graph, 0)
    for u, v, attributes in graph.edges(data=True):
        flow = residual[u][v]["flow"]
        assert isinstance(flow, int) and 0 <= flow <= attributes["capacity"]
        balance[u] -= flow
        balance[v] += flow
    assert balance[source] == -value and balance[sink] == value
    assert all(b == 0 for node, b in balance.items() if node not in (source, sink))
    reachable = {source}
    queue = deque([source])
    while queue:
        u = queue.popleft()
        for v, attributes in residual[u].items():
            if v not in reachable and attributes["flow"] < attributes["capacity"]:
                reachable.add(v)
                queue.append(v)
    assert sink not in reachable
    cut = sum(
        a["capacity"]
        for u, v, a in graph.edges(data=True)
        if u in reachable and v not in reachable
    )
    assert cut == value
    selected = tuple(i for i in voters if ("v", i) in reachable)
    union = set().union(*(e.ballots[i] & e.W for i in selected))
    assert all(("w", w) in reachable for w in union)
    objective = e.n * len(union) - e.k * len(selected)
    # Canonicalisation can only improve a cut; optimality forces equality.
    assert value == e.k * len(voters) + objective
    return objective, selected, len(union)


def verify_pjr_plus(e, audit, max_nodes=None, seconds=None):
    """Match the archived API; max_nodes now budgets mincuts, not masks.

    Without a resource budget this always returns PASS or FAIL. Time limits
    are checked between cuts; a single flow call can exceed the limit.
    """
    if max_nodes is not None and (type(max_nodes) is not int or max_nodes < 0):
        raise ValueError("max_nodes must be a nonnegative integer or None")
    if seconds is not None and seconds < 0:
        raise ValueError("seconds must be nonnegative or None")
    started = time.monotonic()
    cuts = 0
    for candidate in e.outside:
        if e.support[candidate].bit_count() * e.k < e.n:
            continue
        if (max_nodes is not None and cuts >= max_nodes) or (
            seconds is not None and time.monotonic() - started >= seconds
        ):
            return audit.Result(
                "UNKNOWN",
                "pjr+",
                "Mincut resource budget exhausted",
                nodes=cuts,
                fallback_used=True,
            )
        objective, voters, representation = _closure_cut(e, candidate)
        cuts += 1
        if objective <= -e.n:
            witness = audit.Witness(
                (candidate,), voters, representation + 1, "outside-union-mincut"
            )
            assert audit.check_witness(e, "pjr+", witness)
            return audit.Result(
                "FAIL",
                "pjr+",
                "Integer mincut gives a checked PJR+ coalition",
                witness,
                cuts,
                True,
            )
    return audit.Result(
        "PASS",
        "pjr+",
        "All outsider closure minima exclude a PJR+ violation",
        nodes=cuts,
        fallback_used=True,
    )
