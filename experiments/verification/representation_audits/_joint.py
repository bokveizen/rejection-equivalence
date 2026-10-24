"""Logical implication certificates only; no distributional inference."""

from collections import deque

IMPLICATIONS = {
    "core": ("fjr",),
    "fjr": ("ejr", "fpjr"),
    "ejr": ("pjr",),
    "pjr": ("jr",),
    "core+": ("fjr+", "core"),
    "fjr+": ("ejr+", "fjr"),
    "ejr+": ("pjr+", "ejr"),
    "pjr+": ("jr", "pjr"),
    "fpjr": ("pjr",),
    "jr": (),
}
PATHS = {}
for source in IMPLICATIONS:
    queue = deque([(source,)])
    seen = {source}
    while queue:
        path = queue.popleft()
        for target in IMPLICATIONS[path[-1]]:
            if target not in seen:
                seen.add(target)
                PATHS[source, target] = path + (target,)
                queue.append(path + (target,))
