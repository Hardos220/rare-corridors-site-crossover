"""Small topology-aware predicates for frontier connectivity states."""


def noncrossing(labels):
    """Return whether a cyclic frontier partition is non-crossing.

    Negative labels are inactive/closed frontier positions.  The test is
    independent of the canonical names of the remaining components.
    """
    # The four-point form covers all component sizes and is independent of
    # canonical label names.
    active = [(i, label) for i, label in enumerate(labels) if label >= 0]
    for ai, (a, x) in enumerate(active):
        for bi in range(ai + 1, len(active)):
            b, y = active[bi]
            if x == y:
                continue
            for ci in range(bi + 1, len(active)):
                c, z = active[ci]
                if z != x:
                    continue
                for di in range(ci + 1, len(active)):
                    d, w = active[di]
                    if w == y:
                        return False
    return True
