"""Transport H connections down in occupation using pivotal-site detours.

Each exposed turn with an unrevealed three-site bypass saves a fixed
fraction in the entropy chain rule. Geometry of the finite mask matters:
in particular one may not just assume all turns extend to a face.
See Section 6.13 of reports/site_crossover_certificate.md.
"""
from fractions import Fraction as Q
from itertools import combinations

from site_endpoint_bounds import graphs
from site_priced_exit import require
from site_rate_balance import power_floor


RULE = "hexagon-entropy-v1"
WIDE = "hexagon-entropy-wide-v2"
GRID = 1 << 96
DELTA = Q(47, 500)
LOSS = 6
DIRECTIONS = ((1, 2), (2, 1), (1, -1), (-1, 1), (-1, -2), (-2, -1))


def geometry(adj):
    """Check the ten orderings and the charge for missing boundary turns."""
    exceptions = 0
    loaded = {}
    capacity = {}
    for v, near in adj.items():
        require(1 <= len(near) <= 3, "wrong honeycomb degree")
        claimed = set()
        missing = 0
        for a, b in combinations(near, 2):
            paths = [(i, j, k) for i in adj[a]-{v} for k in adj[b]-{v}
                     for j in adj[i] & adj[k] if len({a, b, v, i, j, k}) == 6]
            if not paths:
                require(len(near) == 3, "unprotected degree-two turn")
                if min(len(adj[a]), len(adj[b])) == 1:
                    # A simple path can use this turn only next to an endpoint.
                    continue
                missing += 1
                low = [u for u in (a, b) if len(adj[u]) == 2]
                if low:
                    u = min(low)
                    loaded[u] = loaded.get(u, 0)+1
                else:
                    exceptions += 1
                continue
            path, = paths
            valid = {d for d in DIRECTIONS if all(
                d[0]*(x-v[1])+d[1]*(y-v[2]) > 0 for _, x, y in path)}
            require(len(valid) == 2 and not valid & claimed, "overlapping detour directions")
            claimed |= valid
            if len(near) == 2:
                # Two copies each of the ascending and descending orders
                # within degree two, followed by all higher degrees.
                other = [u for u in path if len(adj[u]) == 2]
                require(len(other) <= 1, "insufficient boundary orders")
                capacity[v] = 1 if other else 2
        require(missing <= 1, "ambiguous boundary turn")
    require(exceptions <= LOSS-4 and all(n <= capacity[u] for u, n in loaded.items()),
            "unpaid boundary turn")


def increment(record, s, e):
    p = Q(record["p"])
    require(record["rate_scale"] == 1 and record["exit_rule"] == "bk-induced-path-v1"
            and Q(591, 1000) <= s < p <= Q(3, 5)
            and 1 < e < 2 and power_floor(p, e) >= s, "unsupported entropy interval")
    # Compare conditional entropies at p = 3/5 after multiplying by
    # 2500. Lower occupations allow a slightly smaller bypass probability.
    if s**3/(1-s**3) >= Q(67, 250):
        delta = DELTA
        require(Q(317, 250)**1902 * Q(67, 250)**268 * Q(3, 5)**795 <= Q(217, 250)**2170,
                "insufficient local entropy saving")
    else:
        delta = Q(23, 250)
        require(s**3/(1-s**3) >= Q(13, 50)
                and Q(63, 50)**1890 * Q(13, 50)**260 * Q(3, 5)**810 <= Q(43, 50)**2150,
                "insufficient local entropy saving")
    for root, adj in graphs("H", record):
        require(root in adj, "missing root")
        geometry(adj)
    unit = 1 << 22
    return Q((e-1)*delta*unit//(1-delta), unit)


def chord(lo, hi, p, e, extra):
    """Chord of m**e (m/p**LOSS)**extra. It suffices to use it below p**LOSS."""
    require(0 <= lo <= hi <= p**LOSS and 0 < extra and e+extra <= 2,
            "bad turn chord")
    scale = power_floor(p**LOSS, extra)

    def above(x):
        return -(-GRID//(power_floor(1/x, e+extra)*scale)) if x else 0

    a = above(lo)
    b = max(0, -((a-above(hi))//(hi-lo))) if hi > lo else 0
    return a, b
