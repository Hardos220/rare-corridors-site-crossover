"""Exact finite controls for the breadth-first exit test on a site cylinder.

The two ends are open boundaries. A fixed open root is used for enumeration;
closing the root gives no exits. No infinite-cylinder estimate is inferred.
"""

import unittest
from collections import Counter
from itertools import combinations, product

from site_exit_replay import neighbours


def cylinder(family, width, height):
    """Signed seam increments, computed before reducing the transverse coordinate."""
    graph = {}
    for u in product(range(1 + (family == "H")), range(width), range(height)):
        edges = graph[u] = {}
        for o, x, j in neighbours(family, u):
            if 0 <= j < height:
                k, i = divmod(x, width)
                v = o, i, j
                if v in edges or u == v:
                    raise ValueError("need a simple covering locally injective on neighbours")
                edges[v] = k
    return graph


def collisions(graph, root, opened, reverse):
    """Use the first tested lift, even if it is closed. Count distinct extra lifts."""
    tested = {root: 0}
    todo = [root]
    extra = set()
    for u in todo:
        for v in sorted(graph[u], reverse=reverse):
            k = tested[u] + graph[u][v]
            if v not in tested:
                tested[v] = k
                if v in opened:
                    todo.append(v)
            elif k != tested[v]:
                extra.add((v, k))
    return {(v, k-tested[v]) for v, k in extra}


def cycles(graph, y):
    """All simple nonzero-winding cycles through y, without using a search tree."""
    def dfs(u, first, path, index):
        for v, delta in graph[u].items():
            if v == y:
                if first < u and index+delta:
                    yield first, u, path, index+delta
            elif v not in path:
                yield from dfs(v, first, path | {v}, index+delta)

    for start, k in graph[y].items():
        yield from dfs(start, start, {start}, k)


def distances(graph, root, opened):
    """Graph distances with y deleted; double-cover bits share the same occupation."""
    depth = {root: 0}
    queue = [root]
    for u in queue:
        for v in graph[u]:
            if v in opened and v not in depth:
                depth[v] = depth[u]+1
                queue.append(v)
    cover = {(root, 0)}
    todo = list(cover)
    for u, bit in todo:
        for v, k in graph[u].items():
            item = v, (bit+k) % 2
            if v in opened and item not in cover:
                cover.add(item)
                todo.append(item)
    return depth, cover


def deleted_exit(graph, root, y, dist, reverse, is_open):
    """Predict an exit at y from the other bits by comparing shortest paths."""
    choose = max if reverse else min
    paths = {root: (root,)}
    winding = {root: 0}
    for u in sorted(dist, key=dist.get):
        if u == root:
            continue
        parent = choose((v for v in graph[u] if dist.get(v) == dist[u]-1), key=paths.get)
        paths[u] = paths[parent]+(u,)
        winding[u] = winding[parent]+graph[parent][u]
    adjacent = graph[y].keys() & dist.keys()
    m = min(dist[v] for v in adjacent)
    a = choose((v for v in adjacent if dist[v] == m), key=paths.get)
    first = winding[a]+graph[a][y]
    for b in adjacent:
        if winding[b]+graph[b][y] == first:
            continue
        via = paths[a]+(y, b)
        if not is_open or dist[b] < m+2 or (
                dist[b] == m+2 and choose(paths[b], via) == paths[b]):
            return True
    return False


def audit(family, width, height, orbit):
    graph = cylinder(family, width, height)
    root = orbit, 0, height//2
    others = sorted(set(graph)-{root})
    candidates = {}
    for y in others:
        walks = list(cycles(graph, y))
        if any(abs(k) != 1 for _, _, _, k in walks):
            raise AssertionError("unexpected simple winding")
        candidates[y] = [(a, b, path) for a, b, path, _ in walks]
    totals = Counter()
    for bits in range(1 << len(others)):
        opened = {root} | {v for j, v in enumerate(others) if bits >> j & 1}
        exits = set()
        by_order = {}
        for reverse in (False, True):
            lifts = collisions(graph, root, opened, reverse)
            projected = {y for y, k in lifts if abs(k) == 1}
            if len(lifts) != len(projected) or root in projected:
                raise AssertionError((family, opened, lifts))
            exits.update(projected)
            by_order[reverse] = projected
        # Store the union of the two deterministic orders only as a stress test.
        for y in others:
            rest = opened-{y}
            dist, cover = distances(graph, root, rest)
            adjacent = graph[y].keys() & dist.keys()
            totals["trials"] += 1
            if not adjacent:
                if y in exits:
                    raise AssertionError("exit disconnected after deletion")
                continue
            for reverse, projected in by_order.items():
                if deleted_exit(graph, root, y, dist, reverse, y in opened) != (y in projected):
                    raise AssertionError((family, opened, y, reverse, "wrong deleted-graph test"))
            minimum = min(dist[u] for u in adjacent)
            forced = basic = near = False
            for a, b, path in candidates[y]:
                if path <= rest:
                    forced = True
                    if a in adjacent and min(dist[a], dist[b]) == minimum:
                        basic = True
                        if max(dist[a], dist[b]) <= minimum+2:
                            near = True
                            break
            parity = any(
                min(dist[a], dist[b]) == minimum
                and (y not in opened or max(dist[a], dist[b]) <= minimum+2)
                and any((a, j) in cover and (b, (j+graph[y][a]-graph[y][b]+1) % 2) in cover
                        for j in (0, 1))
                for a, b in combinations(adjacent, 2))
            witness = near if y in opened else basic
            if (y in exits and not witness) or (witness and not (forced and parity)):
                raise AssertionError((family, root, opened, y, exits, witness, forced, parity))
            totals["forced"] += forced
            totals["basic"] += basic
            totals["witness"] += witness
            totals["parity"] += parity
            totals["open" if y in opened else "closed"] += y in exits
    return totals


class CylinderCycleTests(unittest.TestCase):
    def test_attached_cycles_and_lift_multiplicity(self):
        # Counts over (configuration, y), including closed and open y. The
        # double cover overcounts even on a two-column honeycomb cylinder.
        expected = {
            ("H", 2, 3, 0): (4384, 4096, 3856, 3878),
            ("H", 2, 3, 1): (4384, 4096, 3856, 3878),
            ("T", 2, 5, 0): (2152, 2152, 2152, 2152),
            ("T", 3, 4, 0): (4784, 4784, 4304, 4304),
        }
        for (family, w, n, orbit), counts in expected.items():
            with self.subTest(family=family, width=w, orbit=orbit):
                stats = audit(family, w, n, orbit)
                count = (1+(family == "H"))*w*n
                self.assertEqual(stats["trials"], (count-1)*2**(count-1))
                self.assertGreater(min(stats["open"], stats["closed"]), 0)
                self.assertEqual(tuple(stats[k] for k in ("forced", "basic", "witness", "parity")),
                                 counts)


if __name__ == "__main__":
    unittest.main()
