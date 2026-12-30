"""Bond percolation on a periodic cylinder by frontier connectivity.

The marked class is wired to the starting cross-section. Killing a state when
that class leaves the frontier gives the exponential rate of longitudinal
connection. Computing the same rate for the planar dual at 1-p gives the
second sector; neither operator is a transverse-momentum projection.

At fixed circumference, opening a bounded set of bonds at the join can turn
a spanning path into a cluster with both torus windings, without changing its
exponential rate in the length. Conversely, axial winding entails a crossing
of the cut cylinder. No torus winding is dual to both dual windings. Thus the
rate comparison gives the long-cylinder critical-polynomial criterion.
"""

from collections import deque
import math

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigs
from frontier_states import noncrossing


def canonical(labels, marked=False):
    """Renumber by first occurrence, reserving label zero for the mark."""
    names = {0: 0} if marked else {}
    return tuple(names.setdefault(x, len(names)) for x in labels)


def merge(state, a, b, marked=False):
    x, y = sorted((state[a], state[b]))
    if x == y:
        return state
    return canonical((x if label == y else label for label in state), marked)


def ordered_cell(basis, points, edges):
    """Choose representatives in one cell and sweep them in longitudinal order."""
    fractions = np.round(np.linalg.solve(basis, np.asarray(points).T).T, 9)
    offsets = np.floor(fractions).astype(np.int64)
    fractions -= offsets
    order = sorted(range(len(points)), key=lambda v: (fractions[v, 1], fractions[v, 0]))
    rank = {v: k for k, v in enumerate(order)}
    periodic = []
    for u, v, a, b in edges:
        x, y = np.array([a, b]) + offsets[v] - offsets[u]
        periodic.append((rank[u], rank[v], int(x), int(y)))
    return len(points), periodic


def primal_and_dual(cell):
    """Construct the periodic planar dual, including the displacement across each seam."""
    around = {
        u: [(u, v, a, b) for _, v, a, b, _ in cell.darts[u]]
        for u in range(cell.nv)
    }
    next_dart = {}
    for cycle in around.values():
        for i, (u, v, a, b) in enumerate(cycle):
            next_dart[v, u, -a, -b] = cycle[(i - 1) % len(cycle)]

    faces, owner = [], {}
    for start in next_dart:
        if start in owner:
            continue
        dart = start
        x = y = 0
        points = []
        while dart not in owner:
            u, _, a, b = dart
            owner[dart] = len(faces), x, y
            points.append(cell.P[u] + cell.M @ [x, y])
            x, y = x + a, y + b
            dart = next_dart[dart]
        if dart != start or (x, y) != (0, 0):
            raise ValueError("face in the rotation system does not bound a disk")
        faces.append(np.mean(points, axis=0))
    if cell.nv - len(cell.edges) + len(faces) != 0:
        raise ValueError("periodic graph does not give a cellular torus embedding")

    dual_edges = []
    for u, v, a, b in cell.edges:
        f, x, y = owner[u, v, a, b]
        g, z, w = owner[v, u, -a, -b]
        dual_edges.append((f, g, x + a - z, y + b - w))
    return (ordered_cell(cell.M, cell.P, cell.edges),
            ordered_cell(cell.M, faces, dual_edges))


class CylinderStrip:
    """Periodic graph quotiented transversely; integer vertex IDs unwrap its length."""

    def __init__(self, cell, width, transverse_positions=None):
        nv, edges = cell
        if width < 1:
            raise ValueError("cylinder width must be positive")
        self.period = width * nv
        geometric_order = transverse_positions is not None
        if transverse_positions is None:
            transverse_positions = [float(index) for index in range(nv)]
        if len(transverse_positions) != nv:
            raise ValueError("one transverse position is required per cell vertex")
        self.transverse_positions = tuple(transverse_positions)

        def position(vertex):
            base = vertex % self.period
            orbit, transverse = divmod(base, width)
            return transverse + self.transverse_positions[orbit], orbit

        def order(frontier):
            return (sorted(frontier, key=position) if geometric_order
                    else list(frontier))

        incoming = [[] for _ in range(self.period)]
        horizon = [0] * self.period
        for i in range(width):
            for u, v, a, b in edges:
                left = u * width + i
                right = v * width + (i + a) % width + b * self.period
                left, right = sorted((left, right))
                gap = right - left
                if gap:  # Loops cannot change longitudinal connectivity.
                    incoming[right % self.period].append(gap)
                    horizon[left % self.period] = max(horizon[left % self.period], gap)

        self.incoming = incoming
        initial = [
            v for v in range(-max(horizon), 0) if v + horizon[v % self.period] >= 0
        ]
        if not initial:
            raise ValueError("cylinder has no longitudinal connections")
        self.initial = order(initial)

        frontier = self.initial.copy()
        self.operations = []
        self.max_frontier = len(frontier)
        for v, gaps in enumerate(incoming):
            self.operations.append(("add", ()))
            frontier.append(v)
            self.max_frontier = max(self.max_frontier, len(frontier))
            for gap in gaps:
                self.operations.append(("bond", (frontier.index(v - gap), len(frontier) - 1)))
            reordered = order(frontier)
            if reordered != frontier:
                permutation = tuple(frontier.index(old) for old in reordered)
                self.operations.append(("permute", permutation))
                frontier = reordered
            keep = tuple(i for i, u in enumerate(frontier) if u + horizon[u % self.period] > v)
            if len(keep) < len(frontier):
                self.operations.append(("keep", keep))
                frontier = [frontier[i] for i in keep]
        assert frontier == [v + self.period for v in self.initial]

    def edges_through(self, periods):
        """Finite strip edges for independent enumeration; each enters once."""
        return [(v - gap, v) for v in range(periods * self.period)
                for gap in self.incoming[v % self.period]]


def successors(operation, state, *, planar=False):
    name, args = operation
    if name == "permute":
        following = tuple(state[index] for index in args)
        return (following,) if not planar or noncrossing(following) else (None,)
    if name == "bond":
        return state, merge(state, *args, marked=True)
    if name == "add":
        return (state + (max(state) + 1,),)
    reduced = tuple(state[i] for i in args)
    following = canonical(reduced, marked=True) if 0 in reduced else None
    if following is None or (planar and not noncrossing(following)):
        return (None,)
    return (following,)


class CylinderTransfer:
    """Compile the reachable marked states once; all p evaluations reuse them."""

    def __init__(self, strip, max_states=400_000, *, streaming=False, progress=None,
                 planar_frontier=False):
        self.planar_frontier = planar_frontier
        if streaming:
            self.compile_streaming(strip, max_states, progress)
            return
        ops = strip.operations
        states = [{} for _ in ops]
        jumps = [[] for _ in ops]
        initial = (0,) * len(strip.initial)
        states[0][initial] = 0
        pending = deque([(0, initial)])
        total = 1
        while pending:
            step, state = pending.popleft()
            next_step = (step + 1) % len(ops)
            destinations = []
            for following in successors(
                    ops[step], state, planar=planar_frontier):
                if following is None:
                    destinations.append(-1)
                    continue
                table = states[next_step]
                if following not in table:
                    if total >= max_states:
                        raise ValueError(f"reached the limit of {max_states:,} cylinder states")
                    table[following] = len(table)
                    total += 1
                    pending.append((next_step, following))
                destinations.append(table[following])
            assert states[step][state] == len(jumps[step])
            jumps[step].append(destinations)

        self.size = len(states[0])
        self.total_states = total
        self.max_frontier = strip.max_frontier
        self.steps = []
        for step, destinations in enumerate(jumps):
            n_next = len(states[(step + 1) % len(ops)])
            table = np.asarray(destinations, dtype=np.int32).T.copy()
            table[table < 0] = n_next
            self.steps.append((n_next, table))

    def compile_streaming(self, strip, max_states, progress):
        """Keep only two frontier dictionaries at once, plus compact transition arrays."""
        sizes = []
        size = len(strip.initial)
        for name, args in strip.operations:
            sizes.append(size)
            if name == "add":
                size += 1
            elif name == "keep":
                size = len(args)
        # A cyclic shift preserves the exponential rate and can shrink the eigenproblem.
        cut = sizes.index(min(sizes))
        ops = strip.operations[cut:] + strip.operations[:cut]
        initial = (0,) * sizes[cut]
        basis = {initial}
        while True:
            current = basis
            total = 0
            for op in ops:
                following = set()
                for state in current:
                    for target in successors(
                            op, state, planar=self.planar_frontier):
                        if target is not None:
                            following.add(target)
                total += len(current)
                if total > max_states:
                    raise ValueError(f"reached the limit of {max_states:,} cylinder states")
                current = following
            if progress:
                progress(f"reachable sweep: {total:,} states, {len(current)} at the cut")
            if current <= basis:
                break
            basis = basis | current

        start = {initial: 0}
        for state in sorted(basis):
            start.setdefault(state, len(start))
        current = start
        self.size = len(start)
        self.total_states = total
        self.max_frontier = strip.max_frontier
        self.steps = []
        report_interval = max(1, len(ops) // 4)
        for step, op in enumerate(ops, 1):
            closing = step == len(ops)
            following = start if closing else {}
            branches = 2 if op[0] == "bond" else 1
            table = np.empty((branches, len(current)), dtype=np.int32)
            for state, j in current.items():
                for k, target in enumerate(successors(
                        op, state, planar=self.planar_frontier)):
                    if target is None:
                        table[k, j] = -1
                    elif closing:
                        table[k, j] = following[target]
                    else:
                        table[k, j] = following.setdefault(target, len(following))
            size = len(following)
            table[table < 0] = size
            self.steps.append((size, table))
            current = following
            if progress and (step % report_interval == 0 or closing):
                progress(f"compiled operations {step}/{len(ops)}")

    def apply(self, vector, p):
        for size, table in self.steps:
            if len(table) == 1:
                vector = np.bincount(table[0], vector, minlength=size + 1)[:size]
            else:
                absent = np.bincount(table[0], vector, minlength=size + 1)[:size]
                present = np.bincount(table[1], vector, minlength=size + 1)[:size]
                vector = (1 - p) * absent + p * present
        return vector

    def survival(self, p, periods):
        vector = np.zeros(self.size)
        vector[0] = 1
        for _ in range(periods):
            vector = self.apply(vector, p)
        return float(vector.sum())

    def rate(self, p):
        if self.size <= 4:
            matrix = np.column_stack([self.apply(v, p) for v in np.eye(self.size)])
            values, vectors = np.linalg.eig(matrix)
            idx = np.argmax(values.real)
            value, vector = values[idx], vectors[:, idx]
        else:
            operator = LinearOperator(
                (self.size, self.size), matvec=lambda v: self.apply(v, p), dtype=np.float64,
            )
            values, vectors = eigs(operator, k=1, which="LR", tol=1e-11,
                                   v0=np.ones(self.size), maxiter=2_000)
            value, vector = values[0], vectors[:, 0]
        residual = np.linalg.norm(self.apply(vector.real, p) - value.real * vector.real)
        if abs(value.imag) > 1e-12 or value.real <= 0 or residual > 1e-9 * value.real:
            raise ArithmeticError(f"invalid Perron eigenpair: {value}, residual {residual:g}")
        return float(value.real)


def cylinder_root(primal, dual, bracket=(0.3, 0.7)):
    """Equality of primal/dual rates per identical geometric longitudinal period."""
    def score(p):
        return math.log(primal.rate(p)) - math.log(dual.rate(1 - p))

    root = brentq(score, *bracket, xtol=2e-13)
    return float(root), abs(score(root))
