"""Certified finite-box bounds for site-percolation decay rates.

The calculation uses integer outward bounds.  A state stores the open/closed
status of the active frontier and the connectivity partition of open sites.
The resulting point and weighted-exit inequalities are plane bounds; they do
not use a finite-width extrapolation.

The exit driver supports an optional finite bulged mask, which widens the
transverse interval around the root while keeping narrower longitudinal ends.
It is still an explicitly enumerated finite graph and uses the same
no-pruning calculation.

For a periodic cell with vertices (u, x, y), the coordinate y is the
longitudinal coordinate used in the rare-corridor theorem.  The T calculation
is the matching-graph calculation: the triangular lattice is self-matching,
so this is not a planar-dual substitution.
"""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import struct
import subprocess

import numpy as np

from strip_decay import honeycomb


SCALE = 1 << 128
CHECKPOINT_VERSION = 2
METHOD = "site-finite-box-v2"
EXIT_RULE = "bk-unconditional-continuation"


class StateLimit(Exception):
    pass


class Preempted(Exception):
    pass


def write_json_atomic(path, data):
    """Write a checkpoint without exposing a partially written JSON file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, indent=2) + "\n",
                         encoding="utf-8")
    temporary.replace(path)


def read_json_checkpoint(path):
    """Read one orbit checkpoint; ignore torn or incompatible files."""
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if (not isinstance(data, dict)
            or data.get("checkpoint_version") != CHECKPOINT_VERSION
            or "root_orbit" not in data
            or type(data.get("weight_upper_num")) is not int
            or data["weight_upper_num"] < 0):
        return None
    return data


def adjacency(cell):
    """Return both orientations of the periodic cell edges."""
    nv, edges = cell
    result = [[] for _ in range(nv)]
    for u, v, dx, dy in edges:
        result[u].append((v, dx, dy))
        result[v].append((u, -dx, -dy))
    return result


def triangular_primitive():
    """One-orbit triangular cell with longitudinal period E2.

    Since 3 E2 = A + B, one primitive y-step is one third of the
    macroscopic B-coordinate.  The caller records this conversion explicitly.
    """
    return 1, [(0, 0, 1, -1), (0, 0, 0, 1), (0, 0, 1, -2)]


def masked_graph(cell, inside, root=(0, 0, 0)):
    """Build the root component inside an arbitrary finite vertex mask.

    Exits contain neighbours just outside the box.  The graph is generated
    from the periodic cell, so the same routine handles H and T.  ``inside``
    receives a vertex tuple ``(orbit, x, y)`` and must return whether that
    vertex belongs to the finite set.  The mask is assumed to be finite; the
    breadth-first exploration therefore terminates after the root component
    has been enumerated.
    """
    nbr = adjacency(cell)
    if not inside(root):
        raise ValueError("the root is outside the finite mask")
    vertices = [root]
    seen = {root}
    edges = set()
    exits = defaultdict(list)
    for u in vertices:
        orbit, x, y = u
        for v, dx, dy in nbr[orbit]:
            target = (v, x + dx, y + dy)
            if inside(target):
                if target not in seen:
                    seen.add(target)
                    vertices.append(target)
                edges.add(tuple(sorted((u, target))))
            else:
                exits[u].append(target)
    return vertices, sorted(edges), exits


def box_graph(cell, half_width, bottom, top, root=(0, 0, 0)):
    """Build the root component in a finite coordinate box."""
    return masked_graph(
        cell,
        lambda vertex: (
            -half_width <= vertex[1] <= half_width
            and bottom <= vertex[2] <= top
        ),
        root=root,
    )


def aligned_graph(cell, radius, bottom, top, root, forbidden=()):
    """Finite masks centred along the physical normal to A.

    In T coordinates a=-x, b=x+y, the edge differences are (1,0),
    (0,1), (1,1) and their negatives. The primitive height is a+b.
    """
    if cell == triangular_primitive():
        def inside(v):
            a, b = -v[1], v[1] + v[2]
            return (abs(a - b) <= radius and bottom <= a <= top
                    and bottom <= b <= top)
    elif cell == honeycomb():
        def inside(v):
            orbit, x, y = v
            return abs(2*x + y + orbit - root[0]) <= radius and bottom <= y <= top
    else:
        raise ValueError("unknown cell for aligned mask")
    vertices, edges, exits = masked_graph(
        cell, lambda v: v not in forbidden and inside(v), root)
    if forbidden:
        exits = {u: [z for z in zs if z not in forbidden] for u, zs in exits.items()}
    return vertices, edges, exits


def grouped_weights(vertices, edges, exits, q, coordinate, multiplier=None):
    """Count a common exterior site only once for two adjacent parents.

    Let u be the earlier parent and v the later one. If u is open and
    the root reaches v, it also reaches u. Thus the union is the disjoint
    sum of reaching u and reaching v with u closed. The latter is selected
    when v is introduced, while u is necessarily still active.
    """
    order = {v: i for i, v in enumerate(sweep_order(vertices, coordinate))}
    parents = defaultdict(list)
    for u, targets in exits.items():
        for z in targets:
            parents[z].append(u)
    neighbours = set(edges)
    weights, conditional = defaultdict(Fraction), defaultdict(list)
    for z, sites in parents.items():
        w = q ** z[2]
        if multiplier is not None:
            w *= multiplier(z, sites)
        if len(sites) == 2 and tuple(sorted(sites)) in neighbours:
            u, v = sorted(sites, key=order.get)
            weights[u] += w
            conditional[v].append((u, w))
        else:
            for u in sites:
                weights[u] += w
    return dict(weights), dict(conditional)


def bulged_box_graph(
        cell, outer_half_width, inner_half_width, inner_bottom, inner_top,
        bottom, top, root=(0, 0, 0)):
    """Build a box widened on a longitudinal interval around the root.

    This is a finite mask, not a pruning rule.  The wider central section can
    reduce artificial side exits near the root while avoiding the state-space
    cost of using the larger width for the whole longitudinal range.
    """
    if outer_half_width < 0:
        raise ValueError("the outer width must be nonnegative")
    if not (bottom <= inner_bottom <= inner_top <= top):
        raise ValueError("the bulge interval must contain the root")
    if not (inner_bottom <= 0 <= inner_top):
        raise ValueError("the bulge interval must contain the root")
    if inner_half_width < outer_half_width:
        raise ValueError("the inner width must not be smaller than the outer width")

    def inside(vertex):
        width = (
            inner_half_width
            if inner_bottom <= vertex[2] <= inner_top
            else outer_half_width
        )
        return -width <= vertex[1] <= width and bottom <= vertex[2] <= top

    return masked_graph(cell, inside, root=root)


def sweep_order(vertices, coordinate):
    if coordinate == -2:
        # Reverse the triangular sweep: in each adjacent exit pair the
        # parent at greater longitudinal height is introduced first.
        return sorted(vertices, key=lambda v: (v[1], -v[2], v[0]))
    if coordinate == -1:
        return sorted(vertices, key=lambda v: (-v[1], v[2], v[0]))
    return sorted(vertices, key=lambda v: (v[coordinate], v[3 - coordinate], v[0]))


def sweep_size(vertices, edges, coordinate):
    order = sweep_order(vertices, coordinate)
    index = {v: i for i, v in enumerate(order)}
    last = index.copy()
    for u, v in edges:
        left, right = sorted((index[u], index[v]))
        last[order[left]] = max(last[order[left]], right)
    changes = [0] * (len(vertices) + 1)
    for vertex, end in last.items():
        i = index[vertex]
        changes[i] += 1
        changes[end + 1] -= 1
    live = peak = 0
    for change in changes:
        live += change
        peak = max(peak, live)
    return peak


def describe_sweep(vertices, edges, coordinate):
    order = sweep_order(vertices, coordinate)
    index = {v: i for i, v in enumerate(order)}
    last = index.copy()
    incoming = defaultdict(list)
    for u, v in edges:
        if index[u] > index[v]:
            u, v = v, u
        incoming[v].append(u)
        last[u] = max(last[u], index[v])

    active = []
    for i, vertex in enumerate(order):
        active.append(vertex)
        positions = {v: j for j, v in enumerate(active)}
        keep = [j for j, u in enumerate(active) if last[u] > i]
        yield vertex, len(active) - 1, [positions[u] for u in incoming[vertex]], keep
        active = [active[j] for j in keep]


def clique_positions(frontier, future, neighbours):
    """Bits of sites whose remaining neighbours are pairwise adjacent."""
    mask = 0
    for i, v in enumerate(frontier):
        targets = future(v)
        if all(targets - {u} <= neighbours(u) for u in targets):
            mask |= 1 << i
    return mask


def sweep_cliques(steps, selectors):
    """Never forget the occupancy of an earlier parent still to be queried."""
    neighbours = defaultdict(set)
    last_query = {}
    frontier = []
    for i, (u, _, incoming, keep) in enumerate(steps):
        for pos in incoming:
            v = frontier[pos]
            neighbours[u].add(v)
            neighbours[v].add(u)
        for pos, _ in selectors.get(u, (0,))[1:]:
            last_query[frontier[pos]] = i
        frontier.append(u)
        frontier = [frontier[j] for j in keep]
    frontier, done = [], set()
    for i, (u, _, _, keep) in enumerate(steps):
        done.add(u)
        frontier.append(u)
        frontier = [frontier[j] for j in keep]
        mask = clique_positions(frontier, lambda v: neighbours[v] - done, neighbours.__getitem__)
        for j, v in enumerate(frontier):
            if last_query.get(v, -1) > i:
                mask &= ~(1 << j)
        yield mask


def canonical(state):
    """Keep -1 closed, 0 root and 1 terminal labels fixed."""
    names = {0: 0, 1: 1}
    next_label = 2
    result = []
    for label in state:
        if label < 0:
            result.append(-1)
        elif label in (0, 1):
            result.append(label)
        else:
            if label not in names:
                names[label] = next_label
                next_label += 1
            result.append(names[label])
    return tuple(result)


def next_component(state):
    return max((label for label in state if label >= 2), default=1) + 1


def merge(state, left, right):
    a, b = state[left], state[right]
    if a < 0 or b < 0 or a == b:
        return state, False
    if {a, b} == {0, 1}:
        return None, True
    old, new = sorted((a, b))
    return canonical(tuple(old if label == new else label for label in state)), False


def mark(state, position, label):
    old = state[position]
    if old < 0:
        return None, False
    if old == label:
        return state, False
    if {old, label} == {0, 1}:
        return None, True
    return canonical(tuple(label if value == old else value for value in state)), False


def multiply(value, probability, *, upper):
    numerator, denominator = probability.numerator, probability.denominator
    if upper:
        return (value * numerator + denominator - 1) // denominator
    return value * numerator // denominator


def add(table, state, value):
    if value:
        table[state] += value


def float_bits(value, upper):
    rounded = float(value)
    if upper and rounded < value:
        rounded = math.nextafter(rounded, math.inf)
    elif not upper and rounded > value:
        rounded = math.nextafter(rounded, 0)
    return struct.unpack("<Q", struct.pack("<d", rounded))[0]


def packed_sum(steps, weights, p, *, upper, max_states, backend,
               root, planar=False, checkpoint_path=None, pair_masses=False, cliques=False,
               resume_sweep=None):
    mode = 0
    if upper:
        mode = 1 if planar else 3
        if any(len(w) > 1 for w in weights.values()):
            mode = 4
    header = [mode, float_bits(p, upper), float_bits(1 - p, upper),
              len(steps), max_states]
    rows = []
    masks = sweep_cliques(steps, weights) if cliques else None
    for vertex, added, incoming, keep in steps:
        weight, *extras = weights.get(vertex, (0,))
        row = [int(vertex == root), float_bits(weight, upper),
               len(incoming), *incoming, len(keep), *keep]
        if mode == 4:
            row.append(len(extras))
            for pos, extra in extras:
                row.extend((pos, float_bits(extra, True)))
        if cliques:
            row.append(next(masks))
        rows.append(row)
    payload = "\n".join(" ".join(map(str, row)) for row in [header, *rows])
    env = os.environ.copy()
    env.pop("SITE_SWEEP_CHECKPOINT", None)
    command = [str(backend.resolve())]
    layout = ""
    if pair_masses:
        if mode not in (3, 4):
            raise ValueError("pair masses require the no-pruning upper sweep")
        command.append("--pair-masses")
        layout = "pair-masses-v1\n"
    if cliques:
        if not pair_masses:
            raise ValueError("future cliques require pair masses")
        command.append("--cliques")
        layout = "pair-cliques-v1\n"
    if checkpoint_path and mode in (3, 4):
        signature = hashlib.sha256((layout + payload).encode("ascii")).hexdigest()[:24]
        snapshot = checkpoint_path.with_suffix(f".{signature}.sweep")
        snapshot.parent.mkdir(parents=True, exist_ok=True)
        if resume_sweep and not snapshot.exists():
            # Changing the cap does not change a transition. Derive the
            # source name from the entire old protocol, including its cap.
            seed, old_cap, expected = resume_sweep
            if not pair_masses or not 0 < old_cap <= max_states:
                raise ValueError("incompatible pair sweep restart")
            prior = " ".join(map(str, [*header[:-1], old_cap])) + "\n" + payload.split("\n", 1)[1]
            old_id = hashlib.sha256((layout + prior).encode("ascii")).hexdigest()[:24]
            source = seed.with_suffix(f".{old_id}.sweep")
            if expected and not source.is_file():
                raise ValueError(f"missing source sweep {source}")
            if source.is_file():
                tmp = snapshot.with_suffix(".sweep.importing")
                shutil.copyfile(source, tmp)
                sha = hashlib.sha256()
                with tmp.open("rb") as stream:
                    while block := stream.read(1 << 20):
                        sha.update(block)
                digest = sha.hexdigest()
                if expected and digest != expected:
                    tmp.unlink()
                    raise ValueError("pair restart sweep digest mismatch")
                tmp.replace(snapshot)
                print("imported sweep", source.name, digest, flush=True)
        env["SITE_SWEEP_CHECKPOINT"] = str(snapshot.resolve())
    process = subprocess.run(command, input=payload, text=True,
                             capture_output=True, env=env)
    if process.returncode == 1:
        raise StateLimit(process.stderr.strip() or "packed site frontier")
    if process.returncode == 2:
        raise Preempted
    if process.stderr:
        print(process.stderr.rstrip(), flush=True)
    process.check_returncode()
    bits, peak = map(int, process.stdout.split())
    bound = struct.unpack("<d", struct.pack("<Q", bits))[0]
    if not math.isfinite(bound) or bound < 0:
        raise ArithmeticError("invalid packed bound")
    numerator, denominator = bound.as_integer_ratio()
    scale = 1 << 128
    return ((numerator * scale + (denominator - 1 if upper else 0)) // denominator,
            peak)


def numba_upper_sum(steps, weights, p, max_states, root):
    # uint64 has room for twelve full five-bit labels, including the
    # temporary site just added. Overflow would silently merge states.
    if any(added >= 12 for _, added, _, _ in steps):
        raise StateLimit("Numba frontier exceeds 12 packed labels")
    from site_frontier_numba import packed_upper

    count = len(steps)
    max_incoming = max((len(step[2]) for step in steps), default=0)
    max_keep = max((len(step[3]) for step in steps), default=0)
    roots = np.zeros(count, dtype=np.bool_)
    weight_array = np.zeros(count, dtype=np.float64)
    incoming = np.zeros((count, max_incoming), dtype=np.int64)
    incoming_count = np.zeros(count, dtype=np.int64)
    keeps = np.zeros((count, max_keep), dtype=np.int64)
    keep_count = np.zeros(count, dtype=np.int64)
    for index, (vertex, _, bonds, keep) in enumerate(steps):
        roots[index] = vertex == root
        if vertex in weights:
            weight_array[index] = struct.unpack(
                "<d", struct.pack("<Q", float_bits(weights[vertex], True)))[0]
        incoming_count[index] = len(bonds)
        incoming[index, :len(bonds)] = bonds
        keep_count[index] = len(keep)
        keeps[index, :len(keep)] = keep
    open_probability = struct.unpack(
        "<d", struct.pack("<Q", float_bits(p, True)))[0]
    closed_probability = struct.unpack(
        "<d", struct.pack("<Q", float_bits(1 - p, True)))[0]
    answer, peak, completed = packed_upper(
        roots, weight_array, incoming, incoming_count, keeps, keep_count,
        open_probability, closed_probability, max_states)
    if not completed:
        raise StateLimit(peak)
    numerator, denominator = answer.as_integer_ratio()
    return ((numerator * SCALE + denominator - 1) // denominator, peak)


def connection_sum(vertices, edges, weights, p, *, upper, max_states,
                   coordinate=None, backend=None, planar=False, root=(0, 0, 0),
                   conditional=None, checkpoint_path=None, pair_masses=False, cliques=False,
                   resume_sweep=None):
    """Bound sum_v weights[v] P(root <-> v), with site states."""
    if root not in vertices:
        raise ValueError("missing root in finite graph")
    if cliques and not pair_masses:
        raise ValueError("future cliques require pair masses")
    if pair_masses and (not backend or backend == "numba" or planar or not upper):
        raise ValueError("pair masses require an unpruned C++ upper sweep")
    if not 0 < p < 1 or any(weight < 0 for weight in weights.values()):
        raise ValueError("invalid site probability or negative weight")
    if coordinate is None:
        coordinate = min((1, 2), key=lambda axis: sweep_size(vertices, edges, axis))
    steps = list(describe_sweep(vertices, edges, coordinate))
    if conditional and (backend == "numba" or planar or not upper):
        raise ValueError("grouped exits require an unpruned Python or C++ upper sweep")
    if backend == "numba":
        if not upper:
            raise ValueError("numba backend currently supports upper bounds only")
        return numba_upper_sum(steps, weights, p, max_states, root)
    selectors = {vertex: [weight] for vertex, weight in weights.items()}
    if conditional:
        active = []
        for vertex, _, incoming, keep in steps:
            for earlier, extra in conditional.get(vertex, ()):
                pos = active.index(earlier)
                if pos not in incoming or extra <= 0:
                    raise ValueError("invalid paired exit selector")
                selectors.setdefault(vertex, [0]).append((pos, extra))
            active.append(vertex)
            active = [active[i] for i in keep]
    if backend:
        return packed_sum(steps, selectors, p, upper=upper,
                          max_states=max_states, backend=backend,
                          planar=planar, root=root, checkpoint_path=checkpoint_path,
                          pair_masses=pair_masses, cliques=cliques, resume_sweep=resume_sweep)
    closed = 1 - p
    values = {(): SCALE}
    answer = 0
    peak = 1
    root_seen = False
    stop = os.environ.get("RMQ_STOP_FILE")

    for vertex, added, incoming, keep in steps:
        if stop and Path(stop).exists():
            raise Preempted

        expanded = defaultdict(int)
        for state, mass in values.items():
            label = next_component(state)
            add(expanded, state + (-1,), multiply(mass, closed, upper=upper))
            add(expanded, state + (label,), multiply(mass, p, upper=upper))
        values = expanded

        for old in incoming:
            success_mass = 0
            following = defaultdict(int)
            for state, mass in values.items():
                target, success = merge(state, old, added)
                if success:
                    success_mass += mass
                else:
                    add(following, target, mass)
            answer += success_mass
            values = following

        if vertex == root:
            root_seen = True
            following = defaultdict(int)
            for state, mass in values.items():
                target, success = mark(state, added, 0)
                if success:
                    answer += mass
                elif target is not None:
                    add(following, target, mass)
            values = following

        if vertex in selectors:
            base, *extras = selectors[vertex]
            following = defaultdict(int)
            for state, mass in values.items():
                add(following, state, mass)
                if 1 in state or state[added] < 0:
                    continue
                weight = base + sum(w for pos, w in extras if state[pos] < 0)
                if not weight:
                    continue
                target, success = mark(state, added, 1)
                if success:
                    answer += multiply(mass, weight, upper=upper)
                elif target is not None:
                    add(following, target, multiply(mass, weight, upper=upper))
            values = following

        if keep:
            following = defaultdict(int)
            for state, mass in values.items():
                target = tuple(state[j] for j in keep)
                if root_seen and 0 not in target:
                    continue
                if 1 in state and 1 not in target:
                    continue
                add(following, canonical(target), mass)
            values = following
        else:
            values = {}

        peak = max(peak, len(values))
        if peak > max_states:
            raise StateLimit(peak)

    return answer, peak


def point_test(cell, half_width, length, p, max_states, coordinate=None,
               backend=None, planar=False):
    if length <= 0:
        raise ValueError("point displacement must be positive")
    vertices, edges, _ = box_graph(cell, half_width, -2, length + 2)
    target = (0, 0, length)
    if target not in vertices:
        raise ValueError("target is not in the root component")
    bound, peak = connection_sum(
        vertices, edges, {target: Fraction(1)}, p, upper=False,
        max_states=max_states, coordinate=coordinate, backend=backend,
        planar=planar)
    return dict(probability_lower_num=bound, scale=SCALE,
                displacement_Y=length, rate_scale=1,
                vertices=len(vertices),
                edges=len(edges), peak=peak,
                rate_display=-math.log(bound / SCALE) / length if bound else None)


def _exit_orbit_test(cell, orbit, half_width, bottom, top, p, q, max_states,
                     coordinate, backend, planar, checkpoint_path=None,
                     bulge=None, calculation_id=None, aligned=False):
    root = (orbit, 0, 0)
    if aligned:
        vertices, edges, exits = aligned_graph(cell, half_width, bottom, top, root)
        coordinate = -1 if cell == triangular_primitive() else 2
    elif bulge is None:
        vertices, edges, exits = box_graph(
            cell, half_width, bottom, top, root=root)
    else:
        vertices, edges, exits = bulged_box_graph(
            cell, *bulge, bottom, top, root=root)
    # Split an open simple path at its first edge x -> z out of the box.
    # BK uses the disjoint vertex witnesses (root ... x) and (z ... end).
    # The unconditional second event already requires z to be open.
    conditional = {}
    if aligned:
        weights, conditional = grouped_weights(vertices, edges, exits, q, coordinate)
    else:
        weights = {vertex: sum(q ** target[2] for target in ends)
                   for vertex, ends in exits.items()}
    bound, peak = connection_sum(
        vertices, edges, weights, p, upper=True,
        max_states=max_states, coordinate=coordinate, backend=backend,
        planar=planar, root=root, conditional=conditional,
        checkpoint_path=checkpoint_path)
    record = dict(
        checkpoint_version=CHECKPOINT_VERSION,
        calculation_id=calculation_id,
        root_orbit=orbit,
        root_vertex=list(root),
        paired_exits=sum(map(len, conditional.values())),
        weight_upper_num=bound,
        vertices=len(vertices),
        edges=len(edges),
        peak=peak,
    )
    if checkpoint_path is not None:
        write_json_atomic(checkpoint_path, record)
    return record


def _run_exit_orbit(argument):
    return _exit_orbit_test(*argument)


def exit_test(cell, half_width, bottom, top, p, q, max_states, coordinate=None,
              backend=None, planar=False, workers=1, completed_records=None,
              checkpoint_dir=None, checkpoint_prefix=None, on_record=None,
              bulge=None, aligned=False):
    """Bound the weighted first-exit sum for every vertex orbit.

    A translated copy of the box can be rooted at any vertex type. Taking
    the maximum over all orbit representatives is necessary when the
    translation subgroup is not vertex-transitive (as for the honeycomb
    cell).
    """
    if bulge is not None and half_width != bulge[0]:
        raise ValueError("the exit half-width must equal the bulge outer width")
    p, q = Fraction(p), Fraction(q)
    if not 0 < p < 1 or q <= 1:
        raise ValueError("require 0 < p < 1 and q > 1")
    if aligned and (bulge or planar or backend == "numba"):
        raise ValueError("aligned masks require an unpruned Python or C++ sweep")
    calculation_id = exit_id(cell, half_width, bottom, top, p, q, planar, bulge, aligned)

    def reusable(record, orbit):
        return (isinstance(record, dict)
                and record.get("checkpoint_version") == CHECKPOINT_VERSION
                and record.get("calculation_id") == calculation_id
                and record.get("root_orbit") == orbit
                and record.get("root_vertex") == [orbit, 0, 0]
                and type(record.get("weight_upper_num")) is int
                and record["weight_upper_num"] >= 0)

    records_by_orbit = {}
    for record in completed_records or ():
        orbit = record.get("root_orbit") if isinstance(record, dict) else None
        if orbit in range(cell[0]) and reusable(record, orbit):
            records_by_orbit[orbit] = record

    checkpoint_dir = Path(checkpoint_dir) if checkpoint_dir else None
    if checkpoint_dir is not None and checkpoint_prefix is not None:
        for orbit in range(cell[0]):
            path = checkpoint_dir / f"{checkpoint_prefix}.orbit{orbit}.json"
            record = read_json_checkpoint(path)
            if reusable(record, orbit):
                records_by_orbit[orbit] = record

    arguments = []
    for orbit in range(cell[0]):
        if orbit in records_by_orbit:
            continue
        checkpoint_path = None
        if checkpoint_dir is not None and checkpoint_prefix is not None:
            checkpoint_path = (
                checkpoint_dir / f"{checkpoint_prefix}.orbit{orbit}.json")
        arguments.append((
            cell, orbit, half_width, bottom, top, p, q, max_states,
            coordinate, backend, planar, checkpoint_path, bulge, calculation_id, aligned))

    def accept(record):
        records_by_orbit[record["root_orbit"]] = record
        if on_record is not None:
            on_record(record)

    if workers == 1 or len(arguments) <= 1:
        for argument in arguments:
            accept(_exit_orbit_test(*argument))
    else:
        with ProcessPoolExecutor(max_workers=min(workers, len(arguments))) as pool:
            futures = {
                pool.submit(_run_exit_orbit, argument): argument[1]
                for argument in arguments
            }
            for future in as_completed(futures):
                accept(future.result())
    records = [records_by_orbit[orbit] for orbit in sorted(records_by_orbit)]
    protocol = 4 if any(r["paired_exits"] for r in records) else 3
    result = dict(
        checkpoint_version=CHECKPOINT_VERSION,
        calculation_id=calculation_id,
        exit_rule=EXIT_RULE,
        complete=True,
        p=str(p),
        q=str(q),
        max_states=max_states,
        backend=("numba" if backend == "numba" else "cpp" if backend else "python"),
        frontier_pruning="noncrossing" if planar else "none",
        backend_protocol=1 if planar else protocol,
        scale=SCALE,
        orbits=records,
        verified=(not planar and len(records) == cell[0]
                  and all(record["weight_upper_num"] < SCALE for record in records)),
        rate_candidate=math.log(float(q)),
    )
    if aligned:
        result["mask"] = dict(type="aligned", radius=half_width, bottom=bottom, top=top)
    if bulge is not None:
        result["mask"] = {
            "type": "bulged_box",
            "outer_half_width": bulge[0],
            "inner_half_width": bulge[1],
            "inner_bottom": bulge[2],
            "inner_top": bulge[3],
        }
    return result


def exit_id(cell, half_width, bottom, top, p, q, planar, bulge, aligned=False):
    """Bind orbit checkpoints to the graph, mask, tilt and exit convention."""
    spec = (CHECKPOINT_VERSION, EXIT_RULE, cell, half_width, bottom, top,
            str(p), str(q), planar, bulge, aligned)
    return hashlib.sha256(json.dumps(spec).encode("utf-8")).hexdigest()


def exit_record_complete(record, family):
    """A v1 record can never supply a corrected exit bound."""
    if (not isinstance(record, dict) or record.get("complete") is not True
            or record.get("checkpoint_version") != CHECKPOINT_VERSION
            or record.get("exit_rule") != EXIT_RULE or not record.get("calculation_id")):
        return False
    expected = {0, 1} if family == "H" else {0}
    orbits = record.get("orbits")
    if not isinstance(orbits, list) or not all(isinstance(item, dict) for item in orbits):
        return False
    actual = [item.get("root_orbit") for item in orbits]
    return (len(actual) == len(expected)
            and len(set(actual)) == len(actual)
            and set(actual) == expected
            and all(item.get("checkpoint_version") == CHECKPOINT_VERSION
                    and item.get("calculation_id") == record["calculation_id"]
                    and item.get("root_vertex") == [item["root_orbit"], 0, 0]
                    and type(item.get("weight_upper_num")) is int
                    and item["weight_upper_num"] >= 0 for item in orbits))


def checkpoint_prefix(job, max_states, planar):
    """Names checkpoints by all parameters that affect their computation."""
    text = "\0".join(map(str, (CHECKPOINT_VERSION, job, max_states, planar)))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:24]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=("H", "T"))
    parser.add_argument("--p", type=Fraction, action="append", required=True)
    parser.add_argument("--point", type=int, nargs=2, action="append", default=[],
                        metavar=("HALF_WIDTH", "LENGTH"))
    parser.add_argument("--exit", type=int, nargs=3, action="append", default=[],
                        metavar=("HALF_WIDTH", "BOTTOM", "TOP"))
    parser.add_argument("--q", type=Fraction, action="append", default=[])
    parser.add_argument("--aligned", action="store_true",
                        help="use a normal-centred exit mask; see aligned_graph for units")
    parser.add_argument(
        "--bulge", type=int, nargs=4,
        metavar=("OUTER_HALF_WIDTH", "INNER_HALF_WIDTH",
                 "INNER_BOTTOM", "INNER_TOP"),
        help=(
            "use a finite box widened on the inclusive longitudinal "
            "interval; applies to every --exit job"))
    parser.add_argument("--max-states", type=int, default=1_000_000)
    parser.add_argument("--backend", type=Path)
    parser.add_argument("--workers", type=int, default=1,
                        help="parallelize independent vertex-orbit checks")
    parser.add_argument("--planar-frontier", action="store_true",
                        help="use non-crossing pruning only with a proved planar sweep")
    parser.add_argument("--numba", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not args.point and not args.exit:
        parser.error("provide --point or --exit")
    if bool(args.exit) != bool(args.q):
        parser.error("--exit and --q must be supplied together")
    if args.bulge is not None and not args.exit:
        parser.error("--bulge requires --exit")
    if args.aligned and (not args.exit or args.bulge or args.numba or args.planar_frontier):
        parser.error("--aligned needs --exit and unpruned Python or C++ without --bulge")
    if any(not (0 < p < 1) for p in args.p) or any(q <= 1 for q in args.q):
        parser.error("require 0 < p < 1 and q > 1")
    if args.numba and args.backend:
        parser.error("--numba and --backend are mutually exclusive")
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.backend and not args.backend.is_file():
        parser.error(f"backend does not exist: {args.backend}")
    bulge = tuple(args.bulge) if args.bulge is not None else None
    if bulge is not None:
        outer, inner, inner_bottom, inner_top = bulge
        if outer < 0 or inner < outer:
            parser.error("require 0 <= outer half-width <= inner half-width")
        if any(exit_spec[0] != outer for exit_spec in args.exit):
            parser.error("the exit half-width must equal the bulge outer width")
        if not all(
                exit_spec[1] <= inner_bottom
                and inner_top <= exit_spec[2]
                for exit_spec in args.exit):
            parser.error("the bulge interval must lie inside every --exit")
        if not inner_bottom <= 0 <= inner_top:
            parser.error("the bulge interval must contain 0")

    cell = honeycomb() if args.family == "H" else triangular_primitive()
    rate_scale = 1 if args.family == "H" else 3
    backend = "numba" if args.numba else args.backend
    data = dict(method=METHOD, family=args.family, results={})
    if args.out.exists():
        old = json.loads(args.out.read_text(encoding="utf-8"))
        if old.get("method") != data["method"] or old.get("family") != data["family"]:
            parser.error("checkpoint belongs to another method or family")
        data = old
    args.out.parent.mkdir(parents=True, exist_ok=True)
    checkpoint_dir = args.out.with_name(args.out.name + ".checkpoints")
    progress_json = args.out.with_name(args.out.stem + ".progress.json")

    jobs = []
    for p in args.p:
        for width, length in args.point:
            jobs.append((str(p), "point", width, length))
        for width, bottom, top in args.exit:
            for q in args.q:
                suffix = ("aligned",) if args.aligned else (bulge or ())
                jobs.append((str(p), "exit", width, bottom, top, str(q), *suffix))

    progress = os.environ.get("RMQ_PROGRESS_FILE")
    for index, job in enumerate(jobs, 1):
        key = " ".join(map(str, job))
        existing = data["results"].get(key)
        if job[1] == "exit":
            calculation_id = exit_id(cell, *job[2:5], job[0], job[5],
                                     args.planar_frontier, bulge, args.aligned)
            if existing is not None and existing.get("calculation_id") != calculation_id:
                parser.error("incompatible exit checkpoint; use another --out")
        if (existing is not None
                and (job[1] != "exit"
                     or exit_record_complete(existing, args.family))):
            continue
        p = Fraction(job[0])
        try:
            if job[1] == "point":
                record = point_test(cell, job[2], job[3], p, args.max_states,
                                   backend=backend,
                                   planar=args.planar_frontier)
                record["rate_scale"] = rate_scale
                if record["rate_display"] is not None:
                    record["rate_display"] *= rate_scale
            else:
                q = Fraction(job[5])
                partial_by_orbit = {
                    item["root_orbit"]: item
                    for item in (existing or {}).get("orbits", [])
                    if item.get("calculation_id") == calculation_id
                    and item.get("checkpoint_version") == CHECKPOINT_VERSION
                    and item.get("root_orbit") in range(cell[0])
                }
                prefix = checkpoint_prefix(job, args.max_states,
                                           args.planar_frontier)
                partial = dict(
                    checkpoint_version=CHECKPOINT_VERSION,
                    exit_rule=EXIT_RULE,
                    calculation_id=calculation_id,
                    max_states=args.max_states,
                    scale=SCALE,
                    orbits=[partial_by_orbit[orbit]
                            for orbit in sorted(partial_by_orbit)],
                    verified=False,
                    complete=False,
                    rate_candidate=rate_scale * math.log(float(q)),
                    rate_scale=rate_scale,
                    p=str(p),
                    q=str(q),
                    rate_exact=f"{rate_scale}*log({q})",
                    frontier_pruning=(
                        "noncrossing" if args.planar_frontier else "none"),
                    backend_protocol=1 if args.planar_frontier else 3,
                )
                if bulge is not None:
                    partial["mask"] = {
                        "type": "bulged_box",
                        "outer_half_width": bulge[0],
                        "inner_half_width": bulge[1],
                        "inner_bottom": bulge[2],
                        "inner_top": bulge[3],
                    }
                data["results"][key] = partial
                write_json_atomic(args.out, data)

                def save_orbit_checkpoint(orbit_record):
                    partial_by_orbit[orbit_record["root_orbit"]] = orbit_record
                    partial["orbits"] = [
                        partial_by_orbit[orbit]
                        for orbit in sorted(partial_by_orbit)
                    ]
                    data["results"][key] = partial
                    write_json_atomic(args.out, data)
                    write_json_atomic(progress_json, {
                        "method": "site-finite-box-progress-v2",
                        "job": key,
                        "completed_orbits": sorted(partial_by_orbit),
                        "total_orbits": cell[0],
                        "complete": False,
                    })

                if progress:
                    Path(progress).write_text(
                        f"{index}/{len(jobs)} {key}: "
                        f"{len(partial_by_orbit)}/{cell[0]} orbits",
                        encoding="utf-8")
                record = exit_test(cell, job[2], job[3], job[4], p, q,
                                   args.max_states, backend=backend,
                                   planar=args.planar_frontier,
                                   workers=args.workers,
                                   completed_records=partial["orbits"],
                                   checkpoint_dir=checkpoint_dir,
                                   checkpoint_prefix=prefix,
                                   on_record=save_orbit_checkpoint,
                                   bulge=bulge, aligned=args.aligned)
                record["rate_scale"] = rate_scale
                record["rate_candidate"] *= rate_scale
                record["rate_exact"] = f"{rate_scale}*log({q})"
        except (StateLimit, Preempted):
            raise
        data["results"][key] = record
        write_json_atomic(args.out, data)
        write_json_atomic(progress_json, {
            "method": "site-finite-box-progress-v2",
            "job": key,
            "completed_orbits": (
                [item["root_orbit"] for item in record.get("orbits", [])]
                if job[1] == "exit" else []),
            "total_orbits": cell[0] if job[1] == "exit" else 0,
            "complete": True,
        })
        print(key, json.dumps(record), flush=True)
        if progress:
            Path(progress).write_text(f"{index}/{len(jobs)} site finite-box certificates",
                                      encoding="utf-8")


if __name__ == "__main__":
    main()
