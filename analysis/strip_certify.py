"""Certified plane decay bounds from finite honeycomb boxes.

X = 6*x + 3*y, Y = 3*y in the coordinates of paper/rare_corridors.md.
All probability bounds use integer arithmetic with outward rounding.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import struct
import subprocess

from bond_cylinder import canonical, merge


STEPS = {
    "H": ((0, 2), (3, -1), (-3, -1)),
    "dual": ((2, 0), (-1, 1), (-1, -1)),
}
ROOT = (0, 0)
SCALE = 1 << 96


class StateLimit(Exception):
    pass


class Preempted(Exception):
    pass


def box_graph(family, width, bottom, top, orbit=1, forbidden=None):
    """Return the root component of the deterministic box and its exit bonds."""
    colour = {ROOT: orbit}
    pending = [ROOT]
    edges, exits = [], defaultdict(list)
    for u in pending:
        sign = colour[u]
        for dx, dy in STEPS[family]:
            v = u[0] + sign * dx, u[1] + sign * dy
            if v == forbidden:
                continue
            if abs(v[0]) > width or not bottom <= v[1] <= top:
                exits[u].append(v)
                continue
            if v not in colour:
                colour[v] = -sign
                pending.append(v)
            if u < v:
                edges.append((u, v))
    return pending, edges, exits


def sweep_size(vertices, edges, axis):
    index = {v: i for i, v in enumerate(sorted(vertices, key=lambda v: (v[axis], v[1 - axis])))}
    last = list(range(len(vertices)))
    for u, v in edges:
        left, right = sorted((index[u], index[v]))
        last[left] = max(last[left], right)
    changes = [0] * (len(vertices) + 1)
    for i, end in enumerate(last):
        changes[i + 1] += 1
        changes[end + 1] -= 1
    live = peak = 0
    for change in changes:
        live += change
        peak = max(peak, live)
    return peak


def describe_sweep(vertices, edges, sweep):
    if sweep is None:
        sweep = min((0, 1), key=lambda axis: sweep_size(vertices, edges, axis))
    order = sorted(vertices, key=lambda v: (v[sweep], v[1 - sweep]))
    index = {v: i for i, v in enumerate(order)}
    last = index.copy()
    incoming = defaultdict(list)
    for u, v in edges:
        if index[u] > index[v]:
            u, v = v, u
        incoming[v].append(u)
        last[u] = max(last[u], index[v])

    active = []
    for i, v in enumerate(order):
        added = len(active) + 2
        bonds = [active.index(u) + 2 for u in incoming[v]]
        active.append(v)
        keep = [j + 2 for j, u in enumerate(active) if last[u] > i]
        yield v, added, bonds, keep
        active = [active[j - 2] for j in keep]


def float_bits(value, upper):
    rounded = float(value)
    if upper and rounded < value:
        rounded = math.nextafter(rounded, math.inf)
    elif not upper and rounded > value:
        rounded = math.nextafter(rounded, 0)
    return struct.unpack("<Q", struct.pack("<d", rounded))[0]


def packed_sum(steps, weights, p, *, upper, max_states, backend, prune, moments):
    mode = 2 if moments and upper else int(upper)
    header = [mode, float_bits(p, upper), float_bits(1 - p, upper),
              float_bits(prune, True), len(steps), max_states]
    rows = [header]
    for v, _, bonds, keep in steps:
        rows.append([int(v == ROOT), float_bits(weights.get(v, 0), upper),
                     len(bonds), *bonds, len(keep) + 2, 0, 1, *keep])
    payload = "\n".join(" ".join(map(str, row)) for row in rows)
    process = subprocess.run([str(backend.resolve())], input=payload, text=True, capture_output=True)
    if process.returncode == 1:
        raise StateLimit(process.stderr.strip() or "packed frontier width")
    if process.returncode == 2:
        raise Preempted
    process.check_returncode()
    bits, peak = map(int, process.stdout.split())
    bound = struct.unpack("<d", struct.pack("<Q", bits))[0]
    num, den = bound.as_integer_ratio()
    return (num * SCALE + (den - 1 if upper else 0)) // den, peak


def connection_sum(vertices, edges, weights, p, *, upper, max_states, sweep=None,
                   backend=None, prune=0, moments=False):
    """Bound sum_v weights[v] P(root is connected to v).

    Two permanent labels represent the root and a terminal. A weighted branch
    has placed one terminal bond; a branch with no terminal bond may place one
    at the current vertex. Once the two labels meet, add the branch weight:
    the unopened bonds integrate to one.
    """
    steps = list(describe_sweep(vertices, edges, sweep))
    if backend:
        return packed_sum(steps, weights, p, upper=upper, max_states=max_states,
                          backend=backend, prune=prune, moments=moments)
    stop = os.environ.get("RMQ_STOP_FILE")
    p_num, denom = p.numerator, p.denominator
    add_rounding = int(upper)
    values = {(0, 1): SCALE}
    answer = 0
    peak = 1
    root_seen = False
    for v, added, bonds, keep in steps:
        if stop and Path(stop).exists():
            raise Preempted
        values = {state + (max(state) + 1,): mass for state, mass in values.items()}
        for old in bonds:
            following = defaultdict(int)
            for state, mass in values.items():
                if state[old] == state[added]:
                    following[state] += mass
                    continue
                closed = (mass * (denom - p_num) + add_rounding * (denom - 1)) // denom
                opened = (mass * p_num + add_rounding * (denom - 1)) // denom
                if closed:
                    following[state] += closed
                if opened:
                    target = merge(state, old, added)
                    if target[0] == target[1]:
                        answer += opened
                    else:
                        following[target] += opened
            values = following
            peak = max(peak, len(values))
            if peak > max_states:
                raise StateLimit(peak)

        if v == ROOT:
            root_seen = True
            following = defaultdict(int)
            for state, mass in values.items():
                target = merge(state, 0, added)
                if target[0] == target[1]:
                    answer += mass
                else:
                    following[target] += mass
            values = following

        if v in weights:
            num, den = weights[v].as_integer_ratio()
            following = defaultdict(int)
            for state, mass in values.items():
                if 1 in state[2:]:
                    continue
                selected = (mass * num + add_rounding * (den - 1)) // den
                if selected:
                    target = merge(state, 1, added)
                    if target[0] == target[1]:
                        answer += selected
                    else:
                        following[target] += selected
            for state, mass in following.items():
                values[state] = values.get(state, 0) + mass
            peak = max(peak, len(values))
            if peak > max_states:
                raise StateLimit(peak)

        if len(keep) < added - 1:
            following = defaultdict(int)
            for state, mass in values.items():
                live = tuple(state[j] for j in keep)
                if root_seen and 0 not in live:
                    continue
                if 1 in state[2:] and 1 not in live:
                    continue
                following[canonical((0, 1) + live)] += mass
            values = following
    return answer, peak


def exit_test(family, width, bottom, top, p, q, max_states, backend=None, prune=0, moments=False):
    """Use signed q**Y tilt and separate bounds on both root orbits."""
    results = []
    # Reflection in Y=0 fixes each dual orbit. Point inversion exchanges them.
    for orbit in (1, -1) if family == "H" else (1,):
        vertices, edges, exits = box_graph(family, width, bottom, top, orbit)
        weights = {u: p * sum(q ** v[1] for v in ends) for u, ends in exits.items()}
        bound, peak = connection_sum(vertices, edges, weights, p, upper=True, max_states=max_states,
                                     backend=backend, prune=prune, moments=moments)
        results.append(dict(orbit=orbit, weight_upper_num=bound, vertices=len(vertices),
                            bonds=len(edges), peak=peak))
    return dict(scale=SCALE, orbits=results, verified=all(r["weight_upper_num"] < SCALE for r in results),
                rate_candidate=3 * math.log(float(q)))


def entry_class(family, orbit, direction):
    # Reflection in X=0 preserves the tilt. For H it exchanges the two
    # oblique directions; for the dual it also exchanges the two orbits.
    if family == "H":
        return orbit, min(direction, 1)
    return (1, direction) if orbit == 1 else (1, (0, 2, 1)[direction])


def oriented_exit_rows(family, width, bottom, top, p, q, profile, max_states,
                       backend, prune, moments):
    targets = {}
    for orbit in (1, -1):
        for i, (dx, dy) in enumerate(STEPS[family]):
            targets[orbit * dx, orbit * dy] = entry_class(family, -orbit, i)
    results = []
    for entry, scale in profile.items():
        orbit, direction = entry
        dx, dy = STEPS[family][direction]
        vertices, edges, exits = box_graph(family, width, bottom, top, orbit,
                                          forbidden=(orbit * dx, orbit * dy))
        weights = {
            u: p * sum(q ** v[1] * profile[targets[v[0] - u[0], v[1] - u[1]]] / scale
                       for v in ends)
            for u, ends in exits.items()
        }
        upper, peak = connection_sum(vertices, edges, weights, p, upper=True,
                                     max_states=max_states, backend=backend, prune=prune,
                                     moments=moments)
        results.append(dict(orbit=orbit, predecessor=direction, weight_upper_num=upper,
                            vertices=len(vertices), bonds=len(edges), peak=peak))
    return results


def oriented_exit_test(family, width, bottom, top, p, q, max_states, backend, prune, moments):
    classes = sorted({entry_class(family, orbit, i) for orbit in (1, -1) for i in range(3)})
    profile = dict.fromkeys(classes, 1)
    # A cheap heuristic selects positive rational row weights. Only the
    # subsequent comparison on the requested box is used as a certificate.
    pilot_width = 15 if family == "H" else 9
    pilot = oriented_exit_rows(family, pilot_width, -5, 10, p, q, profile,
                               max_states, backend, 0, moments)
    profile = {key: max(1, 1000 * row["weight_upper_num"] // SCALE)
               for key, row in zip(classes, pilot)}
    orbits = oriented_exit_rows(family, width, bottom, top, p, q, profile,
                                max_states, backend, prune, moments)
    return dict(scale=SCALE, orbits=orbits, entry_weights=list(profile.values()),
                verified=all(row["weight_upper_num"] < SCALE for row in orbits),
                rate_candidate=3 * math.log(float(q)))


def point_test(family, width, length, p, max_states, backend=None, prune=0):
    """Lower-bound a displacement probability; its rate bounds the plane rate above."""
    vertices, edges, _ = box_graph(family, width, -2, length + 2)
    target = (0, length)
    if target not in vertices:
        raise ValueError("target must lie in the box and on the root orbit")
    bound, peak = connection_sum(vertices, edges, {target: Fraction(1)}, p,
                                 upper=False, max_states=max_states, backend=backend, prune=prune)
    return dict(probability_lower_num=bound, scale=SCALE, displacement_Y=length,
                vertices=len(vertices), bonds=len(edges), peak=peak,
                rate_display=-3 * math.log(bound / SCALE) / length if bound else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=tuple(STEPS))
    parser.add_argument("--p", type=Fraction, action="append", required=True,
                        help="primal mosaic p; the dual is evaluated at 1-p")
    parser.add_argument("--exit", type=int, nargs=3, action="append", default=[],
                        metavar=("HALF_WIDTH", "BACK", "FORWARD"))
    parser.add_argument("--q", type=Fraction, action="append", default=[],
                        help="each candidate proves tau >= 3 log(q) if its exit test passes")
    parser.add_argument("--point", type=int, nargs=2, action="append", default=[],
                        metavar=("HALF_WIDTH", "LENGTH"))
    parser.add_argument("--max-states", type=int, default=500_000)
    parser.add_argument("--backend", type=Path, help="compiled strip_frontier executable")
    parser.add_argument("--prune", type=Fraction, default=0,
                        help="discard tiny exit states and add a rigorous allowance for their mass")
    parser.add_argument("--moments", action="store_true",
                        help="use a single root mark and propagate component reward moments")
    parser.add_argument("--exit-predecessor", action="store_true",
                        help="track the incoming bond and forbid revisiting the preceding vertex")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not all(0 < p < 1 for p in args.p) or not all(q > 1 for q in args.q):
        parser.error("require 0 < p < 1 and q > 1")
    if (bool(args.exit) != bool(args.q)) or not (args.exit or args.point):
        parser.error("provide --point or both --exit and --q")
    if any(min(shape) < 1 for shape in args.exit + args.point) or args.max_states < 1:
        parser.error("dimensions and max states must be positive")
    if args.prune < 0 or (args.prune and not args.backend):
        parser.error("--prune requires --backend and must be nonnegative")
    if args.moments and not args.backend:
        parser.error("--moments requires --backend")
    if args.backend and not args.backend.is_file():
        parser.error(f"backend does not exist: {args.backend}")
    period = 6 if args.family == "H" else 2
    if any(length % period for _, length in args.point):
        parser.error(f"point lengths must be multiples of {period} in Y")

    jobs = [(p, "point", width, length) for width, length in args.point for p in args.p]
    jobs += [(p, "exit", width, back, forward, q)
             for width, back, forward in args.exit for p in args.p for q in args.q]
    data = dict(method="finite-box-weighted-exits-v1", family=args.family, results={})
    if args.out.exists():
        existing = json.loads(args.out.read_text(encoding="utf-8"))
        if any(existing.get(key) != data[key] for key in ("method", "family")):
            parser.error("checkpoint belongs to another method or family")
        data = existing
    args.out.parent.mkdir(parents=True, exist_ok=True)
    progress = os.environ.get("RMQ_PROGRESS_FILE")
    done = 0
    for mosaic_p, kind, *parameters in jobs:
        key_parts = [mosaic_p, kind, *parameters]
        if kind == "exit" and args.exit_predecessor:
            key_parts.insert(-1, "predecessor")
        key = " ".join(map(str, key_parts))
        if key not in data["results"]:
            p = mosaic_p if args.family == "H" else 1 - mosaic_p
            print(f"{args.family}: {key}", flush=True)
            try:
                if kind == "point":
                    width, length = parameters
                    record = point_test(args.family, width, length, p, args.max_states, args.backend)
                else:
                    width, back, forward, q = parameters
                    evaluate = oriented_exit_test if args.exit_predecessor else exit_test
                    record = evaluate(args.family, width, -back, forward, p, q,
                                      args.max_states, args.backend, args.prune, args.moments)
            except StateLimit as error:
                print(f"value not evaluated: exceeded {args.max_states:,} states ({error})",
                      flush=True)
            except Preempted:
                return
            else:
                data["results"][key] = record
                tmp = args.out.with_suffix(args.out.suffix + ".tmp")
                tmp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
                tmp.replace(args.out)
                print(json.dumps(record), flush=True)
        done += 1
        if progress:
            Path(progress).write_text(f"{done}/{len(jobs)} finite boxes {args.family}", encoding="utf-8")


if __name__ == "__main__":
    main()
