"""Unpruned site survival on a transverse quotient with a height-preserving lift.

The reference graph is always the plane modulo W*A, never a quotient in
the longitudinal direction. See reports/site_crossover_certificate.md.
"""
import argparse
import base64
import ctypes as ct
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

import numpy as np

from bond_cylinder import CylinderStrip
from site_strip_certify import (adjacency, clique_positions, honeycomb,
                                triangular_primitive, write_json_atomic)


METHOD = "site-transverse-cover-v1"
CLIQUE_LAYOUT = "future-cliques-v1"
GRAPH_LAYOUT = "future-graph-v1"


def graph_geometry(family, width, cell):
    """Future vertices ordered by their introduction time in the quotient.

    Use the flat triangular cut or interleave the two honeycomb orbits.
    A phase stores the size of the current boundary, the images of the
    surviving vertices, neighbours of the entering vertex, and the physical
    edges within the next boundary. The latter need not be stored in a state.
    """
    order = [(o, x) for x in range(width) for o in range(cell[0])]
    rank = {v: i for i, v in enumerate(order)}
    period = len(order)
    nbr = adjacency(cell)
    forward = []
    for i, (o, x) in enumerate(order):
        gaps = {rank[b, (x+dx) % width] + dy*period-i for b, dx, dy in nbr[o]}
        forward.append(sorted(d for d in gaps if d > 0))
    span = max(max(row, default=0) for row in forward)

    def frontier(i):
        return sorted({j+d for j in range(i-span, i)
                       for d in forward[j % period] if j+d >= i})

    initial = frontier(0)
    steps = []
    for i in range(period):
        old, new = frontier(i), frontier(i+1)
        if not old or old[0] != i or len(old) > 24:
            raise ValueError("unsupported future boundary")
        if set(new) != set(old[1:]) | {i+d for d in forward[i]}:
            raise ValueError("invalid future boundary transition")
        image = [new.index(t) for t in old[1:]]
        adjacent = sum(1 << new.index(i+d) for d in forward[i])
        physical = [sum(1 << k for k, t in enumerate(new) if t-v in forward[v % period])
                    for v in new]
        steps.append([len(old), len(new), image, adjacent, physical])
    if frontier(period) != [t+period for t in initial]:
        raise ValueError("future boundary does not close")
    return initial, steps


def clique_geometry(family, width, cell):
    """Use an interleaved H row or a sloping T cut on the same quotient."""
    nbr = adjacency(cell)

    def neighbours(v):
        o, x, y = v
        return {(b, (x+dx) % width, y+dy) for b, dx, dy in nbr[o]}

    # Each period adds exactly one translate of every (orbit, column).
    # For T, x+y is constant along the sweep except for the seam.
    heights = [-x if family == "T" else 0 for x in range(width)]
    order = [(o, x, heights[x]) for x in range(width) for o in range(cell[0])]
    if family == "T":
        order.reverse()
    done = set()

    def processed(v):
        return v[2] < heights[v[1]] or v in done

    def future(v):
        return {u for u in neighbours(v) if not processed(u)}

    jump = max(abs(dy) for edges in nbr for _, _, dy in edges)
    initial = [(o, x, y) for o, x, _ in order
               for y in range(min(heights)-jump, heights[x]) if future((o, x, y))]
    finish = [(o, x, y+1) for o, x, y in initial]
    frontier = initial
    steps = []
    for v in order:
        if len(frontier) >= 25:
            raise ValueError("frontier too wide for the packed cover compiler")
        past = neighbours(v) - future(v)
        if not past <= set(frontier):
            raise ValueError("missing quotient neighbour")
        incoming = [i for i, u in enumerate(frontier) if u in past]
        done.add(v)
        extended = frontier + [v]
        retained = [u for u in extended if future(u)]
        if v == order[-1]:
            if set(retained) != set(finish):
                raise ValueError("sloping quotient sweep does not close")
            retained = finish
        keep = [extended.index(u) for u in retained]
        mask = clique_positions(retained, future, neighbours)
        steps.append([len(frontier), incoming, keep, mask])
        frontier = retained
    return initial, steps


def geometry(family, width, *, cliques=False, graph=False):
    if family not in ("H", "T") or type(width) is not int or width < 2:
        raise ValueError("invalid transverse quotient")
    cell = honeycomb() if family == "H" else triangular_primitive()
    if graph:
        if cliques or width > (12 if family == "T" else 21):
            raise ValueError("invalid future graph layout or width")
        initial, steps = graph_geometry(family, width, cell)
        scale = 1 if family == "H" else 3
        spec = dict(method=METHOD, family=family, width=width, cell=cell,
                    initial=initial, steps=steps, scale=scale, layout=GRAPH_LAYOUT)
        return steps, scale, hashlib.sha256(json.dumps(spec).encode()).hexdigest()
    if cliques:
        if width * cell[0] > 48 or (family == "T" and width > 12):
            raise ValueError("quotient too wide for the packed cover compiler")
        initial, steps = clique_geometry(family, width, cell)
        scale = 1 if family == "H" else 3
        spec = dict(method=METHOD, family=family, width=width, cell=cell,
                    initial=initial, steps=steps, scale=scale, layout=CLIQUE_LAYOUT)
        return steps, scale, hashlib.sha256(json.dumps(spec).encode()).hexdigest()
    strip = CylinderStrip(cell, width)
    if strip.max_frontier > 25:
        raise ValueError("frontier too wide for the packed cover compiler")
    # CylinderStrip orders vertices by orbit and transverse cell. Every
    # incoming edge joins the new vertex to the preceding frontier.
    steps = []
    length = len(strip.initial)
    for op, args in strip.operations:
        if op == "add":
            steps.append([length, [], list(range(length + 1))])
            length += 1
        elif op == "bond" and args[1] == length - 1:
            steps[-1][1].append(args[0])
        elif op == "keep":
            steps[-1][2] = list(args)
            length = len(args)
        else:
            raise ValueError("unexpected quotient operation")
    if length != len(strip.initial) or len(steps) != strip.period:
        raise ValueError("quotient sweep does not close")
    scale = 1 if family == "H" else 3
    spec = dict(method=METHOD, family=family, width=width, cell=cell,
                initial=strip.initial, steps=steps, scale=scale)
    fingerprint = hashlib.sha256(json.dumps(spec).encode()).hexdigest()
    return steps, scale, fingerprint


def compile_tables(steps, fingerprint, backend, directory, cap, *, mapped=False,
                   release_scratch=False):
    """Fill all reachable phases of the cyclic transfer, with atomic resume."""
    if not 1 <= cap < 2**31-1:
        raise ValueError("invalid state cap")
    directory.mkdir(exist_ok=True, parents=True)
    source = Path(__file__).with_suffix(".cpp").read_bytes().replace(b"\r\n", b"\n")
    graph = len(steps[0]) == 5
    if graph:
        source += Path(__file__).with_name("site_cover_graph.hpp").read_bytes().replace(b"\r\n", b"\n")
    version = hashlib.sha256(source).hexdigest()[:16]
    path = directory / f"{fingerprint[:24]}.{version}.tables"
    if not path.exists():
        lines = [[len(steps), cap]]
        cliques = len(steps[0]) == 4
        if graph:
            for n, m, image, adjacent, physical in steps:
                lines.append([n, m, *image, adjacent, *physical])
        else:
            for n, incoming, keep, *mask in steps:
                if len(mask) != int(cliques):
                    raise ValueError("mixed cover layouts")
                lines.append([n, len(incoming), *incoming, len(keep), *keep, *mask])
        payload = "\n".join(" ".join(map(str, row)) for row in lines)
        cmd = [str(backend.resolve()), str(path)]
        if cliques:
            cmd.append("--cliques")
        if graph:
            cmd.append("--graph")
        subprocess.run(cmd, input=payload, text=True, check=True)
    tables = []
    with path.open("rb") as f:
        total = 0
        for _ in steps:
            n, = np.fromfile(f, dtype="<u4", count=1)
            total += int(n)
            if not n or total > cap:
                raise ValueError("invalid or oversized cover table")
            if mapped:
                table = np.memmap(path, mode="r", dtype="<i4", offset=f.tell(), shape=(int(n), 2))
                f.seek(8*int(n), 1)
            else:
                table = np.fromfile(f, dtype="<i4", count=2*int(n)).reshape(int(n), 2)
            tables.append(table)
        if f.read(1):
            raise ValueError("unexpected cover table data")
    for i, table in enumerate(tables):
        if table.min() < -1 or table.max() >= len(tables[(i+1) % len(tables)]):
            raise ValueError("invalid cover transition")
    if graph and release_scratch:
        # A complete immutable table now replaces these append checkpoints.
        work = path.with_suffix(".tables.build")
        (work/"prefix").unlink(missing_ok=True)
        for i in range(len(steps)):
            for suffix in ("keys", "edges"):
                (work/f"{i}.{suffix}").unlink(missing_ok=True)
    return tables


def backward(tables, vector, p, *, direction=None):
    """Apply the transpose. The extra zero at index -1 represents death."""
    closed, opened = float(1-p), float(p)
    if direction is not None:
        closed = math.nextafter(closed, direction)
        opened = math.nextafter(opened, direction)
    for table in reversed(tables):
        padded = np.append(vector, 0.0)
        left = closed * padded[table[:, 0]]
        right = opened * padded[table[:, 1]]
        if direction is None:
            vector = left + right
        else:
            np.nextafter(left, direction, out=left)
            np.nextafter(right, direction, out=right)
            vector = np.nextafter(left + right, direction)
    return vector


def enclose(tables, vector, p):
    """Collatz bounds for Mᵀ, evaluating every operation outwards."""
    if (vector.shape != (len(tables[0]),) or not np.isfinite(vector).all()
            or vector.min() <= 0 or not isinstance(p, Fraction) or not 0 < p < 1):
        raise ValueError("invalid cover test vector or exact occupation")
    lo = backward(tables, vector, p, direction=0.0)
    hi = backward(tables, vector, p, direction=math.inf)
    a = math.nextafter(float(np.min(lo / vector)), 0.0)
    b = math.nextafter(float(np.max(hi / vector)), math.inf)
    if not 0 < a <= b < 1:
        raise ArithmeticError("invalid cover spectral bounds")
    return a, b


class SurvivalStep:
    """Two reusable work arrays for the optional native vector search."""

    def __init__(self, tables, library):
        self.tables = tables
        self.step = ct.CDLL(str(library.resolve())).site_survival_step
        ptr, u = ct.c_void_p, ct.c_uint32
        self.step.argtypes = [ptr, u, ptr, u, ptr, ct.c_double, ct.c_double]
        self.step.restype = ct.c_int
        if not all(t.dtype == np.int32 and 0 < len(t) < 2**31 and t.shape == (len(t), 2)
                   and t.flags.c_contiguous and t.flags.aligned for t in tables):
            raise ValueError("need contiguous pairs of 32-bit indices")
        self.work = np.empty((2, max(map(len, tables))+1), dtype=np.float64)
        self.work[:, 0] = 0.

    def __call__(self, vector, p):
        if vector.shape != (len(self.tables[0]),):
            raise ValueError("wrong survival vector length")
        closed, opened = float(1-p), float(p)
        src, dst = self.work
        size = len(vector)
        src[1:1+size] = vector
        for table in reversed(self.tables):
            if self.step(table.ctypes.data, len(table), src.ctypes.data, size,
                         dst[1:].ctypes.data, closed, opened):
                raise ValueError("invalid native survival transition")
            size = len(table)
            src, dst = dst, src
        # The caller compares this result with the old vector. Do not
        # expose either buffer to a later iteration.
        return src[1:1+size].copy()


def positive_vector(tables, p, checkpoint, *, apply=None, initial=None):
    # The iteration is a search for a convenient vector. Only enclose()
    # contributes to the proof. Store a restart point every eight periods.
    v, count = initial, 0
    if checkpoint.is_file():
        with np.load(checkpoint, allow_pickle=False) as saved:
            v, count = saved["v"], int(saved["count"])
    if v is None:
        v = np.ones(len(tables[0]))
    if (v.shape != (len(tables[0]),) or v.dtype != np.float64 or not np.isfinite(v).all()
            or v.min() <= 0 or not 0 <= count <= 96):
        raise ValueError("invalid survival iteration seed")
    stop = os.getenv("RMQ_STOP_FILE")
    progress = os.getenv("RMQ_PROGRESS_FILE")
    while count < 96:
        w = backward(tables, v, p) if apply is None else apply(v, p)
        count += 1
        ratio = w / v
        if float(np.ptp(ratio)) < 1e-9:
            break
        v = w / w.max()
        halt = stop and Path(stop).exists()
        if count % 8 == 0 or halt:
            tmp = checkpoint.with_suffix(".tmp")
            with tmp.open("wb") as f:
                np.savez(f, v=v, count=count)
            tmp.replace(checkpoint)
            if progress:
                Path(progress).write_text(f"{count}/96 survival iteration", encoding="utf8")
            if halt:
                raise InterruptedError("resource manager stop")
    return v


def checked_cover(path, *, tables=None, expected_width=None, primitive_bounds=None, vectors=None,
                  intervals=None):
    """Check the geometry, units and exact endpoint; optionally replay Mᵀ."""
    d = json.loads(path.read_bytes())
    family, width = d["family"], d["width"]
    if "layout" in d and d["layout"] not in (CLIQUE_LAYOUT, GRAPH_LAYOUT):
        raise ValueError("invalid quotient layout")
    steps, scale, fingerprint = geometry(family, width, cliques=d.get("layout") == CLIQUE_LAYOUT,
                                         graph=d.get("layout") == GRAPH_LAYOUT)
    p = Fraction(d["p"])
    if (d.get("method") != METHOD or d.get("mode") != "site"
            or (expected_width is not None and width != expected_width)
            or d.get("topology") != "quotient-by-WA"
            or d.get("frontier_pruning") != "none"
            or d.get("operator") != "transpose-wired-survival"
            or d.get("geometry_sha256") != fingerprint
            or d.get("macroscopic_B_per_period") != str(Fraction(1, scale))
            or d.get("period_sites") != len(steps)
            or any(type(d.get(k)) is not int for k in ("states", "total_states", "max_states"))
            or not 0 < d["states"] <= d["total_states"] <= d["max_states"] < 2**31-1
            or d["total_states"] < d["states"] + len(steps)-1
            or not 0 < p < 1 or str(p) != d["p"]):
        raise ValueError(f"incompatible transverse quotient in {path}")
    a, b = (float.fromhex(d[f"rho_{k}_hex"]) for k in ("lower", "upper"))
    if not 0 < a <= b < 1 or (a, b) != (d["rho_lower"], d["rho_upper"]):
        raise ValueError("invalid binary quotient interval")
    if "layout" in d:
        if "vector_hex" in d or not isinstance(d.get("vector_f64le_base64"), str):
            raise ValueError("missing or ambiguous binary quotient vector")
        raw = base64.b64decode(d["vector_f64le_base64"], validate=True)
        v = np.frombuffer(raw, dtype="<f8")
    else:
        v = np.fromiter(map(float.fromhex, d["vector_hex"]), dtype=float)
    if (not len(v) or len(v) != d["states"] or not np.isfinite(v).all()
            or v.min() <= 0 or (v.min(), v.max()) != (d["vector_min"], d["vector_max"])):
        raise ValueError("invalid quotient test vector")
    if tables is not None and (len(tables) != len(steps)
                              or sum(map(len, tables)) != d["total_states"]
                              or enclose(tables, v, p) != (a, b)):
        raise ValueError("quotient interval replay mismatch")
    if primitive_bounds is not None:
        primitive_bounds[path] = len(steps), Fraction.from_float(a)
    if intervals is not None:
        intervals[path] = (family, fingerprint, p, len(steps), Fraction.from_float(a),
                           Fraction.from_float(b))
    if vectors is not None:
        vectors[path] = v, {k: value for k, value in d.items()
                            if k not in ("vector_hex", "vector_f64le_base64")}
    return family, p, Fraction.from_float(a)**scale


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=("H", "T"))
    parser.add_argument("width", type=int)
    parser.add_argument("occupations", type=Fraction, nargs="+")
    parser.add_argument("--max-states", type=int, required=True)
    parser.add_argument("--backend", type=Path, required=True)
    parser.add_argument("--apply-lib", type=Path,
                        help="optional shared library for test-vector search only; warm-start each occupation")
    parser.add_argument("--release-scratch", action="store_true",
                        help="release the graph build prefixes after validating the final table")
    layouts = parser.add_mutually_exclusive_group()
    layouts.add_argument("--cliques", action="store_true",
                         help="merge equivalent states using the unprocessed graph")
    layouts.add_argument("--graph", action="store_true",
                         help="eliminate processed vertices into edges between future sites")
    parser.add_argument("--out", type=Path, required=True, help="output file prefix")
    args = parser.parse_args()
    if any(not 0 < p < 1 for p in args.occupations):
        parser.error("occupations must be strictly between zero and one")
    steps, scale, fingerprint = geometry(args.family, args.width, cliques=args.cliques,
                                         graph=args.graph)
    directory = args.out.parent / "cache"
    tables = compile_tables(steps, fingerprint, args.backend, directory, args.max_states,
                            mapped=args.graph, release_scratch=args.release_scratch)
    initial = None
    for p in args.occupations:
        name = f"{args.out.stem}_{p.numerator}_{p.denominator}"
        out = args.out.with_name(name + ".json")
        if not out.exists():
            suffix = ".native" if args.apply_lib else ""
            ckpt = directory / f"{name}.{fingerprint[:24]}{suffix}.npz"
            apply = SurvivalStep(tables, args.apply_lib) if args.apply_lib else None
            v = positive_vector(tables, p, ckpt, apply=apply, initial=initial)
            del apply
            initial = None
            # Always enclose and replay with the original outward operations.
            a, b = enclose(tables, v, p)
            record = dict(
                method=METHOD, family=args.family, mode="site", p=str(p), width=args.width,
                topology="quotient-by-WA", frontier_pruning="none",
                operator="transpose-wired-survival", geometry_sha256=fingerprint,
                macroscopic_B_per_period=str(Fraction(1, scale)), period_sites=len(steps),
                max_states=args.max_states, states=len(v), total_states=sum(map(len, tables)),
                rho_lower=a, rho_upper=b, rho_lower_hex=a.hex(), rho_upper_hex=b.hex(),
                vector_min=float(v.min()), vector_max=float(v.max()))
            if args.cliques or args.graph:
                record["layout"] = GRAPH_LAYOUT if args.graph else CLIQUE_LAYOUT
                record["vector_f64le_base64"] = base64.b64encode(
                    np.ascontiguousarray(v, dtype="<f8")).decode("ascii")
            else:
                record["vector_hex"] = [value.hex() for value in v]
            write_json_atomic(out, record)
            del record, v
        vectors = {} if args.apply_lib else None
        family, occupation, rho = checked_cover(out, tables=tables, expected_width=args.width,
                                                 vectors=vectors)
        if vectors is not None:
            initial, _ = vectors.pop(out)
        if family != args.family or occupation != p:
            raise ValueError("output belongs to a different quotient calculation")
        print(out.name, "replayed", "states", len(tables[0]), "total", sum(map(len, tables)),
              "macroscopic tau upper", -math.log(float(rho)), flush=True)


if __name__ == "__main__":
    main()
