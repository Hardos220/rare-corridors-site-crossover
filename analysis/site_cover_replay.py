"""Check a quotient table from the wired state and replay it with integers.

The input tables may come from a producer's cache or a fresh compilation.
Their transitions are checked by propagating a second encoding of the
connectivity partition. No assumption of uniqueness of the state IDs is
needed. The integer replay uses both directed divisions for every site.
"""
import argparse
import ctypes as ct
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import struct

import numpy as np

from site_cover import CLIQUE_LAYOUT, GRAPH_LAYOUT, checked_cover, geometry
from site_strip_certify import write_json_atomic


GRID = 1 << 62


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load_backend(path):
    lib = ct.CDLL(str(path.resolve()))
    ptr, u, w = ct.c_void_p, ct.c_uint32, ct.c_uint64
    lib.check_edges.argtypes = [ptr, ptr, u, ptr, u, u, ptr]
    lib.check_edges.restype = ct.c_int64
    lib.check_future.argtypes = lib.check_edges.argtypes
    lib.check_future.restype = ct.c_int64
    if hasattr(lib, "check_future_wide"):
        lib.check_future_wide.argtypes = lib.check_edges.argtypes
        lib.check_future_wide.restype = ct.c_int64
    lib.integer_phase.argtypes = [ptr, u, ptr, u, ptr, w, w]
    lib.integer_phase.restype = ct.c_int
    return lib


def independent_geometry(family, width, cliques, graph=False):
    """Build the incidence sets directly from the two plane lattices."""
    def neighbours(v):
        o, x, y = v
        if family == "H":
            d = 2*o-1
            return {(1-o, x, y), (1-o, (x+d) % width, y), (1-o, x, y+d)}
        return {(0, (x+i) % width, y+j) for i, j in
                ((0, 1), (0, -1), (1, -1), (-1, 1), (1, -2), (-1, 2))}

    def level(v):
        return v[2] + (v[1] if cliques and family == "T" else 0)

    orbits = range(2 if family == "H" else 1)
    if graph:
        # Derive the boundary from unprocessed vertices with at least one
        # processed neighbour, using explicit lattice coordinates.
        def boundary(time):
            def past(u):
                o, x, y = u
                return (y*width+x)*len(orbits)+o < time
            sites = [(o,x,y) for y in range(4) for x in range(width) for o in orbits]
            return [u for u in sites if not past(u) and any(map(past, neighbours(u)))]

        old, steps = boundary(0), []
        for i in range(width*len(orbits)):
            new = boundary(i+1)
            v = old[0]
            image = [new.index(u) for u in old[1:]]
            adjacent = sum(1 << j for j, u in enumerate(new) if v in neighbours(u))
            physical = [sum(1 << j for j in range(i+1, len(new)) if u in neighbours(new[j]))
                        for i, u in enumerate(new)]
            steps.append([len(old), len(new), image, adjacent, physical])
            old = new
        return steps
    order = [(o, x, -x if family == "T" and cliques else 0)
             for o in orbits for x in range(width)]
    if cliques:
        order.sort(key=lambda v: (v[1], v[0]), reverse=family == "T")
    added = set()

    def future(v):
        return {w for w in neighbours(v) if level(w) >= 0 and w not in added}

    start = [(o, x, y) for o, x, h in order for y in range(-width-2, h)
             if future((o, x, y))]
    if not cliques:
        start.sort(key=lambda v: (v[2], v[0], v[1]))
    end = [(o, x, y+1) for o, x, y in start]
    cut, steps = start, []
    for v in order:
        past = neighbours(v) - future(v)
        incoming = sorted(cut.index(w) for w in past)
        added.add(v)
        new = cut + [v]
        rest = [w for w in new if future(w)]
        if v == order[-1]:
            if set(rest) != set(end):
                raise ValueError("incomplete quotient period")
            rest = end
        mask = 0
        if cliques:
            for i, u in enumerate(rest):
                if all(b in neighbours(a) for a in future(u) for b in future(u) if a != b):
                    mask |= 1 << i
        steps.append((len(cut), incoming, [new.index(w) for w in rest], mask))
        cut = rest
    return steps


def checked_steps(family, width, cliques, *, graph=False):
    steps, _, fingerprint = geometry(family, width, cliques=cliques, graph=graph)
    other = independent_geometry(family, width, cliques, graph)
    if graph:
        if steps != other:
            raise ValueError("inconsistent future boundary geometry")
        return ([np.array([n, m, *image, adj, *physical], dtype="<u4")
                 for n, m, image, adj, physical in steps], fingerprint)
    if len(steps) != len(other):
        raise ValueError("inconsistent period length")
    specs = []
    for (n, incoming, keep, *masks), check in zip(steps, other, strict=True):
        mask = masks[0] if masks else 0
        if (not 0 < n <= 24 or not 0 < len(keep) <= 24 or
                (n, sorted(incoming), keep, mask) != check):
            raise ValueError("inconsistent quotient incidence or reduction")
        specs.append(np.array([n, len(keep), len(incoming), mask, *incoming, *keep], dtype="<u4"))
    return specs, fingerprint


def table_index(path, phases, data):
    offsets, sizes = [], []
    with path.open("rb") as f:
        for _ in range(phases):
            n, = struct.unpack("<I", f.read(4))
            if not 0 < n < 2**31:
                raise ValueError("invalid quotient phase size")
            sizes.append(n)
            offsets.append(f.tell())
            f.seek(8*n, 1)
        if (f.tell() != path.stat().st_size or sum(sizes) != data["total_states"]
                or sizes[0] != data["states"]):
            raise ValueError("wrong quotient table size")
    return offsets, sizes


def edges(path, offset, n):
    return np.memmap(path, mode="r", dtype="<u4", offset=offset, shape=(n, 2))


def verify_graph(lib, specs, table, offsets, sizes, directory, *, graph=False):
    """Propagate partition labels from state 0, checkpointing each phase."""
    directory.mkdir(exist_ok=True, parents=True)
    files = [directory/f"{i}.keys" for i in range(len(sizes))]
    ckpt = directory/"prefix.json"
    words = 4 if graph else 2
    checker = lib.check_future if graph else lib.check_edges
    if graph and max(max(spec[:2]) for spec in specs) > 22:
        if not hasattr(lib, "check_future_wide"):
            raise ValueError("24-site cuts require the wide graph checker")
        words, checker = 5, lib.check_future_wide
    # The ordinary partition uses label 0 for all wired sites. For the
    # future graph every initial diagonal must contain a link to the wire.
    start = (sum(1 << (j*(j+1)//2+j) for j in range(int(specs[0][0])))
             if graph else 0).to_bytes(8*words, "little")
    done, seen = [0]*len(sizes), [1]+[0]*(len(sizes)-1)
    if ckpt.exists():
        d = json.loads(ckpt.read_bytes())
        done, seen = d["done"], d["seen"]
        if (len(done) != len(sizes) or len(seen) != len(sizes) or not seen[0]
                or any(not 0 <= a <= b <= n for a, b, n in zip(done, seen, sizes, strict=True))
                or any(path.stat().st_size != 8*words*n for path, n in zip(files, sizes, strict=True))):
            raise ValueError("invalid graph checkpoint")
    else:
        for path, n in zip(files, sizes, strict=True):
            with path.open("wb") as f:
                f.truncate(8*words*n)
                if path == files[0]:
                    f.write(start)
    with files[0].open("rb") as f:
        if f.read(len(start)) != start:
            raise ValueError("wrong initial replay state")
    while done != sizes:
        before = sum(done)
        for i, spec in enumerate(specs):
            n = seen[i] - done[i]
            if not n:
                continue
            j = (i+1) % len(specs)
            src = np.memmap(files[i], mode="r", dtype="<u8", offset=8*words*done[i], shape=(n, words))
            dst = np.memmap(files[j], mode="r+", dtype="<u8", shape=(sizes[j], words))
            block = edges(table, offsets[i]+8*done[i], n)
            count = checker(src.ctypes.data, block.ctypes.data, n, dst.ctypes.data,
                            seen[j], sizes[j], spec.ctypes.data)
            if count < 0:
                raise ValueError(f"wrong transition in phase {i}, code {count}")
            dst.flush()
            del src, dst, block
            done[i], seen[j] = seen[i], count
            write_json_atomic(ckpt, dict(done=done, seen=seen))
            if filename := os.getenv("RMQ_PROGRESS_FILE"):
                Path(filename).write_text(f"{sum(done)}/{sum(sizes)} quotient replay")
            if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
                raise InterruptedError("resource manager stop")
        if sum(done) == before:
            raise ValueError("unreachable quotient states")
        print(f"{sum(done)}/{sum(sizes)} states checked", flush=True)


def replay_vector(lib, data, table, offsets, sizes, p, v):
    if p.denominator >= 1 << 64 or v.max() > 1:
        raise ValueError("unsupported probability or vector scale")
    test = (v*GRID).astype("<u8")
    if not test.min() or not np.array_equal(test.astype(float)/GRID, v):
        raise ValueError("test vector is not on the fixed grid")
    src = np.repeat(test[:, None], 2, axis=1)
    for offset, n in reversed(list(zip(offsets, sizes, strict=True))):
        block = edges(table, offset, n)
        dst = np.empty((n, 2), dtype="<u8")
        result = lib.integer_phase(src.ctypes.data, len(src), block.ctypes.data, n,
                                   dst.ctypes.data, p.numerator, p.denominator)
        if result:
            raise ValueError("invalid integer transfer")
        src = dst
        del block
    endpoints = []
    for col, key in enumerate(("rho_lower_hex", "rho_upper_hex")):
        value = Fraction.from_float(float.fromhex(data[key]))
        if not 0 < value < 1:
            raise ValueError("invalid spectral endpoint")
        # Compare 128-bit products as Python integers. No divisions.
        num, den = value.numerator, value.denominator
        sign = 1 if col == 0 else -1
        margin = min(sign*(den*int(y)-num*int(x)) for x, y in zip(test, src[:, col], strict=True))
        if margin < 0:
            raise ValueError(f"integer Collatz check failed for {key}")
        endpoints.append(margin)
    return endpoints


def replay(lib, path, directory, *, table=None, scratch=None):
    vectors = {}
    family, p, rho = checked_cover(path, vectors=vectors)
    v, data = vectors.pop(path)
    graph = data.get("layout") == GRAPH_LAYOUT
    specs, signature = checked_steps(family, data["width"], data.get("layout") == CLIQUE_LAYOUT,
                                     graph=graph)
    if table is None:
        table, = (path.parent/"cache").glob(signature[:24]+".*.tables")
    table_sha = digest(table)
    version = digest(Path(__file__).with_suffix(".cpp"))[:16]
    cache = directory / f"{signature[:24]}.{table_sha}.{version}"
    offsets, sizes = table_index(table, len(specs), data)
    verify_graph(lib, specs, table, offsets, sizes, cache, graph=graph)
    margins = replay_vector(lib, data, table, offsets, sizes, p, v)
    if scratch is not None:
        scratch[cache] = len(sizes)
    return dict(method="site-integer-cover-replay-v1", verified=True, family=family,
                width=data["width"], occupation=str(p), source=path.name,
                sha256=digest(path), table_sha256=table_sha, geometry_sha256=signature,
                states=sizes[0], total_states=sum(sizes), branches=2*sum(sizes),
                grid=GRID, min_cross_product_slack=margins, rho_lower_per_B=str(rho))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sources", type=Path, nargs="+")
    ap.add_argument("--backend", type=Path, required=True)
    ap.add_argument("--tables", type=Path, help="directory with independently rebuilt tables")
    ap.add_argument("--release-scratch", action="store_true",
                    help="release the transient state labels after completing the entire batch")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    lib = load_backend(args.backend)
    inputs = [dict(source=p.name, sha256=digest(p)) for p in args.sources]
    result = dict(method="site-cover-replay-batch-v1", complete=False, inputs=inputs, checks=[])
    previous = []
    scratch = {}
    if args.out.exists():
        old = json.loads(args.out.read_bytes())
        if old.get("method") != result["method"] or old.get("inputs") != inputs:
            raise ValueError("different replay inputs; choose a new --out")
        previous = old["checks"]
    for i, path in enumerate(args.sources):
        table = None
        if args.tables:
            signature = json.loads(path.read_bytes())["geometry_sha256"]
            table, = args.tables.glob(signature[:24]+".*.tables")
        item = replay(lib, path, args.out.with_suffix(".work"), table=table, scratch=scratch)
        if i < len(previous) and item != previous[i]:
            raise ValueError("previous replay check differs")
        print("checked", path.name, item["min_cross_product_slack"], flush=True)
        result["checks"].append(item)
        result["complete"] = len(result["checks"]) == len(args.sources)
        if i >= len(previous) or result["complete"]:
            write_json_atomic(args.out, result)
    if args.release_scratch and result["complete"]:
        for directory, phases in scratch.items():
            (directory/"prefix.json").unlink(missing_ok=True)
            for i in range(phases):
                (directory/f"{i}.keys").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
