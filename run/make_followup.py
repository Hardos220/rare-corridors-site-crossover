"""Build the input bundle for the triangle/hexagon domain and h=1 stacking experiments."""

import argparse
import hashlib
import json
import math
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPS = ((0, 0), (1, 0), (0, 1))
POSITIVE_EDGES = ((1, 0), (0, 1), (1, -1))


def triangular_links():
    # A=(1,1), B=(-1,2) span the color-zero sublattice in triangular coordinates.
    for u, (x, y) in enumerate(REPS):
        for dx, dy in POSITIVE_EDGES:
            i, j = x + dx, y + dy
            v = next(v for v, (a, b) in enumerate(REPS) if (i - j - a + b) % 3 == 0)
            i, j = i - REPS[v][0], j - REPS[v][1]
            yield u, v, (2 * i + j) // 3, (j - i) // 3


def island_width(n):
    """Width of the half-area mask in primitive color-sublattice cells."""
    return math.isqrt(n * n // 2 - 1) + 1


def domain_cell(n, family):
    if family in ("triangular", "honeycomb"):
        removed = {(0, 0, 0)} if family == "honeycomb" else set()
    else:
        # Exactly half the candidate centers form one island, with at most one partial row.
        half = n * n // 2
        width = island_width(n)
        height, extra = divmod(half, width)
        island = {(a + 1, b + 1, 0) for b in range(height) for a in range(width)}
        island.update((a + 1, height + 1, 0) for a in range(extra))
        assert width < n - 1 and height + bool(extra) < n - 1
        candidates = {(a, b, 0) for a in range(n) for b in range(n)}
        removed = island if family == "tri-host" else candidates - island
        assert len(removed) == half

    return triangular_subgraph(n, removed)


def triangular_subgraph(n, removed):
    """Periodic triangular lattice with a specified subset of color-zero sites removed."""
    surviving = (
        (a, b, u)
        for a in range(n) for b in range(n) for u in range(3)
        if (a, b, u) not in removed
    )
    nodes = {key: idx for idx, key in enumerate(surviving)}
    links = list(triangular_links())
    edges = []
    for (a, b, u), i in nodes.items():
        for start, v, da, db in links:
            if start != u:
                continue
            wa, aa = divmod(a + da, n)
            wb, bb = divmod(b + db, n)
            j = nodes.get((aa, bb, v))
            if j is not None:
                edges.append((i, j, wa, wb))
    assert len(nodes) == 3 * n * n - len(removed)
    assert len(edges) == 9 * n * n - 6 * len(removed)
    return len(nodes), edges


def stacking_layers():
    import numpy as np

    sys.path.insert(0, str(ROOT / "analysis"))
    from slip_coupled_cells import recut, slipped

    d = json.loads((ROOT / "data/cells/02__2__eu_4f_4k_2.json").read_bytes())
    # The accepted common cut and slip of the h=1 pair, as used for the GPU runs.
    meta_path = ROOT / "data/coupled/02__2__eu_4f_4k_2.json"
    meta = json.loads(meta_path.read_bytes()) if meta_path.exists() else {"cut": 0.475481, "s": 1}
    p, eclipsed = recut(d, meta["cut"])
    staggered = slipped(d, p, eclipsed, meta["s"])
    assert staggered is not None
    assert all(b in (0, 1) for _, _, _, b in eclipsed + staggered)
    return d, p, {"E": eclipsed, "S": staggered}, meta["s"]


def stacking_graphs(words=("ESES", "EESS")):
    import numpy as np

    d, p, layers, slip = stacking_layers()
    from periodic_checks import Cell, isometries
    from slip_coupled_cells import as_cell

    def load(tag):
        return json.loads((ROOT / "data" / "cells" / f"{tag}.json").read_bytes())

    t1, t2 = np.array(d["T1"]), np.array(d["T2"])

    def stack(word):
        n = len(word)
        period = word.count("S") * slip / 2
        shift = 0.0
        pos, edges = [], []
        for row, registry in enumerate(word):
            pos.extend(p + row * t2 + shift * t1)
            for u, v, a, b in layers[registry]:
                wind, other = divmod(row + b, n)
                offset = wind * period
                # Use an orthogonal torus basis when the accumulated slip is an integer.
                a += int(offset) if period.is_integer() else 0
                edges.append((row * len(p) + u, other * len(p) + v, a, wind))
            if registry == "S":
                shift += slip / 2
        period_vec = n * t2 + (0 if period.is_integer() else period) * t1
        cell = as_cell(d, pos, edges, period_vec)
        cell["nv"] = len(pos)
        cell["vertex_configs"] = d["vertex_configs"] * n
        graph = Cell(cell)
        assert graph.validity() == "ok", word
        return graph

    assert isometries(stack("ES"), Cell(load("03__2_21__eu_4h_4k2_6")), first=True)
    assert isometries(stack("EESS"), Cell(load("07__2_43__eu_4f2_4h_4k4_4")), first=True)
    return {word: stack(word) for word in words}


def stacking_cells():
    return {word: (graph.nv, graph.edges) for word, graph in stacking_graphs().items()}


def make_bundle(out):
    (out / "cells").mkdir(parents=True, exist_ok=True)
    for file in ("nz_gpu.cu", "nz_pair_gpu.cu", "run_followup.sh"):
        shutil.copyfile(ROOT / "gpu" / file, out / file)
    cells = stacking_cells()
    for n in (8, 12, 16, 24, 32, 48, 64, 96, 128, 160, 192, 256):
        for family in ("tri-host", "hex-host"):
            cells[f"{family}-{n:03d}"] = domain_cell(n, family)
    for family in ("triangular", "honeycomb"):
        cells[family] = domain_cell(1, family)

    bounds = {}
    for name, (nv, edges) in cells.items():
        text = f"{nv} {len(edges)}\n" + "".join("%d %d %d %d\n" % edge for edge in edges)
        (out / "cells" / f"{name}.txt").write_text(text, encoding="ascii", newline="\n")
        bounds[name] = max(sum(abs(edge[i]) for edge in edges) for i in (2, 3))

    plans = {}

    def add(batch, cell, mode, lx, ly, seconds, block, partner="-"):
        kind = "single" if partner == "-" else "pair"
        name = f"{batch}__{cell}__{mode}__{lx}x{ly}__b{block:02d}"
        seed = int.from_bytes(hashlib.sha256(name.encode()).digest()[:8], "big")
        gpu_gb = {"pilot": 8, "bond-small": 3, "bond-mid": 5, "bond-large": 8,
                  "bond-tail": 12, "site": 6, "site-tail": 9, "stacking": 3}[batch]
        for candidate in (cell,) if partner == "-" else (cell, partner):
            # Any displacement of a union-find tree path is bounded by the sum over all torus edges.
            assert lx * ly * bounds[candidate] < 32000, (name, bounds[candidate])
        nv, edges = cells[cell]
        per_sample = lx * ly * (nv * (8 if kind == "single" else 16)
                                + 4 * (len(edges) if mode == "bond" else nv))
        assert per_sample * 128 < (gpu_gb - 1.5) * (1 << 30) * 0.85, name
        plans.setdefault(batch, []).append((kind, name, cell, partner, mode, lx, ly, seconds, seed))

    for cell in ("triangular", "honeycomb", "tri-host-008", "hex-host-008"):
        for mode in ("bond", "site"):
            add("pilot", cell, mode, 16 if cell in ("triangular", "honeycomb") else 4,
                16 if cell in ("triangular", "honeycomb") else 4, 15, 0)
    for cell in ("tri-host-128", "hex-host-128"):
        add("pilot", cell, "bond", 7, 7, 30, 0)
    add("pilot", "EESS", "bond", 24, 4, 20, 0, "ESES")

    sizes = {n: (4, 8, 12) for n in (8, 12, 16, 24, 32, 48)}
    sizes.update({64: (4, 8, 10), 96: (3, 6, 9), 128: (3, 5, 7),
                  160: (3, 5, 7), 192: (3, 5, 6), 256: (3, 4, 5)})
    for batch, mode, ns, seconds, blocks in (
        ("bond-small", "bond", (8, 12, 16, 24), 180, 4),
        ("bond-mid", "bond", (32, 48, 64), 360, 4),
        ("bond-large", "bond", (96, 128), 600, 4),
        ("site", "site", (8, 16, 32, 64, 128), 300, 3),
        ("bond-tail", "bond", (160, 192, 256), 600, 3),
        ("site-tail", "site", (192, 256), 600, 4),
    ):
        for block in range(blocks):
            # Run the largest torus of each domain scale before polishing the smaller sizes.
            for level in (2, 0, 1):
                for n in ns:
                    for host in ("tri", "hex"):
                        repeat = sizes[n][level]
                        add(batch, f"{host}-host-{n:03d}", mode, repeat, repeat, seconds, block)
    for block in range(8):
        for lx, ly in ((24, 4), (48, 9), (72, 13)):
            add("stacking", "EESS", "bond", lx, ly, 900, block, "ESES")

    for batch, rows in plans.items():
        (out / f"{batch}.txt").write_text(
            "".join(" ".join(map(str, row)) + "\n" for row in rows), encoding="ascii", newline="\n"
        )
        print(f"{batch}: {len(rows)} blocks, {sum(r[-2] for r in rows) / 3600:.2f} h")
    seeds = [row[-1] for rows in plans.values() for row in rows]
    assert len(seeds) == len(set(seeds))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    make_bundle(parser.parse_args().bundle)
