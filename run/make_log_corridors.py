"""Build gpuq manifests and periodic cells for the rare-corridor crossover."""

import argparse
import hashlib
import math
import os
from pathlib import Path
import re
import shutil

from make_followup import ROOT, triangular_subgraph

CELL_TAG = re.compile(r"corr-(tri|hex)-n(\d+)-w(\d+)")
SPECS = {
    # n, torus repeats, seconds per independent block, reserved GiB
    "n032": (32, (3, 4, 6), 90, 3),
    "n064": (64, (3, 4, 6), 120, 4),
    "n128": (128, (3, 4, 6), 180, 7),
    "n256": (256, (2, 3, 4), 240, 11),
    "n384": (384, (2, 3), 300, 14),
    "n512": (512, (2, 3), 300, 22),
}


def widths(n, tail=False):
    choices = {f"{a}log": max(2, round(a * math.log(n))) for a in (0.5, 1, 2, 4)}
    if not tail:
        choices.update({"fixed": 2, "sqrt": math.ceil(math.sqrt(n))})
    return choices


def removed_count(n, w, host):
    island_sites = (n - w) ** 2
    return island_sites if host == "tri" else n * n - island_sites


def mask(n, w, host):
    lo = w // 2
    hi = lo + n - w
    if host == "tri":
        return {(a, b, 0) for a in range(lo, hi) for b in range(lo, hi)}
    return {(a, b, 0) for a in range(n) for b in range(n)
            if not (lo <= a < hi and lo <= b < hi)}


def sizes(n, w, host):
    removed = removed_count(n, w, host)
    return 3 * n * n - removed, 9 * n * n - 6 * removed


def check_budget(n, w, host, m, gpu_gib):
    nv, ne = sizes(n, w, host)
    # At most 4n seam-crossing edges in either direction, even before deletions.
    if 4 * n * m * m >= 32000:
        raise ValueError(f"int16 displacement bound exceeded for {host}, n={n}, repeats={m}")
    per_thread = m * m * (nv * 8 + ne * 4)
    if per_thread * 128 >= (gpu_gib - 1.5) * (1 << 30) * 0.85:
        raise ValueError(f"GPU memory reserve too small for {host}, n={n}, repeats={m}")


def make_manifest(batch, mode="bond"):
    if batch == "pilot":
        levels = [(32, (3,), (2, 7), 15, 8), (128, (3,), (5, 10), 20, 8),
                  (256, (3,), (6, 11), 30, 8)]
        blocks = 1
    else:
        n, repeats, seconds, gpu_gib = SPECS[batch]
        selected = sorted(set(widths(n, tail=n == 512).values()))
        levels = [(n, repeats, selected, seconds, gpu_gib)]
        blocks = 3
    records = []
    for block in range(blocks):
        for n, repeats, selected, seconds, gpu_gib in levels:
            for m in reversed(repeats):
                for w in selected:
                    for host in ("tri", "hex"):
                        check_budget(n, w, host, m, gpu_gib)
                        cell = f"corr-{host}-n{n:04d}-w{w:03d}"
                        name = f"log-{batch}__{cell}__{mode}__{m}x{m}__b{block:02d}"
                        seed = int.from_bytes(hashlib.sha256(name.encode()).digest()[:8], "big")
                        records.append(("single", name, cell, "-", mode, m, m, seconds, seed))
    return records


def generate_cells(manifest, target=Path("cells")):
    target.mkdir(parents=True, exist_ok=True)
    seen = set()
    gpu_gib = float(os.environ["GPUQ_GPU_MEM_GB"]) if "GPUQ_GPU_MEM_GB" in os.environ else None
    for line in manifest.read_text(encoding="ascii").splitlines():
        _, _, cell, _, _, m, _, _, _ = line.split()
        match = CELL_TAG.fullmatch(cell)
        if match is None:
            raise ValueError(f"bad corridor cell name: {cell}")
        host, n, w = match.groups()
        n, w = int(n), int(w)
        if gpu_gib is not None:
            check_budget(n, w, host, int(m), gpu_gib)
        if cell in seen:
            continue
        seen.add(cell)
        out = target / f"{cell}.txt"
        if out.exists():
            with out.open(encoding="ascii") as f:
                if tuple(map(int, f.readline().split())) != sizes(n, w, host):
                    raise ValueError(f"cached cell has the wrong size: {out}")
            continue
        removed = mask(n, w, host)
        assert len(removed) == removed_count(n, w, host)
        nv, edges = triangular_subgraph(n, removed)
        assert (nv, len(edges)) == sizes(n, w, host)
        assert max(sum(abs(e[d]) for e in edges) for d in (2, 3)) <= 4 * n
        tmp = out.with_suffix(".part")
        with tmp.open("w", encoding="ascii", newline="\n") as f:
            f.write(f"{nv} {len(edges)}\n")
            f.writelines("%d %d %d %d\n" % edge for edge in edges)
        tmp.replace(out)
        print(f"{cell}: {nv:,} vertices, {len(edges):,} bonds", flush=True)


def make_bundle(out, mode="bond"):
    for source, destination in (
        ("gpu/nz_gpu.cu", "nz_gpu.cu"), ("gpu/run_followup.sh", "run_followup.sh"),
        ("run/make_followup.py", "run/make_followup.py"),
        ("run/make_log_corridors.py", "run/make_log_corridors.py"),
        ("run/log_corridors_a100.sh", "run/log_corridors_a100.sh"),
    ):
        path = out / destination
        path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / source, path)
    for batch in ("pilot", *SPECS):
        records = make_manifest(batch, mode)
        text = "".join(" ".join(map(str, r)) + "\n" for r in records)
        (out / f"{batch}.txt").write_text(text, encoding="ascii", newline="\n")
        print(f"{batch}: {len(records)} blocks, {sum(r[-2] for r in records) / 3600:.2f} h")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="action", required=True)
    bundle = subcommands.add_parser("bundle")
    bundle.add_argument("out", type=Path)
    bundle.add_argument("--mode", choices=("bond", "site"), default="bond")
    cells = subcommands.add_parser("cells")
    cells.add_argument("manifest", type=Path)
    args = parser.parse_args()
    if args.action == "bundle":
        make_bundle(args.out, args.mode)
    else:
        generate_cells(args.manifest)
