"""Build a small A100 bundle for the critical window of the two pure hosts."""

import argparse
import hashlib
from pathlib import Path
import shutil

from make_followup import ROOT, domain_cell, island_width

SCALES = (24, 32, 48, 64, 96, 128, 160, 192, 256)
HOSTS = ("triangular", "honeycomb")


def gap(n):
    """Available width in color-sublattice repeats, before centering the seam."""
    return n - island_width(n)


def make_bundle(out):
    (out / "cells").mkdir(parents=True, exist_ok=True)
    for name in ("nz_gpu.cu", "run_followup.sh"):
        shutil.copyfile(ROOT / "gpu" / name, out / name)
    for host in HOSTS:
        nv, edges = domain_cell(1, host)
        text = f"{nv} {len(edges)}\n" + "".join("%d %d %d %d\n" % edge for edge in edges)
        (out / "cells" / f"{host}.txt").write_text(text, encoding="ascii", newline="\n")
    for mode in ("bond", "site"):
        rows = []
        for block in range(4):
            for n in reversed(SCALES):
                width = gap(n)
                for host in HOSTS:
                    name = f"host-window-{mode}__{host}__{mode}__{width}x{width}__b{block:02d}"
                    seed = int.from_bytes(hashlib.sha256(name.encode()).digest()[:8], "big")
                    rows.append(f"single {name} {host} - {mode} {width} {width} 120 {seed}\n")
        (out / f"host-{mode}.txt").write_text("".join(rows), encoding="ascii", newline="\n")
        print(f"{mode}: {len(rows)} blocks, {len(rows) * 120 / 3600:.1f} hours")
    print("Widths of the pure rhombic tori:", *(gap(n) for n in SCALES))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    make_bundle(parser.parse_args().bundle)
