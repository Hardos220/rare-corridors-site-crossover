"""Particle estimates of the site-percolation pure-strip crossover."""

import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from bond_cylinder import CylinderStrip  # noqa: E402
from site_strip_decay import triangular  # noqa: E402
from strip_decay import honeycomb  # noqa: E402


def sample(exe, strip, p, count, burnin, periods, blocks, seed):
    offset = -min(strip.initial)
    start = [v + offset for v in strip.initial]
    end = [v + offset + strip.period for v in strip.initial]
    vertices = strip.period + offset
    edges = [(a + offset, b + offset) for a, b in strip.edges_through(1)]
    threshold = (p.numerator << 64) // p.denominator
    rows = [
        (len(start), vertices, len(edges), threshold, count, burnin, periods, blocks, seed),
        start,
        end,
        *edges,
    ]
    payload = "\n".join(" ".join(map(str, row)) for row in rows)
    proc = subprocess.run([str(exe.resolve())], input=payload, text=True,
                          capture_output=True)
    if proc.returncode == 2:
        raise SystemExit
    proc.check_returncode()
    return list(map(float, proc.stdout.splitlines()))


def crossing(group):
    keys = sorted({p for p, _ in group})
    if len(keys) != 2 or any((p, f) not in group for p in keys for f in ("H", "T")):
        return None
    lo, hi = keys
    d_lo = statistics.mean(group[lo, "H"]) - statistics.mean(group[lo, "T"])
    d_hi = statistics.mean(group[hi, "H"]) - statistics.mean(group[hi, "T"])
    denominator = d_lo - d_hi
    if denominator <= 0:
        return None
    fraction = d_lo / denominator
    p = float(lo) + fraction * float(hi - lo)
    mass = statistics.mean(group[lo, "H"]) + fraction * (
        statistics.mean(group[hi, "H"]) - statistics.mean(group[lo, "H"])
    )
    return dict(p=p, a=1 / mass, mass=mass, bracketed=0 <= fraction <= 1)


def summarize(results):
    grouped = defaultdict(list)
    for result in results.values():
        grouped[result["width"], result["replica"], Fraction(result["p"]),
                result["family"]].extend(result["blocks"])
    summary = {}
    for width in sorted({key[0] for key in grouped}):
        replicas = []
        pooled = defaultdict(list)
        for replica in sorted({key[1] for key in grouped if key[0] == width}):
            group = {(p, family): grouped[width, replica, p, family]
                     for _, r, p, family in grouped if _ == width and r == replica}
            estimate = crossing(group)
            if estimate is not None:
                replicas.append(estimate)
                for key, blocks in group.items():
                    pooled[key].extend(blocks)
        estimate = crossing(pooled)
        if estimate is None:
            continue
        estimate["replicas"] = len(replicas)
        if len(replicas) > 1:
            estimate["p_replica_se"] = statistics.stdev(x["p"] for x in replicas) / math.sqrt(len(replicas))
            estimate["a_replica_se"] = statistics.stdev(x["a"] for x in replicas) / math.sqrt(len(replicas))
        summary[str(width)] = estimate
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="+", type=int)
    parser.add_argument("--backend", type=Path, required=True)
    parser.add_argument("--particles", type=int, default=32_000)
    parser.add_argument("--burnin", type=int, default=220)
    parser.add_argument("--periods", type=int, default=1000)
    parser.add_argument("--blocks", type=int, default=10)
    parser.add_argument("--replicas", type=int, default=5)
    parser.add_argument("--p", type=Fraction, nargs=2,
                        default=(Fraction("0.573"), Fraction("0.579")))
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if min(args.widths) < 1 or args.particles < 2 or args.replicas < 1:
        parser.error("invalid width, population or replica count")
    if args.periods < 1 or args.blocks < 1 or args.periods % args.blocks:
        parser.error("periods must be positive and divisible by blocks")
    ps = sorted(args.p)
    if not 0 < ps[0] < ps[1] < 1 or not args.backend.is_file():
        parser.error("require two interior probabilities and an existing backend")

    spec = dict(method="site-cylinder-conditional-particles-v1",
                particles=args.particles, burnin=args.burnin, periods=args.periods,
                blocks=args.blocks, p=list(map(str, ps)))
    data = dict(**spec, results={}, summary={})
    if args.out.exists():
        old = json.loads(args.out.read_text(encoding="utf-8"))
        if any(old.get(key) != value for key, value in spec.items()):
            parser.error("checkpoint uses different sampling parameters")
        data = old
    args.out.parent.mkdir(parents=True, exist_ok=True)
    progress = os.environ.get("RMQ_PROGRESS_FILE")
    families = {"H": honeycomb(), "T": triangular()}
    total = len(set(args.widths)) * args.replicas * len(ps) * 2
    done = 0
    for width in sorted(set(args.widths)):
        strips = {family: CylinderStrip(cell, width) for family, cell in families.items()}
        for replica in range(args.replicas):
            for p in ps:
                for family, strip in strips.items():
                    key = f"{width} {replica} {p} {family}"
                    if key not in data["results"]:
                        seed = int.from_bytes(
                            hashlib.sha256(f"{spec} {key}".encode()).digest()[:8], "little")
                        print(key, flush=True)
                        raw = sample(args.backend, strip, p if family == "H" else 1 - p,
                                     args.particles, args.burnin, args.periods, args.blocks, seed)
                        data["results"][key] = dict(width=width, replica=replica,
                                                    p=str(p), family=family, blocks=raw)
                        data["summary"] = summarize(data["results"])
                        tmp = args.out.with_suffix(args.out.suffix + ".tmp")
                        tmp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
                        tmp.replace(args.out)
                        print(data["summary"].get(str(width)), flush=True)
                    done += 1
                    if progress:
                        Path(progress).write_text(f"{done}/{total} site particle runs",
                                                  encoding="utf-8")


if __name__ == "__main__":
    main()
