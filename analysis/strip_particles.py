"""Sample marked-cylinder transfer eigenvalues at circumferences beyond exact enumeration."""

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

from bond_cylinder import CylinderStrip
from strip_decay import honeycomb, triangular_dual


def sample(exe, strip, p, count, burnin, periods, blocks, seed):
    offset = -min(strip.initial)
    start = [v + offset for v in strip.initial]
    end = [v + offset + strip.period for v in strip.initial]
    vertices = strip.period + offset
    edges = [(a + offset, b + offset) for a, b in strip.edges_through(1)]
    threshold = (p.numerator << 64) // p.denominator
    rows = [(len(start), vertices, len(edges), threshold, count, burnin, periods, blocks, seed),
            start, end, *edges]
    payload = "\n".join(" ".join(map(str, row)) for row in rows)
    proc = subprocess.run([str(exe.resolve())], text=True, input=payload, capture_output=True)
    if proc.returncode == 2:
        raise SystemExit
    proc.check_returncode()
    result = list(map(float, proc.stdout.splitlines()))
    if len(result) != blocks:
        raise ArithmeticError("wrong block count")
    return result


def cross(group):
    ps = sorted({p for p, _ in group})
    if len(ps) != 2 or any((p, family) not in group for p in ps for family in ("H", "dual")):
        return None
    lo, hi = ps
    h1, d1 = group[lo, "H"], group[lo, "dual"]
    h2, d2 = group[hi, "H"], group[hi, "dual"]
    contrast = (h1 - d1) - (h2 - d2)
    if contrast <= 0:
        return None
    t = (h1 - d1) / contrast
    mass = h1 + t * (h2 - h1)
    if mass <= 0:
        return None
    return dict(p=float(lo) + t * float(hi - lo), a=1 / mass, mass=mass, bracketed=0 <= t <= 1)


def summarize(results):
    grouped = defaultdict(lambda: defaultdict(dict))
    for case in results.values():
        key = (Fraction(case["p"]), case["family"])
        grouped[case["width"]][case["replica"]][key] = case["blocks"]
    summary = {}
    for width, replicas in grouped.items():
        pooled = defaultdict(list)
        complete = []
        for group in replicas.values():
            result = cross({key: statistics.mean(blocks) for key, blocks in group.items()})
            if result is not None:
                complete.append(result)
                for key, blocks in group.items():
                    pooled[key].extend(blocks)
        result = cross({key: statistics.mean(blocks) for key, blocks in pooled.items()})
        if result is None:
            continue
        result["replicas"] = len(complete)
        if len(complete) > 1:
            for key in ("p", "a"):
                result[f"{key}_replica_se"] = statistics.stdev(x[key] for x in complete) / math.sqrt(len(complete))
        summary[str(width)] = result
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="+", type=int)
    parser.add_argument("--backend", type=Path, required=True)
    parser.add_argument("--particles", type=int, default=24_000)
    parser.add_argument("--burnin", type=int, default=180)
    parser.add_argument("--periods", type=int, default=1200)
    parser.add_argument("--blocks", type=int, default=12)
    parser.add_argument("--replicas", type=int, default=4)
    parser.add_argument("--p", type=Fraction, nargs=2, default=(Fraction("0.4675"), Fraction("0.4695")))
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if min(args.widths) < 1 or args.particles < 2 or args.replicas < 1 or args.burnin < 0:
        parser.error("invalid width, population, replicas or burn-in")
    if args.blocks < 1 or args.periods < 1 or args.periods % args.blocks:
        parser.error("period count must be positive and divisible by block count")
    ps = sorted(args.p)
    if not 0 < ps[0] < ps[1] < 1 or not args.backend.is_file():
        parser.error("require two interior mosaic probabilities and an existing backend")
    spec = dict(method="cylinder-conditional-particles-v1", particles=args.particles,
                burnin=args.burnin, periods=args.periods, blocks=args.blocks, p=list(map(str, ps)))
    data = dict(**spec, results={}, summary={})
    if args.out.exists():
        data = json.loads(args.out.read_text(encoding="utf-8"))
        if any(data.get(key) != value for key, value in spec.items()):
            parser.error("checkpoint uses different sampling parameters")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    progress = os.environ.get("RMQ_PROGRESS_FILE")
    widths = sorted(set(args.widths))
    total = 4 * len(widths) * args.replicas
    done = 0
    for width in widths:
        strips = {"H": CylinderStrip(honeycomb(), width),
                  "dual": CylinderStrip(triangular_dual(), width)}
        for replica in range(args.replicas):
            for p in ps:
                for family, strip in strips.items():
                    key = f"{width} {replica} {p} {family}"
                    if key not in data["results"]:
                        seed = int.from_bytes(hashlib.sha256(f"{spec} {key}".encode()).digest()[:8], "little")
                        print(key, flush=True)
                        raw = sample(args.backend, strip, p if family == "H" else 1 - p,
                                     args.particles, args.burnin, args.periods, args.blocks, seed)
                        rates = raw if family == "H" else [3 * x for x in raw]
                        data["results"][key] = dict(width=width, replica=replica, p=str(p), family=family,
                                                    blocks=rates)
                        data["summary"] = summarize(data["results"])
                        tmp = args.out.with_suffix(args.out.suffix + ".tmp")
                        tmp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
                        tmp.replace(args.out)
                        print(f"tau={statistics.mean(rates):.8f}", data["summary"].get(str(width)), flush=True)
                    done += 1
                    if progress:
                        Path(progress).write_text(f"{done}/{total} cylinder particle runs", encoding="utf-8")


if __name__ == "__main__":
    main()
