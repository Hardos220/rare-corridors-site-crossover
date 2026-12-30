"""Bound plane decay from above by enclosing the cylinder survival radius."""

import argparse
from fractions import Fraction
import json
import os
from pathlib import Path

import numpy as np

from bond_cylinder import CylinderStrip, CylinderTransfer
from strip_decay import honeycomb, triangular_dual


def downward_probability(p):
    f = float(p)
    return np.nextafter(f, 0) if f > p else f


def transpose_survival(transfer, vector, p, *, lower=False):
    """Backward transfer, with zero payoff at the killed state."""
    open, closed = float(p), float(1 - p)
    if lower:
        open, closed = downward_probability(p), downward_probability(1 - p)
    for _, destinations in reversed(transfer.steps):
        padded = np.empty(vector.size + 1)
        padded[:-1] = vector
        padded[-1] = 0
        if len(destinations) == 1:
            vector = padded[destinations[0]]
            continue
        absent = closed * padded[destinations[0]]
        present = open * padded[destinations[1]]
        if lower:
            np.nextafter(absent, 0, out=absent)
            np.nextafter(present, 0, out=present)
        vector = absent + present
        if lower:
            np.nextafter(vector, 0, out=vector)
    return vector


def radius_lower(transfer, p, iterations, progress):
    """Construct any test vector, then verify a componentwise subeigenvalue."""
    vector = np.ones(transfer.size)
    for i in range(iterations):
        image = transpose_survival(transfer, vector, p)
        vector = image / max(image)
        if (i + 1) % 8 == 0:
            progress(f"survival vector {i + 1}/{iterations}")
    nonzero = vector > 0
    image = transpose_survival(transfer, vector, p, lower=True)
    verified = np.nextafter(image[nonzero] / vector[nonzero], 0).min()
    if not 0 < verified < 1:
        raise ArithmeticError(f"invalid lower bound on survival radius: {verified}")
    return verified.as_integer_ratio()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=("H", "dual"))
    parser.add_argument("width", type=int)
    parser.add_argument("--p", type=Fraction, action="append", required=True,
                        help="primal mosaic p; the dual is evaluated at 1-p")
    parser.add_argument("--max-states", type=int, default=12_000_000)
    parser.add_argument("--iterations", type=int, default=40)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.width < 1 or args.iterations < 1 or not all(0 < p < 1 for p in args.p):
        parser.error("positive width and iterations and 0 < p < 1 required")
    data = dict(method="cylinder-sub-eigenvector-v1", family=args.family, results={})
    if args.out.exists():
        checkpoint = json.loads(args.out.read_text(encoding="utf-8"))
        if any(checkpoint.get(key) != data[key] for key in ("method", "family")):
            parser.error("checkpoint belongs to another method or family")
        data = checkpoint
    stop = os.environ.get("RMQ_STOP_FILE")

    def report(text):
        if stop and Path(stop).exists():
            raise SystemExit
        print(f"{args.family} W={args.width}: {text}", flush=True)

    requested = {f"{p} cylinder {args.width}": p for p in args.p}
    pending = requested.keys() - data["results"].keys()
    if not pending:
        return
    cell = honeycomb() if args.family == "H" else triangular_dual()
    transfer = CylinderTransfer(CylinderStrip(cell, args.width), args.max_states,
                                streaming=True, progress=report)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    progress = os.environ.get("RMQ_PROGRESS_FILE")
    for key in sorted(pending, key=requested.get):
        p = requested[key]
        num, den = radius_lower(transfer, p if args.family == "H" else 1 - p,
                                args.iterations, report)
        record = dict(probability_lower_num=num, scale=den,
                      displacement_Y=3 if args.family == "H" else 1,
                      states=transfer.total_states)
        data["results"][key] = record
        tmp = args.out.with_suffix(args.out.suffix + ".tmp")
        tmp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
        tmp.replace(args.out)
        print(key, json.dumps(record), flush=True)
        if progress:
            done = len(requested.keys() & data["results"].keys())
            Path(progress).write_text(f"{done}/{len(requested)} certified cylinder parameters",
                                      encoding="utf-8")


if __name__ == "__main__":
    main()
