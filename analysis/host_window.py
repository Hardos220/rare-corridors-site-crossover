"""Measure the pure-host window from winding slopes at the known pure threshold."""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import binom

from followup_scaling import REFERENCE
from followup_thresholds import read_archives
from wrap import COLS, Hist


def winding_slope(hist, p):
    # d/dp Pr[Bin(N,p) >= n] = N Pr[Bin(N-1,p) = n-1].
    deriv = hist.N * binom.pmf(hist.n - 1, hist.N - 1, p)
    weights = hist.c[:, COLS["e"] - 1] + hist.c[:, COLS["x"] - 1]
    return float(np.dot(weights, deriv) / hist.M)


def summarize(archives, ref, min_width):
    groups = defaultdict(list)
    for (batch, host, partner, mode, lx, ly), texts in read_archives(archives):
        if not batch.startswith("host-window-") or partner != "-" or lx != ly:
            raise ValueError(f"expected a pure-host rhombic torus, got {batch}/{host}/{lx}x{ly}")
        p = ref[host][mode]
        blocks = [Hist(texts=[text]) for text in texts]
        samples = sum(h.M for h in blocks)
        estimates = [(h.M / samples, winding_slope(h, p)) for h in blocks]
        slope = sum(weight * estimate for weight, estimate in estimates)
        if slope <= 0 or len(blocks) < 2:
            raise ValueError(f"{host}/{mode}/{lx}: insufficient winding data")
        var = sum(weight * (estimate - slope) ** 2 for weight, estimate in estimates)
        error = math.sqrt(var / (len(blocks) - 1))
        groups[host, mode].append(dict(width=lx, samples=samples, p_host=p, slope=slope,
                                       slope_err=error, window=1 / slope,
                                       window_err=error / slope ** 2))

    for (host, mode), points in sorted(groups.items()):
        points.sort(key=lambda row: row["width"])
        selected = [row for row in points if row["width"] >= min_width]
        exponent = None
        if len(selected) >= 2:
            x = np.log([row["width"] for row in selected])
            y = np.log([row["slope"] for row in selected])
            exponent = float(np.polyfit(x, y, 1)[0])
        yield dict(host=host, mode=mode, points=points, min_width=min_width, slope_exponent=exponent)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", nargs="+", type=Path)
    parser.add_argument("--min-width", type=int, default=18)
    args = parser.parse_args()
    ref = json.loads(REFERENCE.read_text(encoding="utf-8"))
    thresholds = {"triangular": ref["01__eu_6a_1"], "honeycomb": ref["01__eu_3d_1"]}
    print(json.dumps(list(summarize(args.archives, thresholds, args.min_width)), indent=2))
