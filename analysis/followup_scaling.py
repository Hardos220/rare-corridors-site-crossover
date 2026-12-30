"""Check the n^{-3/4} shift and width at fixed numbers of torus repeats."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np

REFERENCE = Path(__file__).resolve().parents[1] / "reference" / "archimedean.json"


def diagnostics(rows, references, exponent=0.75, n_min=96, repeats=None):
    groups = defaultdict(list)
    for row in rows:
        if row["batch"] == "pilot" or "-host-" not in row["cell"]:
            continue
        host, n = row["cell"].split("-host-")
        mode, n = row["mode"], int(n)
        lx, ly = int(row["lx"]), int(row["ly"])
        if lx != ly or n < n_min or (repeats is not None and lx not in repeats):
            continue
        expected = references[host][mode]
        sign = 1 if host == "tri" else -1
        shift = sign * (float(row["p_torus"]) - expected)
        slope = float(row["slope"])
        if slope <= 0:
            raise ValueError(f"non-positive slope in {row['cell']} ({lx} x {ly}, {mode})")
        groups[mode, host, lx].append(dict(n=n, shift=shift, err=float(row["err"]), slope=slope,
                                         scaled_shift=shift * n ** exponent,
                                         scaled_slope=slope / n ** exponent))

    out = []
    for (mode, host, repeat), series in sorted(groups.items()):
        series.sort(key=lambda row: row["n"])
        ns = [row["n"] for row in series]
        if len(set(ns)) != len(ns):
            raise ValueError(f"duplicate n for {mode}, {host}, {repeat} repeats")
        if len(ns) < 2:
            continue
        x = np.log(ns)
        slopes = [row["slope"] for row in series]
        shifts = [row["shift"] for row in series]
        estimate = (float(-np.polyfit(x, np.log(shifts), 1)[0])
                    if min(shifts) > 0 else None)
        out.append(dict(mode=mode, host=host, host_threshold=references[host][mode], repeats=repeat,
                        shift_exponent=estimate, slope_exponent=float(np.polyfit(x, np.log(slopes), 1)[0]),
                        points=series))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="output from followup_thresholds.py")
    parser.add_argument("--n-min", type=int, default=96)
    parser.add_argument("--repeats", type=int, nargs="+", help="default: all fixed-aspect repeat series")
    parser.add_argument("--exponent", type=float, default=0.75)
    args = parser.parse_args()
    ref = json.loads(REFERENCE.read_text(encoding="utf-8"))
    hosts = {"tri": ref["01__eu_6a_1"], "hex": ref["01__eu_3d_1"]}
    with args.csv.open(encoding="utf-8-sig", newline="") as f:
        series = diagnostics(csv.DictReader(f), hosts, args.exponent, args.n_min, args.repeats)
    if not series:
        parser.error("no fixed-repeat series with at least two domain scales")
    print(json.dumps(dict(scaling_test=args.exponent, n_min=args.n_min, series=series), indent=2))


if __name__ == "__main__":
    main()
