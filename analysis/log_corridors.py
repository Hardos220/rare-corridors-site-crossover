"""Compare the two rare hosts at matched cell width and torus size."""

import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path
import re
import sys

from followup_thresholds import read_archives, summarize

EXACT_GAP = 1 - 4 * math.sin(math.pi / 18)
CELL = re.compile(r"corr-(tri|hex)-n(\d+)-w(\d+)")
FIELDS = ["batch", "n", "w", "repeats", "w_over_log_n", "p_tri_host", "err_tri_host",
          "p_hex_host", "err_hex_host", "delta", "err_delta", "normalized_delta",
          "err_normalized", "samples_tri_host", "samples_hex_host"]


def compare(rows, expected_mode="bond"):
    groups = defaultdict(dict)
    for row in rows:
        match = CELL.fullmatch(row["cell"])
        if (not match or row["mode"] != expected_mode or row["partner"] != "-"
                or row["lx"] != row["ly"]):
            raise ValueError(f"unexpected corridor run: {row['cell']}")
        host, n, w = match.groups()
        key = (row["batch"], int(n), int(w), int(row["lx"]))
        if host in groups[key]:
            raise ValueError(f"duplicate {host} threshold for {key}")
        groups[key][host] = row
    for (batch, n, w, repeats), hosts in sorted(groups.items()):
        if len(hosts) != 2:
            raise ValueError(f"missing phase at {batch}, n={n}, w={w}, repeats={repeats}")
        tri, hexagonal = hosts["tri"], hosts["hex"]
        delta = hexagonal["p_torus"] - tri["p_torus"]
        error = math.hypot(tri["err"], hexagonal["err"])
        yield dict(batch=batch, n=n, w=w, repeats=repeats, w_over_log_n=w / math.log(n),
                   p_tri_host=tri["p_torus"], err_tri_host=tri["err"],
                   p_hex_host=hexagonal["p_torus"], err_hex_host=hexagonal["err"],
                   delta=delta, err_delta=error, normalized_delta=delta / EXACT_GAP,
                   err_normalized=error / EXACT_GAP, samples_tri_host=tri["samples"],
                   samples_hex_host=hexagonal["samples"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", nargs="+", type=Path)
    parser.add_argument("--mode", choices=("bond", "site"), default="bond")
    parser.add_argument("--out", type=Path, help="write the CSV to this path instead of stdout")
    args = parser.parse_args()

    def write_csv(out):
        writer = csv.DictWriter(out, FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(compare(summarize(read_archives(args.archives)), args.mode))

    if args.out:
        temp = args.out.with_suffix(args.out.suffix + ".tmp")
        with temp.open("w", encoding="utf-8", newline="") as out:
            write_csv(out)
        temp.replace(args.out)
    else:
        write_csv(sys.stdout)


if __name__ == "__main__":
    main()
