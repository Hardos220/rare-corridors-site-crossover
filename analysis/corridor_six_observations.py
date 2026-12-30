"""Independently tabulate the extra microstructure statistics at side six.

The base data are ordered occupied triple counts. For each choice of extra
statistics, count *base tables* with at least one pair of candidates matching
the extra data and differing on infinite occupied connectivity.
"""
import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path

from corridor_six import ALL, fingerprint, require, save, translated
from corridor_six_summary import orientations, permute, unbounded

NEIGHBOURS = tuple(sum(1 << ((i+dx) % 6 + 6*((i//6+dy) % 6))
                       for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))) for i in range(36))
FEATURES = ("sizes", "cluster", "runs", "square")


def components(m):
    """Partition into components by bitset growth in the periodic quotient."""
    while m:
        part = todo = m & -m
        while todo:
            i = todo.bit_length()-1
            reached = NEIGHBOURS[i] & m & ~part
            part |= reached
            todo = (todo ^ (1 << i)) | reached
        yield part
        m ^= part


def measure(m):
    parts = list(components(m))
    sizes = tuple(sorted(a.bit_count() for a in parts))
    pairs = [0]*36
    for a in parts:
        for i, t in enumerate(translated(a)):
            pairs[i] += (a & t).bit_count()
    tr = tuple(translated(m))
    q = (m & tr[1] & tr[6] & tr[7]).bit_count()
    runs = []
    for d in (1, 6):
        starts = m
        for r in range(6):
            starts &= tr[r*d]
            runs.append(starts.bit_count())
    return sizes, tuple(pairs), tuple(runs), q


def cases(primary):
    for h, block in primary["blocks"].items():
        if block["groups"]:
            for perm, flip in orientations(h, block["profiles"]):
                for group in block["groups"]:
                    yield [permute(m, perm) ^ flip for m in group]


def tally(primary):
    subsets = [p for r in range(5) for p in combinations(range(4), r)]
    counts = Counter()
    both = Counter()
    for group in cases(primary):
        states = list(map(unbounded, group))
        if len(set(states)) < 2:
            continue
        data = list(map(measure, group))
        matches, complements = set(), set()
        for i, j in combinations(range(len(group)), 2):
            if states[i] == states[j]:
                continue
            matched = {t for t in range(4) if data[i][t] == data[j][t]}
            matches.update(p for p in subsets if matched.issuperset(p))
            if matched.issuperset((0, 1, 2)):
                a, b = measure(ALL ^ group[i]), measure(ALL ^ group[j])
                if a[:3] == b[:3]:
                    complements.add("all")
                    if 3 in matched and a[3] == b[3]:
                        complements.add("all_and_square")
        counts.update(matches)
        both.update(complements)
    return {"+".join(FEATURES[i] for i in p) or "base": counts[p] for p in subsets}, dict(both)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("summary", type=Path)
    parser.add_argument("audit", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    primary, summary, audit = (json.loads(p.read_bytes()) for p in (args.input, args.summary, args.audit))
    require(summary["input_sha256"] == fingerprint(args.input) == audit["files"]["six.json"]
            and audit["files"]["six_summary.json"] == fingerprint(args.summary)
            and audit["verified"], "audit coverage")
    counts, both = tally(primary)
    totals = summary["translation"]["total"]
    old = audit["supplements"]["tables"]
    require(counts["base"] == totals["mixed_tables"]
            and counts["square"] == totals["mixed_tables_with_equal_squares"]
            and all(counts[f] == old[f] for f in FEATURES[:3])
            and counts["sizes+cluster+runs"] == old["all"]
            and counts["sizes+cluster+runs+square"] == old.get("all_and_square", 0)
            and both["all"] == old["both_phases"]
            and both.get("all_and_square", 0) == old.get("both_phases_and_square", 0), "observations differ")
    save(args.out, {"method": "binary-six-observations-v1", "source_sha256": fingerprint(Path(__file__)),
                    "input_sha256": fingerprint(args.input), "audit_sha256": fingerprint(args.audit),
                    "directed": counts, "both_phases": both, "verified": True})
    print(counts, both)
    print("SHA256", fingerprint(args.out))


if __name__ == "__main__":
    main()
