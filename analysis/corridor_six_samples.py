"""Determine the minimum number of fixed torus cluster counts given triples and Q.

Q counts fully occupied 2 by 2 squares. The target is existence of an infinite
side-connected component in the periodic lift. Read both complete censuses.
"""
import argparse
import json
from itertools import combinations
from pathlib import Path

import corridor_six_audit as direct
from corridor_six import fingerprint, require, save
from corridor_six_observations import cases, measure
from corridor_six_summary import unbounded
from corridor_six_verify import translated_min

OFFSETS = [i for i in range(1, 36) if i <= (-i) % 6 + 6*(-(i//6) % 6)]


def key(group):
    return tuple(sorted(map(translated_min, group)))


def features(m):
    f = direct.points(m)
    return direct.descriptors(f)[1], direct.squares(f)


def mixed(groups, lift, sample):
    result = {}
    for g in groups:
        outcomes = list(map(lift, g))
        if len(set(outcomes)) > 1:
            data = dict(zip(g, map(sample, g), strict=True))
            result[key(g)] = {translated_min(m): (v, *data[m]) for m, v in zip(g, outcomes, strict=True)}
    return result


def counts(g, subsets):
    """Maximum number of separated pairs and complete covers of this size."""
    best = 0
    covers = []
    for choice in subsets:
        covered = 0
        for i in choice:
            covered |= g[i]
        n = covered.bit_count()
        best = max(best, n)
        if n == g[0]:
            covers.append(choice)
    return best, covers


def minimum(primary, crt):
    a = mixed(cases(primary), unbounded, lambda m: measure(m)[1::2])
    b = mixed(direct.restore(crt), lambda m: direct.infinite(direct.points(m)), features)
    require(a == b, "different lifts or component tables")
    require(len(OFFSETS) == 19, "wrong directions")
    indicators = dict.fromkeys(OFFSETS, 0)
    n = 0
    groups = 0
    for row in a.values():
        before = n
        for (x, u, q), (y, v, r) in combinations(row.values(), 2):
            if x == y or q != r:
                continue
            for i in OFFSETS:
                if u[i] != v[i]:
                    indicators[i] |= 1 << n
            n += 1
        groups += n != before
    require(n > 0, "no pairs to distinguish")
    indicators[0] = n
    best = []
    for k in range(1, 5):
        separated, covers = counts(indicators, combinations(OFFSETS, k))
        best.append(separated)
        if covers:
            break
    # The four order-three directions, up to sign.
    require((2, 12, 14, 16) in covers, "symmetric solution missing")
    return {"mixed_tables": len(a), "mixed_tables_with_equal_squares": groups, "pairs": n,
            "maximum_separated": best, "minimum": k, "optimal_lists": covers}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", type=Path)
    parser.add_argument("crt", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    result = minimum(json.loads(args.primary.read_bytes()), json.loads(args.crt.read_bytes()))
    print({k: v for k, v in result.items() if k != "optimal_lists"}, len(result["optimal_lists"]))
    result.update(method="binary-six-cluster-samples-v1", source_sha256=fingerprint(Path(__file__)),
                  primary_sha256=fingerprint(args.primary), crt_sha256=fingerprint(args.crt))
    save(args.out, result)
    print("SHA256", fingerprint(args.out))


if __name__ == "__main__":
    main()
