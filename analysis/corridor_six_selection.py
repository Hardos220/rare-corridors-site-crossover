"""Check the selection by maximum pair multiplicity at side six.

R_f(a) counts the pairs with displacement a. The projected counts of
the nine fibres modulo three determine the four triples of line sums
up to short, explicitly enumerable lists. This avoids scanning 2^36 masks.
"""
import argparse
import json
import subprocess
from collections import Counter, defaultdict
from itertools import product
from math import comb, prod
from pathlib import Path

from corridor_six import (
    SHIFTS,
    affine,
    burnside,
    fingerprint,
    image,
    require,
    save,
    translated,
)
from corridor_six_summary import INVERT, orientations, permute

LINES = tuple(tuple((i*a+i//3*b) % 3 for i in range(9)) for a, b in
              ((1, 0), (0, 1), (1, 1), (1, 2)))
MOTIONS = SHIFTS + tuple(affine((-1, 0, 0, -1), i) for i in range(9))


def profile_pairs(h):
    return tuple(sum(int(x)*int(y) for x, y in zip(h, image(h, t))) for t in SHIFTS)


def compatible(h):
    """All profiles with the prescribed projected pairs, up to shift and inversion."""
    k = sum(map(int, h))
    choices = []
    for line in LINES:
        sums = [sum(int(x) for x, v in zip(h, line) if v == i) for i in range(3)]
        norm = sum(s*s for s in sums)
        choices.append([(a, b, k-a-b) for a, b in product(range(13), repeat=2)
                        if 0 <= k-a-b <= 12 and a*a+b*b+(k-a-b)**2 == norm])
    profiles = set()
    for values in product(*choices):
        # Lines through z contain z four times and each other point once.
        raw = [sum(s[line[i]] for s, line in zip(values, LINES))-k for i in range(9)]
        if all(v in (0, 3, 6, 9, 12) for v in raw):
            g = "".join(str(v//3) for v in raw)
            profiles.add(min(image(g, t) for t in MOTIONS))
    require(all(profile_pairs(p) == profile_pairs(h) for p in profiles)
            and min(image(h, t) for t in MOTIONS) in profiles, "pair projection")
    return sorted(profiles)


def halfturn_orbits(h):
    """Burnside: ternary inversion pairs fibres or fixes one fibre."""
    masks, shifts = burnside(h)
    order = sum(h == image(h, t) for t in SHIFTS)*4
    total = shifts*order
    for t in MOTIONS[9:]:
        if h != image(h, t):
            continue
        free = prod(comb(4, int(h[i])) for i in range(9) if i < t[i])
        (n,) = [int(h[i]) for i in range(9) if i == t[i]]
        total += free*(comb(4, n) + 3*(0 if n % 2 else comb(2, n//2)))
        order += 4
    require(total % order == 0, "nonintegral half-turn count")
    return masks, total//order


def orbit(m):
    return min(min(translated(m)), min(translated(permute(m, INVERT))))


def pairs(m):
    return tuple((m & s).bit_count() for s in translated(m))


def counts(binary, h, targets):
    profiles = compatible(h)
    lines = subprocess.check_output([str(binary.resolve()), *profiles],
                                    input="".join(f"{m}\n" for m in targets), text=True).splitlines()
    require(len(lines) == len(profiles)+len(targets)+1, "wrong native record count")
    totals = {}
    for line, g in zip(lines, profiles):
        name, size, classes = line.split()
        require(name == g and (int(size), int(classes)) == halfturn_orbits(g), "wrong profile total")
        totals[g] = [int(size), int(classes)]
    sizes = {}
    for line, m in zip(lines[len(profiles):-1], targets, strict=True):
        i, count = map(int, line.split())
        require(i == m and count > 1, "missing pair bucket")
        sizes[m] = count
    witness = list(map(int, lines[-1].split()))
    require(len({pairs(m) for m in witness}) == 1 and len({orbit(m) for m in witness}) == len(witness)
            and all(m.bit_count() == sum(map(int, h)) for m in witness), "wrong witness")
    return totals, sizes, witness


def selection(binary, data):
    sizes = defaultdict(dict)
    best = {}
    records = {}
    for h, b in data["blocks"].items():
        if not b["groups"]:
            continue
        groups = [g for g in b["groups"] if len(set(map(orbit, g))) > 1]
        if not groups:
            continue
        totals, by_mask, witness = counts(binary, h, [g[0] for g in groups])
        k = sum(map(int, h))
        require(k <= 18, "unexpected representative density")
        if len(witness) > len(best.get(k, [])):
            best[k] = witness
        for perm, flip in orientations(h, b["profiles"]):
            for g in groups:
                key = tuple(sorted({orbit(permute(m, perm) ^ flip) for m in g}))
                r = key[0].bit_count()
                n = by_mask[g[0]]
                require(len(key) <= n and sizes[r].setdefault(key, n) == n, "inconsistent multiplicity")
        records[h] = {"totals": totals, "multiplicities": by_mask}
        print(h, totals, "largest with triple collision", max(by_mask.values()),
              "example size", len(witness), flush=True)
    hist = {k: dict(sorted(Counter(v.values()).items())) for k, v in sorted(sizes.items())}
    require(all(hist[k] == hist[36-k] for k in hist), "complementary pair multiplicities")
    return {"records": records, "by_occupation": hist, "witnesses": best,
            "nonmaximal": all(max(hist[k]) < len(best[min(k, 36-k)]) for k in hist)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backend", type=Path)
    parser.add_argument("input", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    data = json.loads(args.input.read_bytes())
    require(data["method"] == "binary-six-triples-v1", "wrong primary data")
    result = selection(args.backend, data)
    print(result["by_occupation"], "strictly nonmaximal", result["nonmaximal"])
    result.update(method="binary-six-pair-selection-v1", input_sha256=fingerprint(args.input),
                  source_sha256=fingerprint(Path(__file__)), native_sha256=fingerprint(Path(__file__).with_suffix(".cpp")))
    save(args.out, result)
    print("SHA256", fingerprint(args.out))


if __name__ == "__main__":
    main()
