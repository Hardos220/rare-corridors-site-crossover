"""Count ambiguities of six-by-six masks, with or without a half-turn.

Input: corridor_six.py output. All counts concern the full set of masks.
The point-group action is undone before testing square-grid adjacency.
"""
import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path

from corridor_six import (
    ALL,
    FLIP,
    GL,
    SHIFTS,
    affine,
    fingerprint,
    image,
    profiles,
    require,
    save,
    translated,
    verify_block,
)


def lift(p):
    """Pull back by a ternary permutation while keeping both parities."""
    indices = []
    for j in range(36):
        x, y = j % 6, j//6
        q = p[x % 3 + 3*(y % 3)]
        i, k = q % 3, q//3
        indices.append(i + 3*((x-i) % 2) + 6*(k + 3*((y-k) % 2)))
    require(len(set(indices)) == 36, "noninvertible lift")
    return indices


def permute(m, indices):
    return sum(((m >> i) & 1) << j for j, i in enumerate(indices))


INVERT = lift(affine((-1, 0, 0, -1)))


def orientations(h, size):
    """One image of h per translation class, keeping inverse images distinct."""
    seen = set()
    for mat in GL:
        p = affine(mat)
        s = image(h, p)
        for key, change in ((s, 0), (s.translate(FLIP), ALL)):
            if key in seen:
                continue
            seen.update(image(key, t) for t in SHIFTS)
            yield lift(p), change
    require(len(seen) == size, "profile orbit")


def unbounded(m):
    """A repeated residue at two distinct lifts gives a path with nonzero period."""
    visited = {}
    for i in range(36):
        if i in visited or not (m >> i & 1):
            continue
        visited[i] = (i % 6, i//6)
        todo = [i]
        while todo:
            x, y = visited[todo.pop()]
            for point in ((x+1, y), (x-1, y), (x, y+1), (x, y-1)):
                j = point[0] % 6 + 6*(point[1] % 6)
                if m >> j & 1:
                    if j not in visited:
                        visited[j] = point
                        todo.append(j)
                    elif visited[j] != point:
                        return True
    return False


def square(m):
    tr = list(translated(m))
    return (m & tr[1] & tr[6] & tr[7]).bit_count()


def refine(group, order):
    """Return exactly the nontrivial subgroups surviving the next order."""
    shifts = [list(translated(m)) for m in group]
    unresolved = [list(range(len(group)))]
    for offsets in combinations(range(1, 36), order-1):
        next_groups = []
        for indices in unresolved:
            counts = {}
            for i in indices:
                common = group[i]
                for t in offsets:
                    common &= shifts[i][t]
                counts.setdefault(common.bit_count(), []).append(i)
            next_groups.extend(g for g in counts.values() if len(g) > 1)
        unresolved = next_groups
        if not unresolved:
            break
    return [[group[i] for i in indices] for indices in unresolved]


def add(row, n, size, types, states, weight):
    row[f"size_{size}"] += weight
    row["ambiguous_tables"] += weight
    row["ambiguous_classes"] += weight*size
    row["ambiguous_masks"] += n
    if len(set(states)) > 1:
        row["mixed_tables"] += weight
        row["mixed_masks"] += n
        if len(set(zip(types, states))) > len(set(types)):
            row["mixed_tables_with_equal_squares"] += weight


def check_complements(counts):
    # Complementation bijects triple fibres and respects both symmetry
    # groups. The occupied components of the two phases may be different.
    def multiplicities(row):
        return {k: v for k, v in row.items() if k.startswith(("ambiguous_", "size_"))}

    for k, row in counts.items():
        require(36-k in counts and multiplicities(row) == multiplicities(counts[36-k]),
                "asymmetric fibre multiplicities")


def summaries(data):
    reps = profiles()
    require(set(reps) == set(data["blocks"]), "profile coverage")
    require(sum(reps.values()) == data["checked_profiles"], "profile total")
    require(sum(b["masks"] for b in data["blocks"].values()) == data["enumerated_masks"]
            and sum(b["profiles"]*b["masks"] for b in data["blocks"].values()) == data["covered_masks"],
            "mask totals")
    directed, halfturn = {}, {}
    witnesses = {}
    unresolved = []
    for h, block in data["blocks"].items():
        require(reps[h] == block["profiles"], "profile multiplicity")
        verify_block(h, block)
        if not block["groups"]:
            continue
        transforms = list(orientations(h, reps[h]))
        for group in block["groups"]:
            remaining = refine(group, 4)
            if remaining:
                unresolved.extend(remaining)
            classes = {min(translated(m)) for m in group}
            inverse = {min(translated(permute(m, INVERT))) for m in group}
            require(not (classes & inverse) or classes == inverse, "partial inverse table")
            period = len(set(translated(group[0])))
            require(all(len(set(translated(m))) == period for m in group), "different periods")
            # If the two oriented tables are distinct each contributes half
            # of a table after reversal; each raw mask always contributes once.
            rev_size = len({min(min(translated(m)), min(translated(permute(m, INVERT))))
                            for m in group})
            weight = 2 if classes == inverse else 1
            n = len(group)*period
            for perm, change in transforms:
                images = [permute(m, perm) ^ change for m in group]
                k = images[0].bit_count()
                states = [unbounded(m) for m in images]
                q = [square(m) for m in images]
                add(directed.setdefault(k, Counter()), n, len(group), q, states, 1)
                if rev_size > 1:
                    add(halfturn.setdefault(k, Counter()), n, rev_size, q, states, weight)
                if len(set(states)) > 1:
                    for i, j in combinations(range(len(images)), 2):
                        if states[i] != states[j]:
                            name = "equal_squares" if q[i] == q[j] else "different_squares"
                            witnesses.setdefault(name, [images[i], images[j]])
    for counts in halfturn.values():
        for key, value in list(counts.items()):
            if not key.endswith("_masks"):
                require(value % 2 == 0, "unpaired inverse")
                counts[key] = value//2

    result = {"witnesses": witnesses, "unresolved_four_representatives": unresolved}
    translations = (2**36+3*2**18+8*2**12+24*2**6)//36
    both = (36*translations+9*2**20+27*2**18)//72
    for name, counts, total in (("translation", directed, translations), ("halfturn", halfturn, both)):
        check_complements(counts)
        summary = sum(counts.values(), Counter())
        summary["all_classes"] = total
        summary["all_tables"] = total-summary["ambiguous_classes"]+summary["ambiguous_tables"]
        result[name] = {"total": dict(summary), "by_occupation": {str(k): dict(counts[k]) for k in sorted(counts)}}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    data = json.loads(args.input.read_bytes())
    require(data["method"] == "binary-six-triples-v1" and
            all(data[k] == fingerprint(Path(__file__).with_name("corridor_six."+ext))
                for k, ext in (("source_sha256", "py"), ("native_sha256", "cpp"))), "source mismatch")
    report = summaries(data)
    report.update(method="binary-six-summary-v1", input_sha256=fingerprint(args.input),
                  source_sha256=fingerprint(Path(__file__)))
    save(args.out, report)
    for name in ("translation", "halfturn"):
        print(name, report[name]["total"])
    print("unresolved at order four", len(report["unresolved_four_representatives"]))
    print("SHA256", fingerprint(args.out))


if __name__ == "__main__":
    main()
