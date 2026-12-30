"""Recount the six-by-six ambiguities directly on restored mask orbits.

Usage: python corridor_six_audit.py six.json six_crt.json six_summary.json
Requires only the standard library and the two local Python drivers.
"""
import argparse
import json
import os
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

from corridor_six_verify import check, compare, digest, translated_min, write

POINTS = list(product(range(6), repeat=2))
FULL = (1 << 36)-1


def points(m):
    return {(x, y) for x, y in POINTS if m >> (x+6*y) & 1}


def move(field, a, b, c, d):
    return sum(1 << ((a*x+b*y) % 6 + 6*((c*x+d*y) % 6)) for x, y in field)


def translations(field):
    return {sum(1 << ((x+i) % 6 + 6*((y+j) % 6)) for x, y in field) for i, j in POINTS}


def infinite(field):
    # Explore actual vertices of the plane. A finite component has at most
    # one lift of each occupied residue; the converse follows by pigeonhole.
    pending = set(field)
    while pending:
        start = pending.pop()
        found = {start}
        todo = [start]
        while todo:
            x, y = todo.pop()
            for v in ((x, y+1), (x, y-1), (x+1, y), (x-1, y)):
                r = (v[0] % 6, v[1] % 6)
                if v not in found and r in field:
                    pending.discard(r)
                    found.add(v)
                    if len(found) > len(field):
                        return True
                    todo.append(v)
    return False


def squares(field):
    return sum(all(((x+i) % 6, (y+j) % 6) in field for i, j in ((1, 0), (0, 1), (1, 1)))
               for x, y in field)


def equivalent(a, b):
    # All translates of a mask have equal multiplicities. Test patterns by
    # containment in the translated masks, with no ordering of relative shifts.
    left, right = translations(points(a)), translations(points(b))
    check(len(left) == len(right), "period mismatch")
    for i, j, k in combinations(range(1, 36), 3):
        p = 1 | (1 << i) | (1 << j) | (1 << k)
        if sum(v & p == p for v in left) != sum(v & p == p for v in right):
            return False
    return True


def images(h):
    """Generate the ternary changes directly as integer matrices modulo 6."""
    seen = set()
    for a, b, c, d in product((1, 3, 5), (0, 2, 4), (0, 2, 4), (1, 3, 5)):
        if (a*d-b*c) % 3 == 0:
            continue
        for flip in (0, FULL):
            grid = {}
            for i, n in enumerate(map(int, h)):
                x, y = i % 3, i//3
                grid[(a*x+b*y) % 3, (c*x+d*y) % 3] = 4-n if flip else n
            label = min(tuple(grid[(x+i) % 3, (y+j) % 3] for x, y in product(range(3), repeat=2))
                        for i, j in product(range(3), repeat=2))
            if label not in seen:
                seen.add(label)
                yield (a, b, c, d), flip


def restore(crt):
    groups = set()
    for h, block in crt["blocks"].items():
        if not block["groups"]:
            continue
        ops = list(images(h))
        for raw in block["groups"]:
            fields = list(map(points, raw))
            for transform, flip in ops:
                key = frozenset(translated_min(move(s, *transform) ^ flip) for s in fields)
                check(len(key) == len(fields) and key not in groups, "duplicate transformed class")
                groups.add(key)
    return groups


def fourth_pairs(crt, out):
    pairs = [(a, b) for block in crt["blocks"].values() for g in block["groups"]
             for a, b in combinations(g, 2)]
    bad = set()
    for start in range(0, len(pairs), 512):
        batch = pairs[start:start+512]
        path = out.with_suffix(".checkpoints")/f"{start}.json" if out else None
        key = sha256((digest(Path(__file__))+repr(batch)).encode()).hexdigest()
        if path and path.exists():
            cached = json.loads(path.read_bytes())
            hits = list(map(tuple, cached["hits"]))
            check(cached["key"] == key and set(hits) <= set(batch)
                  and cached["sha256"] == sha256(repr(hits).encode()).hexdigest(), "bad audit block")
        else:
            hits = [(a, b) for a, b in batch if equivalent(a, b)]
            if path:
                write(path, {"key": key, "hits": hits, "sha256": sha256(repr(hits).encode()).hexdigest()})
        bad.update(hits)
        if start % 4096 == 0 or start+512 >= len(pairs):
            print(f"{start+len(batch)}/{len(pairs)} pairs checked", flush=True)
        if path and (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
            raise SystemExit("saved fourth-order checks for restart")
    return bad


def descriptors(field):
    """Torus component sizes, same-component pair counts, and axial run counts."""
    pending = set(field)
    sizes = []
    pairs = [0]*36
    while pending:
        component = [pending.pop()]
        for x, y in component:
            for r in ((x, (y+1) % 6), (x, (y-1) % 6), ((x+1) % 6, y), ((x-1) % 6, y)):
                if r in pending:
                    pending.remove(r)
                    component.append(r)
        sizes.append(len(component))
        for (x, y), (u, v) in product(component, repeat=2):
            pairs[(x-u) % 6 + 6*((y-v) % 6)] += 1
    runs = []
    for i, j in ((1, 0), (0, 1)):
        starts = field
        for d in range(6):
            starts = {(x, y) for x, y in starts if ((x+i*d) % 6, (y+j*d) % 6) in field}
            runs.append(len(starts))
    return tuple(sorted(sizes)), tuple(pairs), tuple(runs)


def supplements(groups):
    """Count directed triple tables still allowing both connectivity outcomes."""
    results = Counter()
    examples = {}
    for group in groups:
        if len(group) < 2:
            continue
        grid = {m: points(m) for m in sorted(group)}
        outcomes = {m: infinite(f) for m, f in grid.items()}
        if len(set(outcomes.values())) == 1:
            continue
        metrics = {m: descriptors(f) for m, f in grid.items()}
        seen = set()
        for m, n in combinations(grid, 2):
            if outcomes[m] == outcomes[n]:
                continue
            if metrics[m] == metrics[n]:
                seen.add("all")
                examples["all"] = min(examples.get("all", (m, n)), (m, n))
                if squares(grid[m]) == squares(grid[n]):
                    seen.add("all_and_square")
                    examples["all_and_square"] = min(examples.get("all_and_square", (m, n)), (m, n))
                if descriptors(points(FULL ^ m)) == descriptors(points(FULL ^ n)):
                    seen.add("both_phases")
                    if squares(grid[m]) == squares(grid[n]):
                        seen.add("both_phases_and_square")
                        examples["both_phases_and_square"] = min(
                            examples.get("both_phases_and_square", (m, n)), (m, n))
            for name, a, b in zip(("sizes", "cluster", "runs"), metrics[m], metrics[n], strict=True):
                if a == b:
                    seen.add(name)
        results.update(seen)
    return {"tables": dict(results), "examples": examples}


def histogram(groups, orbits):
    result = defaultdict(Counter)
    for group in groups:
        if len(group) < 2:
            continue
        row = result[str(next(iter(group)).bit_count())]
        row["size_"+str(len(group))] += 1
        row["ambiguous_tables"] += 1
        row["ambiguous_classes"] += len(group)
        row["ambiguous_masks"] += sum(orbits[m] for m in group)
        fields = [points(m) for m in group]
        outcomes = [(squares(f), infinite(f)) for f in fields]
        if any(state != outcomes[0][1] for _, state in outcomes):
            row["mixed_tables"] += 1
            row["mixed_masks"] += sum(orbits[m] for m in group)
            if any((q, not state) in outcomes for q, state in outcomes):
                row["mixed_tables_with_equal_squares"] += 1
    return result


def audit(files, out=None):
    primary, crt, summary = [json.loads(p.read_bytes()) for p in files]
    check(summary["input_sha256"] == digest(files[0]), "wrong primary data")
    folder = Path(__file__).parent
    for record, keys, base in ((primary, ("source_sha256", "native_sha256"), "corridor_six"),
                               (crt, ("driver", "native"), "corridor_six_verify"),
                               (summary, ("source_sha256",), "corridor_six_summary")):
        for key, extension in zip(keys, (".py", ".cpp")):
            check(record[key] == digest(folder/(base+extension)), "source changed")
    compare(primary, crt)
    bad = fourth_pairs(crt, out)
    directed = restore(crt)
    unresolved = {tuple(sorted((translated_min(x), translated_min(y))))
                  for g in summary["unresolved_four_representatives"] for x, y in combinations(g, 2)}
    check(bad == unresolved, "fourth order mismatch")
    members = [m for g in directed for m in g]
    check(len(set(members)) == len(members), "overlapping fibres")
    inverse = {m: translated_min(move(points(m), -1, 0, 0, -1)) for m in members}
    check(all(frozenset(inverse[m] for m in g) in directed for g in directed), "missing inverse table")
    halfturn = {frozenset(min(m, inverse[m]) for m in g) for g in directed}
    sizes = {m: len(translations(points(m))) for m in members}
    both = {m: n*(1+(m != inverse[m])) for m, n in sizes.items()}
    for name, groups, lengths, total in (("translation", directed, sizes, 1908897152),
                                         ("halfturn", halfturn, both, 954677952)):
        by_size = histogram(groups, lengths)
        check(by_size == summary[name]["by_occupation"], "occupation counts: "+name)
        totals = sum(by_size.values(), Counter())
        totals["all_classes"] = total
        totals["all_tables"] = total-sum(len(g)-1 for g in groups)
        check(totals == summary[name]["total"], "table totals: "+name)
        print(name, dict(totals), flush=True)
    print("verified; unresolved pairs at order four on representatives:", len(bad))
    extra = supplements(directed)
    print("directed tables admitting both outcomes after supplements:", extra)
    for path in files:
        print("SHA256", path.name, digest(path))
    if out:
        write(out, {"method": "binary-six-audit-v1", "source_sha256": digest(Path(__file__)),
                    "files": {f.name: digest(f) for f in files}, "supplements": extra,
                    "unresolved_four_pairs": len(bad), "verified": True})
        print("SHA256", out.name, digest(out))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs=3, type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    audit(args.files, args.out)
