"""Exact exceptional triple tables on the binary torus of side six.

Compile corridor_six.cpp with C++20. Run this file with BACKEND OUT.
The proof for omitted profiles and the counting convention are in §11.2
of rare_corridors_journal.md. One restartable block per profile orbit.
"""
import argparse
import json
import os
import subprocess
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import comb, prod
from pathlib import Path

V = range(9)
GL = tuple((a, b, c, d) for a, b, c, d in product(range(3), repeat=4)
           if (a*d-b*c) % 3)
ALL = (1 << 36)-1


def require(ok, why):
    if not ok:
        raise ValueError(why)


def affine(matrix, shift=0):
    a, b, c, d = matrix
    return tuple((a*(i % 3)+b*(i//3)+shift) % 3
                 + 3*((c*(i % 3)+d*(i//3)+shift//3) % 3) for i in V)


SHIFTS = tuple(affine((1, 0, 0, 1), i) for i in V)
AFFINE = tuple(affine(mat, i) for mat in GL for i in V)
FLIP = str.maketrans("01234", "43210")


def image(h, perm):
    return "".join(h[i] for i in perm)


def profiles():
    """Orbit representatives and counts of actual h (including complements)."""
    seeds = {"".join(z) for digits in ("024", "13") for z in product(digits, repeat=9)}
    # Two nonzero Fourier directions give an additive 3 by 3 matrix,
    # after a linear change of basis. Affine maps of a 3-line give S3.
    vectors = list(combinations_with_replacement(range(5), 3))
    for u, v in product(vectors, repeat=2):
        if v[0] == 0 and u[2]+v[2] <= 4:
            seeds.add("".join(str(x+y) for y in v for x in u))
    result = {}
    while seeds:
        h = next(iter(seeds))
        orbit = {image(h, p) for p in AFFINE}
        orbit.update({s.translate(FLIP) for s in orbit})
        seeds.difference_update(orbit)
        result[min(orbit)] = len(orbit)
    return dict(sorted(result.items()))


def burnside(h):
    """Count translation classes for this exact profile, without the backend."""
    mult = []
    for p in SHIFTS:
        if image(h, p) != h:
            continue
        # The shifts on the ternary factor have cycles of length 1 or 3.
        # On closing a cycle, the same binary shift has to fix the subset.
        reps = [i for i in V if i == min(i, p[i], p[p[i]])]
        weights = [int(h[i]) for i in reps]
        mult.append(prod(comb(4, n) for n in weights))
        mult.extend([prod(0 if n % 2 else comb(2, n//2) for n in weights)]*3)
    require(sum(mult) % len(mult) == 0, "nonintegral orbit count")
    return mult[0], sum(mult)//len(mult)


def translated(m):
    left = ALL//63
    for _ in range(6):
        row = m
        for _ in range(6):
            yield row
            row = ((row & ~left) >> 1) | ((row & left) << 5)
        m = (m >> 6) | ((m & 63) << 30)


def profile(m):
    return "".join(str(sum(m >> (i % 3 + 6*(i//3) + k) & 1 for k in (0, 3, 18, 21)))
                   for i in V)


def triple(m):
    tr = tuple(translated(m))
    return bytes((m & u & v).bit_count() for u in tr for v in tr)


def verify_block(h, block):
    require((block["masks"], block["orbits"]) == burnside(h), "wrong totals for "+h)
    seen, tables = set(), set()
    shifts = [t for t in range(36) if image(h, SHIFTS[t % 3 + 3*((t//6) % 3)]) == h]
    for group in block["groups"]:
        require(len(group) >= 2, "singleton reported")
        table = triple(group[0])
        require(table not in tables, "duplicate triple group")
        tables.add(table)
        for m in group:
            require(0 <= m <= ALL and profile(m) == h and m not in seen, "invalid mask")
            seen.add(m)
            tr = tuple(translated(m))
            require(min(tr[t] for t in shifts) == m, "noncanonical mask")
            require(triple(m) == table, "unequal triple tables")
    require(len(seen) <= block["orbits"], "too many masks")


def scan(backend, h):
    lines = subprocess.check_output([str(backend.resolve()), h], text=True).splitlines()
    n, k = map(int, lines[0].split())
    return {"masks": n, "orbits": k, "groups": [list(map(int, s.split())) for s in lines[1:]]}


def fingerprint(path):
    return sha256(path.read_bytes()).hexdigest()


def save(path, doc):
    raw = (json.dumps(doc, separators=(",", ":"))+"\n").encode()
    if path.exists():
        require(path.read_bytes() == raw, "refusing to replace "+str(path))
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name+".tmp")
    tmp.write_bytes(raw)
    tmp.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backend", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--check", action="store_true", help="rerun every native block")
    args = parser.parse_args()
    meta = {"method": "binary-six-triples-v1", "source_sha256": fingerprint(Path(__file__)),
            "native_sha256": fingerprint(Path(__file__).with_suffix(".cpp"))}
    engine = fingerprint(args.backend)
    reps = profiles()
    blocks = {}
    sizes = Counter()
    for i, (h, count) in enumerate(reps.items(), 1):
        path = args.out.with_suffix(".checkpoints")/(h+".json")
        if path.exists() and not args.check:
            data = json.loads(path.read_bytes())
            require(data["source"] == meta and data["engine"] == engine and data["h"] == h,
                    "mismatched checkpoint")
            block = data["block"]
            require(data["digest"] == sha256(json.dumps(block).encode()).hexdigest(), "bad checkpoint")
        else:
            block = scan(args.backend, h)
        verify_block(h, block)
        if not args.check and not path.exists():
            save(path, {"source": meta, "engine": engine, "h": h, "block": block,
                        "digest": sha256(json.dumps(block).encode()).hexdigest()})
        blocks[h] = dict(block, profiles=count)
        sizes.update(map(len, block["groups"]))
        if i % 20 == 0 or block["groups"] or i == len(reps):
            print(f"{i}/{len(reps)} {h} masks {block['masks']} groups {len(block['groups'])}", flush=True)
        if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
            return
    meta.update(checked_profiles=sum(reps.values()), enumerated_masks=sum(b["masks"] for b in blocks.values()),
                covered_masks=sum(b["masks"]*b["profiles"] for b in blocks.values()), blocks=blocks)
    if args.check:
        require(json.loads(args.out.read_bytes()) == meta, "different native census")
    else:
        save(args.out, meta)
    print({k: v for k, v in meta.items() if k != "blocks"}, "representative sizes", sizes)
    print("SHA256", fingerprint(args.out))


if __name__ == "__main__":
    main()
