"""Recheck six-by-six triple groups with independently indexed CRT masks.

Run this script with the C++20 checker executable and a new output path.
With --compare FILE additionally compare every result to corridor_six.py.
"""
import argparse
import json
import os
import subprocess
from hashlib import sha256
from pathlib import Path


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def translated_min(m):
    # Rotate explicitly in row and column order, without the native CRT map.
    rows = [(m >> (6*y)) & 63 for y in range(6)]
    best = m
    for i in range(6):
        word = sum((((r << i) | (r >> (6-i))) & 63) << (6*y) for y, r in enumerate(rows))
        for _ in range(6):
            best = min(best, word)
            word = (word >> 6) + ((word % 64) << 30)
    return best


def canonical(groups):
    return sorted(sorted(map(translated_min, group)) for group in groups)


def compare(primary, check_data):
    check(primary["method"] == "binary-six-triples-v1" and
          check_data["method"] == "binary-six-crt-v1", "census versions")
    check(primary["blocks"].keys() == check_data["blocks"].keys(), "different profiles")
    total = 0
    for h, b in primary["blocks"].items():
        other = check_data["blocks"][h]
        check(other["profiles"] == b["profiles"] and other["orbits"] == b["orbits"]
              and other["groups"] == canonical(b["groups"]), "different groups at "+h)
        total += len(other["groups"])
    print("matched", len(primary["blocks"]), "profiles and", total, "nonsingleton groups")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write(path, obj):
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()+b"\n"
    if path.exists():
        check(path.read_bytes() == raw, "existing output differs")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    tmp.write_bytes(raw)
    tmp.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backend", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--compare", type=Path)
    args = parser.parse_args()
    binary = str(args.backend.resolve())
    key = (digest(args.backend)+digest(Path(__file__)))
    records = {"method": "binary-six-crt-v1", "blocks": {}, "driver": digest(Path(__file__)),
               "native": digest(Path(__file__).with_suffix(".cpp"))}
    lines = subprocess.check_output([binary], text=True).splitlines()
    for i, line in enumerate(lines, 1):
        h, n = line.split()
        check(h not in records["blocks"] and len(h) == 9 and h.isdigit(), "invalid profile")
        path = args.out.with_suffix(".checkpoints")/(h+".txt")
        if path.exists():
            saved = json.loads(path.read_bytes())
            check(saved["key"] == key and saved["profile"] == h and
                  saved["digest"] == sha256(saved["data"].encode()).hexdigest(), "checkpoint mismatch")
            raw = saved["data"]
        else:
            raw = subprocess.check_output([binary, h], text=True)
            write(path, {"key": key, "profile": h, "data": raw,
                         "digest": sha256(raw.encode()).hexdigest()})
        body = raw.splitlines()
        masks = [list(map(int, row.split())) for row in body[1:]]
        records["blocks"][h] = {"profiles": int(n), "orbits": int(body[0]), "groups": canonical(masks)}
        if i % 20 == 0 or i == len(lines):
            print(f"{i}/{len(lines)} checked CRT profiles", flush=True)
        if (flag := os.getenv("RMQ_STOP_FILE")) and Path(flag).exists():
            return
    write(args.out, records)
    print("SHA256", digest(args.out))
    if args.compare:
        compare(json.loads(args.compare.read_bytes()), records)


if __name__ == "__main__":
    main()
