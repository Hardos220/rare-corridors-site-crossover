"""Resume an independent exit replay on another CPU using a pinned first-row snapshot."""
import argparse
import hashlib
import json
import os
from pathlib import Path
from shutil import copyfile

import site_exit_replay as sweep
from site_exit_replay import require


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1 << 20):
            h.update(block)
    return h.hexdigest()


def initialize(primary, tube, out, cap, seed, expected):
    """Validate the input, including the source code and state cap, before staging a copy."""
    record, tubes = [json.loads(path.read_bytes()) for path in (primary, tube)]
    upper, _, payload = next(sweep.tasks(record, tubes, cap))
    signature = hashlib.sha256((sweep.source_digest()+payload).encode("ascii")).hexdigest()
    require(upper and seed.name == signature+".bin", "wrong first-row protocol")
    target = out.with_suffix(".work")/seed.name
    require(seed.resolve() != target.resolve() and out.resolve() not in
            {x.resolve() for x in (primary, tube, seed)}, "use a separate replay directory")
    with seed.open("rb") as stream:
        require(stream.read(64) == signature.encode("ascii"), "wrong first-row header")
    require(digest(seed) == expected, "first-row snapshot digest mismatch")
    if not target.exists() and not out.exists():
        target.parent.mkdir(parents=True, exist_ok=True)
        tmp = target.with_suffix(".importing")
        copyfile(seed, tmp)
        require(digest(tmp) == expected, "first-row snapshot changed while copying")
        tmp.replace(target)
    # A later snapshot has its own embedded protocol and content checksum.
    # The native checker validates both when loading that snapshot.
    print("initial snapshot", signature, expected, flush=True)


def run(primary, tube, out, backend, cap, seed, expected):
    initialize(primary, tube, out, cap, seed, expected)
    result = sweep.replay(primary, tube, backend, out, cap)
    require(result["verified"] and result == sweep.replay(primary, tube, None, out, cap, check=True),
            "different saved replay")
    print("verified", len(result["checks"]), "peak", max(x["peak"] for x in result["checks"]))
    print("SHA256", digest(out), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("primary", "tube", "seed"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--sha256", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--max-states", type=int, required=True)
    ap.add_argument("--backend", type=Path, required=True)
    args = ap.parse_args()
    try:
        run(args.primary, args.tube, args.out, args.backend, args.max_states, args.seed, args.sha256)
    except InterruptedError:
        if not (os.getenv("RMQ_STOP_FILE") and Path(os.environ["RMQ_STOP_FILE"]).exists()):
            raise
        print("Saved independent exit replay for RMQ requeue", flush=True)


if __name__ == "__main__":
    main()
