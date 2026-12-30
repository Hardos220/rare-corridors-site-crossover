"""Complete a pinned partial honeycomb sweep in a fresh RMQ output directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path

from site_induced_exit import CLIQUE_LAYOUT, RULE, certify, validate_rows
from site_strip_certify import METHOD, SCALE, Preempted


def finish(source, prefix_sha, snapshot_sha, backend, out):
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != prefix_sha:
        raise ValueError("wrong H prefix")
    doc = json.loads(raw)
    record, = doc["results"].values()
    if not (doc["method"] == METHOD and doc["family"] == "H" and record["exit_rule"] == RULE
            and record["layout"] == CLIQUE_LAYOUT and record["frontier_pruning"] == "none"
            and record["scale"] == SCALE and len(record["rows"]) == 3):
        raise ValueError("expected three unpruned H rows")
    validate_rows("H", record, partial=True)
    mask = tuple(record["mask"][k] for k in ("radius", "bottom", "top"))
    saved = certify("H", mask, record["p"], record["q"], record["factors"],
                    record["max_states"], backend, out, pair_masses=True, cliques=True,
                    resume_from=source, resume_digests=(prefix_sha, snapshot_sha))
    result, = saved["results"].values()
    rows = validate_rows("H", result, rows_only=True)
    if not (saved == json.loads(out.read_bytes()) and result["complete"] is True
            and len(rows) == 4 and result["rows"][:3] == record["rows"]):
        raise ValueError("different completed H rows")
    print("H rows", *map(float, rows), "raw verified", result["verified"])
    print("SHA256", hashlib.sha256(out.read_bytes()).hexdigest(), flush=True)
    return saved


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("--prefix-sha256", required=True)
    ap.add_argument("--snapshot-sha256", required=True)
    ap.add_argument("--backend", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    try:
        finish(args.source, args.prefix_sha256, args.snapshot_sha256, args.backend, args.out)
    except Preempted:
        if not (os.getenv("RMQ_STOP_FILE") and Path(os.environ["RMQ_STOP_FILE"]).exists()):
            raise
        print("Saved H row for RMQ requeue", flush=True)


if __name__ == "__main__":
    main()
