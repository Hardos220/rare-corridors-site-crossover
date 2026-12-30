"""Resume only the paid H595 sweep from GPUQ #8450, in a new output tree."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch

import site_rim_direct as rim
from site_priced_exit import require
from site_strip_certify import connection_sum, write_json_atomic

PREFIX = "05b3227cc454b96ab631c40d807857c2c3747df72952bd19dab558749a70c816"
SNAPSHOT = "4253f96b55920de99c303535b2365c6f8c8d7949d1c7d4e657bdb932ebf60158"
PLAN = "eddda15b0ece47db29ec8ffddb58b36786f4921be2a465aa0abc267a1214ef9f"
CAP = 250_000_000


def validate(plan, source, out):
    require(__debug__ and source.resolve() != out.resolve() and plan.resolve() != out.resolve()
            and source.with_suffix(".work").resolve() != out.with_suffix(".work").resolve(),
            "enable assertions and use a new output tree")
    raw = source.read_bytes()
    require(sha256(raw).hexdigest() == PREFIX and sha256(plan.read_bytes()).hexdigest() == PLAN,
            "wrong #8450 source or plan")
    prefix = json.loads(raw)
    require(prefix["code_sha256"] == rim.source_digest("pair") and prefix["plan_sha256"] == PLAN
            and prefix["max_states"] == CAP and len(prefix["rows"]) == 1
            and not prefix["complete"], "incompatible #8450 code or prefix")
    header = {k: v for k, v in prefix.items() if k not in ("rows", "complete", "verified")}
    key = sha256(json.dumps(header, sort_keys=True).encode()).hexdigest()[:24]
    require(key == "91ff09e8136e9e57ba8a225a", "incompatible #8450 signature")
    seed = source.with_suffix(".work")/key/"row1.json"
    if out.exists():
        previous = json.loads(out.read_bytes())
        require(previous["rows"][:1] == prefix["rows"], "lost #8450 row")
    return prefix, seed


def finish(plan, source, backend, out):
    prefix, seed = validate(plan, source, out)
    if not out.exists():
        write_json_atomic(out, prefix)

    def resume(*args, **kwargs):
        # The native driver derives the snapshot filename from the complete
        # unpruned integer-bit protocol. Existing new checkpoints take precedence.
        if kwargs["checkpoint_path"].name == "row1.json":
            kwargs["resume_sweep"] = seed, CAP, SNAPSHOT
        return connection_sum(*args, **kwargs)

    print("GPUQ #8450 prefix", PREFIX, "plan", PLAN, flush=True)
    with patch.object(rim.direct, "connection_sum", resume):
        result = rim.sweep(plan, out, "pair", CAP, backend)
    require(result["complete"] and len(result["rows"]) == 4 and result["rows"][:1] == prefix["rows"]
            and json.loads(out.read_bytes()) == result, "invalid completed H595 rows")
    print("H595 pair", result["verified"],
          "all below 99/100", all(row["upper_num"]*100 < 99*result["scale"] for row in result["rows"]))
    print("SHA256", sha256(out.read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("plan", type=Path)
    ap.add_argument("source", type=Path)
    ap.add_argument("--backend", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    finish(args.plan, args.source, args.backend, args.out)
