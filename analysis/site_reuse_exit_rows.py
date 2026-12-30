"""Share only the four checked full-mask rows when changing the tube width."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from site_exit_replay import replay, require, write_record


def seed(exit_file, previous_tubes, report, expected, tubes, out, cap):
    """Pin and check the old job; the next replay verifies every imported protocol."""
    require(out.resolve() not in {v.resolve() for v in (report, exit_file, previous_tubes, tubes)},
            "new replay needs a separate output")
    source = report.read_bytes()
    require(sha256(source).hexdigest() == expected, "previous replay digest mismatch")
    old = replay(exit_file, previous_tubes, None, report, cap, check=True)
    require(sha256(report.read_bytes()).hexdigest() == expected and old == json.loads(source),
            "previous replay changed")
    data = tubes.read_bytes()
    new = json.loads(data)
    require(new["complete"] is True and new["method"] == "site-selector-tubes-v1"
            and all(new[key] == old[key] for key in ("family", "mask", "p"))
            and new["frontier_pruning"] == "none" and new["selectors"], "wrong replacement tubes")
    ref = dict(source=tubes.name, sha256=sha256(data).hexdigest())
    first = old["checks"][:4]
    require(len(first) == 4 and all(row["upper"] is True and row["slack"] >= 0 for row in first),
            "missing verified upper rows")
    entry = dict(old, inputs=[old["inputs"][0], ref], complete=False, checks=first)
    del entry["verified"]
    if out.exists():
        saved = json.loads(out.read_bytes())
        require(all(saved[k] == v for k, v in entry.items() if k not in ("complete", "checks"))
                and saved["checks"][:4] == first, "different replay prefix")
    else:
        write_record(out, entry)
    return entry


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("exit", "previous_tubes", "report", "tubes", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--max-states", type=int, required=True)
    args = parser.parse_args()
    seed(args.exit, args.previous_tubes, args.report, args.sha256, args.tubes, args.out, args.max_states)
    print("imported 4 upper rows", args.sha256, flush=True)


if __name__ == "__main__":
    main()
