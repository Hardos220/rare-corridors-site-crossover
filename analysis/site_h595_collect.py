"""Check the returned H595 integer rows against the native run and the RMQ receipt.

The output is a row comparison only. It supplies no T sweep or plane interval.
Run at the repository root. With --check no scheduler or stage is required.
"""
import argparse
import json
import subprocess
from hashlib import sha256
from pathlib import Path

import site_h595_fourth as primary
import site_h595_integer as worker
import site_rim_direct as rim
from site_exit_replay import require
from site_replay_audit import check_rmq

MANIFEST = "6da91fb50f40fb2fa6cefde4ee3992be8b81058e2725ed594bb7593714abc425"
PAIR = worker.PLAN.parent/"rmq/3352/out"/primary.NAME
PAIR_SHA = "d6c28bfddea90c2b4a52bca7a5ac44d851be9dd94cc6e48bb7a77b514fa2dcd1"
COMMAND = "python -B -u site_h595_integer.py run "+MANIFEST
NODE = "Пароварка"
TASK = "bk2-H595-integer-replay"


def validate_receipt(job, status, log, report, manifest, raw):
    require(status["id"] == job and status["name"] == TASK and status["node"] == NODE
            and status["state"] == "done" and status["exit_code"] == 0
            and status["command"] == COMMAND, "different or incomplete RMQ task")
    require(sha256(manifest).hexdigest() == MANIFEST, "wrong manifest")
    spec = json.loads(manifest)
    require(spec["worker"] == worker.digest(Path(worker.__file__))
            and spec["backend"] == worker.BACKEND_SHA and spec["checker"] == worker.replay.source_digest(),
            "different integer worker")
    require(report == json.loads(raw) and report["engine"] == "integer" and report["verified"] is True
            and report["complete"] is True and len(report["rows"]) == 4
            and all(report[k] == v for k, v in spec["header"].items()), "invalid H595 report")
    lines = [f"manifest {MANIFEST} backend {worker.BACKEND_SHA}"]
    for i, (row, request) in enumerate(zip(report["rows"], spec["rows"], strict=True), start=1):
        require(all(row[k] == v for k, v in request.items()), "different integer request")
        lines.append(f"{i}/4 peak {row['peak']} upper_num {row['upper_num']} prefix {row['prefix_sha256']}")
    lines.append("SHA256 "+sha256(raw).hexdigest())
    require(log[-len(lines):] == lines, "missing or inconsistent RMQ transcript")


def compare(pair, replay):
    require(pair["engine"] == "pair" and replay["engine"] == "integer"
            and pair["verified"] is replay["verified"] is True
            and pair["complete"] is replay["complete"] is True
            and pair["plan_sha256"] == replay["plan_sha256"] == worker.PLAN_SHA
            and len(pair["rows"]) == 4, "incomplete H comparison")
    for x, y in zip(pair["rows"], replay["rows"], strict=True):
        require(all(x[k] == y[k] for k in ("entrance", "selectors", "prices_sha256"))
                and 0 < y["upper_num"]*pair["scale"] <= x["upper_num"]*replay["scale"]
                and 100*x["upper_num"] < 99*pair["scale"], "unconfirmed H595 budget")


def collect(job, folder, rmq, dest):
    info = json.loads(subprocess.check_output([str(rmq), "status", str(job), "--json"]))
    require(Path(info["cwd"]).resolve() == folder.resolve()
            and info["remote"]["state"] == "done" and info["remote"]["exit_code"] == 0,
            "wrong stage or nonzero remote exit")
    fields = "id name command state exit_code cpu ram time_s started_at finished_at run_s restarts peak_ram"
    status = {k: info[k] for k in fields.split()}
    status["node"] = info["where"]
    worker.inputs(folder, MANIFEST)
    manifest = (folder/"manifest.json").read_bytes()
    raw = (folder/"out"/worker.NAME).read_bytes()
    data = json.loads(raw)
    for i, row in enumerate(data["rows"]):
        require(json.loads((folder/"out"/f"row{i}.json").read_bytes()) == row, "row file mismatch")
    log = subprocess.check_output([str(rmq), "logs", str(job), "--tail", "10000"])
    kept = [s.decode("ascii") for s in log.splitlines()
            if s.startswith((b"manifest ", b"1/4 peak ", b"2/4 peak ", b"3/4 peak ", b"4/4 peak ", b"SHA256 "))]
    validate_receipt(job, status, kept, data, manifest, raw)
    worker.save(dest/"status.json", status)
    primary.save(dest/"log.txt", ("\n".join(kept)+"\n").encode("ascii"))
    primary.save(dest/"manifest.json", manifest)
    primary.save(dest/"out"/worker.NAME, raw)


def verify(job, dest):
    target = dest/"out"/worker.NAME
    raw = target.read_bytes()
    manifest = (dest/"manifest.json").read_bytes()
    check_rmq(target, {"id": job, "path": target.as_posix(), "sha256": sha256(raw).hexdigest()})
    require(worker.digest(PAIR) == PAIR_SHA and worker.digest(worker.PLAN) == worker.PLAN_SHA,
            "wrong H595 primary or plan")
    jobs = rim.reconstruct(json.loads(worker.PLAN.read_bytes()))
    pair, replay = (rim.checked(worker.PLAN, p, jobs=jobs) for p in (PAIR, target))
    validate_receipt(job, json.loads((dest/"status.json").read_bytes()),
                     (dest/"log.txt").read_text("ascii").splitlines(), replay, manifest, raw)
    compare(pair, replay)
    print("H595 integer rows", [r["upper_num"] for r in replay["rows"]], "scale", replay["scale"])
    print("H595 exact checks: integer <= pair < 99/100; primary SHA256", PAIR_SHA)
    print("integer", target.as_posix(), sha256(raw).hexdigest())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("job", type=int)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--stage", type=Path)
    ap.add_argument("--rmq", type=Path, default=Path("rmq.cmd"))
    args = ap.parse_args()
    if args.job <= 0 or (args.stage is None) != args.check:
        ap.error("specify a positive job ID and either --check or --stage DIR")
    dest = worker.PLAN.parent/"rmq"/str(args.job)
    if not args.check:
        collect(args.job, args.stage, args.rmq, dest)
    verify(args.job, dest)


if __name__ == "__main__":
    main()
