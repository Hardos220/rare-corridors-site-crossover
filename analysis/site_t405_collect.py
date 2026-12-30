"""Authenticate the RMQ T405 native sweep and compare with GPUQ 8445, offline if requested."""
import argparse
import json
import subprocess
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

import site_priced_exit as direct
import site_t405_pair as worker
from site_h595_fourth import BASE, digest, require, save
from site_replay_audit import check_rmq

MANIFEST = "cd56e46422f904c640249a279d290271ec9ca6392ef02077a2675582e34af54d"
TASK = "bk2-T405-pair-12222"
COMMAND = "python -B -u site_t405_pair.py run "+MANIFEST
OFFER = BASE/"offer_T405_late_8445.json"
OFFER_SHA = "8912bcba6ba1705b19d781458f0cc1570df178f6bb1a6fc8e09a1f7e91f3b4ae"


def receipt(job, status, lines, manifest, raw, answers):
    require(status["id"] == job and status["node"] == "Пароварка" and status["state"] == "done"
            and status["exit_code"] == 0 and status["name"] == TASK and status["command"] == COMMAND,
            "unexpected T405 job or nonzero exit")
    require(sha256(manifest).hexdigest() == MANIFEST, "wrong manifest")
    meta = json.loads(manifest)
    report = json.loads(raw)
    require(meta["snapshot"] == worker.SEED_SHA and meta["source"] == 12222
            and meta["binaries"]["site_t405_pair.py"] == digest(Path(worker.__file__))
            and meta["binaries"]["site_h595_fourth.py"] == digest(Path(worker.util.__file__))
            and meta["sources"] == {k: sha256(v).hexdigest() for k, v in worker.code()[1].items()},
            "different T405 snapshot, worker or native build")
    expected = [f"manifest {MANIFEST} snapshot {worker.SEED_SHA}"]
    prefix, rows = worker.signature(meta["header"]), []
    for i, (req, reply, native) in enumerate(zip(meta["rows"], answers, meta["native"], strict=True)):
        peak, bits = reply["row"]["peak"], reply["bits"]
        row = worker.entry(req, prefix, bits, peak)
        require((i or peak >= worker.PEAK) and reply == {
            "row": row, "bits": bits, "manifest": MANIFEST, "native": native}, "changed native reply")
        prefix = row["prefix_sha256"]
        rows.append(row)
        expected.append(f"{i+1}/4 bits {bits} peak {peak} prefix {prefix}")
    expected.append("SHA256 "+sha256(raw).hexdigest())
    require(len(rows) == 4 and lines[-len(expected):] == expected
            and report == dict(meta["header"], rows=rows, complete=True, verified=True),
            "missing T405 transcript or inconsistent report")


def collect(job, folder, rmq, dest):
    info = json.loads(subprocess.check_output([str(rmq), "status", str(job), "--json"]))
    require(Path(info["cwd"]).resolve() == folder.resolve() and info["remote"]["state"] == "done"
            and info["remote"]["exit_code"] == 0, "T405 task incomplete or wrong stage")
    keys = ("id", "name", "command", "state", "exit_code", "cpu", "ram", "time_s", "started_at",
            "finished_at", "run_s", "restarts", "peak_ram")
    status = {k: info[k] for k in keys}
    status["node"] = info["where"]
    worker.inputs(folder, MANIFEST)
    manifest = (folder/"manifest.json").read_bytes()
    raw = (folder/"out"/worker.NAME).read_bytes()
    answers = [json.loads((folder/"out"/f"row{i}.json").read_bytes()) for i in range(4)]
    log = subprocess.check_output([str(rmq), "logs", str(job), "--tail", "10000"])
    kept = [s.decode("ascii") for s in log.splitlines()
            if s.startswith((b"manifest ", b"1/4 bits ", b"2/4 bits ", b"3/4 bits ", b"4/4 bits ", b"SHA256 "))]
    receipt(job, status, kept, manifest, raw, answers)
    save(dest/"status.json", worker.encode(status))
    save(dest/"log.txt", ("\n".join(kept)+"\n").encode("ascii"))
    save(dest/"manifest.json", manifest)
    save(dest/"native.json", worker.encode(answers))
    save(dest/"out"/worker.NAME, raw)


def compare(pair, replay):
    require(pair["engine"] == "pair" and replay["engine"] == "integer" and len(pair["rows"]) == 4
            and pair["verified"] is replay["verified"] is pair["complete"] is replay["complete"] is True
            and pair["rate_scale"] == replay["rate_scale"] == 3
            and pair["plan_sha256"] == replay["plan_sha256"] == worker.PLAN_SHA, "incomplete T405 comparison")
    for a, b in zip(pair["rows"], replay["rows"], strict=True):
        require(all(a[k] == b[k] for k in ("entrance", "selectors", "prices_sha256"))
                and 0 < b["upper_num"]*pair["scale"] <= a["upper_num"]*replay["scale"]
                and 100*a["upper_num"] < 99*pair["scale"], "unconfirmed T405 budget")


def verify(job, dest):
    import site_price_transfer as transfer

    target = dest/"out"/worker.NAME
    raw = target.read_bytes()
    check_rmq(target, {"path": target.as_posix(), "id": job, "sha256": sha256(raw).hexdigest()})
    manifest = (dest/"manifest.json").read_bytes()
    receipt(job, json.loads((dest/"status.json").read_bytes()), (dest/"log.txt").read_text("ascii").splitlines(),
            manifest, raw, json.loads((dest/"native.json").read_bytes()))
    require(digest(worker.PLAN) == worker.PLAN_SHA and digest(worker.INTEGER) == worker.INTEGER_SHA
            and digest(OFFER) == OFFER_SHA, "changed T405 sources")
    # The usual driver checks the integer encodings and prices. Re-export
    # the primary encodings too, including the native checkpoint key.
    header, requests, payloads = worker.requests()
    meta = json.loads(manifest)
    require(meta["header"] == header and requests == meta["rows"]
            and [worker.native_hash(data) for data in payloads] == meta["native"],
            "native T405 inputs do not match the plan")
    pair, replay = (direct.checked(worker.PLAN, file) for file in (target, worker.INTEGER))
    compare(pair, replay)
    proposal = json.loads(OFFER.read_bytes())
    costs = [Q(a["upper_num"], pair["scale"]) for a in pair["rows"]]
    rows = transfer.compare(json.loads(worker.PLAN.read_bytes()), proposal, costs)
    require(len(rows) == 4 and all(0 < Q(row["upper"]) < 1 for row in rows), "unverified new T405 tilt")
    result = {"method": "t405-paired-rows-and-late-prices-v1", "family": "T", "mode": "site",
              "rate_scale": 3, "plan_sha256": worker.PLAN_SHA, "offer_sha256": OFFER_SHA, "tilt": proposal["tilt"],
              "integer_sha256": worker.INTEGER_SHA, "pair_sha256": digest(target), "rows": rows,
              "rmq": job, "gpuq_integer": 8445, "verified": True, "plane_interval": False}
    save(dest/"late_prices.json", worker.encode(result))
    print("T405 exact checks: integer <= pair < 99/100; transferred rows < 1", proposal["tilt"])
    print("T405", target.as_posix(), digest(target), "late_prices", digest(dest/"late_prices.json"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job", type=int)
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--stage", type=Path)
    which.add_argument("--check", action="store_true")
    parser.add_argument("--rmq", type=Path, default=Path("rmq.cmd"))
    args = parser.parse_args()
    require(args.job > 0, "positive job ID required")
    dest = BASE/"rmq"/str(args.job)
    if not args.check:
        collect(args.job, args.stage, args.rmq, dest)
    verify(args.job, dest)


if __name__ == "__main__":
    main()
