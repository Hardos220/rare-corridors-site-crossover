"""Check the long H595 sweep, its restart and the two repriced sums of #3190.

Use from the repository root. The saved integer transfers are checked against
regenerated protocols. A successful H run by itself gives no crossover interval.
"""
import argparse
import json
import os
import subprocess
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import site_h595_collect as collect
import site_h595_fourth as native
import site_h595_resume as restart
import site_price_transfer as transfer
import site_quotient_window as window
import site_rim_direct as rim
import site_strip_certify as driver
from site_exit_replay import require
from site_h596_certificate import LIFT, TUBE
from site_precision_summary import BASE, INDEX
from site_replay_audit import check_lift_report, check_rmq, digest

PLAN = collect.worker.PLAN
FIRST = BASE/"recovery_20261220/8450/out"/native.NAME
PREFIX = native.SOURCE/"out"/native.NAME
PRIMARY = collect.PAIR
REPLAY = BASE/"rmq/3397/out"/collect.worker.NAME
OFFER = BASE/"offer_H595_long_outer_tube_126740.json"
GROUP = (PLAN, PRIMARY, REPLAY, OFFER)
PINS = {
    PLAN: collect.worker.PLAN_SHA, FIRST: restart.PREFIX, PREFIX: native.PREFIX,
    native.SOURCE/"log.txt": native.LOG, PRIMARY: collect.PAIR_SHA, INDEX: window.AUDIT,
    REPLAY: "eed922a143e2d5f7c8e233ff4e4398cc24170641e1e79431870a8203dcdea88c",
    OFFER: "d71c36355276b9e522f0f68805237062cc178f7ee68292139d8fe61a3647658d",
    PRIMARY.with_name("row3.json"): "9128e49c0e7ad14c8daef902a0f87a16e9940a16725aebe32a336be1ff60c422",
    REPLAY.parents[1]/"manifest.json": collect.MANIFEST,
}


def read(path):
    return json.loads(path.read_bytes())


def sources():
    files = [*PINS, TUBE, LIFT]
    for path in (PRIMARY, REPLAY, LIFT, TUBE):
        files.extend([path.parents[1]/"log.txt", path.parents[1]/("exit.json" if path == TUBE else "status.json")])
    hashes = {p.as_posix(): digest(p) for p in files}
    require(__debug__ and all(hashes[p.as_posix()] == pin for p, pin in PINS.items()),
            "changed H595 source or disabled assertions")
    return hashes


def check_gpuq(job, path):
    """Check both the fixed audit and the downloaded successful end of the run."""
    require(digest(INDEX) == window.AUDIT, "unrecognized GPUQ index")
    record, = [entry for entry in read(INDEX)["jobs"] if entry["id"] == job]
    file, = [item for item in record["files"] if item["path"] == path.as_posix()]
    folder = path.parents[1]
    log = (folder/"log.txt").read_text("utf-8").splitlines()
    require(folder.name == str(job) and record["state"] == "COMPLETED" and record["exit_code"] == 0
            and file["sha256"] == digest(path) and read(folder/"exit.json") == {
                "exit_code": 0, "ended_at": record["ended_at"]}
            and log[-1] == f"[gpuq] {record['ended_at']} job {job} finished, exit code 0",
            "unmatched GPUQ data, log or exit code")
    return file


def receipts():
    roots = read(PRIMARY), read(REPLAY)
    pair, integer = roots
    prefix = read(PREFIX)
    first, _ = restart.validate(PLAN, FIRST, PREFIX)
    require(prefix["rows"][:1] == first["rows"] and
            prefix == dict(pair, rows=pair["rows"][:3], complete=False, verified=False)
            and "imported sweep row1.d37fa570da4d28ab96a0e2c0.sweep "+restart.SNAPSHOT
            in (native.SOURCE/"log.txt").read_text("utf-8").splitlines(), "unmatched H595 restart")
    dest = REPLAY.parents[1]
    check_rmq(REPLAY, {"id": 3397, "path": REPLAY.as_posix(), "sha256": PINS[REPLAY]})
    collect.validate_receipt(3397, read(dest/"status.json"), (dest/"log.txt").read_text("ascii").splitlines(),
                             integer, (dest/"manifest.json").read_bytes(), REPLAY.read_bytes())
    collect.compare(*roots)
    file = check_gpuq(8408, TUBE)
    lift, = read(INDEX)["rmq_lifts"]
    require(lift["id"] == 3103 and Path(lift["path"]) == LIFT and file["selectors"] == 404
            and check_lift_report(TUBE, LIFT, lift) == 404, "missing H tube replay")
    require(read(OFFER)["lower_h"] == {"rule": "honeycomb-priced-remainder-v1",
                                      "path": TUBE.as_posix(), "sha256": file["sha256"]},
            "unconfirmed H lift reference")
    return {"entrances": 4, "selectors": sum(r["selectors"] for r in pair["rows"]),
            "tube_checks": 404, "rmq": [3103, 3352, 3397], "gpuq": [8408], "prefixes": [8450, 10946]}


def check_fourth(plan, job, pair):
    """Regenerate the exact native request and decode the logged reply, without a snapshot."""
    folder = PRIMARY.parents[1]
    status = read(folder/"status.json")

    def reply(command, *, input, env, **kwargs):
        data = input.encode("ascii")
        require(command[1:] == native.FLAGS and Path(env["SITE_SWEEP_CHECKPOINT"]).name == native.SEED
                and status["input_sha256"] == sha256(data).hexdigest()
                and status["worker_sha256"] == digest(Path(native.__file__)), "H595 native input or worker")
        return subprocess.CompletedProcess(command, 0, stdout=native.checked_reply(folder, data, 3352), stderr="")

    with TemporaryDirectory() as tmp, patch.object(driver, "subprocess", SimpleNamespace(run=reply)):
        num, peak = rim.direct.pair_sum(plan, job, Path("backend.exe"), restart.CAP, Path(tmp)/"row3.json")
    row = pair["rows"][3]
    require((num, peak) == (row["upper_num"], row["peak"]), "unmatched H595 fourth row")


def check_prices(rows, pair):
    require(len(rows) == len(pair["rows"]) == 4, "missing H price rows")
    for row, old in zip(rows, pair["rows"], strict=True):
        base = Q(old["upper_num"], pair["scale"])
        a, b = Q(row["strong_upper"]), Q(row["anchor_upper"])
        require(0 < base == Q(row["raw_upper"]) < Q(99, 100)
                and 0 <= Q(row["remainder"]) <= base
                and 0 <= min(a, b) and max(a, b) == Q(row["upper"]) < 1, "H595 price bound failed")


def verify_prices():
    plan, offer = read(PLAN), read(OFFER)
    jobs = rim.reconstruct(plan)
    pair, integer = (rim.checked(PLAN, source, jobs=jobs) for source in (PRIMARY, REPLAY))
    collect.compare(pair, integer)
    check_fourth(plan, jobs[3], pair)
    require(offer["tilt"] == "6337/5000" and plan["p"] == "119/200" and plan["mask"] == [14, -11, 36]
            and [len(row[2]) for row in jobs] == [124, 124, 126, 126], "unexpected H geometry or tilt")
    limits = [Q(row["upper_num"], pair["scale"]) for row in pair["rows"]]
    rows = transfer.compare(plan, offer, limits, original=jobs)
    check_prices(rows, pair)
    return rows


def stage(label):
    print(label, flush=True)
    if progress := os.getenv("RMQ_PROGRESS_FILE"):
        Path(progress).write_text(label, encoding="ascii")
    if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
        raise SystemExit("Stopped at a certificate checkpoint")


def checkpoint(path, key, compute):
    """Only --out can resume. A separate --check always reruns the comparison."""
    if path is not None and path.exists():
        saved = read(path)
        require(saved["key"] == key, "different checkpoint inputs")
        return saved["result"]
    result = compute()
    if path is not None:
        collect.worker.save(path, {"key": key, "result": result})
    return result


def code_digest():
    here = Path(__file__).parent
    return sha256(b"".join(p.name.encode()+bytes.fromhex(digest(p))
                           for p in sorted(here.glob("site_*")) if p.suffix in (".py", ".cpp", ".hpp"))).hexdigest()


def verify(out=None):
    before = sources()
    key = {"sources": before, "code": code_digest()}
    work = out.with_suffix(".work") if out else None
    audit = checkpoint(work/"receipts.json" if work else None, key, receipts)
    stage("1/2 H595 receipts and 404 H596 tubes")
    rows = checkpoint(work/"prices.json" if work else None, key, verify_prices)
    check_prices(rows, read(PRIMARY))
    require(sources() == before and code_digest() == key["code"] and audit["selectors"] == 500,
            "changed data or incomplete H595 coverage")
    result = {"method": "site-h595-outer-prices-v1", "verified": True, "plane_interval": False,
              "mode": "site", "family": "H", "p": "119/200", "tilt": "6337/5000",
              "mask": [14, -11, 36], "rows": rows, "replay": audit, "sources": before}
    if out:
        collect.worker.save(out, result)
    stage("2/2 H595 prices from both arithmetic implementations")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--check", type=Path)
    args = parser.parse_args()
    path = args.out or args.check
    result = verify(args.out)
    require(result == read(path), "different H595 comparison")
    print("H595, no plane interval; upper rows", [float(Q(r["upper"])) for r in result["rows"]])
    print("SHA256", digest(path))


if __name__ == "__main__":
    main()
