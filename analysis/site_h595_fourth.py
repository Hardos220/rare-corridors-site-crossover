"""Finish the last H595 row from GPUQ #10946 with a portable native worker.

Run prepare and collect at the repository root. Only run needs the static
backend. It uses the Python standard library and the exact native input
exported by prepare. For collect save the RMQ receipt in folder/status.json
and the corresponding log lines in folder/log.txt. The native reply still
requires an independent integer transfer check.
"""
import argparse
import json
import os
import shutil
import struct
import subprocess
from hashlib import file_digest, sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

BASE = Path("results/followup_a100/bk_v2/cover")
SOURCE = BASE/"recovery_20261221/10946"
NAME = "priced_H595r14_long_12661743_pair.json"
PREFIX = "4ca2e773dcd6c9603bdb96febcb46a91f1438ae5f9907b6f723669759493819c"
LOG = "3e3d78dae94477a3e5dc4ee68516f25dfb6d048f4963d64be4993a1acc2c2215"
SNAPSHOT = "6959b2e83fe879f8688c3a838067de784016fcd6a153cd1dcc29749ab8e1c741"
SEED = "row3.52f3c248059e19219fd7ca4e.sweep"
BACKEND = "bde2030494398fc5aade77a30c1b1046e8788e59fd760d5266bf9ae195563dab"
FLAGS = ["--pair-masses", "--cliques"]
PEAK = 186_975_191


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def save(path, raw):
    if path.exists():
        require(path.read_bytes() == raw, f"changed file: {path}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix+".tmp")
    tmp.write_bytes(raw)
    tmp.replace(path)


def identity(payload):
    signature = sha256(b"pair-cliques-v1\n"+payload).hexdigest()
    require(SEED == f"row3.{signature[:24]}.sweep", "wrong fourth-row input")
    return {"method": "site-h595-native-row-v1", "source": 10946, "prefix_sha256": PREFIX,
            "snapshot_sha256": SNAPSHOT, "backend_sha256": BACKEND, "protocol_sha256": signature}


def reply(record, payload):
    bits, peak = record["bits"], record["peak"]
    require(record == dict(identity(payload), bits=bits, peak=peak)
            and type(bits) is int and 0 < bits < 0x7ff0000000000000
            and type(peak) is int and PEAK <= peak <= 250_000_000, "wrong native result")
    return f"{bits} {peak}"


def check_seed(seed):
    require(digest(seed) == SNAPSHOT, "wrong #10946 snapshot")
    with seed.open("rb") as stream:
        header = struct.unpack("<4Q", stream.read(32))
    require(header == (0xd041495253575032, 730, PEAK, 3_199_638), "wrong snapshot header")


def stage(folder, backend, seed, data):
    """Allow an empty directory reserved for an RMQ --after transfer."""
    request = identity(data)
    require(digest(backend) == BACKEND, "unexpected static backend")
    check_seed(seed)
    folder.mkdir(parents=True, exist_ok=True)
    require(not any(folder.iterdir()), "nonempty H595 staging directory")
    for src, name in ((backend, "backend.exe"), (seed, SEED), (Path(__file__), Path(__file__).name)):
        shutil.copyfile(src, folder/name)
        require(digest(src) == digest(folder/name), "failed to stage "+name)
    save(folder/"row3.in", data)
    require(identity((folder/"row3.in").read_bytes()) == request, "changed staged request")
    print("prepared", request, flush=True)


def worker(folder):
    """Stage the original snapshot once. Later native checkpoints take precedence."""
    payload = (folder/"row3.in").read_bytes()
    request = identity(payload)
    seed, backend = folder/SEED, folder/"backend.exe"
    target = folder/"out"/"row3.json"
    require(digest(backend) == BACKEND, "changed binary")
    check_seed(seed)
    print("initial snapshot", SEED, SNAPSHOT, "input", request["protocol_sha256"], flush=True)
    if not target.exists():
        work = folder/"work"/SEED
        if not work.exists():
            work.parent.mkdir(parents=True, exist_ok=True)
            tmp = work.with_suffix(".importing")
            shutil.copyfile(seed, tmp)
            require(digest(tmp) == SNAPSHOT, "invalid snapshot copy")
            tmp.replace(work)
        env = dict(os.environ, SITE_SWEEP_CHECKPOINT=str(work.resolve()))
        result = subprocess.run([str(backend.resolve()), *FLAGS], input=payload,
                                stdout=subprocess.PIPE, env=env, check=False)
        if result.returncode == 2 and (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
            print("Saved fourth-row checkpoint for RMQ requeue", flush=True)
            return
        result.check_returncode()
        bits, peak = map(int, result.stdout.split())
        record = dict(request, bits=bits, peak=peak)
        reply(record, payload)
        save(target, (json.dumps(record, indent=2)+"\n").encode("ascii"))
    print("native", reply(json.loads(target.read_bytes()), payload))
    print("SHA256", digest(target), flush=True)


class Prepared(Exception):
    """Stop the producer at its native call, before assigning a value to the row."""


def checked_reply(folder, payload, job):
    from site_replay_audit import check_rmq

    path = folder/"out/row3.json"
    raw = path.read_bytes()
    check_rmq(path, {"path": path.as_posix(), "id": job, "sha256": sha256(raw).hexdigest()})
    status = json.loads((folder/"status.json").read_bytes())
    log = (folder/"log.txt").read_text(encoding="utf-8").splitlines()
    signed = identity(payload)["protocol_sha256"]
    result = reply(json.loads(raw), payload)
    require(status["command"].split()[-2:] == ["site_h595_fourth.py", "run"]
            and f"native {result}" in log
            and f"initial snapshot {SEED} {SNAPSHOT} input {signed}" in log,
            "missing H595 restart receipt")
    return result


def local(folder, *, backend=None, out=None, job=None):
    import site_h595_resume as old
    import site_strip_certify as driver

    require((backend is None) != (out is None) and (out is None) == (job is None),
            "select prepare or collect")
    plan = BASE/"plan_H595r14_long_12661743.json"
    original = BASE/"recovery_20261220/8450/out"/NAME
    source = SOURCE/"out"/NAME
    require(digest(source) == PREFIX and digest(SOURCE/"log.txt") == LOG, "wrong #10946 evidence")
    first, _ = old.validate(plan, original, source)
    prefix = json.loads(source.read_bytes())
    require(len(prefix["rows"]) == 3 and prefix["rows"][:1] == first["rows"]
            and prefix["complete"] is prefix["verified"] is False
            and all(v["upper_num"]*100 < 99*prefix["scale"] for v in prefix["rows"]),
            "wrong H595 prefix or row budget")
    require(f"imported sweep row1.d37fa570da4d28ab96a0e2c0.sweep {old.SNAPSHOT}"
            in (SOURCE/"log.txt").read_text().splitlines(), "missing #8450 import")
    seed = source.with_suffix(".work")/"91ff09e8136e9e57ba8a225a"/SEED
    if backend is None:
        check_seed(seed)

    def native(command, *, input, env, **kwargs):
        data = input.encode("ascii")
        require(command[1:] == FLAGS and Path(env["SITE_SWEEP_CHECKPOINT"]).name == SEED,
                "different native command or checkpoint")
        if backend is not None:
            stage(folder, backend, seed, data)
            raise Prepared
        return subprocess.CompletedProcess(command, 0, stdout=checked_reply(folder, data, job), stderr="")

    # Regenerate the rational prices, the three prefix signatures and the
    # exact fourth request in both passes. Use the driver's own bit conversion.
    with TemporaryDirectory() as tmp:
        copy = Path(tmp)/NAME
        driver.write_json_atomic(copy, prefix)
        try:
            with patch.object(driver, "subprocess", SimpleNamespace(run=native)):
                result = old.rim.sweep(plan, copy, "pair", old.CAP, Path("backend.exe"))
        except Prepared:
            return
        require(out is not None and result["complete"] and result["rows"][:3] == prefix["rows"]
                and len(result["rows"]) == 4, "incomplete H595 sweep")
        save(out, copy.read_bytes())
        print("all four below 99/100", all(v["upper_num"]*100 < 99*result["scale"]
                                          for v in result["rows"]))
        print("SHA256", digest(out), flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    cmds = parser.add_subparsers(dest="mode", required=True)
    prepare = cmds.add_parser("prepare")
    prepare.add_argument("folder", type=Path)
    prepare.add_argument("backend", type=Path)
    cmds.add_parser("run")
    collect = cmds.add_parser("collect")
    collect.add_argument("folder", type=Path)
    collect.add_argument("job", type=int)
    collect.add_argument("out", type=Path)
    args = parser.parse_args(argv)
    if args.mode == "run":
        worker(Path.cwd())
    elif args.mode == "prepare":
        local(args.folder, backend=args.backend)
    else:
        local(args.folder, out=args.out, job=args.job)


if __name__ == "__main__":
    main()
