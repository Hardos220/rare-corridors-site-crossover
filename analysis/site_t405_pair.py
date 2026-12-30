"""Portable T405 sweep, resumed from the first native checkpoint of GPUQ 12222.

Use build, prepare, pack at the repository root, then run in the staged folder.
Only the last step runs the transfer. The input digest is that of the original
driver. The manifest also records the separate native build and its only source
change, a longer interval between routine writes of the multi-GB snapshot.
"""
import argparse
import json
import os
import shutil
import struct
import subprocess
import zlib
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import site_h595_fourth as util
from site_h595_fourth import BASE, FLAGS, digest, require, save

PLAN = BASE/"plan_T405r9_long_10817.json"
PLAN_SHA = "b3a28bdb51c60e170f2a9a285607d8a3deeeab9037b6fd9f02dd512a67228483"
INTEGER = BASE.parents[1]/"8445/out/priced_T405r9_long_10817_integer.json"
INTEGER_SHA = "b25a77371f72763e59f712ba141f27b1db721cfe0dc1dca3db7d93fc60e215c2"
NAME = "priced_T405r9_long_10817_pair.json"
KEY = "e1f4f520423025529fa2f329"
FIRST = "row0.2273812dcc34c76262b5ac8d.sweep"
SEED = BASE/"recovery_20261221_T405/12222/out"/(NAME[:-5]+".work")/KEY/FIRST
SEED_SHA = "65efd04f4e72e18ab1f1bfccdc93c2863a5bc43c7ada5911c76fb4edb73fa161"
SIZE = 2_058_923_592
PEAK = 214_719_251
HEADER = (0x5041495253575032, 348, PEAK, 17_978_736, 0)
CAP = 2_050_000_000
CHUNK = 16 << 20
BUILD = ["-O3", "-std=c++20", "-static", "-DSITE_PAIR_MASSES", "-fno-fast-math",
         "-ffp-contract=off", "-Wl,--no-insert-timestamp"]


def encode(data):
    return (json.dumps(data, sort_keys=True, indent=2)+"\n").encode("ascii")


def signature(data):
    return sha256(json.dumps(data, sort_keys=True).encode("ascii")).hexdigest()


def native_hash(raw):
    return sha256(b"pair-cliques-v1\n"+raw).hexdigest()


def code():
    names = ["site_priced_exit.py", "site_induced_exit.py", "site_exit_tubes.py",
             "site_parent_relations.py", "site_exit_bridges.py", "site_contact_profiles.py",
             "site_certificate_crosscheck.py", "site_exit_replay.py", "site_strip_certify.py",
             "strip_decay.py", "site_frontier.cpp", "site_pair_masses.hpp"]
    files = [Path(__file__).with_name(n).read_bytes().replace(b"\r\n", b"\n") for n in names]
    original = sha256(b"".join(files)).hexdigest()
    require(original == "70719eabb9c2225500523cc975fe3c288ea2e70ae0f62ebaf7efbae8163fb4a1",
            "driver changed since GPUQ #12222")
    old = b"Clock::now()-saved >= std::chrono::seconds(90)"
    require(files[-1].count(old) == 1, "missing checkpoint timer")
    files[-1] = files[-1].replace(old, old.replace(b"(90)", b"(900)"))
    return original, dict(zip(names[-2:], files[-2:], strict=True))


def build(folder, compiler):
    _, sources = code()
    folder.mkdir(parents=True, exist_ok=True)
    for name, raw in sources.items():
        save(folder/name, raw)
    require(not (folder/"backend.exe").exists(), "use a new output directory")
    subprocess.run([str(compiler.resolve()), *BUILD, "site_frontier.cpp", "-o", "backend.exe"],
                   cwd=folder, check=True)
    print("backend", digest(folder/"backend.exe"))


def protocol(plan, job, i):
    """Export the exact driver bytes without ever supplying a synthetic answer."""
    import site_priced_exit as direct
    import site_strip_certify as driver

    class Exported(Exception):
        pass

    def capture(command, *, input, env, **kwargs):
        raw = input.encode("ascii")
        expected = f"row{i}.{native_hash(raw)[:24]}.sweep"
        require(command[1:] == FLAGS and Path(env["SITE_SWEEP_CHECKPOINT"]).name == expected,
                "unexpected native protocol")
        raise Exported(raw)

    with TemporaryDirectory() as temp, patch.object(driver, "subprocess", SimpleNamespace(run=capture)):
        try:
            direct.pair_sum(plan, job, Path("backend.exe"), CAP, Path(temp)/f"row{i}.json")
        except Exported as exported:
            return exported.args[0]
    raise ValueError("native call missing")


def requests():
    import site_priced_exit as direct

    require(digest(PLAN) == PLAN_SHA and digest(INTEGER) == INTEGER_SHA, "changed T405 sources")
    plan, replay = (json.loads(p.read_bytes()) for p in (PLAN, INTEGER))
    header = {k: v for k, v in replay.items() if k not in ("rows", "verified", "complete")}
    header.update(engine="pair", scale=direct.SCALE, max_states=CAP, code_sha256=code()[0])
    require(signature(header)[:24] == KEY, "wrong #12222 driver header")
    jobs = direct.reconstruct(plan)
    rows, payloads = [], []
    for i, (job, known) in enumerate(zip(jobs, replay["rows"], strict=True)):
        raw = protocol(plan, job, i)
        prices = [(e, str(v)) for e, v in zip(*job[2:], strict=True)]
        entry = {"entrance": list(list(direct.integer.PREDECESSORS["T"])[i]),
                 "prices_sha256": sha256(repr(prices).encode()).hexdigest(), "selectors": len(prices)}
        require(all(known[k] == v for k, v in entry.items()), "different #8445 price list")
        check = direct.integer_payload(plan, i, job, CAP).encode("ascii")
        entry["protocol_sha256"] = sha256(check).hexdigest()
        rows.append(entry)
        payloads.append(raw)
    require(len(rows) == 4, "four T405 entrances required")
    return header, rows, payloads


def prepare(folder, binary_dir):
    header, rows, payloads = requests()
    folder.mkdir(parents=True, exist_ok=True)
    require(not any(folder.iterdir()), "use an empty T405 staging directory")
    _, sources = code()
    for name, raw in sources.items():
        require((binary_dir/name).read_bytes() == raw, "wrong native sources")
    files = [Path(__file__), Path(util.__file__), binary_dir/"backend.exe"]
    for path in files:
        shutil.copyfile(path, folder/path.name)
    for i, data in enumerate(payloads):
        save(folder/f"row{i}.in", data)
    meta = {"method": "site-t405-portable-pair-v1", "source": 12222, "snapshot": SEED_SHA,
            "header": header, "rows": rows, "native": [native_hash(p) for p in payloads],
            "binaries": {p.name: digest(p) for p in files}, "build": BUILD, "checkpoint_seconds": 900,
            "sources": {key: sha256(raw).hexdigest() for key, raw in sources.items()}}
    path = folder/"manifest.json"
    save(path, encode(meta))
    require(inputs(folder, digest(path)) == (meta, payloads), "failed export")
    print("manifest", digest(path), "native", meta["native"], flush=True)


def inputs(folder, signed):
    raw = (folder/"manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == signed, "wrong T405 manifest")
    meta = json.loads(raw)
    require(meta["snapshot"] == SEED_SHA and signature(meta["header"])[:24] == KEY
            and meta["build"] == BUILD and meta["checkpoint_seconds"] == 900
            and len(meta["rows"]) == len(meta["native"]) == 4, "bad T405 specification")
    for path in [Path(__file__), Path(util.__file__), folder/"backend.exe"]:
        require(digest(path) == meta["binaries"][path.name] == digest(folder/path.name),
                "different worker or backend")
    payloads = []
    for i, code_hash in enumerate(meta["native"]):
        data = (folder/f"row{i}.in").read_bytes()
        lines = data.splitlines()
        require(native_hash(data) == code_hash and len(lines) == 817 and
                list(map(int, lines[0].split())) == [4, 4600967451314246124, 4603534503101847307, 816, CAP],
                "different T405 row")
        payloads.append(data)
    require(FIRST == f"row0.{meta['native'][0][:24]}.sweep", "wrong first native request")
    return meta, payloads


def stopped():
    return bool((stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists())


def parts(folder):
    return [folder/"seed"/f"{i:03}.z" for i in range((SIZE+CHUNK-1)//CHUNK)]


def pack(folder, signed):
    """Compress in resumable chunks to fit the RMQ network project limit."""
    inputs(folder, signed)
    h = sha256()
    with SEED.open("rb") as src:
        for i, part in enumerate(parts(folder)):
            data = src.read(CHUNK)
            require(len(data) == min(CHUNK, SIZE-i*CHUNK), "truncated GPUQ snapshot")
            h.update(data)
            if not part.exists():
                save(part, zlib.compress(data, 1))
            require(zlib.decompress(part.read_bytes()) == data, "corrupt packed chunk")
            if progress := os.getenv("RMQ_PROGRESS_FILE"):
                Path(progress).write_text(f"{i+1}/{len(parts(folder))} T405 snapshot")
            if stopped():
                return
        require(not src.read(1) and h.hexdigest() == SEED_SHA, "different GPUQ snapshot")
    total = sum(p.stat().st_size for p in folder.rglob("*") if p.is_file())
    require(total < 1_000_000_000, "bundle too large for network worker")
    print("T405 bytes", total, "snapshot", h.hexdigest(), flush=True)


def restore(folder, path):
    if path.exists():
        return  # native atomic checkpoint from a previous attempt
    tmp = path.with_suffix(".importing")
    h = sha256()
    with tmp.open("wb") as out:
        for i, part in enumerate(parts(folder)):
            data = zlib.decompress(part.read_bytes())
            require(len(data) == min(CHUNK, SIZE-i*CHUNK), "bad T405 chunk size")
            out.write(data)
            h.update(data)
            if stopped():
                raise InterruptedError
    with tmp.open("rb") as check:
        require(h.hexdigest() == SEED_SHA and struct.unpack("<5Q", check.read(40)) == HEADER,
                "wrong T405 snapshot")
    tmp.replace(path)


def entry(request, prefix, bits, peak):
    require(type(bits) is int and 0 < bits < 0x7ff0000000000000 and type(peak) is int
            and 0 < peak <= CAP, "invalid native result")
    numerator, denominator = struct.unpack("<d", struct.pack("<Q", bits))[0].as_integer_ratio()
    value = (numerator*(1 << 128)+denominator-1)//denominator
    row = dict(request, upper_num=value, peak=peak)
    row["prefix_sha256"] = sha256((prefix+json.dumps(row, sort_keys=True)).encode()).hexdigest()
    return row


def run(folder, signed):
    meta, payloads = inputs(folder, signed)
    print("manifest", signed, "snapshot", SEED_SHA, flush=True)
    prefix, rows = signature(meta["header"]), []
    for i, (request, raw) in enumerate(zip(meta["rows"], payloads, strict=True)):
        if stopped():
            raise InterruptedError
        target = folder/"out"/f"row{i}.json"
        work = folder/"work"/f"row{i}.{meta['native'][i][:24]}.sweep"
        if target.exists():
            old = json.loads(target.read_bytes())
            bits, peak = old["bits"], old["row"]["peak"]
        else:
            work.parent.mkdir(parents=True, exist_ok=True)
            if not i:
                restore(folder, work)
            env = dict(os.environ, SITE_SWEEP_CHECKPOINT=str(work.resolve()))
            result = subprocess.run([str((folder/"backend.exe").resolve()), *FLAGS], input=raw,
                                    stdout=subprocess.PIPE, env=env, check=False)
            if result.returncode == 2 and stopped():
                raise InterruptedError
            result.check_returncode()
            bits, peak = map(int, result.stdout.split())
        row = entry(request, prefix, bits, peak)
        require(i or peak >= PEAK, "lost first checkpoint peak")
        save(target, encode({"row": row, "bits": bits, "native": meta["native"][i], "manifest": signed}))
        prefix = row["prefix_sha256"]
        rows.append(row)
        print(f"{i+1}/4 bits {bits} peak {peak} prefix {prefix}", flush=True)
    data = dict(meta["header"], rows=rows, complete=True, verified=all(r["upper_num"] < 1 << 128 for r in rows))
    save(folder/"out"/NAME, encode(data))
    print("SHA256", digest(folder/"out"/NAME), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="task", required=True)
    for action, arg in (("build", "compiler"), ("prepare", "binary_dir"), ("pack", "signed"), ("run", "signed")):
        cmd = commands.add_parser(action)
        if action != "run":
            cmd.add_argument("folder", type=Path)
        cmd.add_argument(arg, type=str if arg == "signed" else Path)
    args = parser.parse_args()
    if args.task == "build":
        build(args.folder, args.compiler)
    elif args.task == "prepare":
        prepare(args.folder, args.binary_dir)
    elif args.task == "pack":
        pack(args.folder, args.signed)
    else:
        try:
            run(Path.cwd(), args.signed)
        except InterruptedError:
            if not stopped():
                raise
            print("T405 stopped for RMQ requeue", flush=True)


if __name__ == "__main__":
    main()
