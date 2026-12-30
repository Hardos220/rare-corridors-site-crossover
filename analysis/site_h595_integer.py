"""Independent integer replay of the four long H595 rows on a stdlib-only node.

Prepare at the repository root; run in the new bundle directory. Keep the
manifest digest as the worker argument. After transfer, check the report with
site_rim_direct.checked and the RMQ receipt before combining it with other data.
"""
import argparse
import json
import os
import shutil
from hashlib import sha256
from pathlib import Path

import site_exit_replay as replay
from site_exit_replay import require

PLAN = Path("results/followup_a100/bk_v2/cover/plan_H595r14_long_12661743.json")
PLAN_SHA = "eddda15b0ece47db29ec8ffddb58b36786f4921be2a465aa0abc267a1214ef9f"
BACKEND_SHA = "b338642f9e8a0872ee88417688189838f2d2e3f9a18c238e44bee06d8e36fe6e"
NAME = "priced_H595r14_long_12661743_integer.json"
CAP = 85_000_000


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def save(path, data):
    raw = (json.dumps(data, sort_keys=True, indent=2)+"\n").encode("ascii")
    if path.exists():
        require(path.read_bytes() == raw, f"different saved record: {path}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_bytes(raw)
    tmp.replace(path)


def prepare(folder, backend):
    import site_rim_direct as rim

    require(digest(PLAN) == PLAN_SHA and digest(backend) == BACKEND_SHA, "wrong H595 input")
    folder.mkdir(parents=True, exist_ok=True)
    require(not any(folder.iterdir()), "use an empty staging directory")
    plan = json.loads(PLAN.read_bytes())
    jobs = rim.reconstruct(plan)
    header = {"method": rim.METHOD, "family": "H", "mode": "site", "engine": "integer",
              "p": plan["p"], "mask": plan["mask"], "tilt": plan["tilt"], "plan_sha256": PLAN_SHA,
              "rate_scale": 1, "code_sha256": rim.source_digest("integer"), "frontier_pruning": "none",
              "scale": replay.GRID, "max_states": CAP}
    rows = []
    for i, (job, key) in enumerate(zip(jobs, replay.PREDECESSORS["H"], strict=True)):
        data = rim.direct.integer_payload(plan, i, job, CAP).encode("ascii")
        (folder/f"row{i}.in").write_bytes(data)
        terms = [(a, str(b)) for a, b in zip(*job[2:], strict=True)]
        rows.append({"entrance": list(key), "protocol_sha256": sha256(data).hexdigest(),
                     "prices_sha256": sha256(repr(terms).encode()).hexdigest(), "selectors": len(terms)})
    for source in (Path(__file__), Path(replay.__file__), Path(replay.__file__).with_suffix(".cpp")):
        shutil.copyfile(source, folder/source.name)
    shutil.copyfile(backend, folder/"replay.exe")
    save(folder/"manifest.json", {"header": header, "rows": rows, "worker": digest(Path(__file__)),
                                  "checker": replay.source_digest(), "backend": BACKEND_SHA})
    signature = digest(folder/"manifest.json")
    inputs(folder, signature)
    print("manifest", signature, "integer protocol hashes", [r["protocol_sha256"] for r in rows])


def inputs(folder, signature):
    raw = (folder/"manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == signature, "wrong manifest")
    info = json.loads(raw)
    header, rows = info["header"], info["rows"]
    checker = sha256(b"".join((folder/("site_exit_replay"+ext)).read_bytes().replace(b"\r\n", b"\n")
                              for ext in (".py", ".cpp"))).hexdigest()
    require(info["worker"] == digest(folder/Path(__file__).name) == digest(Path(__file__))
            and info["backend"] == BACKEND_SHA == digest(folder/"replay.exe")
            and info["checker"] == checker == replay.source_digest(), "changed worker or backend")
    require(header["plan_sha256"] == PLAN_SHA and header["scale"] == replay.GRID
            and header["max_states"] == CAP and header["engine"] == "integer"
            and [r["entrance"] for r in rows] == list(map(list, replay.PREDECESSORS["H"])),
            "wrong integer sweep specification")
    payloads = []
    for i, row in enumerate(rows):
        raw = (folder/f"row{i}.in").read_bytes()
        require(sha256(raw).hexdigest() == row["protocol_sha256"]
                and list(map(int, raw.splitlines()[0].split()[1:])) == [1389, 1, 119, 200, CAP],
                "wrong integer protocol")
        payloads.append(raw.decode("ascii"))
    return header, rows, payloads


def run(folder, signature):
    header, rows, payloads = inputs(folder, signature)
    print("manifest", signature, "backend", BACKEND_SHA, flush=True)
    prefix = sha256(json.dumps(header, sort_keys=True).encode()).hexdigest()
    done = []
    for i, (spec, data) in enumerate(zip(rows, payloads, strict=True)):
        path = folder/"out"/f"row{i}.json"
        if path.exists():
            old = json.loads(path.read_bytes())
            value, peak = old["upper_num"], old["peak"]
        else:
            value, peak = replay.run_sweep(data, folder/"replay.exe", folder/"work")
        require(type(value) is int and 0 < value < 2**128
                and type(peak) is int and 0 < peak <= CAP, "bad integer result")
        item = dict(spec, upper_num=value, peak=peak)
        prefix = sha256((prefix+json.dumps(item, sort_keys=True)).encode()).hexdigest()
        item["prefix_sha256"] = prefix
        save(path, item)
        done.append(item)
        print(f"{i+1}/4 peak {peak} upper_num {value} prefix {prefix}", flush=True)
        if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
            raise InterruptedError("stopped after integer row")
    report = dict(header, rows=done, complete=True,
                  verified=all(row["upper_num"] < replay.GRID for row in done))
    out = folder/"out"/NAME
    save(out, report)
    print("SHA256", digest(out), flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_subparsers(dest="task", required=True)
    stage = cmd.add_parser("prepare")
    stage.add_argument("folder", type=Path)
    stage.add_argument("backend", type=Path)
    worker = cmd.add_parser("run")
    worker.add_argument("manifest_sha256")
    args = parser.parse_args(argv)
    if args.task == "prepare":
        prepare(args.folder, args.backend)
        return
    try:
        run(Path.cwd(), args.manifest_sha256)
    except InterruptedError:
        if not ((stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists()):
            raise
        print("Saved H595 integer checkpoint for RMQ requeue", flush=True)


if __name__ == "__main__":
    main()
