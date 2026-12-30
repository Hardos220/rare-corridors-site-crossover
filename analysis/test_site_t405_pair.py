"""Tiny, offline tests of the T405 checkpoint transport and receipt."""
import io
import json
import os
import struct
import subprocess
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import site_priced_exit as direct
import site_t405_collect as collect
import site_t405_pair as worker
from test_site_priced_exit import plan


class T405Transport(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.stage = self.root/"stage"
        self.enterContext(redirect_stdout(io.StringIO()))
        data = struct.pack("<5Q", *worker.HEADER)+bytes(range(251))
        seed = self.root/"initial"
        seed.write_bytes(data)
        self.enterContext(patch.multiple(worker, SEED=seed, SEED_SHA=worker.digest(seed),
                                         SIZE=len(data), CHUNK=51))

    def test_compress_restart_and_hash_before_use(self):
        target = self.root/"input.sweep"
        stop = self.root/"stop"
        stop.touch()
        with patch.object(worker, "inputs"), patch.dict(os.environ, RMQ_STOP_FILE=str(stop)):
            worker.pack(self.stage, "test")
            self.assertEqual(len(list(self.stage.rglob("*.z"))), 1)
            with self.assertRaises(InterruptedError):
                worker.restore(self.stage, target)
            self.assertFalse(target.exists())
            stop.unlink()
            worker.pack(self.stage, "test")
            with patch.object(worker, "SEED_SHA", "wrong"), self.assertRaises(ValueError):
                worker.restore(self.stage, target)
            self.assertFalse(target.exists())
            worker.restore(self.stage, target)
            self.assertEqual(target.read_bytes(), worker.SEED.read_bytes())
            target.write_bytes(b"later native checkpoint")
            worker.restore(self.stage, target)
            self.assertEqual(target.read_bytes(), b"later native checkpoint")

    def test_rebuild_inputs_and_reject_changed_payload(self):
        raw = [f"4 4600967451314246124 4603534503101847307 816 {worker.CAP}\n".encode()
               +f"{i}\n".encode()*816 for i in range(4)]
        header = {"family": "T"}
        build = self.root/"build"
        for name, source in worker.code()[1].items():
            worker.save(build/name, source)
        worker.save(build/"backend.exe", b"fixture")
        with (patch.multiple(worker, KEY=worker.signature(header)[:24],
                             FIRST=f"row0.{worker.native_hash(raw[0])[:24]}.sweep"),
              patch.object(worker, "requests", return_value=(header, [{}]*4, raw))):
            worker.prepare(self.stage, build)
            sig = worker.digest(self.stage/"manifest.json")
            self.assertEqual(worker.inputs(self.stage, sig)[1], raw)
            for name in ("manifest.json", "backend.exe", "row1.in", "site_t405_pair.py"):
                path = self.stage/name
                original = path.read_bytes()
                path.write_bytes(original+b"x")
                with self.subTest(name=name), self.assertRaises(ValueError):
                    worker.inputs(self.stage, sig)
                path.write_bytes(original)

    def fixture(self):
        """Generate the real driver inputs on a small triangular mask."""
        source, replay = self.root/"plan", self.root/"integer"
        direct.save(source, plan("T", "81/200", [3, -3, 4]))
        with patch.object(direct.integer, "run_sweep", return_value=(direct.integer.GRID//2, 20)):
            ref = direct.sweep(source, replay, "integer", 100_000, Path("mock"))
        header = {k: v for k, v in ref.items() if k not in ("rows", "verified", "complete")}
        header.update(engine="pair", scale=direct.SCALE, max_states=worker.CAP, code_sha256=worker.code()[0])
        self.enterContext(patch.multiple(worker, PLAN=source, PLAN_SHA=worker.digest(source),
                                         INTEGER=replay, INTEGER_SHA=worker.digest(replay),
                                         KEY=worker.signature(header)[:24]))
        signed, rows, raw = worker.requests()
        self.assertEqual(signed, header)
        self.assertEqual(len(set(raw)), 4)
        meta = {"header": header, "source": 12222, "snapshot": worker.SEED_SHA, "rows": rows,
                "native": [worker.native_hash(p) for p in raw],
                "binaries": {p.name: worker.digest(p) for p in (Path(worker.__file__), Path(worker.util.__file__))},
                "sources": {k: sha256(v).hexdigest() for k, v in worker.code()[1].items()}}
        worker.save(self.stage/"manifest.json", worker.encode(meta))
        self.sig = worker.digest(self.stage/"manifest.json")
        self.enterContext(patch.multiple(collect, MANIFEST=self.sig, OFFER=source, OFFER_SHA=worker.PLAN_SHA))
        self.enterContext(patch.object(worker, "inputs", return_value=(meta, raw)))
        worker.pack(self.stage, self.sig)
        bits, = struct.unpack("<Q", struct.pack("<d", .75))
        self.reply = subprocess.CompletedProcess(["fixture"], 0, stdout=f"{bits} {worker.PEAK}\n".encode())
        self.report = self.stage/"out"/worker.NAME

    def test_native_stop_resume_and_unchanged_rows(self):
        self.fixture()
        stop = self.root/"stop"

        def interrupt(*args, **kwargs):
            stop.touch()
            return subprocess.CompletedProcess(args, 2)

        with (patch.dict(os.environ, RMQ_STOP_FILE=str(stop)),
              patch.object(worker.subprocess, "run") as call):
            call.side_effect = [self.reply, subprocess.CalledProcessError(3, "test")]
            with self.assertRaises(subprocess.CalledProcessError):
                worker.run(self.stage, self.sig)
            self.assertTrue((self.stage/"out/row0.json").exists())
            self.assertFalse(self.report.exists())
            call.side_effect = interrupt
            with self.assertRaises(InterruptedError):
                worker.run(self.stage, self.sig)
            stop.unlink()
        with patch.object(worker.subprocess, "run", return_value=self.reply) as call:
            worker.run(self.stage, self.sig)
            worker.run(self.stage, self.sig)
            self.assertEqual(call.call_count, 3)
        pair = direct.checked(worker.PLAN, self.report)
        self.assertEqual([Q(x["upper_num"], pair["scale"]) for x in pair["rows"]], [Q(3, 4)]*4)
        row = self.stage/"out/row1.json"
        doc = json.loads(row.read_bytes())
        row.write_bytes(worker.encode(dict(doc, native="wrong")))
        with self.assertRaisesRegex(ValueError, "changed file"):
            worker.run(self.stage, self.sig)

    def test_receipt_and_integer_comparison(self):
        self.fixture()
        output = io.StringIO()
        with patch.object(worker.subprocess, "run", return_value=self.reply), redirect_stdout(output):
            worker.run(self.stage, self.sig)
        info = {"id": 17, "name": collect.TASK, "command": collect.COMMAND, "state": "done", "exit_code": 0,
                "where": "Пароварка", "remote": {"state": "done", "exit_code": 0}, "cwd": str(self.stage),
                "cpu": 1, "ram": 11, "time_s": 800, "started_at": 1, "finished_at": 101,
                "run_s": 100, "restarts": 0, "peak_ram": 3}
        dest = self.root/"receipt"
        with patch.object(collect.subprocess, "check_output",
                          side_effect=[json.dumps(info).encode(), output.getvalue().encode()]):
            collect.collect(17, self.stage, Path("rmq.cmd"), dest)
        collect.verify(17, dest)
        result = json.loads((dest/"late_prices.json").read_bytes())
        self.assertFalse(result["plane_interval"])
        self.assertEqual([Q(r["upper"]) for r in result["rows"]], [Q(3, 4)]*4)
        pair = json.loads(self.report.read_bytes())
        for edit in ({"upper_num": 0}, {"upper_num": pair["scale"]}, {"prices_sha256": "wrong"}):
            changed = [*pair["rows"][:3], {**pair["rows"][3], **edit}]
            with self.assertRaisesRegex(ValueError, "unconfirmed"):
                collect.compare(dict(pair, rows=changed), json.loads(worker.INTEGER.read_bytes()))
        (dest/"log.txt").write_bytes(b"")
        with self.assertRaises(ValueError):
            collect.verify(17, dest)


if __name__ == "__main__":
    unittest.main()
