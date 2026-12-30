"""Lightweight checks of the portable integer replay against the normal price driver."""
import io
import json
import os
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import site_h595_collect as collect
import site_h595_integer as worker
import site_rim_direct as rim


class IntegerWorker(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.folder = root/"stage"
        self.plan = root/"plan.json"
        worker.save(self.plan, {"p": "119/200", "mask": [14, -11, 36], "tilt": "12661743/10000000"})
        backend = root/"fixture.exe"
        backend.write_bytes(b"test")
        self.enterContext(redirect_stdout(io.StringIO()))
        self.enterContext(patch.multiple(worker, PLAN=self.plan, PLAN_SHA=worker.digest(self.plan),
                                         BACKEND_SHA=worker.digest(backend)))
        self.jobs = [(None, None, [("x", i)], [i+1]) for i in range(4)]
        self.enterContext(patch.object(rim, "reconstruct", return_value=self.jobs))
        self.enterContext(patch.object(rim.direct, "integer_payload", side_effect=self.protocol))
        worker.prepare(self.folder, backend)
        self.signature = worker.digest(self.folder/"manifest.json")
        self.report = self.folder/"out"/worker.NAME

    @staticmethod
    def protocol(_plan, index, _job, cap):
        return f"16 1389 1 119 200 {cap}\nrow {index}\n"

    def test_resume_and_check_with_original_driver(self):
        stop = self.folder/"stop"
        stop.touch()
        with (patch.dict(os.environ, RMQ_STOP_FILE=str(stop)),
              patch.object(worker.replay, "run_sweep", return_value=(10, 23)) as call,
              self.assertRaises(InterruptedError)):
            worker.run(self.folder, self.signature)
        self.assertEqual(call.call_count, 1)
        self.assertFalse(self.report.exists())
        stop.unlink()
        with patch.object(worker.replay, "run_sweep", return_value=(11, 25)) as call:
            worker.run(self.folder, self.signature)
            worker.run(self.folder, self.signature)
            self.assertEqual(call.call_count, 3)
        saved = rim.checked(self.plan, self.report)
        self.assertEqual([row["upper_num"] for row in saved["rows"]], [10, 11, 11, 11])
        self.assertTrue(saved["complete"] and saved["verified"])

    def test_reject_changed_input_and_resume_record(self):
        for name in ("manifest.json", "row3.in", "site_exit_replay.cpp", "replay.exe", "site_h595_integer.py"):
            path = self.folder/name
            raw = path.read_bytes()
            path.write_bytes(raw+b"x")
            with (self.subTest(name=name), patch.object(worker.replay, "run_sweep") as run,
                  self.assertRaises(ValueError)):
                worker.run(self.folder, self.signature)
            run.assert_not_called()
            path.write_bytes(raw)
        with patch.object(worker.replay, "run_sweep", return_value=(worker.replay.GRID, 10)):
            worker.run(self.folder, self.signature)
        self.assertFalse(rim.checked(self.plan, self.report)["verified"])
        row = self.report.parent/"row0.json"
        row.write_bytes(row.read_bytes().replace(str(worker.replay.GRID).encode(), b"123"))
        self.assertEqual(json.loads(row.read_bytes())["upper_num"], 123)
        with self.assertRaisesRegex(ValueError, "different saved"):
            worker.run(self.folder, self.signature)

    def test_returned_manifest_transcript_and_four_exact_budgets(self):
        stream = io.StringIO()
        with patch.object(worker.replay, "run_sweep", return_value=(98, 10)), redirect_stdout(stream):
            worker.run(self.folder, self.signature)
        raw = self.report.read_bytes()
        data = json.loads(raw)
        log = stream.getvalue().splitlines()
        status = {"id": 8, "name": collect.TASK, "node": collect.NODE, "state": "done",
                  "exit_code": 0, "command": collect.COMMAND}
        manifest = (self.folder/"manifest.json").read_bytes()
        with patch.object(collect, "MANIFEST", self.signature):
            collect.validate_receipt(8, status, log, data, manifest, raw)
            for old, transcript in [(dict(status, exit_code=1), log), (status, log[1:]),
                                    (status, [*log[:-2], "fake", log[-1]])]:
                with self.assertRaises(ValueError):
                    collect.validate_receipt(8, old, transcript, data, manifest, raw)
        pair = json.loads(raw)
        pair.update(engine="pair", scale=200)
        data.update(scale=100)
        for row in pair["rows"]:
            row["upper_num"] = 196
        collect.compare(pair, data)
        for change in ({"upper_num": 195}, {"upper_num": 198}, {"prices_sha256": "fake"}):
            altered = [*pair["rows"][:3], {**pair["rows"][3], **change}]
            with self.assertRaisesRegex(ValueError, "unconfirmed"):
                collect.compare(dict(pair, rows=altered), data)

    def test_full_import_and_offline_recheck(self):
        stream = io.StringIO()
        with patch.object(worker.replay, "run_sweep", return_value=(9, 10)), redirect_stdout(stream):
            worker.run(self.folder, self.signature)
        pair_path = self.folder.parent/"pair.json"
        with patch.object(rim.direct, "pair_sum", return_value=(10 << 32, 12)):
            rim.sweep(self.plan, pair_path, "pair", 250_000_000, backend=Path("test"), jobs=self.jobs)
        info = {"id": 8, "name": collect.TASK, "command": collect.COMMAND, "state": "done", "exit_code": 0,
                "where": collect.NODE, "remote": {"state": "done", "exit_code": 0}, "cwd": str(self.folder),
                "cpu": 1, "ram": 7, "time_s": 800, "started_at": 1, "finished_at": 101,
                "run_s": 100, "restarts": 0, "peak_ram": 3}
        dest = self.folder.parent/"verified"
        with patch.multiple(collect, MANIFEST=self.signature, PAIR=pair_path, PAIR_SHA=worker.digest(pair_path)):
            with patch.object(collect.subprocess, "check_output",
                              side_effect=[json.dumps(info).encode(), stream.getvalue().encode()]):
                collect.collect(8, self.folder, Path("rmq.cmd"), dest)
            collect.verify(8, dest)
            (dest/"log.txt").write_bytes(b"")
            with self.assertRaises(ValueError):
                collect.verify(8, dest)


if __name__ == "__main__":
    unittest.main()
