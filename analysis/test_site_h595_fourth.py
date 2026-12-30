"""Offline checks of the H595 staging, requeue and RMQ receipt protocol."""
import io
import json
import os
import struct
import subprocess
import unittest
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import site_h595_fourth as row


class FourthRow(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.folder = root/"job"
        self.folder.mkdir()
        self.seed = root/"source"
        self.seed.write_bytes(struct.pack("<4Q", 0xd041495253575032, 730, row.PEAK, 3_199_638))
        self.exe = root/"stub"
        self.exe.write_bytes(b"stub backend")
        self.data = b"fixture\n1 2 3"
        sig = sha256(b"pair-cliques-v1\n"+self.data).hexdigest()
        self.enterContext(patch.multiple(row, SEED=f"row3.{sig[:24]}.sweep",
                                         SNAPSHOT=row.digest(self.seed), BACKEND=row.digest(self.exe)))
        self.enterContext(redirect_stdout(io.StringIO()))
        row.stage(self.folder, self.exe, self.seed, self.data)
        self.output = self.folder/"out/row3.json"
        self.work = self.folder/"work"/row.SEED
        self.line = f"4602678819172646912 {row.PEAK}"
        self.done = subprocess.CompletedProcess([], 0, stdout=self.line.encode())

    def complete(self):
        log = io.StringIO()
        with patch.object(row.subprocess, "run", return_value=self.done) as call, redirect_stdout(log):
            row.worker(self.folder)
        self.assertEqual(call.call_args.args[0][1:], ["--pair-masses", "--cliques"])
        self.assertEqual(call.call_args.kwargs["input"], self.data)
        self.assertEqual(call.call_args.kwargs["env"]["SITE_SWEEP_CHECKPOINT"], str(self.work.resolve()))
        self.status = {"id": 42, "state": "done", "exit_code": 0,
                       "command": "python -B -u site_h595_fourth.py run"}
        (self.folder/"status.json").write_text(json.dumps(self.status))
        (self.folder/"log.txt").write_text(log.getvalue(), encoding="utf-8")
        self.assertEqual(row.checked_reply(self.folder, self.data, 42), self.line)

    def test_changed_files_never_start_backend(self):
        with self.assertRaisesRegex(ValueError, "nonempty"):
            row.stage(self.folder, self.exe, self.seed, self.data)
        for name in ("row3.in", row.SEED, "backend.exe"):
            path = self.folder/name
            raw = path.read_bytes()
            path.write_bytes(raw+b"x")
            with self.subTest(name=name), patch.object(row.subprocess, "run") as call:
                with self.assertRaises(ValueError):
                    row.worker(self.folder)
                call.assert_not_called()
            path.write_bytes(raw)
        self.assertFalse(self.output.exists())

    def test_command_line_dispatch(self):
        with patch.object(row, "local") as invoke:
            row.main(["prepare", str(self.folder), str(self.exe)])
            invoke.assert_called_once_with(self.folder, backend=self.exe)
            self.assertTrue(callable(row.stage))
            row.main(["collect", str(self.folder), "42", str(self.output)])
            invoke.assert_called_with(self.folder, job=42, out=self.output)
        with patch.object(row, "worker") as run:
            row.main(["run"])
            run.assert_called_once_with(Path.cwd())

    def test_stop_and_resume_preserve_newer_snapshot_and_finished_row(self):
        stop = self.folder/"stop"
        stop.touch()

        def interrupt(*args, **kwargs):
            self.assertEqual(self.work.read_bytes(), self.seed.read_bytes())
            self.work.write_bytes(b"newer native checkpoint")
            return subprocess.CompletedProcess([], 2)

        with patch.dict(os.environ, RMQ_STOP_FILE=str(stop)), patch.object(row.subprocess, "run", interrupt):
            row.worker(self.folder)
        self.assertFalse(self.output.exists())
        stop.unlink()
        self.complete()
        self.assertEqual(self.work.read_bytes(), b"newer native checkpoint")
        with patch.object(row.subprocess, "run") as call:
            row.worker(self.folder)
            call.assert_not_called()

    def test_no_success_on_unexpected_stop_or_invalid_result(self):
        with (patch.dict(os.environ, RMQ_STOP_FILE=str(self.folder/"absent")),
              patch.object(row.subprocess, "run", return_value=subprocess.CompletedProcess([], 2)),
              self.assertRaises(subprocess.CalledProcessError)):
            row.worker(self.folder)
        for bits, peak in ((0, row.PEAK), (2**63, row.PEAK), (0x7ff0000000000000, row.PEAK),
                           (1, row.PEAK-1), (1, 250_000_001)):
            bad = subprocess.CompletedProcess([], 0, stdout=f"{bits} {peak}".encode())
            with (patch.object(row.subprocess, "run", return_value=bad),
                  self.assertRaisesRegex(ValueError, "wrong native result")):
                row.worker(self.folder)
        self.assertFalse(self.output.exists())

    def test_receipt_binds_job_command_snapshot_input_and_output(self):
        self.complete()
        for field, value in (("state", "cancelled"), ("exit_code", 1), ("id", 41),
                             ("command", "python site_h595_fourth.py run-other")):
            (self.folder/"status.json").write_text(json.dumps({**self.status, field: value}))
            with self.subTest(field=field), self.assertRaises(ValueError):
                row.checked_reply(self.folder, self.data, 42)
        (self.folder/"status.json").write_text(json.dumps(self.status))
        log = self.folder/"log.txt"
        original = log.read_bytes()
        for line in original.splitlines():
            log.write_bytes(original.replace(line, b"missing"))
            with self.assertRaises(ValueError):
                row.checked_reply(self.folder, self.data, 42)
        log.write_bytes(original)
        with self.assertRaises(ValueError):
            row.checked_reply(self.folder, b"other input", 42)
        changed = dict(json.loads(self.output.read_bytes()), bits=1)
        self.output.write_text(json.dumps(changed))
        with self.assertRaisesRegex(ValueError, "unmatched RMQ"):
            row.checked_reply(self.folder, self.data, 42)
        with self.assertRaisesRegex(ValueError, "wrong native result"):
            row.reply(dict(changed, prefix_sha256="other"), self.data)


if __name__ == "__main__":
    unittest.main()
