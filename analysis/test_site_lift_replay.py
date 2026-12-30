"""Cross-check the isolated H lift against the full two-input replay."""
import io
import json
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
from unittest.mock import patch

import site_exit_replay as sweep
import site_induced_exit as induced
import site_lift_replay as lift
import site_mask_rows as masks
import site_rmq_exit_replay as resumed
import site_rmq_primary as primary_job
from site_exit_tubes import calculate
from site_induced_exit import RULE, certify
from site_replay_audit import (
    check_lift_report,
    check_rmq_exit,
    check_rmq_primary,
    check_split_pair,
    digest,
)


@unittest.skipUnless(os.getenv("SITE_CLIQUE_EXE") and os.getenv("SITE_EXIT_REPLAY_EXE"),
                     "compiled paired and independent integer backends")
class LiftTests(unittest.TestCase):
    def test_resume_last_row_of_primary_mask(self):
        backend = Path(os.environ["SITE_CLIQUE_EXE"])
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            root = Path(tmp)
            prefix, dest = root/"old.json", root/"6/out/new.json"
            args = ("H", (3, -2, 3), Q(3, 5), Q(11, 10), [12, 11, 9, 8], 10000, backend)
            reference = certify(*args, pair_masses=True, cliques=True)
            stop = root/"stop"
            stop.touch()
            original = induced.row_sum

            def interrupt(*params, **kw):
                if params[2] == (1, 1):
                    with patch.dict(os.environ, RMQ_STOP_FILE=str(stop)):
                        return original(*params, **kw)
                return original(*params, **kw)

            with patch.object(induced, "row_sum", interrupt), self.assertRaises(induced.Preempted):
                certify(*args, prefix, pair_masses=True, cliques=True)
            snapshot, = (root/"old.json.checkpoints").glob("*.sweep")
            first, second = digest(prefix), digest(snapshot)
            with self.assertRaisesRegex(ValueError, "wrong H prefix"):
                primary_job.finish(prefix, "0"*64, second, backend, dest)
            with self.assertRaisesRegex(ValueError, "sweep digest"):
                primary_job.finish(prefix, first, "0"*64, backend, dest)
            for _ in range(2):
                self.assertEqual(primary_job.finish(prefix, first, second, backend, dest), reference)
            self.assertEqual((digest(prefix), digest(snapshot)), (first, second))
            entry = {"id": 6, "path": dest.as_posix(), "sha256": digest(dest), "prefix": prefix.as_posix(),
                     "prefix_sha256": first, "snapshot_sha256": second}
            sweep.write_record(root/"6/status.json", {"id": 6, "state": "done", "exit_code": 0})
            log = root/"6/log.txt"
            log.write_text(f"importing 3 complete rows {first}\nimported sweep {snapshot.name} {second}\n"
                           f"SHA256 {digest(dest)}\n", encoding="ascii")
            check_rmq_primary(dest, entry)
            for key in ("sha256", "snapshot_sha256", "prefix_sha256"):
                with self.assertRaisesRegex(ValueError, "RMQ"):
                    check_rmq_primary(dest, {**entry, key: "0"*64})
            changed = json.loads(dest.read_bytes())
            result, = changed["results"].values()
            result["rows"][0]["weight_upper_num"] += 1
            sweep.write_record(dest, changed)
            log.write_text(log.read_text().replace(entry["sha256"], digest(dest)), encoding="ascii")
            with self.assertRaisesRegex(ValueError, "different RMQ H prefix"):
                check_rmq_primary(dest, {**entry, "sha256": digest(dest)})

    def test_import_first_row_and_verify_rmq_receipt(self):
        primary = Path(os.environ["SITE_CLIQUE_EXE"])
        checker = Path(os.environ["SITE_EXIT_REPLAY_EXE"])
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            root = Path(tmp)
            full, tube = root/"primary.json", root/"tube.json"
            out = root/"5/out/check.json"
            mask, p, cap = (2, -1, 2), Q(3, 5), 10000
            data = certify("H", mask, p, Q(11, 10), [12, 11, 9, 8], cap, primary, full,
                           rule=RULE, pair_masses=True, cliques=True)
            selector = calculate("H", mask, p, 3, cap, primary, tube)
            _, _, payload = next(sweep.tasks(data, selector, cap))
            stop = root/"stop"
            stop.touch()
            with patch.dict(os.environ, {"RMQ_STOP_FILE": str(stop)}), self.assertRaises(InterruptedError):
                sweep.run_sweep(payload, checker, root/"seed")
            seed, = (root/"seed").glob("*.bin")
            sha = digest(seed)
            with self.assertRaisesRegex(ValueError, "protocol"):
                resumed.initialize(full, tube, out, cap+1, seed, sha)
            with self.assertRaisesRegex(ValueError, "digest"):
                resumed.initialize(full, tube, out, cap, seed, "0"*64)
            self.assertFalse(out.with_suffix(".work").exists())
            resumed.run(full, tube, out, checker, cap, seed, sha)
            self.assertEqual(digest(seed), sha)
            self.assertEqual(json.loads(out.read_bytes()), sweep.replay(full, tube, checker, root/"ref.json", cap))
            resumed.run(full, tube, out, checker, cap, seed, sha)
            entry = {"id": 5, "path": out.as_posix(), "sha256": digest(out),
                     "primary_sha256": digest(full), "tube_sha256": digest(tube)}
            sweep.write_record(root/"5/status.json", {"id": 5, "state": "done", "exit_code": 0})
            (root/"5/log.txt").write_text("SHA256 "+digest(out)+"\n", encoding="ascii")
            self.assertEqual(check_rmq_exit(full, tube, out, entry), len(selector["selectors"]))
            for key in ("primary_sha256", "tube_sha256", "sha256"):
                with self.assertRaisesRegex(ValueError, "RMQ"):
                    check_rmq_exit(full, tube, out, {**entry, key: "0"*64})

    def test_precomputed_rows_match_the_full_replay(self):
        primary = Path(os.environ["SITE_CLIQUE_EXE"])
        checker = Path(os.environ["SITE_EXIT_REPLAY_EXE"])
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            base = Path(tmp)
            tube, full, report = base/"tube.json", base/"full.json", base/"rows.json"
            mask, p, q, factors, cap = (3, -2, 3), Q(3, 5), Q(11, 10), [12, 11, 9, 8], 10000
            result = masks.run(mask, p, q, factors, cap, report, checker)
            self.assertFalse(full.exists())
            sweep.write_record(report, dict(result, complete=False, rows=result["rows"][:2]))
            with self.assertRaisesRegex(ValueError, "different H row"):
                masks.run(mask, p, q, factors[::-1], cap, report, checker)
            self.assertEqual(masks.run(mask, p, q, factors, cap, report, checker), result)
            certify("H", mask, p, q, factors, cap, primary, full, rule=RULE, pair_masses=True, cliques=True)
            calculate("H", mask, p, 3, cap, primary, tube)
            both = sweep.replay(full, tube, checker, base/"both.json", cap)
            self.assertEqual(masks.compare(report, full), [r["slack"] for r in both["checks"][:4]])
            for a, b in zip(result["rows"], both["checks"][:4], strict=True):
                for k in ("num", "peak", "protocol_sha256"):
                    self.assertEqual(a[k], b[k])
            data = json.loads(full.read_bytes())
            raw, = data["results"].values()
            raw["rows"][0]["weight_upper_num"] = result["rows"][0]["num"]*(sweep.SCALE//sweep.GRID)-1
            sweep.write_record(full, data)
            with self.assertRaisesRegex(ValueError, "wrong H bound"):
                masks.compare(report, full)
            raw["complete"] = False
            sweep.write_record(full, data)
            with self.assertRaisesRegex(ValueError, "wrong H primary"):
                masks.compare(report, full)

    def test_independent_lift_and_restart(self):
        primary = Path(os.environ["SITE_CLIQUE_EXE"])
        checker = Path(os.environ["SITE_EXIT_REPLAY_EXE"])
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            base = Path(tmp)
            tube, full, report = base/"tube.json", base/"full.json", base/"out/check.json"
            mask, p, cap = (2, -1, 2), Q(3, 5), 10000
            doc = calculate("H", mask, p, 3, cap, primary, tube)
            saved = lift.replay(tube, report, cap, checker, workers=2)
            self.assertFalse(full.exists())
            certify("H", mask, p, Q(11, 10), [12, 11, 9, 8], cap, primary, full,
                    rule=RULE, pair_masses=True, cliques=True)
            both = sweep.replay(full, tube, checker, base/"both.json", cap)
            self.assertEqual([dict(row, upper=False) for row in saved["checks"]], both["checks"][4:])
            partial = dict(saved, complete=False, verified=False, checks=saved["checks"][:3])
            sweep.write_record(report, partial)
            with self.assertRaisesRegex(ValueError, "missing H lift"):
                lift.replay(tube, report, cap)
            self.assertEqual(lift.replay(tube, report, cap, checker), saved)
            self.assertEqual(lift.replay(tube, report, cap), saved)

            entry = {"id": 7, "path": report.as_posix(), "sha256": digest(report), "tube_sha256": digest(tube)}
            status = {"state": "done", "id": 7, "exit_code": 0}
            sweep.write_record(base/"status.json", status)
            (base/"log.txt").write_text("SHA256 "+digest(report)+"\n", encoding="ascii")
            self.assertEqual(check_lift_report(tube, report, entry), len(doc["selectors"]))
            for changes in ({"state": "pending"}, {"exit_code": 1}, {"id": 8}):
                sweep.write_record(base/"status.json", {**status, **changes})
                with self.assertRaisesRegex(ValueError, "RMQ"):
                    check_lift_report(tube, report, entry)
            sweep.write_record(base/"status.json", status)
            (base/"log.txt").write_text("SHA256 "+"0"*64+"\n", encoding="ascii")
            with self.assertRaisesRegex(ValueError, "RMQ"):
                check_lift_report(tube, report, entry)

            saved["checks"][0]["num"] += 1
            sweep.write_record(report, saved)
            with self.assertRaisesRegex(ValueError, "changed H"):
                lift.replay(tube, report, cap)
            with self.assertRaisesRegex(ValueError, "repeated"):
                list(lift.tasks(dict(doc, selectors=doc["selectors"]*2), cap))
            with self.assertRaisesRegex(ValueError, "missing H selector"):
                list(lift.tasks(dict(doc, selectors=doc["selectors"][:-1]), cap))

    def test_separate_jobs_require_the_same_full_mask(self):
        primary = Path(os.environ["SITE_CLIQUE_EXE"])
        checker = Path(os.environ["SITE_EXIT_REPLAY_EXE"])
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            base = Path(tmp)
            full, tube = base/"full.json", base/"tube.json"
            mask, p, q, weights, cap = (3, -2, 3), Q(3, 5), Q(11, 10), [12, 11, 9, 8], 10000
            certify("H", mask, p, q, weights, cap, primary, full, rule=RULE, pair_masses=True, cliques=True)
            rowfile = base/"1/out/rows.json"
            masks.run(mask, p, q, weights, cap, rowfile, checker)

            def entry(path, job):
                status = {"state": "done", "id": job, "exit_code": 0}
                sweep.write_record(path.parents[1]/"status.json", status)
                (path.parents[1]/"log.txt").write_text("SHA256 "+digest(path)+"\n", encoding="ascii")
                return {"id": job, "sha256": digest(path), "path": path.as_posix(), "tube_sha256": digest(tube)}

            for job, shape, prob in ((2, mask, p), (3, (3, -2, 4), p), (4, mask, Q(1, 2))):
                tube = base/f"tube{job}.json"
                doc = calculate("H", shape, prob, 3, cap, primary, tube)
                replay = base/str(job)/"out/lift.json"
                lift.replay(tube, replay, cap, checker)
                a = {**entry(rowfile, 1), "primary_sha256": digest(full)}
                b = entry(replay, job)
                if job == 2:
                    self.assertEqual(check_split_pair(full, tube, a, b), len(doc["selectors"]))
                    for wrong in ({"id": job}, {"primary_sha256": "0"*64}, {"tube_sha256": "0"*64}):
                        with self.assertRaisesRegex(ValueError, "split H sources"):
                            check_split_pair(full, tube, {**a, **wrong}, b)
                    with self.assertRaisesRegex(ValueError, "RMQ"):
                        check_split_pair(full, tube, {**a, "sha256": "0"*64}, b)
                else:
                    with self.assertRaisesRegex(ValueError, "different split H geometry"):
                        check_split_pair(full, tube, a, b)


if __name__ == "__main__":
    unittest.main()
