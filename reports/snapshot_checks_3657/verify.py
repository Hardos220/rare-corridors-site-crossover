"""Atomic per-case checkpoints for the portable, stdlib-only regression."""
import hashlib
import json
import os
import sys
import time
import unittest
from pathlib import Path


def digest():
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(Path.cwd().glob("*.py"))}


def flatten(suite):
    for entry in suite:
        if isinstance(entry, unittest.TestSuite):
            yield from flatten(entry)
        else:
            yield entry


modules = ("test_conductivity_energy", "test_conductivity_snapshot",
           "test_conductivity_slabs", "test_conductivity_precision")
tests = list(flatten(unittest.defaultTestLoader.loadTestsFromNames(modules)))
sources = digest()
out = Path("checks.json")
data = json.loads(out.read_bytes()) if out.exists() else {"sources": sources, "passed": {}}
assert data["sources"] == sources
assert len({t.id() for t in tests}) == len(tests)
print(sys.version, len(tests), flush=True)
last_progress = float("-inf")
for i, test in enumerate(tests):
    if test.id() in data["passed"]:
        continue
    if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
        raise SystemExit(2)
    label = f"{i}/{len(tests)} {test.id()}"
    if (path := os.getenv("RMQ_PROGRESS_FILE")) and time.monotonic()-last_progress >= 3:
        Path(path).write_text(label, encoding="ascii")
        last_progress = time.monotonic()
    if i % 10 == 0:
        print(label, flush=True)
    result = unittest.TestResult()
    start = time.monotonic()
    test.run(result)
    if result.testsRun != 1 or not result.wasSuccessful() or result.skipped or result.expectedFailures:
        print(test.id(), result.failures, result.errors, result.skipped, result.expectedFailures)
        raise SystemExit(1)
    data["passed"][test.id()] = time.monotonic()-start
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2), encoding="utf-8")
    tmp.replace(out)
assert digest() == sources and len(data["passed"]) == len(tests)
print("All passed; no skips.", {m: sum(t.id().startswith(m+".") for t in tests) for m in modules},
      hashlib.sha256(out.read_bytes()).hexdigest())
