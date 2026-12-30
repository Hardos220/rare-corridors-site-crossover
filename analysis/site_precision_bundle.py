"""Build and verify the small precision supplement to the unmodified RMQ #3205 archive."""
import argparse
import json
import os
import subprocess
import sys
import tempfile
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from site_exit_replay import require
from site_precision_summary import BASE, HEXAGON, LOWER, PARENT, QUOTIENT, UPPER
from site_replay_audit import digest

ARCHIVE = UPPER.with_suffix(".zip")
EXPECTED = "adbf9fe86e05fefe33fc5038d015613b93e02ddd33d7236387b1a9861f05bc0a"
SUMMARY = BASE/"precision_h599w9_t402_t404_h15_t11.json"
MODULES = [Path("analysis")/name for name in (
    "site_precision_summary.py", "site_quotient_window.py", "site_quotient_gap.py",
    "site_hexagon_budget.py", "test_site_precision.py")]
EXTRA = [PARENT, LOWER, HEXAGON, QUOTIENT, *MODULES]
README = f"""Extract {ARCHIVE.name} (SHA-256 {EXPECTED}) into an empty directory,
then extract this supplement there. There are no overlapping filenames.
Use the requirements in VERIFY.txt, Python 3.11+ with assertions enabled.
Run the commands in VERIFY.txt and then, from the same root:

python -m unittest discover -s analysis -p test_site_precision.py
python analysis/site_precision_summary.py --check {SUMMARY.as_posix()}

The strict interval combines independent plane bounds; the two size checks
have no numerical crossing. The replay audit verifies existing integer
reports and source digests. It does not regenerate the large transfers.
See reports/site_crossover_certificate.md, Sections 6.35 through 6.37.
"""


def stage(number, message):
    print(number, message, flush=True)
    if progress := os.getenv("RMQ_PROGRESS_FILE"):
        Path(progress).write_text(f"{number}/4 {message}", encoding="utf-8")
    if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
        raise SystemExit("Stopped between checks")


def package(root, output):
    payload = {p.as_posix(): (root/p).read_bytes() for p in [*EXTRA, SUMMARY]}
    payload["PRECISION.txt"] = README.encode()
    payload["PRECISION.sha256"] = "".join(
        f"{sha256(data).hexdigest()}  {name}\n" for name, data in sorted(payload.items())).encode()
    tmp = output.with_suffix(".part")
    with ZipFile(tmp, "w") as z:
        for name, data in payload.items():
            z.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED)
    with ZipFile(tmp) as z:
        require(z.namelist() == list(payload) and all(z.read(n) == v for n, v in payload.items()),
                "precision archive did not round-trip")
    if output.exists():
        require(digest(output) == digest(tmp), "different supplement already present")
        tmp.unlink()
    else:
        tmp.replace(output)


def verify(scratch):
    require(__debug__ and digest(ARCHIVE) == EXPECTED, "wrong base archive or assertions disabled")
    inputs = {p.as_posix(): digest(p) for p in [*EXTRA, Path(__file__)]}
    key = sha256(json.dumps([EXPECTED, inputs], sort_keys=True).encode()).hexdigest()
    checkpoints = scratch/("precision-"+key[:20])
    checkpoints.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=scratch) as directory, ZipFile(ARCHIVE) as z:
        root = Path(directory)
        require(not set(z.namelist()).intersection(
            [p.as_posix() for p in [*EXTRA, SUMMARY]]+["PRECISION.txt", "PRECISION.sha256"]),
            "supplement shadows a base file")
        z.extractall(root)
        for p in EXTRA:
            (root/p).write_bytes(p.read_bytes())
            require(digest(root/p) == inputs[p.as_posix()], "input changed")
        stage(1, "Isolated base archive and precision inputs")

        def run(*args):
            subprocess.run([sys.executable, "-B", *args], cwd=root, check=True,
                           env=dict(os.environ, PYTHONPATH="", PYTHONNOUSERSITE="1"))

        run("-m", "unittest", "discover", "-s", "analysis", "-p", "test_site_precision.py")
        stage(2, "Precision tests")
        # Both checkers run under separate interpreters. Bind the intermediate
        # result to the complete source set; it never replaces the final check.
        saved = checkpoints/SUMMARY.name
        if not saved.exists():
            run(MODULES[0], "--out", saved.resolve())
        (root/SUMMARY).write_bytes(saved.read_bytes())
        stage(3, "Computed intersection")
        run(MODULES[0], "--check", SUMMARY)
        require(not SUMMARY.exists() or SUMMARY.read_bytes() == saved.read_bytes(),
                "different existing summary")
        package(root, SUMMARY.with_suffix(".zip"))
        if not SUMMARY.exists():
            temp = SUMMARY.with_suffix(".tmp")
            temp.write_bytes(saved.read_bytes())
            temp.replace(SUMMARY)
    for p in (SUMMARY, SUMMARY.with_suffix(".zip")):
        print(p.as_posix(), p.stat().st_size, digest(p))
    stage(4, "Checked supplementary archive")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", type=Path, required=True)
    verify(parser.parse_args().scratch)
