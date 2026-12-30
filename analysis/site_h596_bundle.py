"""Build a disjoint H596 supplement and check its contents in an isolated directory."""
import argparse
import json
import os
import subprocess
import sys
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import site_h596_certificate as cert
from site_exit_replay import require
from site_precision_bundle import ARCHIVE, EXPECTED, SUMMARY
from site_replay_audit import digest

PRIOR = {ARCHIVE: EXPECTED, SUMMARY.with_suffix(".zip"):
         "6c09c965a16c75ac716c62f7b909025f6ef18b90b8b12b530945c37064c55811"}
TEST = Path("analysis/test_site_h596.py")
DRIVER = Path("analysis/site_h596_certificate.py")


def inputs(upper, summary):
    files = [DRIVER, TEST, Path("analysis/site_profile_cache.py"),
             upper, summary, cert.PARENT, cert.EXTENDED, cert.PREFIX, cert.TUBE,
             cert.TUBE.parents[1]/"exit.json"]
    for output in (cert.PRIMARY, cert.ROWS, cert.LIFT):
        files.extend([output, output.parents[1]/"status.json", output.parents[1]/"log.txt"])
    require(all(not p.is_absolute() and ".." not in p.parts and p.is_file() for p in files)
            and len(files) == len(set(files)), "missing, external or repeated input")
    return files


def supplementary(files, upper, summary):
    content = {path.as_posix(): path.read_bytes() for path in files}
    lines = [f"{p.name} (SHA-256 {value})" for p, value in PRIOR.items()]
    content["H596.txt"] = ("\n".join([
        "Extract both earlier archives and this supplement into one new directory:",
        *lines, "The three file lists are disjoint. Use Python 3.11+ with assertions, NumPy and SciPy.",
        "From the extraction root run:",
        f"python -m unittest discover -s analysis -p {TEST.name}",
        f"python {DRIVER.as_posix()} {upper.as_posix()} --check {summary.as_posix()}",
        "",
        "The second command checks the signs, both exterior comparisons, the quotient lower",
        "endpoint and the replay reports. The timed-out three-row prefix is provenance only.",
        "The imported binary snapshot is identified by its logged digest; it is unnecessary",
        "for the separate four-row integer comparison. This check uses recorded transfer",
        "reports. Regenerating the large tables is a separate computation.",
        "For the earlier bounds see VERIFY.txt and PRECISION.txt.",
    ])+"\n").encode()
    content["H596.sha256"] = "".join(f"{sha256(raw).hexdigest()}  {name}\n"
                                     for name, raw in sorted(content.items())).encode()
    return content


def extract(archive, dest, seen):
    with ZipFile(archive) as z:
        names = z.namelist()
        keys = {n.casefold() for n in names}
        require(len(names) == len(keys) and not keys.intersection(seen)
                and all(not Path(n).anchor and ".." not in Path(n).parts
                        and Path(n).as_posix() == n for n in names), "unsafe or overlapping archive paths")
        seen.update(keys)
        z.extractall(dest)


def package(upper, summary, scratch):
    require(__debug__ and all(digest(p) == expected for p, expected in PRIOR.items()), "wrong base archives")
    content = supplementary(inputs(upper, summary), upper, summary)
    output = summary.with_suffix(".zip")
    temp = output.with_suffix(".part")
    with ZipFile(temp, "w") as z:
        for name, raw in content.items():
            z.writestr(ZipInfo(name), raw, compress_type=ZIP_DEFLATED)
    key = sha256((digest(temp)+digest(Path(__file__))).encode()).hexdigest()
    marker = scratch/("h596-"+key[:24]+".json")
    with TemporaryDirectory(dir=scratch) as directory:
        dest = Path(directory)
        seen = set()
        for archive in (*PRIOR, temp):
            extract(archive, dest, seen)
        require(all((dest/k).read_bytes() == v for k, v in content.items()), "extraction mismatch")
        print("Checked unique filenames and extracted all three archives", len(seen), flush=True)
        env = {**os.environ, "PYTHONPATH": "", "PYTHONNOUSERSITE": "1"}
        subprocess.run([sys.executable, "-B", "-m", "unittest", "discover", "-s", "analysis", "-p", TEST.name],
                       env=env, cwd=dest, check=True)
        if not marker.exists():
            subprocess.run([sys.executable, "-u", "-B", DRIVER, upper, "--check", summary],
                           env=env, cwd=dest, check=True)
            tmp = marker.with_suffix(".tmp")
            tmp.write_text(json.dumps({"checked": key}), encoding="ascii")
            tmp.replace(marker)
        require(json.loads(marker.read_bytes()) == {"checked": key}, "different isolated check")
    if output.exists():
        require(digest(output) == digest(temp), "different existing archive")
        temp.unlink()
    else:
        temp.replace(output)
    print(output, len(content), output.stat().st_size, digest(output), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upper", type=Path)
    parser.add_argument("summary", type=Path)
    parser.add_argument("--scratch", type=Path, required=True)
    args = parser.parse_args()
    package(args.upper, args.summary, args.scratch)
