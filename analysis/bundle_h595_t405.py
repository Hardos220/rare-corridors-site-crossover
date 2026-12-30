"""Make and replay the H595/T405 supplement in a clean extraction of all four archives."""
import argparse
import os
import subprocess
import sys
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import site_h595_certificate as cert
import site_h596_bundle as previous
from site_exit_replay import require
from site_replay_audit import digest

PRIOR = {**previous.PRIOR, cert.BASE/"precision_h596w9_t402_t404_h15_t11_59595.zip":
         "1a07d8b3bd79a1acc9f881237248524847c3b48662bb8b7ca1260364a3f1d641"}
DRIVER = Path("analysis/site_h595_certificate.py")
TEST = Path("analysis/test_site_h595_certificate.py")
CODE = [DRIVER, TEST, *[Path("analysis")/(name+".py") for name in (
    "site_h595_collect", "site_h595_fourth", "site_h595_integer", "site_h595_prices",
    "site_h595_resume", "site_t405_pair", "site_t405_collect")]]


def supplement(existing):
    summary = cert.read(cert.SUMMARY)
    require(summary["verified"] is summary["strict"] is True
            and summary["method"] == "site-h595-t405-intersection-v1"
            and summary["sources"] == cert.sources(), "different H595/T405 inputs")
    files = [Path(k) for k in summary["sources"] if k.casefold() not in existing]
    files.extend([cert.SUMMARY, *CODE])
    require(len(set(files)) == len(files) and all(
        not p.anchor and ".." not in p.parts and p.is_file() and p.as_posix().casefold() not in existing
        for p in files), "missing, overlapping or unsafe path")
    content = {p.as_posix(): p.read_bytes() for p in sorted(files)}
    content["H595_T405.txt"] = ("\n".join([
        "Extract these three archives, plus this supplement, into one empty directory:",
        *(f"{p.name} (SHA-256 {v})" for p, v in PRIOR.items()),
        "The file lists are disjoint. Use Python 3.11+ with assertions, NumPy and SciPy.",
        "From the extraction root run:",
        f"python -B -m unittest discover -s analysis -p {TEST.name}",
        f"python -B -u {DRIVER.as_posix()} --check {cert.SUMMARY.as_posix()}",
        "",
        "The check reads saved integer reports and probes, reconstructs the two price comparisons,",
        "checks both signs and the quotient lower endpoint, and verifies the outward rounding.",
        "It does not regenerate the large transfer tables or the frontier sweeps. The cancelled",
        "runs provide restart provenance only; the binary snapshots are unnecessary for this check.",
        "The three earlier bounds have their own instructions in VERIFY.txt, PRECISION.txt and H596.txt.",
    ])+"\n").encode()
    content["H595_T405.sha256"] = "".join(f"{sha256(raw).hexdigest()}  {name}\n"
                                          for name, raw in sorted(content.items())).encode()
    return content


def package(scratch):
    require(__debug__ and all(digest(p) == v for p, v in PRIOR.items()), "wrong prior archives")
    scratch = scratch.resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    target = cert.SUMMARY.with_suffix(".zip")
    temp = target.with_suffix(".part")
    with TemporaryDirectory(dir=scratch) as folder:
        root, seen = Path(folder), set()
        for z in PRIOR:
            previous.extract(z, root, seen)
        content = supplement(seen)
        with ZipFile(temp, "w") as z:
            for name, raw in content.items():
                z.writestr(ZipInfo(name), raw, compress_type=ZIP_DEFLATED)
        previous.extract(temp, root, seen)
        require(all((root/k).read_bytes() == raw for k, raw in content.items()), "different extracted files")
        print(len(content), "additional files;", len(seen), "unique files in four archives", flush=True)
        env = {**os.environ, "PYTHONPATH": "", "PYTHONNOUSERSITE": "1"}
        subprocess.run([sys.executable, "-B", "-m", "unittest", "discover", "-s", "analysis", "-p", TEST.name],
                       env=env, cwd=root, check=True)
        # Resume only a previously interrupted replay of these exact four archives.
        key = sha256(("".join(PRIOR.values())+digest(temp)).encode()).hexdigest()
        work = scratch/("isolated-"+key)
        subprocess.run([sys.executable, "-B", "-u", DRIVER, "--check", cert.SUMMARY, "--resume-dir", work],
                       env=env, cwd=root, check=True)
        require(digest(root/cert.SUMMARY) == digest(cert.SUMMARY), "summary changed during replay")
    if target.exists():
        require(digest(target) == digest(temp), "different existing archive")
        temp.unlink()
    else:
        temp.replace(target)
    print(target, target.stat().st_size, digest(target), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scratch", required=True, type=Path)
    package(parser.parse_args().scratch)
