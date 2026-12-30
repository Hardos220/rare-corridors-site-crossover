"""Bracket the best possible H15/T11 lower endpoint using saved integer replays.

Only the lower end is a plane bound. The upper end restricts these two
quotient comparisons, even with exact Perron roots at arbitrary occupations.
No changes to the archived exit certificates are required.
"""
import argparse
import json
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path

from site_exit_replay import require, write_record
from site_replay_audit import check_cover_item, digest

LOWER = "3.665644514600"
CEILING = "3.668853"
TARGET = F("0.591282683")
SPLIT = F("0.59124523")
UNIT = 1 << 42
EXPONENTS = (5159232159538, 207688388613, 4400238031797, 1701871650261)
AUDIT = "1a393c5b374b7de72c748acfaa6da84b7d1b8b7f7c2e97360e69624bbe68a6f8"


def log_lower(x):
    """The odd atanh series with the entire possible negative tail subtracted."""
    require(x > 0, "log domain")
    z = (x-1)/(x+1)
    partial = 2*sum(z**k/k for k in range(1, 42, 2))
    return partial-2*abs(z)**43/(43*(1-z*z))


def power_lower(b, t):
    """Second evaluation by directed square roots, with no logarithms."""
    require(b > 0 and t >= 0 and (t*UNIT).denominator == 1, "dyadic exponent required")
    whole, bits = divmod(int(t*UNIT), UNIT)
    scale = 1 << 128
    value = (b**whole*scale)//1
    root = (b*scale)//1
    for j in reversed(range(42)):
        root = isqrt(root*scale)
        if bits & (1 << j):
            value = value*root//scale
    return F(value, scale)


def prove(a, b, t, cut):
    """Prove log(a)+t log(b)>cut in two different arithmetics."""
    require(0 <= t and abs(cut) < 1, "comparison range")
    require(log_lower(a)+t*log_lower(b) > cut, "log comparison failed")
    partial = sum(abs(cut)**k/factorial(k) for k in range(21))
    exp_upper = 1/partial if cut < 0 else partial+2*cut**21/factorial(21)
    require(a*power_lower(b, t) > exp_upper, "power comparison failed")


def window(records):
    """Spectral inputs are per macroscopic B step, including the T cube."""
    h, t, power, chord = (F(j, UNIT) for j in EXPONENTS)
    h0, h1 = F(2957, 5000), F(1183, 2000)
    t0, t1, t2 = F(409, 1000), F(83, 200), F(2043, 5000)
    require(0 < TARGET < h0 < h1 < 1 and 0 < 1-TARGET < t0 < t1 < 1, "wrong secant")
    require(0 < SPLIT < h0 and t2 < 1-SPLIT < t0 and power > 1 and 0 < chord < 1,
            "wrong ceiling probes")
    for lo, hi in records.values():
        require(0 < lo <= hi < 1, "bad spectral interval")
    for p, r, goal, sites, exponent in ((h0, h1, TARGET, 30, h), (t0, t1, 1-TARGET, 33, t)):
        alpha, beta = records[p][0], records[r][1]
        for u, v, w in ((goal, p, r), (1-goal, 1-p, 1-r)):
            prove(alpha*(u/v)**sites, alpha/beta*(w/v)**sites, exponent, -1/F(LOWER))
    # If the H occupation is at most SPLIT, monotonicity and a power
    # bound force its quotient rate above 1/CEILING.
    prove(h0/SPLIT, h0, power-1, F())
    prove(F(1), 1/records[h0][1], power, 1/F(CEILING))
    # Otherwise the T occupation is <= 1-SPLIT. Use the reciprocal of
    # the upper Hölder chord on each of the two extreme site counts.
    b0, b1 = records[t2][1], records[t0][1]
    for u, v, w in ((1-SPLIT, t2, t0), (SPLIT, 1-t2, 1-t0)):
        prove((v/u)**33/b0, b0/b1*(w/v)**33, chord, 1/F(CEILING))
    return {"plane_a_star_gt": LOWER, "quotient_optimum_lt": CEILING, "plane_upper_bound": False,
            "target_H": str(TARGET), "ceiling_split_H": str(SPLIT),
            "exponents": dict(zip(("H_secant", "T_secant", "H_power", "T_chord"),
                                  map(str, (h, t, power, chord)), strict=True)),
            "arithmetic": ["rational logarithm bounds", "dyadic powers and Taylor bounds"]}


def header(path):
    """Only metadata is needed here. Bind the *entire* vector separately by digest."""
    with path.open("rb") as stream:
        prefix, sep, _ = stream.read(4096).partition(b',\n  "vector_f64le_base64": "')
    require(sep, "expected a graph-layout vector after the metadata")
    return json.loads(prefix+b"}")


def verify(audit):
    require(digest(audit) == AUDIT, "unexpected GPUQ index")
    index = json.loads(audit.read_bytes())
    records, files = {}, {}

    def source(job, name):
        info, = [j for j in index["jobs"] if j["id"] == job]
        entry, = [f for f in info["files"] if Path(f["path"]).name == name]
        path = Path(entry["path"])
        require(info["state"] == "COMPLETED" and info["exit_code"] == 0 and path.parent.name == "out"
                and path.parents[1].name == str(job)
                and json.loads((path.parents[1]/"exit.json").read_bytes())["exit_code"] == 0
                and digest(path) == entry["sha256"], "unverified quotient source")
        files[path.as_posix()] = entry["sha256"]
        return path

    for family, width, job, replay, probes in (
            ("H", 15, 8276, 8353, ("2957_5000", "1183_2000")),
            ("T", 11, 8266, 8317, ("409_1000", "83_200", "2043_5000"))):
        batch = json.loads(source(replay, f"replay_graph_{family}{width}.json").read_bytes())
        require(batch["method"] == "site-cover-replay-batch-v1" and batch["complete"] is True,
                "incomplete replay")
        identities = set()
        for probe in probes:
            path = source(job, f"{family}{width}_{probe}.json")
            rec = header(path)
            p = F(probe.replace("_", "/"))
            require(rec["mode"] == "site" and rec["family"] == family and rec["width"] == width
                    and F(rec["p"]) == p and rec["topology"] == "quotient-by-WA"
                    and rec["operator"] == "transpose-wired-survival" and rec["layout"] == "future-graph-v1"
                    and rec["period_sites"] == (30 if family == "H" else 11), "wrong graph or occupation")
            item, = [row for ref, row in zip(batch["inputs"], batch["checks"], strict=True)
                     if ref == {"source": path.name, "sha256": files[path.as_posix()]}]
            require(item["sha256"] == files[path.as_posix()], "replay hash")
            check_cover_item(item, path, rec)
            identities.add((item["geometry_sha256"], item["table_sha256"]))
            hi = F(float.fromhex(rec["rho_upper_hex"]))
            records[p] = F(item["rho_lower_per_B"]), hi**(3 if family == "T" else 1)
        require(len(identities) == 1, "different quotient tables")
    return {"method": "site-quotient-window-v1", "verified": True, "mode": "site",
            "quotients": {"H": 15, "T": 11}, "audit_sha256": AUDIT, "sources": files,
            "spectral_per_B": {str(p): list(map(str, row)) for p, row in records.items()}, **window(records)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("audit", type=Path)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--check", type=Path)
    args = ap.parse_args()
    result = verify(args.audit)
    path = args.out or args.check
    if args.out and not path.exists():
        write_record(path, result)
    require(result == json.loads(path.read_bytes()), "wrong saved quotient window")
    print("a* >", LOWER, "H15/T11 lower endpoint <", CEILING, "(no upper bound on a*)")
    print("SHA256", digest(path))


if __name__ == "__main__":
    main()
