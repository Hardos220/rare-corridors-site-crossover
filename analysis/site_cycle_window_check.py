"""Independent check of the H15/T11 truncation budget, using the saved spectral bounds.

No interior expectations or plane endpoints are computed here. Run from the
repository root. Only the standard library and the H596 inputs are required.
"""
import argparse
import json
import re
from fractions import Fraction as Q
from hashlib import file_digest
from math import factorial
from pathlib import Path

if not __debug__:
    raise RuntimeError("assertions required for this checker")

ROOT = Path("results/followup_a100")
BASE = ROOT/"bk_v2/cover"
SUMMARY = BASE/"precision_h596w9_t402_t404_h15_t11_59595.json"
PARENT = "4cfa1a33e2160ff93e38e7b83a342ee1b3a9ae85ea8e1dbd5242f7152469c6e8"
SCALE = 1 << 128


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def advance(value, ratio, steps):
    """Iterate one row at a time, rounding each nonnegative weight up."""
    a, d = ratio.as_integer_ratio()
    assert value >= 0 and 0 < a < d and steps >= 0
    for _ in range(steps):
        value = (value*a+d-1)//d
    return value


def tails(w, q, s, b, z, j, limit):
    assert 0 < s < 1 and z > 1 and 0 < b*z < 1 and 0 <= j < limit
    c = w*sum(1 if k == 0 else 1/s for k in range(q))
    far = sum(Q(advance(SCALE, x, j+1), SCALE)/(1-x) for x in (b*z, b/z))
    # Start at height J, then visit each retained height down to -J.
    weight = advance(advance(SCALE, b*z, j), b, limit+1-j)
    total = weight
    for _ in range(2*j):
        weight = advance(weight, 1/z, 1)
        total += weight
    return c*far, c*2*s*w*q*Q(total, SCALE)/(1-b)


def check_rates(row, r, lower):
    z, b, rate = (Q(row[k]) for k in ("z", "b", "rate_floor"))
    assert 0 < rate < 1 and rate*(lower+Q(1, 10)) > 1
    # Compare exp(rate) to z^r, without using the producer's log series.
    approx = sum(rate**k/factorial(k) for k in range(25))
    assert approx+2*rate**25/factorial(25) < z**r
    return b, z


def check_chord(b, first, last):
    """Check the likelihood at all 31 site counts in the H15 transfer."""
    assert 0 < first < last < 1 and 0 < b < 1
    ratio = first**107 * last**8 / b**115

    def term(p, k):
        return p**k*(1-p)**(30-k)

    for opened in range(31):
        mid = term(Q(5923, 10000), opened)
        a = term(Q(1183, 2000), opened)
        d = term(Q(603, 1000), opened)
        assert mid**115 * ratio < a**107 * d**8


def verify(record):
    assert record["method"] == "site-cycle-window-budget-v1" and record["mode"] == "site"
    assert record["verified"] is True and record["numerical_bracket"] is False
    assert record["interior_expectations_evaluated"] == 0 and record["target_width"] == "1/10"
    assert record["H_chord"] == "8/115" and record["required_interior_at_most"] == "99/100"
    assert digest(SUMMARY) == PARENT
    summary = json.loads(SUMMARY.read_bytes())
    window = BASE/"quotient_window_h15_t11.json"
    batch = ROOT/"8353/out/replay_graph_H15.json"
    probe = ROOT/"8276/out/H15_603_1000.json"
    sources = {p.as_posix(): digest(p) for p in (window, batch, probe)}
    assert record["sources"] == {**sources, SUMMARY.as_posix(): PARENT}
    for p in (window, batch):
        assert sources[p.as_posix()] == summary["sources"][p.as_posix()]
    checks = {x["occupation"]: x for x in json.loads(batch.read_bytes())["checks"]}
    h0, h1 = checks["1183/2000"], checks["603/1000"]
    assert h0["verified"] is h1["verified"] is True and h0["table_sha256"] == h1["table_sha256"]
    assert h1["sha256"] == sources[probe.as_posix()]
    # Recover the binary64 endpoint as an integer over a power of two.
    with probe.open("rb") as stream:
        mantissa, = re.findall(rb'"rho_upper_hex": "0x1\.([0-9a-f]{13})p-1"', stream.read(4096))
    last = Q(2**52+int(mantissa, 16), 2**53)
    bounds = json.loads(window.read_bytes())
    lower = Q(summary["a_star"]["lower"])
    assert lower == Q(bounds["plane_a_star_gt"])
    assert bounds["sources"][(ROOT/"8276/out"/h0["source"]).as_posix()] == h0["sha256"]
    spectral = bounds["spectral_per_B"]
    assert set(record["branches"]) == {"H", "T"}
    for f, w, r, q, s in (("H", 15, 1, 2, Q(5923, 10000)), ("T", 11, 3, 1, Q(4077, 10000))):
        row = record["branches"][f]
        assert (row["width"], row["primitive_rows_per_B"], Q(row["occupation"])) == (w, r, s)
        b, z = check_rates(row, r, lower)
        if f == "H":
            check_chord(b, Q(spectral["1183/2000"][1]), last)
        else:
            assert s < Q(2043, 5000) and Q(spectral["2043/5000"][1]) < b**3
        j, limit = row["J"], row["L"]
        assert row["sites"] == w*q*(2*limit+1)
        far, edge = tails(w, q, s, b, z, j, limit)
        x, y = Q(row["outside_upper"]), Q(row["boundary_upper"])
        assert 0 < far <= x and 0 < edge <= y and x+y < Q(1, 100)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    args = parser.parse_args()
    verify(json.loads(args.record.read_bytes()))
    print("Both truncation budgets verified. No interior check.", digest(args.record))
