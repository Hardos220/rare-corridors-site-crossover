"""Check the limitation of the T402/T404 v4 test over the full probe range.

The two exterior cases use independently replayed H15 and T11 quotient
inequalities. The middle case uses an obstruction to the last comparison,
independent of its anchor. No lower bound on the physical a* follows.
See Section 6.34 of reports/site_crossover_certificate.md.
"""
import argparse
import json
from fractions import Fraction as F
from math import factorial
from pathlib import Path

import site_exit_replay as exits
import site_tube_replay as tubes
from site_certificate_crosscheck import read
from site_replay_audit import check_cover_item, digest
from site_triangle_obstruction_check import check

LOW, HIGH, Q = F(201, 500), F(52, 125), F(543, 500)


def exp_lower(x):
    """A strict lower bound, used to prove X < exp(1/a)."""
    assert x > 0
    return sum(x**k/factorial(k) for k in range(9))


def limits(alpha, beta, triangular, *, power=F(26, 25)):
    """alpha and beta are primitive H radii; triangular is already per B."""
    assert 0 < alpha <= beta < 1 and 0 < triangular < 1
    p, r, u = F(603, 1000), F(151, 250), 1-LOW
    d = min((u/p)*(r/p)**5, ((1-u)/(1-p))*((1-r)/(1-p))**5)
    honeycomb = alpha*(alpha/beta)**5*d**30
    assert 0 < honeycomb < 1 and 1/honeycomb < exp_lower(1/F("3.93"))
    # A larger source occupation s gives at most log(s)/log(HIGH)
    # times the T rate at HIGH. On [LOW,HIGH] the v4 test forces Q.
    assert 1/triangular < Q**3 < exp_lower(1/F("3.93"))
    assert power >= 1 and HIGH**power.numerator <= LOW**power.denominator
    assert Q**3 < exp_lower(1/(power*F("3.8849")))
    return {"H_secant_exponent": 5, "H_survival_at_299_500": str(honeycomb),
            "T_survival_at_52_125": str(triangular), "T_primitive_ceiling": str(Q),
            "power_cap": str(power), "direct_endpoint_gt": "3.93", "power_endpoint_gt": "3.8849"}


def secant(alpha, beta, p, r, target, sites, exponent):
    """Return the survival factor raised to the denominator of the exponent.

    Both radii and the site count are in macroscopic units. This version
    needs no root rounding, even at a half-integral exponent.
    """
    assert 0 < alpha < 1 and 0 < beta < 1 and 0 < p < 1 and 0 < r < 1
    assert 0 < target < 1 and sites > 0 and exponent > 0
    m, n = exponent.numerator, exponent.denominator
    factor = min((target/p)**n*(r/p)**m, ((1-target)/(1-p))**n*((1-r)/(1-p))**m)
    return alpha**n*(alpha/beta)**m*factor**sites


def piecewise_limits(alpha, beta, triangular, upper_t, cells):
    """Restrict the final rate after *any* finite chain of downward powers."""
    floor = F(801, 2000)
    assert 0 < alpha <= beta < 1 and 0 < upper_t**3 < triangular < 1
    square = secant(alpha, beta, F(603, 1000), F(151, 250), 1-floor, 30, F(7, 2))
    last = F(21, 50)
    t = secant(triangular, upper_t**3, HIGH, F(83, 200), last, 33, F(4))
    direct = F(201, 50)
    assert 0 < square < 1 and 1/square < exp_lower(2/direct)
    # For a source s >= last the power inequality in the opposite
    # direction gives tau(s)/(-log s) <= tau(last)/(-log last).
    assert 0 < t < 1 and 1/t < exp_lower(1/direct)
    powers = (F(101, 100), F(129, 125), F(211, 200))
    previous = LOW
    for cell, power in zip(cells, powers, strict=True):
        lo, hi, q = map(F, (cell["lo"], cell["hi"], cell["q"]))
        assert previous == lo < hi <= last and 1 < q
        assert hi**power.numerator <= floor**power.denominator
        assert q**3 < exp_lower(1/direct) and q**3 < exp_lower(1/(4*power))
        previous = hi
    assert previous == last and 1/t < exp_lower(1/(4*powers[-1]))
    return {"T_target_floor": str(floor), "H_secant_exponent": "7/2", "T_secant_exponent": "4",
            "H_survival_squared_at_1199_2000": str(square), "T_survival_at_21_50": str(t),
            "power_caps": list(map(str, powers)), "direct_endpoint_gt": "4.02", "power_endpoint_gt": "4"}


def verify(obstruction, audit):
    doc = json.loads(obstruction.read_bytes())
    end = F(doc["through"])
    assert end in (HIGH, F(21, 50)) and doc["rule"] == "triangular-reached-parents-v4"
    assert "extra_budget" in doc and F(doc["intervals"][0]["lo"]) == LOW
    check(doc)
    index = json.loads(audit.read_bytes())
    assert index["method"] == "site-cover-and-exit-audit"
    records = {}
    used = {}

    def source(job, name=None):
        info, = [j for j in index["jobs"] if j["id"] == job]
        assert info["state"] == "COMPLETED" and info["exit_code"] == 0
        entry, = [f for f in info["files"] if name is None or Path(f["path"]).name == name]
        path = Path(entry["path"])
        assert path.parent.name == "out" and path.parents[1].name == str(job)
        assert json.loads((path.parents[1]/"exit.json").read_bytes())["exit_code"] == 0
        used[path.as_posix()] = entry["sha256"]
        return path, entry["sha256"]

    def cover(job, name, replay, family, width, p):
        path, sha = source(job, name)
        data = read(path, sha)
        assert data["family"] == family and data["width"] == width and F(data["p"]) == p
        assert data["mode"] == "site" and data["period_sites"] == (30 if family == "H" else 11)
        assert data["topology"] == "quotient-by-WA" and data["operator"] == "transpose-wired-survival"
        saved, key = source(replay)
        batch = read(saved, key)
        assert batch["complete"] is True and batch["method"] == "site-cover-replay-batch-v1"
        item, = [r for ref, r in zip(batch["inputs"], batch["checks"], strict=True)
                 if ref == {"source": name, "sha256": sha}]
        assert item["sha256"] == sha
        check_cover_item(item, path, data)
        assert records.setdefault(family, (item["table_sha256"], item["geometry_sha256"])) == (
            item["table_sha256"], item["geometry_sha256"])
        return F(item["rho_lower_per_B"]), F(float.fromhex(data["rho_upper_hex"]))

    files = []
    for n, ref in zip((8293, 8281, 8345, 8343, 8380), [*doc["sources"], doc["extra_budget"]["sources"][1]],
                      strict=True):
        path, sha = source(n)
        assert (path, sha) == (Path(ref["path"]), ref["sha256"])
        files.append(path)
    for n, a, b in ((8451, *files[:2]), (8447, *files[2:4])):
        path, sha = source(n)
        rec = read(path, sha)
        assert len(rec["checks"]) == 572
        exits.replay(a, b, None, path, rec["max_states"], check=True)
    path, sha = source(8403)
    pair = read(path, sha)
    assert len(pair["checks"]) == 2*2*568  # two directions at both occupations
    tubes.replay([files[1], files[3]], path, pair["max_states"])
    a, _ = cover(8276, "H15_603_1000.json", 8353, "H", 15, F(603, 1000))
    _, b = cover(8276, "H15_151_250.json", 8353, "H", 15, F(151, 250))
    t, _ = cover(8266, "T11_52_125.json", 8317, "T", 11, HIGH)
    if end == HIGH:
        proof = limits(a, b, t)
    else:
        _, upper_t = cover(8266, "T11_83_200.json", 8317, "T", 11, F(83, 200))
        proof = piecewise_limits(a, b, t, upper_t, doc["intervals"])
    return {"method": "site-triangle-v4-range-v1" if end == HIGH else "site-triangle-v4-range-v2", "verified": True,
            "scope": "last v4 comparison on T402/T404, finite chains, separate residual budgets",
            "physical_bound": False, "obstruction": obstruction.as_posix(),
            "obstruction_sha256": digest(obstruction), "audit": audit.as_posix(),
            "audit_sha256": digest(audit), "inputs": used, **proof}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("obstruction", type=Path)
    ap.add_argument("audit", type=Path)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--check", type=Path)
    args = ap.parse_args()
    path = args.out or args.check
    result = verify(args.obstruction, args.audit)
    if args.out and not path.exists():
        exits.write_record(path, result)
    assert result == json.loads(path.read_bytes())
    print("Test endpoint must exceed", result["direct_endpoint_gt"], "or with power transfer",
          result["power_endpoint_gt"], "(no physical lower bound)")
    print("SHA256", digest(path))


if __name__ == "__main__":
    main()
