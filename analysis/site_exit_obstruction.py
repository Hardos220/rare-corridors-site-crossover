"""Obstruction to the uncorrected four-type site exit test on two fixed masks.

This is a statement about a sufficient criterion, never a lower bound on a*.
Only the verified tube *lower* probabilities are needed. See Section 6.3
of reports/site_crossover_certificate.md for the quantifiers.
"""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from site_crossover_certificate import reciprocal_log_bound
from site_exit_tubes import plan, validate
from site_induced_exit import entrance_types
from site_strip_certify import SCALE, write_json_atomic


PROBES = {
    "H": (Q(149, 250), (14, -11, 24), Q(641, 500), (1000, 695, 997, 603)),
    "T": (Q(101, 250), (9, -10, 15), Q(217, 200), (1000, 879, 617, 481)),
}


def subsolution(tubes, keys, q, vector):
    """Return rowwise K v / v and its derivative in log q at the probe."""
    if (q <= 1 or not vector or any(type(x) is not int or x <= 0 for x in vector)
            or len(keys) != len(vector) or len(set(keys)) != len(keys)):
        raise ValueError("invalid obstruction vector")
    index = {k: i for i, k in enumerate(keys)}
    values = [Q() for _ in keys]
    slopes = values.copy()
    for item in tubes:
        i = index[tuple(item["entrance"])]
        j = index[tuple(item["target"])]
        h = item["site"][2]
        if type(h) is not int or type(item["num"]) is not int or not 0 <= item["num"] <= SCALE:
            raise ValueError("invalid selector mass")
        # The second T parent needs a closed first parent. Its occupation
        # is at most 1/2 everywhere in the comparison interval.
        den = SCALE if item["closed"] is None else 2*SCALE
        term = Q(item["num"]*vector[j], den*vector[i])*q**h
        values[i] += term
        slopes[i] += h*term
    if min(values) <= 1 or min(slopes) < 0:
        raise ValueError("no uniform obstruction at this tilt")
    return values, slopes


def check(path, family):
    p, mask, q, vector = PROBES[family]
    raw = path.read_bytes()
    data = json.loads(raw)
    spec, tasks = plan(family, mask, p, data["width"], data["max_states"])
    validate(data, spec, tasks)
    keys = tuple(entrance_types(family, spec["exit_rule"])[1])
    values, slopes = subsolution(data["selectors"], keys, q, vector)
    scale = 3 if family == "T" else 1
    return dict(source=path.as_posix(), sha256=sha256(raw).hexdigest(),
                family=family, mask=list(mask), p_min=str(p), q_min=str(q),
                p_max="1/2" if family == "T" else "1", scale=scale,
                entrances=list(map(list, keys)), vector=list(vector),
                ratios=list(map(str, values)), log_slopes=list(map(str, slopes)),
                reciprocal_log_lower=reciprocal_log_bound(q**scale, lower=True))


def obstruction(h, t):
    rows = [check(h, "H"), check(t, "T")]
    if sum(Q(row["p_min"]) for row in rows) != 1:
        raise ValueError("noncomplementary obstruction probes")
    floor = min(Q(row["reciprocal_log_lower"]) for row in rows)
    if floor <= 4:
        raise ValueError("probes do not exclude a direct upper certificate at four")
    return dict(method="site-raw-exit-obstruction-v1", mode="site", verified=True,
                scope="direct uncorrected four-entrance tests on these masks; no overlap corrections",
                hypotheses="H and T probe occupations sum to at least 1; T occupation at most 1/2",
                direct_upper_bound_must_exceed=str(floor), probes=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("honeycomb", type=Path)
    parser.add_argument("triangular", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = obstruction(args.honeycomb, args.triangular)
    if args.out:
        if args.out.exists() and json.loads(args.out.read_bytes()) != result:
            raise ValueError("different obstruction; choose a new path")
        write_json_atomic(args.out, result)
    for row in result["probes"]:
        print(row["family"], "min ratio", float(min(map(Q, row["ratios"]))),
              "min log slope", float(min(map(Q, row["log_slopes"]))),
              "reciprocal bound", row["reciprocal_log_lower"])


if __name__ == "__main__":
    main()
