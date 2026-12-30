"""Summarize strict site finite-box certificates.

The input files contain exact integer lower bounds on point probabilities and
verified weighted-exit contractions.  All sign decisions are made by integer
power comparisons; logarithms are used only for display.
"""

from fractions import Fraction
import argparse
import json
import math
from pathlib import Path

from plane_rate_summary import validate_exit_record
from site_strip_certify import write_json_atomic


def parse(path, family):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("family") != family:
        raise ValueError(f"{path} has the wrong family")
    points, exits = {}, {}
    for key, record in data["results"].items():
        fields = key.split()
        p = Fraction(fields[0])
        if fields[1] == "point":
            length = int(fields[3])
            probability = Fraction(record["probability_lower_num"], record["scale"])
            scale = int(record.get("rate_scale", 1))
            item = (probability, length, scale, key)
            if length <= 0 or scale != (1 if family == "H" else 3):
                raise ValueError(f"{path}: invalid point displacement or rate scale")
            if (p not in points or probability ** (scale * points[p][1])
                    > points[p][0] ** (points[p][2] * length)):
                points[p] = item
        elif fields[1] == "exit" and record.get("verified"):
            if len(fields) < 6:
                continue
            q = Fraction(fields[5])
            validate_exit_record(data, path, family, p, q, record)
            scale = int(record.get("rate_scale", 1))
            item = (q, scale, key)
            if p not in exits or q > exits[p][0]:
                exits[p] = item
    return points, exits


def point_rate(item):
    probability, length, scale, _ = item
    return -scale * math.log(float(probability)) / length


def exit_rate(item):
    return item[1] * math.log(float(item[0]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("honeycomb", type=Path)
    parser.add_argument("triangular", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    h_point, h_exit = parse(args.honeycomb, "H")
    t_point, t_exit = parse(args.triangular, "T")
    common = sorted(set(h_point) & {1 - q for q in t_point})

    roots = []
    for p in common:
        q = 1 - p
        if p in h_exit and q in t_point:
            hq, hscale, _ = h_exit[p]
            tp, length, tscale, _ = t_point[q]
            # log(hq) > -log(tp)/length iff hq**length * tp > 1.
            if hq ** (hscale * length) * tp ** tscale > 1:
                roots.append(("left", p))
        if p in h_point and q in t_exit:
            hp, length, hscale, _ = h_point[p]
            tq, tscale, _ = t_exit[q]
            # -log(hp)/length < log(tq) iff hp * tq**length > 1.
            if hp ** hscale * tq ** (tscale * length) > 1:
                roots.append(("right", p))

    left = max((p for side, p in roots if side == "left"), default=None)
    right = min((p for side, p in roots if side == "right"), default=None)
    result = {
        "method": "site-finite-box-certificate-v2",
        "p_lower": str(left) if left is not None else None,
        "p_upper": str(right) if right is not None else None,
        "a_lower": None,
        "a_upper": None,
        "sign_checks": [{"side": side, "p": str(p)} for side, p in roots],
    }
    if left is not None and left in h_point:
        probability, length, scale, key = h_point[left]
        result["a_lower"] = {
            "p": str(left),
            "point_key": key,
            "approx": length / (-scale * math.log(float(probability))),
        }
    if right is not None and right in h_exit:
        q, scale, key = h_exit[right]
        result["a_upper"] = {
            "p": str(right),
            "exit_key": key,
            "approx": 1 / (scale * math.log(float(q))),
        }
    if args.out:
        write_json_atomic(args.out, result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
