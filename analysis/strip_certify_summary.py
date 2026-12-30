"""Combine exact finite-box inequalities into a crossover certificate."""

import argparse
from fractions import Fraction
from functools import cmp_to_key
import json
import math
from pathlib import Path


def compare_points(left, right):
    """Compare upper rate bounds without evaluating logarithms."""
    p, m = left
    q, n = right
    left_power, right_power = p ** n, q ** m
    return (left_power < right_power) - (left_power > right_power)


def summarize(files):
    lower, upper = {}, {}
    for path in files:
        data = json.loads(path.read_text(encoding="utf-8"))
        if data.get("method") not in ("finite-box-weighted-exits-v1", "cylinder-sub-eigenvector-v1"):
            raise ValueError(f"unrecognized certificate file: {path}")
        family = data["family"]
        for key, result in data["results"].items():
            p, method, *shape = key.split()
            label = (Fraction(p), family)
            scale = result["scale"]
            if method == "exit" and all(r["weight_upper_num"] < scale for r in result["orbits"]):
                lower[label] = max(lower.get(label, Fraction(1)), Fraction(shape[-1]))
            if method in ("point", "cylinder") and result["probability_lower_num"] > 0:
                point = (Fraction(result["probability_lower_num"], scale), result["displacement_Y"])
                if label not in upper or compare_points(point, upper[label]) < 0:
                    upper[label] = point

    probabilities = sorted({p for p, _ in lower.keys() | upper.keys()})
    # The bounds can also be used at other sampled p in the appropriate
    # monotone direction. The dual bounds are already indexed by mosaic p.
    for family, order in (("H", probabilities), ("dual", probabilities[::-1])):
        best = None
        for p in order:
            label = (p, family)
            point = upper.get(label)
            if point is not None and (best is None or compare_points(point, best) < 0):
                best = point
            if best is not None:
                upper[label] = best
        q = Fraction(1)
        for p in reversed(order):
            label = (p, family)
            q = max(q, lower.get(label, 1))
            if q > 1:
                lower[label] = q

    # p_* lies strictly above p_c(T), and the orientation bound gives p_* < 1/2.
    p_left, p_right = None, Fraction(1, 2)
    for p in probabilities:
        for family, other in (("H", "dual"), ("dual", "H")):
            if (p, family) not in lower or (p, other) not in upper:
                continue
            probability, length = upper[p, other]
            if probability * lower[p, family] ** length > 1:
                if family == "H":
                    p_left = p if p_left is None else max(p_left, p)
                else:
                    p_right = min(p_right, p)
    if p_left is not None and p_left >= p_right:
        raise ArithmeticError("incompatible verified sign bounds")

    # m_* = min_p max(tau_H(p), tau_dual(1-p)). A min at a fixed p gives
    # a lower bound on m_* by monotonicity in opposite directions.
    q = Fraction(1)
    mass_upper = []
    for p in probabilities:
        q = max(q, min(lower.get((p, "H"), 1), lower.get((p, "dual"), 1)))
        if p >= p_right:
            q = max(q, lower.get((p, "H"), 1))
        if p_left is not None and p <= p_left:
            q = max(q, lower.get((p, "dual"), 1))
        if (p, "H") in upper and (p, "dual") in upper:
            mass_upper.append(max((upper[p, "H"], upper[p, "dual"]), key=cmp_to_key(compare_points)))
        if p_right <= p and (p, "dual") in upper:
            mass_upper.append(upper[p, "dual"])
        if p_left is not None and p <= p_left and (p, "H") in upper:
            mass_upper.append(upper[p, "H"])

    result = {
        "p_lower": str(p_left) if p_left is not None else "2 sin(pi/18)",
        "p_upper": str(p_right),
        "a_lower": None,
        "a_upper": None,
    }
    if q > 1:
        result["a_upper"] = {"one_over_3_log_q": str(q),
                             "approx": 1 / (3 * math.log(float(q)))}
    if mass_upper:
        prob, length = min(mass_upper, key=cmp_to_key(compare_points))
        result["a_lower"] = {"length_Y": length, "probability": str(prob),
                             "approx": length / (-3 * math.log(float(prob)))}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs="*")
    parser.add_argument("--directory", type=Path, help="include all strip certificate files in a directory")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    files = args.files.copy()
    if args.directory:
        files.extend(path for path in sorted(args.directory.glob("strip_cert_*.json"))
                     if not path.name.startswith("strip_cert_summary") and path != args.out)
    if not files:
        parser.error("no certificate files")
    payload = json.dumps(summarize(dict.fromkeys(files)), indent=2) + "\n"
    tmp = args.out.with_suffix(args.out.suffix + ".tmp")
    tmp.write_text(payload, encoding="utf-8")
    tmp.replace(args.out)
    print(payload, end="")


if __name__ == "__main__":
    main()
