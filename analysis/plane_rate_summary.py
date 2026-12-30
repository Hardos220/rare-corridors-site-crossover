"""Combine a verified plane exit lower bound with an open-strip upper bound."""

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path

from site_strip_certify import (
    CHECKPOINT_VERSION, EXIT_RULE, METHOD, SCALE, exit_id, exit_record_complete,
    honeycomb, triangular_primitive, write_json_atomic,
)
from site_induced_exit import CLUSTER_RULE, RULE as INDUCED_RULE, validate_rows


RATE_METHOD = "site-plane-rate-interval-v2"
EXPECTED_ORBITS = {"H": {0, 1}, "T": {0}}


def macroscopic_rho_lower(data, rho_lower):
    """Lower binary endpoint per B step, checked by an integer square."""
    coordinate = data.get("longitudinal_coordinate", "macroscopic-B")
    if coordinate == "macroscopic-B":
        if data.get("macroscopic_B_per_period", "1") != "1":
            raise ValueError("inconsistent strip period")
        return rho_lower
    advance = {"H": Fraction(2), "T": Fraction(2, 3)}[data["family"]]
    if (coordinate != "normal-period-v1"
            or data.get("macroscopic_B_per_period") != str(advance)
            or data.get("frontier_pruning") != "none"
            or data.get("tau_units") != "per transfer period"):
        raise ValueError("invalid normal strip geometry or period")
    square = Fraction.from_float(rho_lower) ** advance.denominator
    # For D the normalized radius is sqrt(rho); for D/3 it is sqrt(rho^3).
    # Round down on a 53-bit grid so the result is an exact binary64.
    n = math.isqrt((square.numerator << 106) // square.denominator)
    if not n:
        raise ValueError("normalized radius below grid precision")
    return n / (1 << 53)


def validate_open_certificate(data, path):
    """Validate metadata needed before using a strip upper bound."""
    if data.get("mode") != "site":
        raise ValueError(f"{path} is not a site certificate")
    if data.get("family") not in EXPECTED_ORBITS:
        raise ValueError(f"{path} has an unknown family")
    if data.get("topology") != "open-planar-strip":
        raise ValueError(f"{path} is not an open planar strip")
    if data.get("frontier_pruning") not in (None, "none", "noncrossing-planar"):
        raise ValueError(f"{path} uses an unsupported frontier reduction")
    if int(data.get("width", 0)) < 1:
        raise ValueError(f"{path} has an invalid strip width")
    if "p" not in data or not 0 < Fraction(data["p"]) < 1:
        raise ValueError(f"{path} has an invalid occupation")
    for key in ("rho_lower", "rho_upper", "rho_lower_hex", "rho_upper_hex",
                "tau_lower", "tau_upper"):
        if key not in data:
            raise ValueError(f"{path} lacks {key}")
    rho_lower = float.fromhex(data["rho_lower_hex"])
    rho_upper = float.fromhex(data["rho_upper_hex"])
    if float(data["rho_lower"]) != rho_lower or float(data["rho_upper"]) != rho_upper:
        raise ValueError(f"{path} has inconsistent binary spectral metadata")
    if not 0 < rho_lower <= rho_upper < 1:
        raise ValueError(f"{path} has an invalid spectral interval")
    if not (math.isfinite(float(data["tau_upper"]))
            and 0 <= float(data["tau_lower"]) <= float(data["tau_upper"])):
        raise ValueError(f"{path} has an invalid rate interval")
    return macroscopic_rho_lower(data, rho_lower)


def validate_exit_record(exit_data, path, family, occupation, q, record, *, two_step=False,
                         rows_only=False):
    """Reject partial or pruned finite-box certificates."""
    if exit_data.get("method") != METHOD:
        raise ValueError(f"{path}: require v2 exits; v1 double counts the exit site")
    if family not in EXPECTED_ORBITS or exit_data.get("family") != family:
        raise ValueError(f"{path} has the wrong family")
    if not 0 < occupation < 1 or q <= 1:
        raise ValueError(f"{path} has an invalid occupation or tilt")
    if (record.get("checkpoint_version") != CHECKPOINT_VERSION
            or record.get("complete") is not True):
        raise ValueError(f"{path} has incomplete or obsolete checkpoints")
    if type(record.get("scale")) is not int or record["scale"] != SCALE:
        raise ValueError(f"{path} does not use the 2^128 scale")
    if record.get("frontier_pruning") != "none":
        raise ValueError(f"{path} uses unverified frontier pruning")
    if record.get("backend_protocol") not in (3, 4):
        raise ValueError(f"{path} does not use the no-pruning backend")
    if two_step and (family != "T" or record.get("exit_rule") != CLUSTER_RULE
                     or record.get("backend_protocol") != 4):
        raise ValueError("two-step check requires a triangular last-contact calculation")
    if rows_only and (two_step or record.get("exit_rule") !=
                      (CLUSTER_RULE if family == "T" else INDUCED_RULE)):
        raise ValueError("selector refinement requires single-parent entrances")
    if not (two_step or rows_only) and record.get("verified") is not True:
        raise ValueError(f"{path} is not marked verified")
    if record.get("p") != str(occupation):
        raise ValueError(f"{path} disagrees with its occupation key")
    if record.get("q") != str(q):
        raise ValueError(f"{path} disagrees with its tilt key")
    expected_scale = 1 if family == "H" else 3
    if type(record.get("rate_scale")) is not int or record["rate_scale"] != expected_scale:
        raise ValueError(f"{path} has the wrong longitudinal scale")
    orbits = record.get("orbits")
    expected_orbits = EXPECTED_ORBITS[family]
    if not isinstance(orbits, list) or not all(isinstance(item, dict) for item in orbits):
        raise ValueError(f"{path} has invalid orbit records")
    actual_orbits = [item.get("root_orbit") for item in orbits]
    if len(actual_orbits) != len(set(actual_orbits)) or set(actual_orbits) != expected_orbits:
        raise ValueError(f"{path} lacks an orbit-complete check")
    if not all(type(item.get("weight_upper_num")) is int
               and item["weight_upper_num"] > 0
               and (two_step or rows_only or item["weight_upper_num"] < SCALE)
               and item.get("root_vertex") == [item["root_orbit"], 0, 0]
               and item.get("checkpoint_version") == CHECKPOINT_VERSION
               and item.get("calculation_id") == record.get("calculation_id")
               for item in orbits):
        raise ValueError(f"{path} lacks a strict weighted-exit check")
    keys = [k.split() for k, value in exit_data.get("results", {}).items()
            if value == record]
    if len(keys) != 1 or len(keys[0]) < 6 or keys[0][1] != "exit":
        raise ValueError(f"{path} has no unique exit key")
    fields = keys[0]
    if Fraction(fields[0]) != occupation or Fraction(fields[5]) != q:
        raise ValueError(f"{path} key disagrees with the bound")
    shape = tuple(map(int, fields[2:5]))
    if record.get("exit_rule") in (INDUCED_RULE, CLUSTER_RULE):
        mask = record.get("mask", {})
        suffix = "cluster" if record["exit_rule"] == CLUSTER_RULE else "induced"
        if (fields[6:] != [suffix] or
                tuple(mask.get(k) for k in ("radius", "bottom", "top")) != shape):
            raise ValueError(f"{path} has inconsistent entrance geometry")
        return validate_rows(family, record, two_step=two_step, rows_only=rows_only)
    elif record.get("exit_rule") == EXIT_RULE and exit_record_complete(record, family):
        cell = honeycomb() if family == "H" else triangular_primitive()
        aligned = fields[6:] == ["aligned"]
        bulge = None if aligned else tuple(map(int, fields[6:])) or None
        expected = exit_id(cell, *shape, occupation, q, False, bulge, aligned)
        if record["calculation_id"] != expected:
            raise ValueError(f"{path} has an incompatible exit calculation ID")
        if aligned and record.get("mask") != dict(type="aligned", radius=shape[0],
                                                  bottom=shape[1], top=shape[2]):
            raise ValueError(f"{path} has an incompatible aligned mask")
    else:
        raise ValueError(f"{path} uses an unknown exit convention")


def exit_key_parameters(exit_data):
    """Read the strongest verified exact occupation/tilt record."""
    records = exit_data.get("results", {})
    candidates = []
    for key, record in records.items():
        fields = key.split()
        if len(fields) < 6 or fields[1] != "exit":
            continue
        if not record.get("verified"):
            continue
        candidates.append((Fraction(fields[0]), Fraction(fields[5]), record))
    if not candidates:
        raise ValueError("the exit certificate has no verified exit record")
    occupations = {occupation for occupation, _, _ in candidates}
    if len(occupations) != 1:
        raise ValueError("the exit certificate mixes occupations")
    return max(candidates, key=lambda item: item[1])


def checked_exit(path, *, lift=False):
    data = json.loads(path.read_bytes())
    p, q, record = exit_key_parameters(data)
    family = data.get("family")
    validate_exit_record(data, path, family, p, q, record)
    if lift and record["exit_rule"] in (INDUCED_RULE, CLUSTER_RULE):
        # Each exit term grows by at most (q'/q)^height. Keep a strict
        # inequality for every row using only integer arithmetic.
        height = (record["mask"]["top"] + 1) * (1 if family == "H" else 2)
        worst = max(row["weight_upper_num"] for row in record["rows"])
        q = lifted_tilt(q, worst, height)
    return family, p, q, record["rate_scale"]


def checked_two_step(path):
    """Prove a second-iterate contraction, retaining the raw one-step verdict."""
    data = json.loads(path.read_bytes())
    if len(data.get("results", {})) != 1:
        raise ValueError("require a single last-contact calculation")
    record, = data["results"].values()
    p, q = Fraction(record["p"]), Fraction(record["q"])
    proof = validate_exit_record(data, path, "T", p, q, record, two_step=True)
    return "T", p, q, 3, proof


def lifted_tilt(q, worst, height):
    """Increase q on a rational grid while worst*(q'/q)^height < SCALE."""
    if height <= 0 or not 0 < worst < SCALE or q <= 1:
        raise ValueError("invalid height or contraction")
    unit = 10**6
    lo, hi = unit, 2*unit
    target = SCALE * unit**height
    while hi-lo > 1:
        m = (lo+hi)//2
        if worst*m**height < target:
            lo = m
        else:
            hi = m
    return q * Fraction(lo, unit)


def checked_strip(path):
    """Strict crossover inputs use the unpruned macroscopic transfer."""
    data = json.loads(path.read_bytes())
    rho = validate_open_certificate(data, path)
    if (data.get("frontier_pruning") != "none" or "longitudinal_coordinate" not in data):
        raise ValueError(f"{path}: require an unpruned macroscopic strip")
    vector = data.get("vector_hex", ())
    if len(vector) != data.get("states") or not vector:
        raise ValueError(f"{path}: invalid test vector size")
    values = [float.fromhex(x) for x in vector]
    if (not all(math.isfinite(x) and x > 0 for x in values)
            or min(values) != data.get("vector_min")
            or max(values) != data.get("vector_max")):
        raise ValueError(f"{path}: invalid test vector")
    return data["family"], Fraction(data["p"]), Fraction.from_float(rho)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificates", type=Path, nargs="+")
    parser.add_argument("--upper-only", action="store_true",
                        help="build a valid [0, tau_upper] interval from a strip")
    parser.add_argument("--target-occupation", type=Fraction,
                        help="transfer a bound monotonically to this occupation")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.upper_only:
        if len(args.certificates) != 1:
            parser.error("--upper-only takes exactly one open-strip certificate")
        open_path = args.certificates[0]
        open_data = json.loads(open_path.read_text(encoding="utf-8"))
        alpha = validate_open_certificate(open_data, open_path)
        family = open_data.get("family")
        occupation = Fraction(open_data["p"])
        result = {
            "method": RATE_METHOD,
            "family": family,
            "occupation": str(occupation),
            "tau_lower": 0.0,
            "tau_upper": -math.log(alpha),
            "upper_rho_lower": alpha,
            "upper_rho_lower_hex": alpha.hex(),
            "upper_family": family,
            "upper_occupation": open_data["p"],
            "upper_rate_exact": f"-log({alpha.hex()})",
            "exact_rate_order_product": "0",
            "gap": -math.log(alpha),
            "lower_source": "trivial tau >= 0",
            "open_strip_certificate": open_path.as_posix(),
        }
        if args.target_occupation is not None:
            if not 0 < args.target_occupation < 1:
                raise ValueError("target occupation must lie in (0, 1)")
            if args.target_occupation < occupation:
                raise ValueError(
                    "an upper rate bound transfers only to larger occupation")
            result["occupation"] = str(args.target_occupation)
            result["monotonic_transfer"] = (
                f"tau_{family} is nonincreasing in occupation")
        write_json_atomic(args.out, result)
        print(json.dumps(result, indent=2))
        return
    if len(args.certificates) != 2:
        parser.error("provide an exit certificate and an open-strip certificate")
    exit_path, open_path = args.certificates
    exit_data = json.loads(exit_path.read_text(encoding="utf-8"))
    open_data = json.loads(open_path.read_text(encoding="utf-8"))
    alpha = validate_open_certificate(open_data, open_path)
    occupation, q, exit_record = exit_key_parameters(exit_data)
    validate_exit_record(
        exit_data, exit_path, exit_data.get("family"), occupation, q, exit_record)
    if open_data.get("family") != exit_data.get("family"):
        raise ValueError("exit and open-strip families disagree")
    open_occupation = Fraction(open_data["p"])
    if open_occupation != occupation and args.target_occupation is None:
        raise ValueError("exit and open-strip occupations disagree")
    target = (args.target_occupation
              if args.target_occupation is not None else occupation)
    if not 0 < target < 1:
        raise ValueError("target occupation must lie in (0, 1)")
    if target > occupation:
        raise ValueError(
            "a lower rate bound transfers only to smaller occupation")
    if target < open_occupation:
        raise ValueError(
            "an upper rate bound transfers only to larger occupation")
    lower = exit_record["rate_scale"] * math.log(float(q))
    upper = -math.log(alpha)
    rho_lower = Fraction.from_float(alpha)
    scale = exit_record.get("rate_scale", 1)
    tilt_product = Fraction(q) ** scale * rho_lower
    if tilt_product > 1:
        raise ValueError("incompatible plane-rate bounds")
    result = {
        "method": RATE_METHOD,
        "family": exit_data["family"],
        "occupation": str(target),
        "lower_tilt_q": str(q),
        "lower_occupation": str(occupation),
        "lower_rate_scale": exit_record.get("rate_scale", 1),
        "lower_rate_exact": (
            f"{exit_record.get('rate_scale', 1)}*log({q})"),
        "tau_lower": lower,
        "tau_upper": upper,
        "upper_rate_exact": f"-log({alpha.hex()})",
        "upper_rho_lower": alpha,
        "upper_rho_lower_hex": alpha.hex(),
        "upper_family": open_data.get("family"),
        "upper_occupation": open_data.get("p"),
        "exact_rate_order_product": str(tilt_product),
        "gap": upper - lower,
        "exit_certificate": exit_path.as_posix(),
        "open_strip_certificate": open_path.as_posix(),
    }
    if target != occupation or target != open_occupation:
        result["monotonic_transfer"] = (
            f"tau_{exit_data['family']} is nonincreasing in occupation")
    write_json_atomic(args.out, result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
