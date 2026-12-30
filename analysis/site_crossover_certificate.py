"""Verify a strict plane-rate bracket for the site rare-corridor crossover.

The four input files must contain strict plane-rate intervals:

* H at p_minus;
* T at 1 - p_minus;
* H at p_plus;
* T at 1 - p_plus.

The script checks

    tau_H(p_minus) > tau_T(1-p_minus)
    tau_H(p_plus)  < tau_T(1-p_plus)

using exact rational/IEEE endpoints rather than taking floating-point
logarithms.  A successful result is a rigorous numerical bracket conditional
on the plane certificates and the monotonicity/continuity lemmas stated in
reports/site_crossover_certificate.md.
"""

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path

from plane_rate_summary import RATE_METHOD, checked_exit, checked_strip
from site_strip_certify import write_json_atomic


def read_interval(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("method") != RATE_METHOD:
        raise ValueError(f"{path}: rebuild the interval with the v2 verifier")
    required = ("tau_lower", "tau_upper")
    if any(key not in data for key in required):
        raise ValueError(f"{path} is not a plane-rate interval")
    lower, upper = (float(data[key]) for key in required)
    if not (math.isfinite(lower) and math.isfinite(upper)
            and 0 <= lower <= upper):
        raise ValueError(f"invalid rate interval in {path}")
    if "upper_rho_lower_hex" not in data:
        raise ValueError(f"{path} lacks exact upper-bound data")
    rho_lower = Fraction.from_float(
        float.fromhex(data["upper_rho_lower_hex"]))
    tilt = (Fraction(data["lower_tilt_q"])
            if "lower_tilt_q" in data else None)
    rate_scale = data.get("lower_rate_scale", 1)
    if not 0 < rho_lower < 1 or rate_scale < 0:
        raise ValueError(f"invalid exact sign-test data in {path}")
    if tilt is not None and (tilt <= 1 or rate_scale < 1):
        raise ValueError(f"invalid exact lower-bound data in {path}")
    family, occupation = data["family"], Fraction(data["occupation"])
    if not 0 < occupation < 1:
        raise ValueError(f"invalid occupation in {path}")
    strip = Path(data["open_strip_certificate"])
    strip_family, strip_p, strip_rho = checked_strip(strip)
    if (strip_family != family or strip_p > occupation or strip_rho != rho_lower
            or Fraction(data["upper_occupation"]) != strip_p):
        raise ValueError(f"{path}: incompatible strip source or monotonicity")
    lower = 0.0
    upper = -math.log(float(rho_lower))
    if tilt is not None:
        source = Path(data["exit_certificate"])
        exit_family, exit_p, exit_q, scale = checked_exit(source)
        if (exit_family != family or exit_p < occupation or exit_q != tilt
                or Fraction(data["lower_occupation"]) != exit_p
                or scale != rate_scale or rho_lower * tilt**scale > 1):
            raise ValueError(f"{path}: incompatible exit source or monotonicity")
        lower = scale * math.log(float(tilt))
    if not (math.isclose(lower, data["tau_lower"], rel_tol=1e-14)
            and math.isclose(upper, data["tau_upper"], rel_tol=1e-14)):
        raise ValueError(f"{path}: inconsistent displayed rates")
    return {
        "lower": lower,
        "upper": upper,
        "rho_lower": rho_lower,
        "rho_lower_hex": data["upper_rho_lower_hex"],
        "tilt": tilt,
        "rate_scale": rate_scale,
        "family": data.get("family"),
        "occupation": data.get("occupation"),
        "source": path.as_posix(),
    }


def reciprocal_log_bound(x, *, lower, places=12):
    """Strict rational display bound for 1/log(x), using the atanh series."""
    if x <= 1:
        raise ValueError("expected a positive logarithm")
    z = (x-1)/(x+1)
    terms = 16
    partial = 2 * sum(z**(2*i+1)/(2*i+1) for i in range(terms))
    tail = 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    unit = 10**places
    n = unit // (partial + tail) if lower else unit // partial + 1
    return f"{n // unit}.{n % unit:0{places}d}"


def coefficient_bounds(strips, exits, *, lift=False):
    """Combine H/T bounds even when the sign at the probe is unknown.

    Use exp(tau) throughout. Upper probes cover all p* when p_H+p_T <= 1,
    and lower probes when p_H+p_T >= 1. Occupations are family-specific.
    """
    upper, lower = [], []
    for path in strips:
        f, p, rho = checked_strip(path)
        upper.append((f, p, 1/rho, path))
    for path in exits:
        f, p, q, scale = checked_exit(path, lift=lift)
        lower.append((f, p, q**scale, path))
    return combine_rates(upper, lower, lift=lift)


def combine_rates(upper, lower, *, lift=False):
    """Combine validated (family, occupation, exp(rate), source) probes."""
    def pair(records, upper):
        candidates = []
        for family, p, x, src_h in records:
            if family != "H":
                continue
            for other, r, y, src_t in records:
                if other != "T" or (p+r > 1 if upper else p+r < 1):
                    continue
                bound = max(x, y) if upper else min(x, y)
                candidates.append((bound, {"H": src_h.as_posix(), "T": src_t.as_posix(),
                                            "occupation_H": str(p), "occupation_T": str(r),
                                            "exp_rate_H": str(x), "exp_rate_T": str(y)}))
        if not candidates:
            return None
        return (min if upper else max)(candidates, key=lambda x: x[0])

    upper_rate, lower_rate = pair(upper, True), pair(lower, False)
    result = {"lower": None, "upper": None}
    if upper_rate:
        x, sources = upper_rate
        result.update(lower=reciprocal_log_bound(x, lower=True),
                      lower_exact=f"1/log({x})", lower_sources=sources)
    if lower_rate:
        y, sources = lower_rate
        if upper_rate and y > upper_rate[0]:
            raise ValueError("contradictory plane rate bounds")
        result.update(upper=reciprocal_log_bound(y, lower=False),
                      upper_exact=f"1/log({y})", upper_sources=sources)
        if lift:
            result["height_bound"] = (
                "For induced exits use q'=q*m/10^6, largest 10^6<=m<2*10^6 "
                "with max_row*(m/10^6)^D < 1; D=top+1 (H), 2*(top+1) (T).")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p-minus", type=Fraction, required=True)
    parser.add_argument("--p-plus", type=Fraction, required=True)
    parser.add_argument("--h-minus", type=Path, required=True)
    parser.add_argument("--t-minus", type=Path, required=True)
    parser.add_argument("--h-plus", type=Path, required=True)
    parser.add_argument("--t-plus", type=Path, required=True)
    parser.add_argument("--extra-exit", type=Path, action="append", default=[],
                        help="additional lower plane rate for bounding a*")
    parser.add_argument("--extra-strip", type=Path, action="append", default=[],
                        help="additional upper plane rate for bounding a*")
    parser.add_argument("--use-height-bound", action="store_true",
                        help="use maximum exit height to improve the a* upper bound")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not 0 < args.p_minus < args.p_plus < 1:
        parser.error("require 0 < p-minus < p-plus < 1")

    h_minus = read_interval(args.h_minus)
    t_minus = read_interval(args.t_minus)
    h_plus = read_interval(args.h_plus)
    t_plus = read_interval(args.t_plus)

    for label, interval, family in (
        ("h-minus", h_minus, "H"), ("t-minus", t_minus, "T"),
        ("h-plus", h_plus, "H"), ("t-plus", t_plus, "T"),
    ):
        if interval["family"] != family:
            raise ValueError(f"{label} has family {interval['family']!r}")
        if (interval["tilt"] is not None
                and interval["rate_scale"] != (1 if family == "H" else 3)):
            raise ValueError(f"{label} has the wrong longitudinal scale")
    expected_occupations = {
        "h-minus": args.p_minus,
        "t-minus": 1 - args.p_minus,
        "h-plus": args.p_plus,
        "t-plus": 1 - args.p_plus,
    }
    for label, interval in (
        ("h-minus", h_minus), ("t-minus", t_minus),
        ("h-plus", h_plus), ("t-plus", t_plus),
    ):
        if interval["occupation"] is None:
            raise ValueError(f"{label} lacks its exact occupation")
        if Fraction(interval["occupation"]) != expected_occupations[label]:
            raise ValueError(
                f"{label} occupation {interval['occupation']} does not match "
                f"{expected_occupations[label]}")

    # Compare the signs without taking floating-point logarithms. The lower
    # bound is rate_scale*log(tilt), while the open-strip upper bound is
    # -log(rho_lower).
    if h_minus["tilt"] is None:
        raise ValueError("h-minus lacks the lower plane-rate certificate")
    h_minus_tilt = h_minus["tilt"] ** h_minus["rate_scale"]
    minus_product = h_minus_tilt * t_minus["rho_lower"]
    if t_plus["tilt"] is None:
        raise ValueError("t-plus lacks the lower plane-rate certificate")
    t_plus_tilt = t_plus["tilt"] ** t_plus["rate_scale"]
    plus_product = h_plus["rho_lower"] * t_plus_tilt
    minus_verified = minus_product > 1
    plus_verified = plus_product > 1

    g_minus_lower = h_minus["lower"] - t_minus["upper"]
    g_minus_upper = h_minus["upper"] - t_minus["lower"]
    g_plus_lower = h_plus["lower"] - t_plus["upper"]
    g_plus_upper = h_plus["upper"] - t_plus["lower"]
    verified = minus_verified and plus_verified

    result = {
        "method": "site-plane-crossover-certificate-v2",
        "verified": verified,
        "p_minus": str(args.p_minus),
        "p_plus": str(args.p_plus),
        "g_minus": {
            "lower": g_minus_lower,
            "upper": g_minus_upper,
            "exact_sign_test": {
                "product": str(minus_product),
                "verified": minus_verified,
            },
            "H": h_minus,
            "T": t_minus,
        },
        "g_plus": {
            "lower": g_plus_lower,
            "upper": g_plus_upper,
            "exact_sign_test": {
                "product": str(plus_product),
                "verified": plus_verified,
            },
            "H": h_plus,
            "T": t_plus,
        },
        "proof_assumptions": [
            "the H and T rate certificates are valid plane bounds",
            "g(p) = tau_H(p) - tau_T(1-p) is continuous and strictly decreasing",
            "the T rate is computed on the site matching graph",
        ],
        "display_rate_bounds_only": True,
    }
    if verified:
        result["p_star"] = {
            "lower": str(args.p_minus),
            "upper": str(args.p_plus),
        }
    strips = set(args.extra_strip)
    exits = set(args.extra_exit)
    for summary in (args.h_minus, args.t_minus, args.h_plus, args.t_plus):
        data = json.loads(summary.read_bytes())
        strips.add(Path(data["open_strip_certificate"]))
        if "exit_certificate" in data:
            exits.add(Path(data["exit_certificate"]))
    result["a_star"] = coefficient_bounds(
        sorted(strips), sorted(exits), lift=args.use_height_bound)
    result["a_star"]["rounding"] = "strict outward decimals, 16-term rational atanh enclosure"
    result = json.loads(json.dumps(result, default=str))
    write_json_atomic(args.out, result)
    print(json.dumps(result, indent=2))
    if not verified:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
