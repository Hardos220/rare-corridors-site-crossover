"""Improve the upper endpoint of a saved plane bracket with a two-bit H test."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from site_crossover_certificate import reciprocal_log_bound
from site_exit_tubes import checked_refinement
from site_gate_bound import gate_witness
from site_gate_crosscheck import verify
from site_occupation_shift import row_cuts, separated_tilt, tube_cuts, tube_image
from site_priced_exit import require, save
from site_rate_balance import rate_power
from site_selector_power import shifted_kernel


def inputs(doc, family):
    name = doc["a_star"]["upper_sources"][family]
    info = doc["sources"][name]
    raw = Path(name).read_bytes()
    require(info["kind"] == "reweighted" and info["family"] == family
            and sha256(raw).hexdigest() == info["sha256"], "wrong exit input")
    rec, = json.loads(raw)["results"].values()
    proof, support = info["proof"], {}
    tube = Path(proof["tubes"])
    f, _, _, _, rebuilt = checked_refinement(
        Path(name), tube, bridges=True, support=support, chains=True, next_steps=True,
        parent_relations=True, local_paths=True, joint_contacts=True, contact_profiles=True,
        branch_caps=True, saved=proof)
    require(f == family and rebuilt == proof, "wrong contact input")
    return rec, json.loads(tube.read_bytes()), support


def build(path, occupation, *, saved=None, rate=None):
    raw = path.read_bytes()
    doc = json.loads(raw)
    require(doc["method"] == "site-plane-crossover-cover-v1" and doc["verified"] is True
            and doc["branch_caps"], "expected a source bracket with branch caps")
    h, tubes, _ = inputs(doc, "H")
    t, _, support = inputs(doc, "T")
    s, u = occupation, 1-occupation
    p, r = Q(h["p"]), Q(t["p"])
    require(0 < s < p and 0 < r < u < Q(1, 2), "wrong occupation directions")
    _, exponent = rate_power(p, s, Q(2))
    kernel, rem, laws, down = shifted_kernel("H", h, tubes, s, exponent)
    q = Q(h["q"])
    prep = tube_cuts(r, t["rows"], row_cuts("T", t), support)
    shifted, residual, parts = tube_image(u, support, prep)

    def attempt(tilt):
        a = gate_witness(q, kernel, rem, tilt/q, s, laws,
                         None if saved is None else saved["H"]["selector_witness"])
        if a is None:
            return None
        b = separated_tilt(Q(t["q"]), 3, 1/tilt, shifted, residual, support["caps"],
                           step_p=u, parents=support["parents"],
                           saved=None if saved is None else saved["T"]["selector_witness"])
        return (a, b) if b else None

    if saved is not None:
        rate = Q(saved["H"]["selector_witness"]["tilt"])
    if rate is None:
        # Start at an existing rate, then search only for strict improvements.
        coeff = doc["a_star"]
        if "power_upper" in coeff:
            lo = Q(coeff["power_upper"]["exp_rate"])
        elif "balance_upper" in coeff:
            lo = Q(coeff["balance_upper"]["exp_rate"])
        else:
            lo = min(Q(coeff["upper_sources"]["exp_rate_"+f]) for f in ("H", "T"))
        unit = 10**7
        left = lo*unit//1+1
        best = attempt(Q(left, unit))
        require(best is not None, "no improvement at this occupation")
        step = 2048
        while (candidate := attempt(Q(left+step, unit))) is not None:
            best, left, step = candidate, left+step, 2*step
        right = left+step
        while right-left > 1:
            mid = (left+right)//2
            candidate = attempt(Q(mid, unit))
            if candidate:
                left, best = mid, candidate
            else:
                right = mid
        rate = Q(left, unit)
    else:
        best = attempt(rate)
        require(best is not None, "no contraction at this tilt")
    a, b = best
    require(Q(a["tilt"]) == rate < Q(b["tilt"])**3, "wrong rate units")
    upper = reciprocal_log_bound(rate, lower=False)
    require(Q(doc["a_star"]["lower"]) < Q(upper) < Q(doc["a_star"]["upper"]),
            "expected a strict improvement")
    result = dict(method="site-two-bit-gate-v1", certificate=path.as_posix(),
                  certificate_sha256=sha256(raw).hexdigest(), verified=True,
                  p_star=doc["p_star"], a_star=dict(lower=doc["a_star"]["lower"],
                  upper=upper, upper_exact=f"1/log({rate})"), H=dict(down, selector_witness=a),
                  T=dict(exit_occupation=str(u), tube_transfer=parts, cutoffs=[v[2][0] for v in prep],
                         selector_witness=b))
    require(saved is None or result == saved, "different gate certificate")
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path)
    ap.add_argument("--occupation", type=Q, help="H occupation")
    ap.add_argument("--rate", type=Q, help="explicit H tilt; default searches on a rational grid")
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--out", type=Path)
    group.add_argument("--check", type=Path)
    args = ap.parse_args()
    if args.check:
        if any(x is not None for x in (args.source, args.occupation, args.rate)):
            ap.error("--check takes parameters from the record")
        record = json.loads(args.check.read_bytes())
        result = build(Path(record["certificate"]), Q(record["H"]["exit_occupation"]), saved=record)
    else:
        if not args.source or args.occupation is None:
            ap.error("--out needs --source and --occupation")
        result = build(args.source, args.occupation, rate=args.rate)
    verify(result)
    if args.out:
        save(args.out, result)
    for f in ("H", "T"):
        w = result[f]["selector_witness"]
        print(f, result[f]["exit_occupation"], w["tilt"], "maximum", float(max(map(Q, w["row_upper"]))))
    print("two-bit certificate", result["a_star"], sha256((args.out or args.check).read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
