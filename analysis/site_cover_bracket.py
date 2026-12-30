"""Combine certified site exits with height-preserving transverse quotients.

This is a separate comparison from the open-strip verifier. It never
compares two finite-cylinder rates to locate the plane crossover.
"""
import argparse
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path

from plane_rate_summary import checked_exit, checked_two_step
from site_cover import CLIQUE_LAYOUT as COVER_CLIQUES, GRAPH_LAYOUT, checked_cover, compile_tables, geometry
from site_crossover_certificate import combine_rates
from site_exit_tubes import checked_refinement, replay_tubes
from site_induced_exit import CLIQUE_LAYOUT, CLUSTER_RULE, PAIR_LAYOUT, RULE, certify
from site_occupation_shift import best_secant, extend_sign
from site_rate_balance import balance
from site_strip_certify import write_json_atomic


def endpoint(lower, upper, family, intervals=None):
    """Take the sign at the occupation of the lower-rate probe."""
    candidates = []
    for f, p, rate, exit_path in lower:
        if f != family:
            continue
        for g, r, inverse_rho, cover_path in upper:
            # The other family is evaluated at 1-p. Its upper bound
            # transfers from any occupation no greater than 1-p.
            if f == g or p + r > 1 or rate <= inverse_rho:
                continue
            candidates.append((p, rate / inverse_rho, {
                "exit": exit_path.as_posix(), "exit_family": f,
                "exit_occupation": str(p), "exp_lower_rate": str(rate),
                "cover": cover_path.as_posix(), "cover_family": g,
                "cover_occupation": str(r), "target_occupation": str(1-p),
                "rho_lower_per_B": str(1/inverse_rho),
                "exact_product": str(rate / inverse_rho),
                "sign": "positive" if f == "H" else "negative",
            }))
    if not candidates and intervals:
        # A strict sign may be available between probes even if the
        # nearest quotient on the monotone side is too far away.
        other = "T" if family == "H" else "H"
        scale = 3 if other == "T" else 1
        for f, p, rate, exit_path in lower:
            if f != family:
                continue
            value, secant = best_secant(intervals, other, 1-p, Fraction())
            if secant is None or not 0 < value < 1 or rate*value**scale <= 1:
                continue
            source = secant["lower_source"]
            _, _, r, _, alpha, _ = intervals[Path(source)]
            candidates.append((p, rate*value**scale, {
                "exit": exit_path.as_posix(), "exit_family": f,
                "exit_occupation": str(p), "exp_lower_rate": str(rate),
                "cover": source, "cover_family": other,
                "cover_occupation": str(r), "target_occupation": str(1-p),
                "rho_lower_per_B": str(alpha**scale), "cover_secant": secant,
                "exact_product": str(rate*value**scale),
                "sign": "positive" if f == "H" else "negative",
            }))
    if not candidates:
        raise ValueError(f"no strict sign with a {family} exit")
    # For a T lower bound, maximizing its occupation minimizes p_plus.
    p, _, record = max(candidates, key=lambda item: item[:2])
    return (p if family == "H" else 1-p), record


def bracket(covers, exits, two_step=(), reweighted=(), *, shift_grid=None, bridges=(),
            selector_support=False, local_overlap=False, cover_secants=False, contact_chains=False,
            tube_shift=False, balance_rates=False, next_steps=False, parent_relations=False,
            local_paths=False, joint_contacts=False, contact_profiles=False, branch_caps=False,
            replay_parents=None, search_cache=None, selector_power=False):
    upper, lower, raw = [], [], []
    sources = {}
    proofs = {}
    primitive = {}
    intervals = {} if cover_secants else None
    if cover_secants and not shift_grid:
        raise ValueError("--cover-secants requires --shift-grid")
    if balance_rates and not (tube_shift and cover_secants):
        raise ValueError("--balance-rates requires --tube-shift and --cover-secants")
    if selector_power and not (balance_rates and branch_caps):
        raise ValueError("--selector-power requires --balance-rates and --branch-caps")
    if shift_grid is not None and (type(shift_grid) is not int or not 1 <= shift_grid <= 10**12):
        raise ValueError("invalid occupation grid denominator")
    pairs = dict([*reweighted, *bridges])
    bridged = {path for path, _ in bridges}
    if branch_caps:
        contact_profiles = True
    if contact_profiles:
        joint_contacts = True
    if joint_contacts:
        local_paths = True
    if local_paths:
        parent_relations = True
    if parent_relations:
        if shift_grid and not tube_shift:
            raise ValueError("parent relations with occupation changes require --tube-shift")
        next_steps = True
    if next_steps:
        contact_chains = True
    if local_overlap and contact_chains:
        raise ValueError("choose one overlap refinement")
    if tube_shift and not shift_grid:
        raise ValueError("--tube-shift requires --shift-grid")
    if local_overlap or contact_chains or tube_shift:
        selector_support = True
    if selector_support and not bridged:
        raise ValueError("--selector-support requires --bridge")
    supports = {path: {} for path in bridged} if selector_support else {}
    if (len(pairs) != len(reweighted)+len(bridges) or set(exits) & set(two_step)
            or pairs.keys() & (set(exits) | set(two_step))):
        raise ValueError("choose one contraction test per source")
    for path in sorted(set(covers)):
        kwargs = {"primitive_bounds": primitive} if shift_grid else {}
        if cover_secants:
            kwargs["intervals"] = intervals
        family, p, rho = checked_cover(path, **kwargs)
        upper.append((family, p, 1/rho, path))
    for path in sorted(set(exits)):
        family, p, q, scale = checked_exit(path)
        raw.append((family, p, q**scale, path))
        _, _, improved, _ = checked_exit(path, lift=True)
        lower.append((family, p, improved**scale, path))
    for path in sorted(set(two_step)):
        family, p, q, scale, proofs[path] = checked_two_step(path)
        # The single-row height improvement requires a one-step proof.
        raw.append((family, p, q**scale, path))
        lower.append(raw[-1])
    for number, (path, tube) in enumerate(sorted(pairs.items()), start=1):
        saved = None if replay_parents is None else replay_parents["sources"][path.as_posix()]["proof"]
        checkpoint = None
        if search_cache is not None and parent_relations and path in bridged and replay_parents is None:
            # Cache proposals only. Every reuse must regenerate the geometry
            # and validate the complete witness on the current finite inputs.
            key = hashlib.sha256(json.dumps([str(path), str(tube), local_paths,
                                             joint_contacts, contact_profiles]).encode())
            if branch_caps:
                key.update(b"contact-branch-caps-v1")
            for item in (path, tube):
                key.update(hashlib.sha256(item.read_bytes()).digest())
            checkpoint = search_cache/(key.hexdigest()+".json")
            if checkpoint.exists():
                saved = json.loads(checkpoint.read_bytes())
        family, p, q, scale, proofs[path] = checked_refinement(
            path, tube, bridges=path in bridged, support=supports.get(path),
            local=local_overlap and path in bridged, chains=contact_chains and path in bridged,
            next_steps=next_steps and path in bridged,
            parent_relations=parent_relations and path in bridged,
            local_paths=local_paths and path in bridged,
            joint_contacts=joint_contacts and path in bridged,
            contact_profiles=contact_profiles and path in bridged,
            branch_caps=branch_caps and path in bridged,
            saved=saved)
        if checkpoint is not None:
            if saved is not None and proofs[path] != saved:
                raise ValueError("cached selector witness mismatch")
            if saved is None:
                write_json_atomic(checkpoint, proofs[path])
            print("restored" if saved else "checked", path, flush=True)
            if progress := os.getenv("RMQ_PROGRESS_FILE"):
                Path(progress).write_text(f"{number}/{len(pairs)+3} exit and crossover comparisons")
            if (stop := os.getenv("RMQ_STOP_FILE")) and Path(stop).exists():
                raise InterruptedError("resource manager stop after exit comparison")
        raw.append((family, p, q**scale, path))
        lower.append(raw[-1])
    for kind, records in (("exit", lower), ("cover", upper)):
        for f, p, rate, path in records:
            digest = hashlib.sha256()
            with path.open("rb") as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(block)
            sources[path.as_posix()] = dict(kind=kind, family=f, occupation=str(p),
                                            exp_rate=str(rate), sha256=digest.hexdigest())
            if path in proofs:
                check = "reweighted" if path in pairs else "two_step"
                sources[path.as_posix()].update(kind=check, proof=proofs[path])
    for f, p, lo, _ in lower:
        for g, r, hi, _ in upper:
            if f == g and r <= p and lo > hi:
                raise ValueError("inconsistent upper/lower bounds within one family")
    left, minus = endpoint(raw, upper, "H", intervals)
    right, plus = endpoint(raw, upper, "T", intervals)
    if shift_grid:
        for name, sign in (("g_minus", minus), ("g_plus", plus)):
            source = sources[sign["exit"]]
            saved = source.get("proof", {}).get("saved_lower")
            if source["kind"] != "exit" and saved is None:
                continue
            proof = extend_sign(sign, *primitive[Path(sign["cover"])], shift_grid,
                                saved_lower=saved, support=supports.get(Path(sign["exit"])),
                                intervals=intervals, tube_shift=tube_shift,
                                replay_sign=None if replay_parents is None else replay_parents[name])
            if proof:
                sign["extension"] = proof
                if sign is minus:
                    left = Fraction(proof["exit_occupation"])
                else:
                    right = 1-Fraction(proof["exit_occupation"])
    if left >= right:
        raise ValueError("contradictory endpoint signs")
    a = combine_rates(upper, lower, lift=True)
    if balance_rates:
        balance(a, intervals, supports, shift_grid,
                replay=None if replay_parents is None else replay_parents["a_star"])
    if selector_power:
        from site_selector_power import improve
        improve(a, sources, supports, shift_grid,
                replay=None if replay_parents is None else replay_parents["a_star"])
        if Fraction(a["upper"]) <= Fraction(a["lower"]):
            raise ValueError("contradictory selector power bounds")
    if pairs:
        a["selector_bound"] = "Weighted selector lower bounds plus worst-case row remainder"
        if all(path in pairs for _, _, _, path in lower):
            a.pop("height_bound", None)
    a["rounding"] = "strict outward decimals, 16-term rational atanh enclosure"
    result = dict(method="site-plane-crossover-cover-v1", verified=True,
                  comparison="first-discovery lift from the quotient by W*A",
                  p_star=dict(lower=str(left), upper=str(right)),
                  g_minus=minus, g_plus=plus, a_star=a, sources=sources)
    if shift_grid:
        result["shift_grid"] = shift_grid
    if selector_support:
        result["selector_support"] = True
    if local_overlap:
        result["local_overlap"] = True
    if contact_chains:
        result["contact_chains"] = True
    if next_steps:
        result["next_steps"] = True
    if parent_relations:
        result["parent_relations"] = True
    if local_paths:
        result["local_paths"] = True
    if joint_contacts:
        result["joint_contacts"] = True
    if contact_profiles:
        result["contact_profiles"] = True
    if branch_caps:
        result["branch_caps"] = True
    if tube_shift:
        result["tube_shift"] = True
    if cover_secants:
        result["cover_secants"] = True
    if balance_rates:
        result["balance_rates"] = True
    if selector_power:
        result["selector_power"] = True
    return result


def replay_source(path, source, directory, backend):
    """Rebuild a finite certificate in a separate, restartable directory."""
    cache = directory / source["sha256"]
    if source["kind"] == "cover":
        data = json.loads(path.read_bytes())
        graph = data.get("layout") == GRAPH_LAYOUT
        steps, _, signature = geometry(data["family"], data["width"],
                                       cliques=data.get("layout") == COVER_CLIQUES, graph=graph)
        cap = data["max_states"]
        del data
        tables = compile_tables(steps, signature, backend, directory / "tables", cap, mapped=graph)
        checked_cover(path, tables=tables)
        return
    data = json.loads(path.read_bytes())
    record, = data["results"].values()
    rule = record["exit_rule"]
    if rule not in (RULE, CLUSTER_RULE):
        raise ValueError("full replay requires an entrance certificate")
    mask = tuple(record["mask"][key] for key in ("radius", "bottom", "top"))
    rebuilt = certify(data["family"], mask, Fraction(record["p"]), Fraction(record["q"]),
                      list(map(Fraction, record["factors"])), record["max_states"],
                      backend=backend, out=cache / "rows.json", rule=rule,
                      pair_masses=record.get("layout") in (PAIR_LAYOUT, CLIQUE_LAYOUT),
                      cliques=record.get("layout") == CLIQUE_LAYOUT)
    result, = rebuilt["results"].values()
    if (result["calculation_id"] != record["calculation_id"]
            or (source["kind"] == "exit" and not result["verified"])
            or len(result["rows"]) != len(record["rows"])
            or any(r["entrance"] != expected["entrance"]
                   or r["weight_upper_num"] > expected["weight_upper_num"]
                   for r, expected in zip(result["rows"], record["rows"], strict=True))):
        raise ValueError("recomputed exit does not certify the stored row bounds")
    if source["kind"] == "two_step":
        checked_two_step(cache / "rows.json")
    if source["kind"] == "reweighted":
        # The stored upper rows and lower selectors were checked together
        # by bracket(). Recompute both sides in the required directions.
        replay_tubes(Path(source["proof"]["tubes"]), cache / "tubes.json", backend)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exit", type=Path, action="append", default=[])
    parser.add_argument("--two-step", type=Path, action="append", default=[],
                        help="use K² and explicit path lower bounds for one T input")
    parser.add_argument("--reweight", type=Path, action="append", nargs=2, default=[],
                        metavar=("EXIT", "TUBES"), help="refine a tilt using selector lower bounds")
    parser.add_argument("--bridge", type=Path, action="append", nargs=2, default=[],
                        metavar=("EXIT", "TUBES"), help="also bound overlap of nearby exits")
    parser.add_argument("--selector-support", action="store_true",
                        help="retain overlap factors on the row remainder and on shifted probes")
    parser.add_argument("--local-overlap", action="store_true",
                        help="also use compulsory H steps and T detours; implies --selector-support")
    parser.add_argument("--contact-chains", action="store_true",
                        help="use H contact components and T directed chains; implies --selector-support")
    parser.add_argument("--next-steps", action="store_true",
                        help="bound terminal charges by successor types; implies --contact-chains")
    parser.add_argument("--parent-relations", action="store_true",
                        help="use rational inequalities between parent probabilities; implies --next-steps")
    parser.add_argument("--local-paths", action="store_true",
                        help="use second neighbours on H and alternate routes on T; implies --parent-relations")
    parser.add_argument("--joint-contacts", action="store_true",
                        help="use simultaneous reach and bound T chain overflows; implies --local-paths")
    parser.add_argument("--contact-profiles", action="store_true",
                        help="condition on five H contacts and triangular fans; implies --joint-contacts")
    parser.add_argument("--branch-caps", action="store_true",
                        help="bound suffixes with closed first or second steps; implies --contact-profiles")
    parser.add_argument("--cover", type=Path, action="append", default=[])
    parser.add_argument("--shift-grid", type=int,
                        help="extend one-step signs on an occupation grid of step 1/N")
    parser.add_argument("--cover-secants", action="store_true",
                        help="use two checked radii on the same quotient to move a sign")
    parser.add_argument("--tube-shift", action="store_true",
                        help="transport individual selector tubes and the remaining row separately")
    parser.add_argument("--balance-rates", action="store_true",
                        help="optimize complementary occupations for the coefficient bounds")
    parser.add_argument("--selector-power", action="store_true",
                        help="apply the downward occupation power to each growing selector event")
    dest = parser.add_mutually_exclusive_group(required=True)
    dest.add_argument("--out", type=Path)
    dest.add_argument("--check", type=Path, help="recheck sources, hashes and inequalities")
    parser.add_argument("--replay", type=Path, metavar="DIR",
                        help="also recompute finite bounds with a separate checkpoint directory")
    parser.add_argument("--cover-backend", type=Path)
    parser.add_argument("--exit-backend", type=Path)
    args = parser.parse_args()
    if args.replay and not (args.check and args.cover_backend and args.exit_backend):
        parser.error("--replay requires --check, --cover-backend and --exit-backend")
    if args.check:
        if (args.exit or args.cover or args.two_step or args.reweight or args.bridge or args.selector_support
                or args.local_overlap or args.contact_chains or args.next_steps or args.cover_secants or args.tube_shift
                or args.parent_relations or args.local_paths or args.joint_contacts or args.contact_profiles
                or args.branch_caps or args.balance_rates or args.selector_power or args.shift_grid is not None):
            parser.error("--check takes its inputs from the saved certificate")
        saved = json.loads(args.check.read_bytes())
        args.shift_grid = saved.get("shift_grid")
        args.selector_support = saved.get("selector_support", False)
        args.local_overlap = saved.get("local_overlap", False)
        args.contact_chains = saved.get("contact_chains", False)
        args.next_steps = saved.get("next_steps", False)
        args.parent_relations = saved.get("parent_relations", False)
        args.local_paths = saved.get("local_paths", False)
        args.joint_contacts = saved.get("joint_contacts", False)
        args.contact_profiles = saved.get("contact_profiles", False)
        args.branch_caps = saved.get("branch_caps", False)
        args.cover_secants = saved.get("cover_secants", False)
        args.tube_shift = saved.get("tube_shift", False)
        args.balance_rates = saved.get("balance_rates", False)
        args.selector_power = saved.get("selector_power", False)
        for path, entry in saved["sources"].items():
            if entry["kind"] == "reweighted":
                pairs = args.bridge if "bridges" in entry["proof"] else args.reweight
                pairs.append((Path(path), Path(entry["proof"]["tubes"])))
                continue
            {"cover": args.cover, "exit": args.exit, "two_step": args.two_step}[
                entry["kind"]].append(Path(path))
    record = bracket(args.cover, args.exit, args.two_step, args.reweight,
                     shift_grid=args.shift_grid, bridges=args.bridge,
                     selector_support=args.selector_support, local_overlap=args.local_overlap,
                     cover_secants=args.cover_secants, contact_chains=args.contact_chains,
                     tube_shift=args.tube_shift, balance_rates=args.balance_rates, next_steps=args.next_steps,
                     parent_relations=args.parent_relations, local_paths=args.local_paths,
                      joint_contacts=args.joint_contacts, contact_profiles=args.contact_profiles,
                      branch_caps=args.branch_caps, selector_power=args.selector_power,
                     replay_parents=saved if args.check and args.parent_relations else None,
                     search_cache=args.out.with_suffix(".checkpoints") if args.out else None)
    if args.check:
        if saved != record:
            raise ValueError("source or certificate mismatch")
        if args.replay:
            for name, source in record["sources"].items():
                backend = args.cover_backend if source["kind"] == "cover" else args.exit_backend
                replay_source(Path(name), source, args.replay, backend)
                print("replayed", name, flush=True)
    else:
        if args.out.exists() and json.loads(args.out.read_bytes()) != record:
            raise ValueError("use a new --out for a different certificate")
        write_json_atomic(args.out, record)
    print(json.dumps({k: v for k, v in record.items() if k != "sources"}, indent=2))


if __name__ == "__main__":
    main()
