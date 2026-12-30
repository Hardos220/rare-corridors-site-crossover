"""Find and check complementary plane probes with the honeycomb rim comparison."""
import argparse
import json
import os
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

import site_endpoint_bounds as endpoints
import site_inner_strip as strip
import site_mask_interpolation as masks
import site_outer_bound as outer
import site_rim_bound as rim
import site_triangle_ring as triangle
import site_tube_interpolation as interp
from site_crossover_certificate import reciprocal_log_bound
from site_gate_certificate import inputs
from site_occupation_shift import row_cuts, separated_tilt, tube_cuts, tube_image
from site_priced_exit import require, save
from site_rate_balance import rate_power
from site_selector_power import shifted_kernel
from site_strip_certify import write_json_atomic

METHOD = "site-visible-rim-v1"
DOWN = "site-rim-both-down-v1"
UNIT = 10**7


def checkpoint(path, data):
    if path is not None:
        write_json_atomic(path, data)
    if (stop := os.environ.get("RMQ_STOP_FILE")) and Path(stop).exists():
        raise InterruptedError("stopped after wiring table")


def fit(kernel, laws, rest, s, q, groups, rates, tables, guess, tilt, saved=None, *, cuts=None,
        words=False, anchor=None, ends=False, joint=False, split=False, pairs=False, inner_five=False):
    require(not inner_five or (anchor and (joint or saved is not None)), "need joint H search")
    auxiliary = None
    if saved is None and joint:
        from site_outer_joint import propose
        x, dual, coeff, *extra = propose(kernel, laws, rest, s, q, tilt, anchor, rates, groups, tables,
                                          guess, cuts, split=split, inner_five=inner_five)
        auxiliary = extra or None
    elif saved is None:
        x, dual, coeff = rim.propose(kernel, laws, rest, s, q, tilt, rates, groups, tables, guess,
                                     cuts=cuts, words=words)
    else:
        x, dual, coeff = (saved[key] for key in ("multiplier", "parent_dual", "envelope"))
        if "anchor_dual" in saved or "anchor_envelope" in saved:
            auxiliary = saved["anchor_dual"], saved["anchor_envelope"]
    require(auxiliary is None or anchor is not None, "unexpected auxiliary corrections")
    if anchor is None:
        rows = rim.evaluate(kernel, laws, rest, s, q, tilt, rates, groups, tables, x, dual, coeff,
                            individual=cuts is not None, words=words)
    else:
        rows, weak = outer.evaluate(kernel, laws, rest, s, q, tilt, anchor, rates, groups,
                                     tables, x, dual, coeff, auxiliary=auxiliary, inner_five=inner_five)
    result = {"tilt": str(tilt), "ratio": str(tilt/q), "multiplier": x, "parent_dual": dual,
              "envelope": coeff, "row_upper": list(map(str, rows)), "grid": rim.GRID, "tables": tables}
    if cuts is not None:
        result["envelope_rule"] = "per-contact-v1"
    if words:
        result["payment_rule"] = outer.ENDS if ends else rim.WORD_RULE
    if pairs:
        require(ends and anchor and any(k.endswith(":pair") for k in rates), "no paired exterior edges")
        result.update(payment_rule=outer.PAIRS, pair_fees=[[list(v) for v in pair] for pair in outer.pair_fees()])
    if all(int(k[0]) > 2 for k in rates) and rates:
        result["interior_rule"] = strip.RULE if inner_five else rim.FACE_RULE
    if anchor is not None:
        result.update(exterior_rule=outer.RULE, anchor=str(anchor), anchor_upper=list(map(str, weak)))
        if auxiliary is not None:
            result.update(anchor_dual=auxiliary[0], anchor_envelope=auxiliary[1])
    return result


def largest(witness):
    return max(map(Q, witness["row_upper"]+witness.get("anchor_upper", [])))


def reflected_bounds(h, tubes):
    """Take the better lower bound on two equal full-mask reach probabilities."""
    improved = []
    for row in h["rows"]:
        o = row["root_vertex"][0]

        def reflect(v, orbit=o):
            j, x, y = v
            return j, orbit-x-y-j, y

        fixed = set(map(reflect, row["forbidden"])) == set(map(tuple, row["forbidden"]))
        items = [k for k in tubes["selectors"] if k["entrance"] == row["entrance"]]
        lookup = {tuple(k["site"]): k for k in items}
        for item in items:
            if fixed:
                other = lookup[reflect(item["site"])]
                require(reflect(item["parent"]) == tuple(other["parent"]), "asymmetric H parents")
                improved.append(dict(item, num=max(item["num"], other["num"])))
            else:
                improved.append(item)
    return dict(tubes, selectors=improved)


def at_occupation(doc, h, tubes, t, support, prep, s, initial, *, saved=None, cache=None,
                   neighbours=False, individual=False, local=False, entropy=False, words=False,
                   faces=False, both_down=False, outside=False, ends=False, low_h=None, low_t=None,
                   joint=False, ring_t=False, split=False, lift_h=None, pairs=False, reached_t=False,
                   inner_five=False, via_t=()):
    q = Q(h["q"])
    p, r, u = Q(h["p"]), Q(t["p"]), 1-s
    require(not entropy or outside or s >= Q(149, 250), "extended entropy requires exterior verification")
    require(0 < s < p < 1 and 0 < r < Q(1, 2) and 0 < u < Q(1, 2)
            and (u <= r if both_down else r < u), "invalid transport")
    if low_h:
        kernel, rest, laws, down = masks.image("H", h, tubes, s, low_h)
    else:
        _, e = rate_power(p, s, Q(2))
        if neighbours:
            tubes = reflected_bounds(h, tubes)
        limits = endpoints.h_bounds(h, tubes) if local else None
        kernel, rest, laws, down = shifted_kernel("H", h, tubes, s, e, reach_caps=limits, entropy=entropy)
    if lift_h:
        down["lift_h"] = lift_h
    t_proof = doc["sources"][doc["a_star"]["upper_sources"]["T"]]["proof"]
    if both_down:
        if low_t:
            moved, residual, parents, move = masks.image("T", t, prep, u, low_t)
            caps = None
        elif ring_t and u == r:
            moved, parents = support["kernel"], support["parents"]
            residual = [masks.masses(t, prep, i)[1] for i in range(4)]
            move = {"bridges": t_proof["bridges"], "original_mask": True}
        elif u < r:
            require(not ring_t, "T ring transport requires a low mask or a tube pair")
            _, power = rate_power(r, u, Q(2))
            moved, residual, parents, move = shifted_kernel("T", t, prep, u, power)
            caps = None
        else:
            # The original input comparison already covers the exact complement.
            move = {"from_parent": True}
    elif support is None:
        transport = interp.tails_image if prep[2] < r else interp.image
        moved, residual, parents, move = transport(t, u, prep)
        caps = None
    else:
        moved, residual, parts = tube_image(u, support, prep)
        move = {"tube_transfer": parts, "cutoffs": [c[2][0] for c in prep]}
        parents, caps = support["parents"], support["caps"]
        if ring_t:
            move["bridges"] = t_proof["bridges"]
    sets = [[k for k in tubes["selectors"] if k["entrance"] == row["entrance"]] for row in h["rows"]]
    roots = [tuple(row["root_vertex"]) for row in h["rows"]]
    if faces:
        for (root, adj), plan, items in zip(endpoints.graphs("H", h), down["bridges"], sets, strict=True):
            rim.check_faces(set(adj), root, plan)
            if inner_five:
                strip.check_geometry(set(adj), root, plan)
            if ends:
                outer.check_components(plan, items, set(adj))
    if neighbours:
        down["reach_rule"] = "two-neighbours-v1" if low_h else "reflected-two-neighbours-v1"
        laws = [law._replace(relations=(*law.relations, *rim.neighbours_of_parent(plan, items, root)))
                for law, plan, items, root in zip(laws, down["bridges"], sets, roots, strict=True)]
    h_proof = doc["sources"][doc["a_star"]["upper_sources"]["H"]]["proof"]
    guess = h_proof["multiplier"]
    anchor = Q(h_proof["tilt"]) if outside else None
    if ring_t:
        selectors = (prep["selectors"] if both_down else
                     prep[1]["selectors"] if support is None else support["selectors"])
        jumps = [] if saved is None or saved["T"]["selector_witness"]["ring_rule"] in (
            triangle.JUMP_RULE, triangle.READY_RULE) else None
        for plan, row in zip(move["bridges"], t["rows"], strict=True):
            triangle.check_routes(plan)
            if jumps is not None:
                items = [item for item in selectors if item["entrance"] == row["entrance"]]
                jumps.append(triangle.jumps(plan, items, u))
        if both_down:
            initial_t = Q(t_proof["tilt"])
        else:
            from site_parent_relations import parent_witness
            q_t = Q(t["q"])
            if saved is not None:
                old = saved["T"]["initial_witness"]
                initial_witness = parent_witness(q_t, moved, residual, Q(old["ratio"]), u, parents, old)
            else:
                initial_witness = None
                for step in range(0, 161, 2 if via_t else 5):
                    trial = q_t+Q(110-step, 10000)
                    initial_witness = parent_witness(q_t, moved, residual, trial/q_t, u, parents)
                    if initial_witness:
                        break
            if not initial_witness:
                return None
            initial_t = Q(initial_witness["tilt"])
            move["initial_witness"] = initial_witness
        stages = saved["T"].get("intermediate_witnesses") if saved is not None else None
        if via_t or stages is not None:
            require(reached_t and "extension_rule" in move, "need T tails and reached parents")
            improved = triangle.strengthen(Q(t["q"]), moved, residual, u, parents, initial_t, jumps,
                                           via_t if saved is None else (), saved=stages)
            if improved is None:
                return None
            initial_t, move["intermediate_witnesses"] = improved

    def model(tilt):
        if outside:
            return outer.model(kernel, laws, down["bridges"], sets, roots, s, tilt,
                               list(map(Q, h["factors"])), pairs=pairs)
        return rim.model(kernel, laws, down["bridges"], sets, roots, s, tilt, faces=faces)

    def check_t(tilt):
        if ring_t:
            final = triangle.separate(Q(t["q"]), moved, residual, u, parents, initial_t, tilt,
                                      None if saved is None else saved["T"]["selector_witness"],
                                      jumps_by_row=jumps, joint=reached_t)
            if final and "intermediate_witnesses" in move:
                require(Q(final["tilt"]) > initial_t, "final T tilt must exceed intermediate tilts")
            return final
        if both_down and r == u:
            if Q(t_proof["tilt"])**3 <= tilt:
                return None
            return {key: t_proof[key] for key in ("tilt", "row_upper")}
        return separated_tilt(Q(t["q"]), 3, 1/tilt, moved, residual, caps, step_p=u,
                              parents=parents,
                              saved=None if saved is None else saved["T"]["selector_witness"])

    cuts = {} if individual else None
    if saved is not None:
        a = saved["H"]["selector_witness"]
        tilt = Q(a["tilt"])
        rates, groups = model(tilt)
        if outside:
            for key in rates:
                outer.check_prices(int(key[0]), s, a["tables"][key], ends,
                                   int(key.split(":")[1]) if key.endswith(":pair") else 0)
        a = fit(kernel, laws, rest, s, q, groups, rates, a["tables"], guess, tilt, a,
                 cuts=cuts, words=words, anchor=anchor, ends=ends, pairs=pairs, inner_five=inner_five)
        b = check_t(tilt)
    else:
        start = Q(initial, UNIT)
        rates, groups = model(start)
        tables = json.loads(cache.read_bytes()) if cache and cache.exists() else {}
        for name, steps in rates.items():
            d, j = map(int, name.split(":")[:2])
            role = j if name.endswith(":pair") else 0
            if name not in tables:
                objective = [v*guess[i]/guess[j] for i, v in steps]
                tables[name] = (outer.prices(d, s, objective, ends, role) if outside
                                else rim.prices(d, s, objective, words))
                checkpoint(cache, tables)
            if outside:
                outer.check_prices(d, s, tables[name], ends, role)
            else:
                rim.check_prices(d, s, tables[name], words)
        decisions = {}

        def probe(k):
            if k not in decisions:
                z = Q(k, UNIT)
                partner = check_t(z)
                if not partner:
                    print("probe", s, z, "T failed", flush=True)
                    decisions[k] = None
                    return None
                current, _ = model(z)
                stage = cache.with_suffix(f".{k}.json") if cache and individual else None
                old = json.loads(stage.read_bytes()) if stage and stage.is_file() else None
                proposal = fit(kernel, laws, rest, s, q, groups, current, tables, guess, z,
                               old, cuts=cuts, words=words, anchor=anchor, ends=ends, joint=joint, split=split,
                                pairs=pairs, inner_five=inner_five)
                if stage and old is None:
                    checkpoint(stage, {key: value for key, value in proposal.items() if key != "tables"})
                worst = largest(proposal)
                if outside:
                    print("anchor", [float(Q(k)) for k in proposal["anchor_upper"]], flush=True)
                print("probe", s, z, "H", float(max(map(Q, proposal["row_upper"]))), "T", bool(partner), flush=True)
                decisions[k] = (proposal, partner) if worst < 1 and partner else None
            return decisions[k]

        if not probe(initial):
            return None
        left, step = initial, 8192
        while probe(left+step):
            left, step = left+step, 2*step
        right = left+step
        while right-left > 1:
            mid = (left+right)//2
            if probe(mid):
                left = mid
            else:
                right = mid
        a, b = decisions[left]
        tilt = Q(left, UNIT)
    require(b and 1 < tilt < Q(b["tilt"])**3 and largest(a) < 1,
            "no complementary contraction")
    return tilt, dict(down, selector_witness=a), dict(move, exit_occupation=str(u), selector_witness=b)


def build(path, occupations, start=None, *, saved=None, work=None, tube_pair=None, neighbours=False,
          individual=False, local=False, entropy=False, words=False, faces=False, both_down=False,
          outside=False, ends=False, mask_low_h=None, mask_low_t=None, joint=False, ring_t=False, split=False,
           lift_h=None, pairs=False, reached_t=False, mix_t=None, inner_five=False, via_t=()):
    raw = path.read_bytes()
    doc = json.loads(raw)
    require(doc["method"] == "site-plane-crossover-cover-v1" and doc["verified"] is True
            and doc["branch_caps"], "invalid source bracket")
    h, tubes, _ = inputs(doc, "H")
    t, t_tubes, support = inputs(doc, "T")
    if saved is not None:
        outside = saved["method"] == outer.METHOD
        both_down = saved["method"] == DOWN or (outside and not {"tube_pair", "tube_transfer"} & saved["T"].keys())
        if both_down or outside:
            local = "reach_caps" in saved["H"]
        if outside:
            ring_t = "ring_rule" in saved["T"]["selector_witness"]
            reached_t = saved["T"]["selector_witness"].get("ring_rule") == triangle.READY_RULE
            if "priced_remainder" in saved["T"]:
                item = saved["T"]["priced_remainder"]
                mix_t = (Q(item["fraction"]), *(v["path"] for v in item["sources"]))
            lift_h = saved["H"].get("lift_h", {}).get("path")
            mask_low_h, mask_low_t = ([v["path"] for v in saved[f]["mask_inputs"]]
                                      if "mask_inputs" in saved[f] else None for f in ("H", "T"))
    require(not (mask_low_h or mask_low_t) or (outside and both_down),
            "mask interpolation requires an outer comparison with --both-down")
    low_h = masks.source("H", h, mask_low_h) if mask_low_h else None
    low_t = masks.source("T", t, mask_low_t) if mask_low_t else None
    if lift_h:
        require(outside, "lifting H reaches requires the exterior comparison")
        tubes, lift_h = masks.lifted_honeycomb(h, tubes, lift_h)
    joint = joint or split or inner_five
    require(not joint or (outside and saved is None), "joint search requires new exterior probes")
    require(not reached_t or ring_t, "the reached-parent rule needs triangular detours")
    require(not via_t or (saved is None and tube_pair and reached_t and 1 < min(via_t) <= max(via_t) < start
                          and list(via_t) == sorted(set(via_t))), "invalid intermediate T targets")
    require(not ring_t or outside, "the triangular outer path requires an exterior comparison")
    if saved is not None and (saved["method"] == interp.METHOD or (outside and "tube_pair" in saved["T"])):
        tube_pair = [item["path"] for item in saved["T"]["tube_pair"]]
        local = saved["T"].get("remainder_rule") == endpoints.RULE
    require(not local or tube_pair is not None or both_down or outside, "endpoint bounds require a rim comparison")
    require(not both_down or tube_pair is None, "incompatible T comparisons")
    require(not mix_t or (tube_pair and ring_t and len(mix_t) == 4
                          and Q(json.loads(Path(tube_pair[1]).read_bytes())["p"]) == Q(t["p"])),
            "mixed T prices require the original tube and a lower tube")
    if both_down:
        prep = t_tubes
    elif tube_pair is not None:
        if Q(json.loads(Path(tube_pair[1]).read_bytes())["p"]) == Q(t["p"]):
            require(ring_t and local, "extrapolation needs --ring-t and endpoint bounds")
            prep = interp.prepare_tails(t, tube_pair, t_tubes, mixture=mix_t)
        else:
            prep = interp.prepare(t, tube_pair, local=local)
        support = None
    else:
        prep = tube_cuts(Q(t["p"]), t["rows"], row_cuts("T", t), support)
        if ring_t:
            support["selectors"] = t_tubes["selectors"]
    digest = sha256(raw).hexdigest()
    best = None
    if saved is not None:
        occupations = [Q(saved["H"]["exit_occupation"])]
        neighbours = saved["H"].get("reach_rule") in ("reflected-two-neighbours-v1", "two-neighbours-v1")
        individual = saved["H"]["selector_witness"].get("envelope_rule") == "per-contact-v1"
        entropy = "entropy" in saved["H"]
        payment = saved["H"]["selector_witness"].get("payment_rule")
        pairs = payment == outer.PAIRS
        ends = pairs or payment == outer.ENDS
        words = ends or payment == rim.WORD_RULE
        interior = saved["H"]["selector_witness"].get("interior_rule")
        inner_five = interior == strip.RULE
        faces = inner_five or interior == rim.FACE_RULE
    else:
        require(occupations and start and start > 1 and (start*UNIT).denominator == 1, "need a grid start")
        code = sha256(Path(__file__).read_bytes()+Path(rim.__file__).read_bytes())
        if outside:
            code.update(Path(outer.__file__).read_bytes())
        if inner_five:
            code.update(Path(strip.__file__).read_bytes())
        if joint:
            import site_outer_joint
            code.update(Path(site_outer_joint.__file__).read_bytes())
            code.update(bytes([split]))
        if ring_t:
            code.update(Path(triangle.__file__).read_bytes())
            code.update(str(via_t).encode())
        if low_h or low_t or lift_h:
            code.update(Path(masks.__file__).read_bytes()+Path(interp.__file__).read_bytes())
            code.update(json.dumps([item[-1] if item else None for item in (low_h, low_t)]).encode())
            code.update(json.dumps(lift_h).encode())
        if local:
            code.update(Path(endpoints.__file__).read_bytes())
        if entropy:
            import site_hex_entropy
            code.update(Path(site_hex_entropy.__file__).read_bytes())
        if tube_pair is not None:
            code.update(Path(interp.__file__).read_bytes()+json.dumps(prep[0]).encode())
            if mix_t:
                code.update(json.dumps(prep[4], sort_keys=True).encode())
        code = code.hexdigest()
    require(not ends or outside, "endpoint charges require unrestricted exterior paths")
    require(not inner_five or (outside and faces), "inner five-site path requires exterior faces")
    require(not pairs or ends, "paired charges require the endpoint rule")
    require(not outside or (individual and words and faces and neighbours and (low_h or (local and entropy))),
            "need all outer face refinements")
    for i, s in enumerate(occupations, 1):
        if saved is not None:
            best = at_occupation(doc, h, tubes, t, support, prep, s, None, saved=saved,
                                   neighbours=neighbours, individual=individual, local=local,
                                   entropy=entropy, words=words, faces=faces, both_down=both_down,
                                  outside=outside, ends=ends, low_h=low_h, low_t=low_t, ring_t=ring_t,
                                   lift_h=lift_h, pairs=pairs, reached_t=reached_t, inner_five=inner_five)
            continue
        current = max(int(start*UNIT), 1+int(best[0]*UNIT) if best else 0)
        options = neighbours, individual, local, entropy, words, faces, both_down, outside, ends, pairs, reached_t
        key = sha256(f"{digest}/{code}/{s}/{current}/{options}".encode()).hexdigest()[:32]
        stage = work/(key+".candidate.json") if work else None
        if stage and stage.is_file():
            candidate = json.loads(stage.read_bytes())
            result = at_occupation(doc, h, tubes, t, support, prep, s, current, saved=candidate,
                                   neighbours=neighbours, individual=individual, local=local,
                                   entropy=entropy, words=words, faces=faces, both_down=both_down,
                                   outside=outside, ends=ends, low_h=low_h, low_t=low_t,
                                   ring_t=ring_t, lift_h=lift_h, pairs=pairs, reached_t=reached_t,
                                   inner_five=inner_five) if candidate else None
        else:
            result = at_occupation(doc, h, tubes, t, support, prep, s, current, neighbours=neighbours,
                                   individual=individual, local=local, entropy=entropy, words=words, faces=faces,
                                   both_down=both_down, outside=outside, ends=ends,
                                    low_h=low_h, low_t=low_t, joint=joint, ring_t=ring_t, split=split, lift_h=lift_h,
                                    pairs=pairs, reached_t=reached_t, inner_five=inner_five, via_t=via_t,
                                   cache=work/(key+".tables.json") if work else None)
            checkpoint(stage, {"H": result[1], "T": result[2]} if result else {})
        if result and (best is None or result[0] > best[0]):
            best = result
        if progress := os.getenv("RMQ_PROGRESS_FILE"):
            Path(progress).write_text(f"{i}/{len(occupations)+1} occupations")
    require(best, "no improving pair on this grid")
    rate, H, T = best
    upper = reciprocal_log_bound(rate, lower=False)
    require(Q(doc["a_star"]["lower"]) < Q(upper) < Q(doc["a_star"]["upper"]), "no improvement")
    method = outer.METHOD if outside else DOWN if both_down else interp.METHOD if tube_pair is not None else METHOD
    result = {"method": method, "verified": True, "certificate": path.as_posix(), "certificate_sha256": digest,
              "p_star": doc["p_star"], "a_star": {"lower": doc["a_star"]["lower"], "upper": upper,
                                                  "upper_exact": f"1/log({rate})"}, "H": H, "T": T}
    require(saved is None or saved == result, "different rim witness")
    return result


def reuse_upper(path, proposal):
    """Check an old upper witness against a new parent, including its input geometry."""
    raw = path.read_bytes()
    parent = json.loads(raw)
    # The old file is only a proposal. Recompute the signs and the lower
    # endpoint from the new parent in verify(), and all upper rows in build().
    saved = dict(proposal, certificate=path.as_posix(), certificate_sha256=sha256(raw).hexdigest(),
                 p_star=parent["p_star"],
                 a_star=dict(proposal["a_star"], lower=parent["a_star"]["lower"]))
    return build(path, [], saved=saved)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path)
    ap.add_argument("--occupation", action="append", type=Q)
    ap.add_argument("--start", type=Q)
    ap.add_argument("--tube-pair", nargs=2, type=Path, metavar=("T_LOW", "T_HIGH"),
                    help="interpolate two higher T tubes, or extrapolate when T_HIGH is the source tube")
    ap.add_argument("--mix-t", nargs=4, metavar=("FRACTION", "PLAN", "PAIR", "INTEGER"),
                    help="combine raw and priced T residuals at the high tube occupation")
    ap.add_argument("--both-down", action="store_true",
                    help="use the original T comparison or lower its occupation by selector powers")
    ap.add_argument("--lift-h", type=Path, help="use lower-occupation H tubes on the same full mask")
    for family in ("h", "t"):
        ap.add_argument("--mask-low-"+family, nargs=2, type=Path, metavar=("EXIT", "TUBES"),
                        help="interpolate full mask rows with a lower occupation of "+family.upper())
    ap.add_argument("--neighbours", action="store_true",
                    help="use reflected H lower bounds and the two-neighbour reach inequality")
    ap.add_argument("--per-contact", action="store_true",
                    help="choose a separate five-marginal envelope at each profiled contact")
    ap.add_argument("--endpoint-bounds", action="store_true",
                    help="cap H reaches and count necessary T paths at both endpoints")
    ap.add_argument("--hex-entropy", action="store_true",
                    help="strengthen H transport using pivotal turns on intact hexagons")
    ap.add_argument("--word-prices", action="store_true",
                    help="use symmetric five-bit payments for overlapping contacts")
    ap.add_argument("--inner-faces", action="store_true",
                    help="integrate one or three adjacent honeycomb faces inside the mask")
    ap.add_argument("--inner-five", action="store_true",
                    help="average the H envelope over five further interior vertices; includes --joint-weights")
    ap.add_argument("--outer-face", action="store_true",
                    help="include the exterior hexagon, both exponential weights and all inner H refinements")
    ap.add_argument("--rim-ends", action="store_true",
                    help="share the cost between the ends of open components; includes --outer-face")
    ap.add_argument("--rim-pairs", action="store_true",
                    help="redistribute endpoint charges on adjacent H contacts; includes --rim-ends")
    ap.add_argument("--joint-weights", action="store_true",
                    help="maximize the common slack for both exponential comparisons during the search")
    ap.add_argument("--split-envelopes", action="store_true",
                    help="allow separate H marginal corrections at Q and A; includes --joint-weights")
    ap.add_argument("--ring-t", action="store_true",
                    help="allow unrestricted T paths and redirection to either of the next two contacts")
    ap.add_argument("--reached-t", action="store_true",
                    help="use the shared reach event at the middle T contact; includes --ring-t")
    ap.add_argument("--via-t", type=Q, action="append",
                    help="intermediate macroscopic T factor below --start; repeat in increasing order")
    ap.add_argument("--reuse-upper", type=Path,
                    help="recheck the upper witness of another bracket with --source, without solving")
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", type=Path)
    group.add_argument("--out", type=Path)
    args = ap.parse_args()
    args.rim_ends = args.rim_ends or args.rim_pairs
    args.ring_t = args.ring_t or args.reached_t
    if args.via_t and (not args.reached_t or not args.tube_pair or args.check or args.reuse_upper):
        ap.error("--via-t needs a new --reached-t search with the original T tube and a lower tube")
    if args.mix_t and (not args.tube_pair or not args.ring_t or args.check or args.reuse_upper):
        ap.error("--mix-t needs a new --tube-pair search with --ring-t or --reached-t")
    if (args.joint_weights or args.ring_t or args.split_envelopes or args.lift_h or args.inner_five) and (
            args.check or args.reuse_upper or not (args.rim_ends or args.outer_face)):
        ap.error("these search options require --rim-ends or --outer-face and a new output")
    if (args.mask_low_h or args.mask_low_t) and (args.check or args.reuse_upper or
            not (args.both_down and (args.rim_ends or args.outer_face))):
        ap.error("mask inputs require a new --both-down search with --outer-face or --rim-ends")
    if args.check:
        if (args.source or args.occupation or args.start or args.tube_pair or args.neighbours or args.both_down
                or args.reuse_upper or args.per_contact or args.endpoint_bounds or args.hex_entropy
                or args.word_prices or args.inner_faces or args.outer_face or args.rim_ends):
            ap.error("--check uses the parameters from the file")
        witness = json.loads(args.check.read_bytes())
        result = build(Path(witness["certificate"]), [], saved=witness)
    elif args.reuse_upper:
        if (not args.source or args.occupation or args.start or args.tube_pair or args.neighbours or args.both_down
                or args.per_contact or args.endpoint_bounds or args.hex_entropy or args.word_prices or args.rim_ends
                or args.inner_faces or args.outer_face):
            ap.error("--reuse-upper takes only --source and --out")
        result = reuse_upper(args.source, json.loads(args.reuse_upper.read_bytes()))
    else:
        if not args.source or not args.occupation or not args.start:
            ap.error("--out needs --source, --occupation and --start")
        work = args.out.with_suffix(".work")
        work.mkdir(parents=True, exist_ok=True)
        extra = args.outer_face or args.rim_ends
        result = build(args.source, args.occupation, args.start, work=work, tube_pair=args.tube_pair,
                       neighbours=args.neighbours or extra, individual=args.per_contact or extra,
                       local=args.endpoint_bounds or extra, entropy=args.hex_entropy or extra,
                       words=args.word_prices or extra, faces=args.inner_faces or extra,
                       both_down=args.both_down, outside=extra, ends=args.rim_ends, pairs=args.rim_pairs,
                       mask_low_h=args.mask_low_h, mask_low_t=args.mask_low_t, joint=args.joint_weights,
                       ring_t=args.ring_t, split=args.split_envelopes, lift_h=args.lift_h, reached_t=args.reached_t,
                       mix_t=(Q(args.mix_t[0]), *args.mix_t[1:]) if args.mix_t else None,
                        inner_five=args.inner_five, via_t=args.via_t or ())
    if result["method"] == outer.METHOD:
        from site_outer_crosscheck import verify
    elif result["method"] == DOWN:
        from site_rim_paircheck import verify
    else:
        from site_rim_crosscheck import verify
    verify(result)
    if args.out:
        save(args.out, result)
    for f in ("H", "T"):
        a = result[f]["selector_witness"]
        print(f, result[f]["exit_occupation"], a["tilt"], float(max(map(Q, a["row_upper"]))))
        if "anchor_upper" in a:
            print("anchor", a["anchor"], float(max(map(Q, a["anchor_upper"]))))
        elif "ring_rule" in a:
            print("T final anchor", a["anchor"], "intermediate steps", len(result["T"].get("intermediate_witnesses", [])))
    print(result["a_star"], sha256((args.out or args.check).read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
