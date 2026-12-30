"""Use independently replayable H tube lower bounds in a priced exit comparison."""
import json
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

import site_exit_replay as sweep
import site_exit_tubes as tubes
from site_priced_exit import require
from site_strip_certify import SCALE

RULE = "honeycomb-priced-remainder-v1"


def reference(path):
    return {"rule": RULE, "path": path.as_posix(), "sha256": sha256(path.read_bytes()).hexdigest()}


def lower_masses(plan, old, ref):
    """A tube inside a smaller mask suffices for a reach of the same parent."""
    payload = Path(ref["path"]).read_bytes()
    require(set(ref) == {"path", "sha256", "rule"} and ref["rule"] == RULE
            and sha256(payload).hexdigest() == ref["sha256"], "wrong H remainder source")
    doc = json.loads(payload)
    s, p, shape = Q(plan["p"]), Q(doc["p"]), doc["mask"]
    r, bottom, top = plan["mask"]
    require(plan["family"] == doc["family"] == "H" and 0 < s <= p < 1
            and shape[0] <= r and bottom <= shape[1] and shape[2] <= top, "incompatible H remainder")
    spec, tasks = tubes.plan("H", shape, p, doc["width"], doc["max_states"])
    tubes.validate(doc, spec, tasks)
    masses = {}
    for item, (key, _, u, c, _, sub) in zip(doc["selectors"], tasks, strict=True):
        require(c is None, "unexpected H closure")
        if sub:
            # Thin every vertex in the tube. A witness which survives intact
            # still joins the same root to u in the larger full mask.
            v = Q(item["num"], SCALE)*(s/p)**len(sub[0])
            masses[key, u] = max(v, masses.get((key, u), Q()))
    result = [[masses.get((key, u), Q()) for _, u, _, _ in row[2]]
              for key, row in zip(sweep.PREDECESSORS["H"], old, strict=True)]
    require(any(map(any, result)), "no common H reach")
    require(result == replay_masses(plan, old, doc), "independent H reaches disagree")
    return result


def replay_masses(plan, old, doc):
    """Reconstruct the two graphs and every original-coordinate tube independently."""
    s, p = Q(plan["p"]), Q(doc["p"])
    result = []
    for key, (root, graph, entries, _) in zip(sweep.PREDECESSORS["H"], old, strict=True):
        start, _, small, boundary = sweep.mask_graph("H", doc["mask"], key)
        other, _, full, exits = sweep.mask_graph("H", plan["mask"], key)
        require(start == root == other and set(graph[0]) == full.keys() and small.keys() <= full.keys()
                and all(vs <= full[v] for v, vs in small.items()), "inconsistent H submask")
        lower = {}
        for item in doc["selectors"]:
            if tuple(item["entrance"]) != key:
                continue
            z, u = tuple(item["site"]), tuple(item["parent"])
            require(boundary.pop((z, u), None) == (None, tuple(item["target"])) and item["closed"] is None,
                    "unmatched H source reach")
            vertices, _ = sweep.restricted("H", small, root, u, None, doc["width"])
            n = len(vertices)
            require((not item["num"] or (root in vertices and u in vertices))
                    and 0 <= item["num"] <= SCALE, "invalid H thinning")
            amount = Q(item["num"], SCALE)*s**n/p**n
            lower[u] = max(lower.get(u, Q()), amount)
        row = []
        for z, u, c, target in entries:
            require(c is None and exits.pop((z, u), None) == (None, target), "unmatched H target reach")
            row.append(lower.get(u, Q()))
        require(not exits and not boundary, "missing H reach")
        result.append(row)
    return result


def residual_kernel(data, old, lower, budgets):
    """Give the proposal LP the known part in the kernel's discounted units."""
    _, _, kernel, laws, *_ = data
    rows, residual = [], []
    for row, law, job, masses, limit in zip(kernel, laws, old, lower, budgets, strict=True):
        require(not any(row.values()), "expected zero H skeleton")
        rows.append({key: key[3]*base*m for key, base, m in zip(row, law.base, masses, strict=True)})
        remaining = limit-sum(c*m for c, m in zip(job[3], masses, strict=True))
        require(remaining >= 0, "negative H remainder")
        residual.append(remaining)
    return (*data[:2], rows, *data[3:]), residual


def compare(old, prices, lower, upper, factors):
    """Price the known reaches exactly and charge each remaining unit at its worst ratio."""
    rows = []
    for job, strong, weak, masses, limit, ratios in zip(old, *prices, lower, upper, factors, strict=True):
        paid = job[3]
        require(0 < limit < 1 and all(0 <= m <= 1 for m in masses), "no initial H contraction")
        rest = limit-sum(c*m for c, m in zip(paid, masses, strict=True))
        require(rest >= 0, "negative H remainder")
        bounds = []
        for line, factor in zip((strong, weak), ratios, strict=True):
            total = sum(d*m for d, m in zip(line, masses, strict=True))+factor*rest
            # Equivalent inequality written as a credit from the original
            # whole-row cost. Every credit must itself be nonnegative.
            diff = [factor*c-d for c, d in zip(paid, line, strict=True)]
            require(factor >= 0 and min(diff) >= 0 and min(line) >= 0 and
                    total == factor*limit-sum(v*m for v, m in zip(diff, masses, strict=True)),
                    "invalid H residual domination")
            bounds.append(total)
        rows.append({"raw_upper": str(limit), "remainder": str(rest), "factor": str(ratios[0]),
                     "anchor_factor": str(ratios[1]), "strong_upper": str(bounds[0]),
                     "anchor_upper": str(bounds[1]), "upper": str(max(bounds))})
    require(len(rows) == 4, "incomplete H remainder")
    return rows
