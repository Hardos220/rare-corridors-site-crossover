"""Exact local exchange and finite-circumference tests of EESS vs ESES."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

from bond_cylinder import CylinderStrip, CylinderTransfer, canonical, cylinder_root, merge, primal_and_dual

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "run"))
from make_followup import stacking_graphs, stacking_layers  # noqa: E402


def slab(layers, word, nv, width):
    """Two open ends, with identically marked terminal positions for ES and SE."""
    interface = sorted({v for layer in layers.values() for _, v, _, b in layer if b == 1})
    step = width * nv
    terminals = [row * step + v * width + x
                 for row in (0, len(word)) for v in interface for x in range(width)]
    edges = []
    for row, registry in enumerate(word):
        for u, v, a, b in layers[registry]:
            for x in range(width):
                start = row * step + u * width + x
                end = (row + b) * step + v * width + (x + a) % width
                edges.append(tuple(sorted((start, end))))
    edges.sort(key=lambda edge: (edge[1], edge[0]))
    return edges, terminals


def partition_counts(edges, terminals, max_states=200_000):
    """Return exact occupation-count polynomials for the marked boundary partitions."""
    last = {v: i for i, edge in enumerate(edges) for v in edge}
    fixed = set(terminals)
    active = list(terminals)
    values = {tuple(range(len(active))): 1}
    # Pack each integer coefficient in a digit large enough for all 2**K subsets.
    bits = len(edges) + 1
    for i, edge in enumerate(edges):
        added = [v for v in dict.fromkeys(edge) if v not in active]
        active.extend(added)
        a, b = map(active.index, edge)
        keep = [j for j, v in enumerate(active) if v in fixed or last[v] > i]
        following = defaultdict(int)
        for state, counts in values.items():
            label = max(state, default=-1) + 1
            extended = state + tuple(range(label, label + len(added)))
            for occupied, labels in enumerate((extended, merge(extended, a, b))):
                key = canonical(labels[j] for j in keep)
                following[key] += counts << (bits * occupied)
            if len(following) > max_states:
                raise ValueError(f"reached the limit of {max_states:,} slab states after bond {i + 1}")
        active = [active[j] for j in keep]
        values = following
    assert active == list(terminals)
    assert sum(values.values()) == (1 + (1 << bits)) ** len(edges)
    return values


def exchange_result(layers, nv, width, max_states):
    edges_es, terminals = slab(layers, "ES", nv, width)
    edges_se, other = slab(layers, "SE", nv, width)
    if terminals != other or len(edges_es) != len(edges_se):
        raise ValueError("the two slabs do not have the same terminals and number of bonds")
    es = partition_counts(edges_es, terminals, max_states)
    se = partition_counts(edges_se, terminals, max_states)
    difference = Counter(es)
    difference.subtract(se)
    changes = sorted(k for k, v in difference.items() if v)
    record = dict(width=width, bonds=len(edges_es), terminals=len(terminals),
                  identical=not changes, different_partitions=len(changes))
    if changes:
        example = changes[0]
        bits = len(edges_es) + 1
        mask = (1 << bits) - 1
        for m in range(len(edges_es) + 1):
            a = (es.get(example, 0) >> (m * bits)) & mask
            b = (se.get(example, 0) >> (m * bits)) & mask
            if a != b:
                record["witness"] = dict(partition=example, occupied=m, ES=a, SE=b)
                break
    return record


def roots(cells, width, max_states, streaming=False):
    estimates = {}
    for name, (op, cl) in cells.items():
        def report(message):
            print(f"W={width} {name}: {message}", file=sys.stderr, flush=True)
        report("compiling primal sector")
        primal = CylinderTransfer(CylinderStrip(op, width), max_states,
                                  streaming=streaming, progress=report)
        report("compiling dual sector")
        dual = CylinderTransfer(CylinderStrip(cl, width), max_states,
                                streaming=streaming, progress=report)
        report("solving for the crossing of the two rates")
        p, residual = cylinder_root(primal, dual)
        estimates[name] = dict(p=p, log_rate_residual=residual, states=[
            primal.total_states, dual.total_states], frontier=[primal.max_frontier, dual.max_frontier])
    out = dict(width=width, thresholds=estimates)
    if {"EESS", "ESES"} <= estimates.keys():
        out["delta"] = estimates["EESS"]["p"] - estimates["ESES"]["p"]
    if {"EEEE", "SSSS"} <= estimates.keys():
        out["control_delta"] = estimates["EEEE"]["p"] - estimates["SSSS"]["p"]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("test", choices=("exchange", "cylinder"))
    parser.add_argument("widths", type=int, nargs="+", help="circumference in elementary strip periods")
    parser.add_argument("--max-states", type=int, default=400_000)
    parser.add_argument("--controls", action="store_true", help="also compute EEEE and SSSS on the cylinder")
    parser.add_argument("--words", nargs="+", choices=("EESS", "ESES", "EEEE", "SSSS"),
                        help="compute only these cylinder roots")
    parser.add_argument("--streaming", action="store_true", help="use a narrow frontier and stream the state tables")
    parser.add_argument("--out", type=Path, help="save JSON after each width, resume completed widths")
    args = parser.parse_args()
    if min(args.widths) < 1 or args.max_states < 1:
        parser.error("widths and --max-states must be positive")
    if (args.controls or args.words or args.streaming) and args.test != "cylinder":
        parser.error("--controls, --words and --streaming only apply to cylinders")
    if args.words and args.controls:
        parser.error("choose either --words or --controls")

    spec = dict(test=args.test, controls=args.controls)
    if args.words:
        spec["words"] = list(dict.fromkeys(args.words))
    data = dict(**spec, widths={})
    if args.out and args.out.exists():
        data = json.loads(args.out.read_text(encoding="utf-8"))
        if any(data.get(key) != spec.get(key) for key in ("test", "controls", "words")):
            parser.error("existing JSON was created for a different test or control set")

    if args.test == "exchange":
        cell, _, layers, _ = stacking_layers()
    else:
        words = args.words or (("EESS", "ESES", "EEEE", "SSSS") if args.controls else ("EESS", "ESES"))
        cells = {name: primal_and_dual(graph) for name, graph in stacking_graphs(words).items()}
    for width in sorted(set(args.widths)):
        if str(width) not in data["widths"]:
            if args.test == "exchange":
                record = exchange_result(layers, cell["nv"], width, args.max_states)
            else:
                record = roots(cells, width, args.max_states, args.streaming)
            data["widths"][str(width)] = record
            if args.out:
                args.out.parent.mkdir(parents=True, exist_ok=True)
                temp = args.out.with_suffix(args.out.suffix + ".tmp")
                temp.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
                temp.replace(args.out)
        print(json.dumps(data["widths"][str(width)]), flush=True)


if __name__ == "__main__":
    main()
