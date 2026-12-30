"""Bound a row at a third occupation using two sweeps on the same tubes.

The narrow tubes of an older raw row can be replaced by wider ones. Only
the difference between a full selector and its wider tube needs a tail
comparison on the entire mask. See Section 6.9 of the certificate report.
"""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

from site_exit_tubes import plan, validate
from site_occupation_shift import binomial_terms, row_cuts, split, transported_row
from site_priced_exit import require, support
from site_strip_certify import SCALE
import site_endpoint_bounds as endpoints


METHOD = "site-rim-tube-interpolation-v1"
TAILS = "increasing-tube-tails-v1"
MIX = "triangular-priced-remainder-v1"
GRID = 1 << 96


def upper(item, n, cap):
    """Allow for all downward binary64 operations in the single-target sweep."""
    require(0 < n <= 400 and type(cap) is int and 1 <= item["peak"] <= cap <= 500000
            and type(item["num"]) is int and 2**50 <= item["num"] <= SCALE, "unsupported tube")
    work = 64*n*(cap+1)
    return min(Q(1), Q(item["num"]+1, SCALE)/(1-Q(work, 1 << 50)))


def root(x, degree, *, above):
    """Round x**(1/degree) on GRID by integer operations only."""
    require(0 <= x and 1 <= degree <= 64, "invalid moment")
    n = (x.numerator << (96*degree))//x.denominator
    if degree & (degree-1):
        # Start above the root and use integer Newton steps.
        lo = 1 << ((n.bit_length()+degree-1)//degree)
        while lo:
            nxt = ((degree-1)*lo+n//lo**(degree-1))//degree
            if nxt >= lo:
                break
            lo = nxt
    else:
        lo = n
        for _ in range(degree.bit_length()-1):
            lo = isqrt(lo)
    require(lo**degree <= n < (lo+1)**degree, "root mismatch")
    return lo+int(above)


def likelihood(p, s, r):
    """s lies in [p,r]; bound the likelihood ratio per Bernoulli site."""
    require(0 < p <= s <= r < 1 and p < r, "unordered occupations")
    t = (s-p)/(r-p)
    a, b = t.denominator-t.numerator, t.numerator
    require(a+b <= 64, "occupation fraction has a large denominator")
    bound = max((y/x)**a*(y/z)**b for x, y, z in ((p, s, r), (1-p, 1-s, 1-r)))
    return a, b, bound


@lru_cache(maxsize=512)
def cumulative(n, p):
    """Integer numerators for P(Bin(n,p) < k), k = 0,...,n+1."""
    denominator = p.denominator**n
    values = [0]*(n+2)
    values[-1] = denominator
    for j, term in binomial_terms(n, p):
        values[j] = values[j+1]-term
    require(values[0] == 0, "wrong binomial layers")
    return values


def increasing_bound(n, l, p, s, lower, upper_p):
    """Upper bound from a lower and an upper observation of the same increasing event.

    After averaging over permutations its probabilities are a convex
    combination of binomial tails. Choose two multipliers by intersecting
    three tail constraints, then check every cutoff, including the empty tail.
    """
    require(0 <= n <= 400 and 0 < l < p < s < 1 and 0 <= lower <= upper_p <= 1,
            "invalid increasing-event data")
    L, P, S = (cumulative(n, v) for v in (l, p, s))
    dx, dy, dz = L[-1], P[-1], S[-1]
    # The proposal makes the constant event and two adjacent tails tie.
    # Rounding of these slopes is harmless because the intercept is rebuilt.
    u, v = (1-lower)*dx, (1-upper_p)*dy
    k = next((i for i in range(1, n+1) if u*P[i+1] >= v*L[i+1]), n)
    if k:
        det = P[k+1]*L[k]-P[k]*L[k+1]
        a = max(0, round(Q((S[k+1]*L[k]-S[k]*L[k+1])*dy*GRID, det*dz)))
        b = max(0, round(Q((S[k+1]*P[k]-S[k]*P[k+1])*dx*GRID, det*dz)))
    else:
        a, b = GRID, 0
    x, y, z = b*dy*dz, a*dx*dz, GRID*dx*dy
    penalty = max(x*(dx-i)-y*(dy-j)+z*(dz-t) for i, j, t in zip(L, P, S, strict=True))
    bound = (a*upper_p-b*lower+Q(penalty, dx*dy*dz))/GRID
    require(bound >= 0, "inconsistent tube bounds")
    return [a, b, -(-min(Q(1), bound)*GRID//1)]


def mixed_prices(t, tube, fraction, plan_path, pair_path, integer_path):
    """Authenticate a second linear functional on exactly the same T selectors."""
    from site_priced_exit import checked, reconstruct

    require(0 < fraction < 1, "the raw and priced fractions must both be positive")
    paths = tuple(map(Path, (plan_path, pair_path, integer_path)))
    raw = [path.read_bytes() for path in paths]
    refs = [dict(path=path.as_posix(), sha256=sha256(content).hexdigest())
            for path, content in zip(paths, raw, strict=True)]
    spec, primary, exact = map(json.loads, raw)
    require(spec["family"] == tube["family"] == "T" and spec["mask"] == tube["mask"]
            and spec["p"] == t["p"] == tube["p"] and t["exit_rule"] == tube["exit_rule"]
            and spec["mask"] == [t["mask"][k] for k in ("radius", "bottom", "top")],
            "different T sweep or occupation")
    for path, engine, report in zip(paths[1:], ("pair", "integer"), (primary, exact), strict=True):
        require(report["engine"] == engine and report["plan_sha256"] == refs[0]["sha256"]
                and checked(paths[0], path) == report, "missing matching T price sweep")
    budgets = []
    for row, a, b, (root, _, entries, prices) in zip(
            t["rows"], primary["rows"], exact["rows"], reconstruct(spec), strict=True):
        bound = Q(a["upper_num"], primary["scale"])
        require(a["entrance"] == b["entrance"] == row["entrance"] and list(root) == row["root_vertex"]
                and a["prices_sha256"] == b["prices_sha256"] and Q(b["upper_num"], exact["scale"]) <= bound,
                "unconfirmed T row")
        items = [it for it in tube["selectors"] if it["entrance"] == row["entrance"]]
        require(entries == [tuple(None if it[k] is None else tuple(it[k])
                                  for k in ("site", "parent", "closed", "target")) for it in items],
                "different T selector ordering")
        budgets.append(((1-fraction)*Q(row["weight_upper_num"], SCALE)+fraction*bound, prices))
    return dict(rule=MIX, fraction=str(fraction), sources=refs), budgets


def prepare_tails(t, files, source, *, mixture=None):
    """Use the original T tube plus a matching sweep at lower occupation."""
    p = Q(t["p"])
    refs, docs = [], []
    for filename in files:
        path = Path(filename)
        raw = path.read_bytes()
        data = json.loads(raw)
        require(data["width"] == source["width"] and data["mask"] == source["mask"],
                "different extrapolation tubes")
        spec, tasks = plan("T", source["mask"], Q(data["p"]), data["width"], data["max_states"])
        validate(data, spec, tasks)
        docs.append(data)
        refs.append(dict(path=path.as_posix(), sha256=sha256(raw).hexdigest()))
    left, right = docs
    l = Q(left["p"])
    require(right == source and Q(1, 4) <= l < p == Q(right["p"]) < Q(1, 2),
            "the higher tube must be the original source")
    rows = []
    keys = [row["entrance"] for row in t["rows"]]
    groups = [[] for _ in keys]
    q, w = Q(t["q"]), list(map(Q, t["factors"]))
    for lo, hi, task in zip(left["selectors"], right["selectors"], tasks, strict=True):
        i = keys.index(hi["entrance"])
        factor = q**hi["site"][2]*w[keys.index(hi["target"])]/w[i]
        require(task[-1] is not None, "empty extrapolation tube")
        n = len(task[-1][0])
        fixed = 1 if task[-1][2] == task[-1][3] else 2
        lower = Q(lo["num"], SCALE)/l**fixed
        high = min(Q(1), upper(hi, n, right["max_states"])/p**fixed)
        groups[i].append((hi, factor, n-fixed, fixed, lower, high))
    if mixture:
        proof, budgets = mixed_prices(t, right, *mixture)
        fraction = Q(proof["fraction"])
    slopes = []
    for i, ((root_node, adj), row, parts) in enumerate(zip(endpoints.graphs("T", t), t["rows"], groups, strict=True)):
        values = [(a, b) for a, b, *_ in parts]
        total = Q(row["weight_upper_num"], SCALE)
        if mixture:
            total, costs = budgets[i]
            # Keep the kernel and the duals in raw units. Only the residual
            # and the capacity of each cardinality layer use mixed prices.
            values = [(a, (1-fraction)*b+fraction*c) for (a, b), c in zip(values, costs, strict=True)]
            slopes.append(tuple(part[1]/c for part, (_, c) in zip(parts, values, strict=True)))
        known = sum(Q(a["num"], SCALE)*b*(1-p if a["closed"] is not None else 1) for a, b in values)
        rem = total-known
        require(rem > 0, "empty tail budget")
        layer = endpoints.selector_layers(adj, root_node, *zip(*values, strict=True))
        rows.append((parts, layer, endpoints.layer_cut(layer, p, rem)))
    return (refs, right, l, rows, proof, slopes) if mixture else (refs, right, l, rows)


def tails_image(t, s, prep):
    refs, right, l, rows, *extra = prep
    require(l < Q(t["p"]) < s < Q(1, 2), "need a higher T occupation")
    zero, _ = plan("T", right["mask"], s, right["width"], right["max_states"])
    zero.update(complete=True, selectors=[dict(it, num=0) for it in right["selectors"]])
    kernel, parents, links = support(dict(t, family="T", p=str(s)), zero, [Q()]*4)
    rest, records = [], []
    for row, (parts, layer, cut) in zip(kernel, rows, strict=True):
        rem = -(-endpoints.layer_bound(layer, s, *cut)*SCALE//1)
        rest.append(Q(rem, SCALE))
        bounds = []
        for group, (it, factor, n, fixed, lower, high) in zip(row, parts, strict=True):
            line = increasing_bound(n, l, Q(t["p"]), s, lower, high)
            row[group] = group[3]*factor*Q(line[-1], GRID)*s**fixed*(1-s if it["closed"] is not None else 1)
            bounds.append(line)
        records.append(dict(cutoff=cut[0], remainder_upper_num=rem, bounds=bounds))
    witness = dict(tube_pair=refs, grid=GRID, bridges=links["bridges"], interpolation=records,
                   remainder_rule=endpoints.RULE, extension_rule=TAILS)
    if extra:
        witness["priced_remainder"], slopes = extra
        parents = [law._replace(residual_slopes=weights)
                   for law, weights in zip(parents, slopes, strict=True)]
    return kernel, rest, parents, witness


def prepare(t, files, *, local=False):
    """Bind the sources, verify ordered selector identities and extrapolate down."""
    p = Q(t["p"])
    rows, docs, refs = [], [], []
    require(len(files) == 2, "need two tube sweeps")
    mask = [t["mask"][k] for k in ("radius", "bottom", "top")]
    for filename in files:
        path = Path(filename)
        raw = path.read_bytes()
        tube = json.loads(raw)
        u = Q(tube["p"])
        require(Q(1, 4) <= u <= Q(3, 4), "outside rounding range")
        spec, tasks = plan("T", mask, u, tube["width"], tube["max_states"])
        validate(tube, spec, tasks)
        docs.append(tube)
        refs.append(dict(path=path.as_posix(), sha256=sha256(raw).hexdigest()))
    left, right = docs
    require(left["width"] == right["width"], "different tube widths")
    l, h = Q(left["p"]), Q(right["p"])
    require(p < l < h, "need two higher occupations")
    a, b, gain = likelihood(p, l, h)
    keys = [row["entrance"] for row in t["rows"]]
    weights = list(map(Q, t["factors"]))
    q = Q(t["q"])
    pieces = [[] for _ in keys]
    for low, high, task in zip(left["selectors"], right["selectors"], tasks, strict=True):
        i = keys.index(low["entrance"])
        j = keys.index(low["target"])
        require(task[-1] is not None, "empty tube")
        n = len(task[-1][0])
        A = upper(low, n, left["max_states"])
        B = upper(high, n, right["max_states"])
        m = Q(low["num"], SCALE)
        lower = root(m**(a+b)/(gain**n*B**b), a, above=False)
        base = q**low["site"][2]*weights[j]/weights[i]
        pieces[i].append((lower, base, low["closed"] is not None, n, A, B))
    graphs = endpoints.graphs("T", t) if local else None
    for (n, W, *_), part, row in zip(row_cuts("T", t), pieces, t["rows"], strict=True):
        total = Q(row["weight_upper_num"], SCALE)
        known = sum(Q(v, GRID)*w*(1-p if closed else 1) for v, w, closed, *_ in part)
        require(0 < known < total, "invalid extrapolated remainder")
        if local:
            root_node, adj = next(graphs)
            items = [k for k in left["selectors"] if k["entrance"] == row["entrance"]]
            layers = endpoints.selector_layers(adj, root_node, items, [k[1] for k in part])
            rows.append((part, n, layers, endpoints.layer_cut(layers, p, total-known)))
        else:
            cut = split(n-1, p, total-known, p*W)
            rows.append((part, n-1, W, cut))
    return refs, left, h, rows


def image(t, s, prep):
    """Use the whole tube event and its nonnegative complement at both p and s."""
    refs, left, h, rows = prep
    a, b, gain = likelihood(Q(left["p"]), s, h)
    mask, width = left["mask"], left["width"]
    skeleton, _ = plan("T", mask, s, width, left["max_states"])
    skeleton.update(complete=True, selectors=[dict(x, num=0) for x in left["selectors"]])
    kernel, parents, links = support(dict(t, family="T", p=str(s)), skeleton, [Q()]*4)
    rest, records = [], []
    for row, (pieces, n, W, cut) in zip(kernel, rows, strict=True):
        value = (endpoints.layer_bound(W, s, *cut) if isinstance(W, tuple)
                 else transported_row(n, s, s*W, *cut))
        rem = -(-value*SCALE//1)
        rest.append(Q(rem, SCALE))
        bounds = []
        for group, (lower, factor, closed, count, A, B) in zip(row, pieces, strict=True):
            bound = root(gain**count*A**a*B**b, a+b, above=True)
            row[group] = group[3]*factor*Q(bound, GRID)*(1-s if closed else 1)
            bounds.append([lower, bound])
        records.append(dict(cutoff=cut[0], remainder_upper_num=rem, bounds=bounds))
    witness = dict(tube_pair=refs, grid=GRID, bridges=links["bridges"], interpolation=records)
    if isinstance(rows[0][2], tuple):
        witness["remainder_rule"] = endpoints.RULE
    return kernel, rest, parents, witness
