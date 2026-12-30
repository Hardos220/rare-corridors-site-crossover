"""Two unpruned sweeps of the same mask, with different tilts and weights.

Interpolate each selector event, including a prescribed closed predecessor.
Only lower bounds on the individual selectors are used. The two tube widths
need not agree. See Section 6.19 of the certificate report.
"""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from site_induced_exit import validate_rows
from site_exit_tubes import plan, validate
from site_priced_exit import require, support
from site_rate_balance import power_floor, rate_power
from site_strip_certify import SCALE
from site_tube_interpolation import GRID, likelihood, root


RULE = "same-mask-young-v1"
LIFT = "honeycomb-reach-power-v1"


def lifted_honeycomb(high, tubes, path):
    """Improve lower bounds on full H reaches using another tube at lower p.

    Neither subgraph has to contain the other. The new masses apply only
    to the full selectors, never to events in the original narrow tubes.
    """
    data = Path(path).read_bytes()
    other = json.loads(data)
    low, p = Q(other["p"]), Q(high["p"])
    mask = [high["mask"][k] for k in ("radius", "bottom", "top")]
    require(0 < low < p < 1 and tubes["family"] == "H" and tubes["mask"] == mask
            and tubes["exit_rule"] == high["exit_rule"] and Q(tubes["p"]) == p, "wrong H lift")
    validate(other, *plan("H", mask, low, other["width"], other["max_states"]))
    _, exponent = rate_power(low, p, Q(1, 2))
    require(0 < exponent <= 1 and power_floor(1/low, exponent) >= 1/p, "invalid inverse power")
    entries, nums = [], []
    for source, target in zip(other["selectors"], tubes["selectors"], strict=True):
        require(source["closed"] is None and all(source[k] == target[k] for k in
                ("site", "parent", "closed", "target", "entrance")), "different H targets")
        m = Q(source["num"], SCALE)
        num = max(source["num"], int(SCALE*power_floor(m, exponent)) if m else 0)
        nums.append(num)
        entries.append(dict(target, num=max(num, target["num"])))
    proof = dict(rule=LIFT, path=Path(path).as_posix(), sha256=sha256(data).hexdigest(),
                 exponent=str(exponent), lower_num=nums)
    return dict(tubes, selectors=entries), proof


def source(family, high, files):
    refs, inputs = [], []
    for path in map(Path, files):
        data = path.read_bytes()
        refs.append(dict(path=path.as_posix(), sha256=sha256(data).hexdigest()))
        inputs.append(json.loads(data))
    low, tube = inputs
    rec, = low["results"].values()
    require(low["method"] == "site-finite-box-v2" and low["family"] == family
            and rec["complete"] is True and rec["frontier_pruning"] == "none"
            and rec["scale"] == SCALE and Q(rec["q"]) > 1 and min(map(Q, rec["factors"])) > 0
            and 0 < Q(rec["p"]) < Q(high["p"]) < 1
            and all(rec[k] == high[k] for k in ("mask", "exit_rule", "rate_scale")),
            "incompatible low mask")
    validate_rows(family, rec, rows_only=True)
    mask = [rec["mask"][name] for name in ("radius", "bottom", "top")]
    validate(tube, *plan(family, mask, Q(rec["p"]), tube["width"], tube["max_states"]))
    return rec, tube, refs


def masses(rec, tube, i):
    """Measured lower selector masses and leftover budget in the source units."""
    keys = [row["entrance"] for row in rec["rows"]]
    p, q = Q(rec["p"]), Q(rec["q"])
    w = list(map(Q, rec["factors"]))
    row = rec["rows"][i]
    rest = Q(row["weight_upper_num"], SCALE)
    entries = []
    for item in tube["selectors"]:
        if item["entrance"] != keys[i]:
            continue
        base = q**item["site"][2]*w[keys.index(item["target"])]/w[i]
        amount = base*Q(item["num"], SCALE)*(1-p if item["closed"] is not None else 1)
        entries.append((base, amount))
        rest -= amount
    require(entries and rest >= 0, "negative mask budget")
    return entries, rest


def image(family, high, tubes, s, prep):
    """Return coefficients in the high occupation's base units."""
    low, lower_tubes, refs = prep
    a, b, factor = likelihood(Q(low["p"]), s, Q(high["p"]))
    d = a+b
    require(min(a, b) > 0, "need a strictly interior occupation")
    for u, v in zip(lower_tubes["selectors"], tubes["selectors"], strict=True):
        require(all(u[k] == v[k] for k in ("site", "parent", "closed", "target", "entrance")),
                "different ordered mask selectors")
    zero, _ = plan(family, tubes["mask"], s, tubes["width"], tubes["max_states"])
    zero.update(complete=True, selectors=[dict(x, num=0) for x in tubes["selectors"]])
    kernel, laws, links = support(dict(high, family=family, p=str(s)), zero, [Q()]*4)
    remainders, records, cache = [], [], {}
    for i, (row, raw) in enumerate(zip(kernel, high["rows"], strict=True)):
        n = raw["vertices"]
        require(n == low["rows"][i]["vertices"] and 0 < n <= 4096, "wrong mask order")
        left, x = masses(low, lower_tubes, i)
        right, y = masses(high, tubes, i)
        remainders.append((a*x+b*y)/d)
        gain = root(factor**n, d, above=True)
        slopes, powers = [], []
        for group, (u, m), (v, t) in zip(row, left, right, strict=True):
            ratio = v/u
            if ratio not in cache:
                cache[ratio] = root(ratio**a, d, above=True)
            powers.append(cache[ratio])
            slope = Q(gain*powers[-1], GRID**2)
            slopes.append(slope)
            row[group] = group[3]*slope*(a*m+b*t)/d
        records.append(dict(gain=gain, powers=powers))
        laws[i] = laws[i]._replace(residual_slopes=tuple(slopes))
    witness = dict(exit_occupation=str(s), mask_rule=RULE, mask_inputs=refs,
                   mask_rows=records, grid=GRID, bridges=links["bridges"])
    return kernel, remainders, laws, witness
