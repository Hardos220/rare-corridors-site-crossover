"""Check the site plane interval using the long H595 and T405 masks.

The eight large quotient probes and the integer sweeps are saved reports.
Recompute the plane comparisons, the input protocols and the intersection
from the repository root. Without --resume-dir no stages are reused.
"""
import argparse
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path

import site_h595_prices as honey
import site_h596_certificate as prior
import site_price_transfer as transfer
import site_quotient_window as window
import site_t405_collect as collect
from site_exit_replay import require
from site_h595_integer import save
from site_h595_prices import read
from site_precision_summary import BASE, INDEX, LOWER, ROOT
from site_replay_audit import coverage, digest
from site_t405_collect import worker

H_PRICES = BASE/"outer_H595_3397_3190.json"
T_DIR = BASE/"rmq/3419"
T_PRICES = T_DIR/"late_prices.json"
T_PAIR = T_DIR/"out"/worker.NAME
T_GROUP = (worker.PLAN, T_PAIR, worker.INTEGER, collect.OFFER)
INVENTORY = BASE/"recovery_20261221_T405/index.json"
SUMMARY = BASE/"precision_h595_t405_h15_t11.json"
CHECKS = [p for p in prior.CHECKS if p.parents[1].name != "8403"]
JOBS = [8215, 8231, 8232, 8266, 8267, 8276, 8301, 8317, 8343, 8345, 8353, 8390, 8408, 8447]
PINS = {
    prior.PARENT: "9bcea999790aa8f3e94c03799316f659ef76433a470bc31bd7c2283c8d403016",
    prior.EXTENDED: "27ec9f77c1a7ab63c75ad4b7dd43cd245c910eaaabe2e86224a68e1629c1bccf",
    LOWER: "6bd22a536ea19c613dc64d3e4548cb8103d73c7b549640be955b0fe2aea6708e",
    H_PRICES: "112502bb9be9e0c1477f98cb0d24e6e023714ca04cde12bfcb6bb3f063c9271b",
    INVENTORY: "31a0eb4edea91f8b43fb249e1a55dc33f61d031bed18db99f20a12f91df03384",
    worker.PLAN: worker.PLAN_SHA, worker.INTEGER: worker.INTEGER_SHA, collect.OFFER: collect.OFFER_SHA,
    T_PAIR: "d84ffb138a954c6d13a9a061833179fecbafb82b001a0847eb3679995aef303d",
    T_PRICES: "2b1e4d56d7453333de4ef4a819dc99252728075264fde9c315a45418126b1079",
    T_DIR/"manifest.json": collect.MANIFEST,
}
SPECS = {
    "H": (honey.GROUP, "119/200", [14, -11, 36], "12661743/10000000", "6337/5000", 1, 500),
    "T": (T_GROUP, "81/200", [9, -15, 32], "10817/10000", "108219/100000", 3, 920),
}


def sources():
    """Bind the full probes as well as the small reports and restart receipts."""
    files = {*PINS, T_PRICES, prior.PREFIX, *prior.PROBES, *CHECKS, ROOT/"8445/log.txt",
             ROOT/"8445/exit.json", INVENTORY.parent/"12222/log.txt"}
    files.update(p for pair in prior.BRIDGES for p in pair)
    files.update(ROOT/str(job)/"exit.json" for job in JOBS)
    for folder in (prior.PRIMARY.parents[1], prior.ROWS.parents[1], T_DIR):
        files.update([folder/"status.json", folder/"log.txt"])
    files.add(T_DIR/"native.json")
    hashes = honey.sources()
    hashes.update({p.as_posix(): digest(p) for p in files})
    require(__debug__ and all(hashes[p.as_posix()] == v for p, v in PINS.items()),
            "changed input or disabled assertions")
    return hashes


def parent_checks():
    prior.check_inputs()
    prior.check_parent(read(prior.PARENT))
    prior.run("site_cover_bracket", "--check", prior.PARENT, quiet=True)
    prior.run("site_certificate_crosscheck", prior.PARENT)
    return read(prior.PARENT)["p_star"]


def replays():
    replay = coverage(prior.PARENT, prior.EXTENDED, CHECKS)
    require(replay == {"jobs": JOBS, "quotient_vectors": 8, "tables": 2, "states": 1838608655,
                       "branches": 3677217310, "rows": 16, "selectors": 1952,
                       "rmq_primaries": [3204], "rmq_lifts": [3103], "rmq_rows": [3110]},
            f"incomplete parent coverage: {replay}")
    require(window.verify(INDEX) == read(LOWER), "different quotient comparison")
    return replay


def t_receipts():
    inventory = read(INVENTORY)
    entry, = [f for f in inventory["files"] if f["path"].endswith(".sweep")]
    log, = [f for f in inventory["files"] if f["path"] == "12222/log.txt"]
    require(inventory["state"] == "CANCELLED" and inventory["completed_rows"] == 0
            and inventory["verified"] is False and inventory["plan_sha256"] == worker.PLAN_SHA
            and entry["sha256"] == worker.SEED_SHA and entry["step"] == 348
            and INVENTORY.parent/entry["path"] == worker.SEED and entry["remote_hash_checked"] is True
            and digest(INVENTORY.parent/log["path"]) == log["sha256"], "wrong #12222 restart")
    record = honey.check_gpuq(8445, worker.INTEGER)
    require(record["contraction"] is True and record["plan_sha256"] == worker.PLAN_SHA
            and Path(record["plan"]) == worker.PLAN and record["engine"] == "integer"
            and record["family"] == "T" and record["p"] == "81/200", "wrong T405 integer run")
    collect.verify(3419, T_DIR)
    return {"rmq": 3419, "gpuq_integer": 8445, "snapshot_source": 12222, "entrances": 4, "selectors": 920}


def h_receipts():
    prior.run("site_h595_prices", "--check", H_PRICES)
    return read(H_PRICES)["replay"]


def check_rounding(rate, bound):
    """Independent rational enclosure by the alternating series for log(1+x)."""
    x, y = rate-1, Q(bound)
    require(0 < x < 1 and y > 0, "invalid log arguments")
    low = sum((-1)**(i-1)*x**i/i for i in range(1, 33))
    high = low+x**33/33
    require(y*low > 1 and (y-Q(1, 10**12))*high < 1, "inexact outward rounding")


def check_prices(price, h_rows, t_rows, hashes):
    base = price["original"]
    require(price["method"] == transfer.METHOD and base["method"] == "site-direct-rim-upper-v1"
            and price["verified"] is base["verified"] is True
            and set(price["pairs"]) == set(base["pairs"]) == {"H", "T"}, "wrong pricing methods")
    rates, anchors, occupations = [], [], []
    for family, (group, p, mask, initial, tilt, units, count) in SPECS.items():
        rec, old = price["pairs"][family], base["pairs"][family]
        plan, pair, integer, offer = map(read, group)
        (honey.collect if family == "H" else collect).compare(pair, integer)
        paths = [p.as_posix() for p in group]
        require(rec["paths"] == paths and rec["sha256"] == [hashes[k] for k in paths]
                and old["sources"] == {k: hashes[k] for k in paths[:3]}, "different price inputs")
        require(all(d["family"] == family and d["mask"] == mask and d["p"] == p
                    for d in (plan, pair, integer, offer))
                and initial == plan["tilt"] == pair["tilt"] == integer["tilt"] == offer["anchor"]
                and offer["tilt"] == tilt and pair["rate_scale"] == integer["rate_scale"] == units
                and pair["scale"] == 2**128 and integer["scale"] == 2**96
                and sum(r["selectors"] for r in pair["rows"]) == count, "wrong geometry or units")
        require(p == rec["occupation"] == old["occupation"] and Q(rec["exp_rate"]) == Q(tilt)**units
                and Q(old["exp_rate"]) == Q(initial)**units, "wrong macroscopic rate")
        require(rec["rows"] == (h_rows if family == "H" else t_rows), "different price comparison")
        if family == "H":
            honey.check_prices(h_rows, pair)
        else:
            for row, orig in zip(t_rows, pair["rows"], strict=True):
                limit = Q(orig["upper_num"], pair["scale"])
                require(limit == Q(row["raw_upper"]) and
                        0 < limit*Q(row["factor"]) == Q(row["upper"]) < 1, "bad T domination")
        rates.append(Q(tilt)**units)
        anchors.append(Q(initial)**units)
        occupations.append(Q(p))
    require(sum(occupations) == 1 and 1 < min(anchors) < min(rates), "no complementary gain")
    for doc, rate in ((base, min(anchors)), (price, min(rates))):
        require(doc["upper_exact"] == f"1/log({rate})", "incorrect limiting branch")
        check_rounding(rate, doc["upper"])


def intersection(parent, lower, price):
    require(parent["method"] == "site-plane-crossover-cover-v1" and parent["verified"] is True
            and lower["method"] == "site-quotient-window-v1" and lower["plane_upper_bound"] is False
            and lower["verified"] is True and price["method"] == transfer.METHOD
            and price["verified"] is True, "unexpected intersection inputs")
    signs = parent["p_star"]
    for key, sign, p in (("g_minus", "positive", Q(signs["lower"])),
                         ("g_plus", "negative", 1-Q(signs["upper"]))):
        record = parent[key]
        require(record["sign"] == sign and Q(record["extension"]["exit_occupation"]) == p
                and Q(record["extension"]["exact_product"]) > 1, "unconfirmed sign extension")
    left, right = lower["plane_a_star_gt"], price["upper"]
    width = format(Decimal(right)-Decimal(left), "f")
    require(0 < Q(signs["lower"]) < Q(signs["upper"]) < 1
            and 0 < Q(parent["a_star"]["lower"]) < Q(left) < Q(right)
            < Q(price["original"]["upper"]) < Q(parent["a_star"]["upper"])
            and Q(width) == Q(right)-Q(left), "incompatible plane bounds")
    return {"p_star": signs, "a_star": {"lower": left, "upper": right,
                                        "upper_exact": price["upper_exact"], "width": width}}


def verify(work=None):
    hashes = sources()
    key = {"sources": hashes, "code": honey.code_digest()}

    def step(i, label, compute):
        path = work/f"{i}.json" if work is not None else None
        value = honey.checkpoint(path, key, compute)
        honey.stage(f"{i}/5 {label}")
        return value

    signs = step(1, "Plane signs, two arithmetic checks", parent_checks)
    replay = step(2, "Exit, tube and quotient reports", replays)
    t = step(3, "T405 transcript, inputs and prices", t_receipts)
    h = step(4, "H595 prefixes, inputs and prices", h_receipts)
    price = step(5, "Both paired contractions and stronger prices",
                 lambda: transfer.certify([honey.GROUP, T_GROUP]))
    check_prices(price, read(H_PRICES)["rows"], read(T_PRICES)["rows"], hashes)
    bounds = intersection(read(prior.PARENT), read(LOWER), price)
    require(signs == bounds["p_star"] and sources() == hashes and key["code"] == honey.code_digest(),
            "certificate inputs changed during verification")
    return {"method": "site-h595-t405-intersection-v1", "verified": True, "strict": True, "mode": "site",
            "evidence": "plane bounds using saved independent integer reports", **bounds,
            "pricing": price, "replay": {"parent": replay, "H": h, "T": t}, "sources": hashes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--check", type=Path)
    parser.add_argument("--resume-dir", type=Path, help="use a fresh directory per verification run")
    args = parser.parse_args()
    path = args.out or args.check
    result = verify(args.resume_dir)
    if args.out:
        save(path, result)
    require(read(path) == result, "different plane interval")
    print(result["p_star"], result["a_star"], result["replay"], len(result["sources"]), "sources")
    print(path, digest(path))


if __name__ == "__main__":
    main()
