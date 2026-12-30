"""Independent arithmetic for a honeycomb rim and two non-increasing occupations."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

import site_certificate_crosscheck as base
from site_gate_crosscheck import verify_bracket
from site_rim_crosscheck import h_rows


def t_rows(r, move, info):
    """Match the unchanged T witness exactly, or check its transported chords."""
    p, s = F(r["p"]), F(move["exit_occupation"])
    assert 0 < s <= p < F(1, 2) and r["rate_scale"] == 3
    rows = [F(v["weight_upper_num"], base.S) for v in r["rows"]]
    if s == p:
        proof = info["proof"]
        assert move == dict(exit_occupation=str(p), from_parent=True,
                            selector_witness={k: proof[k] for k in ("tilt", "row_upper")})
        return base.row_proof("T", r, info, rows)
    assert set(move) == {"exit_occupation", "exponent", "grid", "chords", "bridges", "selector_witness"}
    return base.row_proof("T", r, info, rows, move, down=True)


def verify(doc):
    if not __debug__:
        raise RuntimeError("enable assertions to verify the two plane comparisons")
    assert doc["verified"] is True and doc["method"] == "site-rim-both-down-v1"
    parent = base.read(doc["certificate"], doc["certificate_sha256"])
    path = parent["a_star"]["upper_sources"]["T"]
    info = parent["sources"][path]

    verify_bracket(doc, h_rows, lambda r, move: t_rows(r, move, info))


if __name__ == "__main__":
    verify(json.loads(Path(sys.argv[1]).read_bytes()))
