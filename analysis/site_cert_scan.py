"""Small parameter scan for site finite-box certificate construction."""

from fractions import Fraction
import argparse
import sys

from site_strip_certify import exit_test, point_test
from site_strip_certify import triangular_primitive
from strip_decay import honeycomb


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--kind", choices=("point", "exit"), required=True)
    parser.add_argument("--family", choices=("H", "T"), required=True)
    parser.add_argument("--p", type=Fraction, required=True)
    parser.add_argument("--widths", type=int, nargs="+", required=True)
    parser.add_argument("--length", type=int, default=20)
    parser.add_argument("--bottom", type=int, default=-2)
    parser.add_argument("--top", type=int, default=4)
    parser.add_argument("--q", type=Fraction, nargs="*")
    parser.add_argument(
        "--bulge", type=int, nargs=4,
        metavar=("OUTER_HALF_WIDTH", "INNER_HALF_WIDTH",
                 "INNER_BOTTOM", "INNER_TOP"))
    parser.add_argument("--max-states", type=int, default=1_000_000)
    args = parser.parse_args()
    cell = honeycomb() if args.family == "H" else triangular_primitive()
    rate_scale = 1 if args.family == "H" else 3
    bulge = tuple(args.bulge) if args.bulge is not None else None
    if bulge is not None:
        if args.kind != "exit":
            parser.error("--bulge requires --kind exit")
        outer, inner, inner_bottom, inner_top = bulge
        if (outer < 0 or inner < outer
                or any(width != outer for width in args.widths)
                or not args.bottom <= inner_bottom <= inner_top <= args.top
                or not inner_bottom <= 0 <= inner_top):
            parser.error("invalid bulge parameters")
    if args.kind == "point":
        for width in args.widths:
            result = point_test(cell, width, args.length, args.p, args.max_states)
            result["rate_display"] *= rate_scale
            print(width, result, flush=True)
    else:
        if not args.q:
            parser.error("--q is required for exit scans")
        for width in args.widths:
            for q in args.q:
                result = exit_test(cell, width, args.bottom, args.top,
                                  args.p, q, args.max_states, bulge=bulge)
                result["rate_candidate"] *= rate_scale
                print(width, q, result, flush=True)


if __name__ == "__main__":
    main()
