"""One-image extrapolation in Theorem 2г, equations (20u)–(20x).

The first coordinate varies fastest. Missing entries are None. The caller
supplies a cell solver returning F/a_c; a filled mask need not have the
original phase fraction. No second observation of the specimen is made.
"""

import math
from collections.abc import Callable, Iterator, Sequence
from fractions import Fraction
from random import Random
from typing import TypeVar

Response = TypeVar("Response", float, Fraction)


def _coin(rng: Random, p: Fraction) -> bool:
    return bool(p) and rng.randrange(p.denominator) < p.numerator


def _fill(row: Sequence[int | None], n: int) -> tuple[int, ...]:
    """Merge the short remainder into the last block of this row."""
    result = []
    for start in range(0, len(row)-n+1, n):
        stop = len(row) if start+2*n > len(row) else start+n
        block = row[start:stop]
        first = next((bit for bit in block if bit is not None), 0)
        result.extend(first if bit is None else bit for bit in block)
    return tuple(result)


def _extra_rates(u: Fraction, nu: Fraction, level: int) -> tuple[Fraction, Fraction]:
    return 2*(level-1)*u/(1-2*u), (level-1)*nu/(1-2*nu)


def extrapolated_masks(
    readings: Sequence[int | None], side: int, dimension: int, ones: int,
    nu: Fraction | float, *, rng: Random, n: int = 2,
) -> Iterator[tuple[int, tuple[int, ...]]]:
    """Yield signed weights and binary masks for one randomised estimate.

    Assumes a uniform subset of observed pixels, independent label flips
    of known probability nu, and known total number of true ones. For exact
    rational rates supply Fraction. The asymptotic risk ranges are stated in
    (5ae) and (5af); the checks below enforce feasibility of the probabilities.
    """
    if dimension < 2 or n < 2 or side < n:
        raise ValueError("need dimension >= 2 and side >= n >= 2")
    size = side**dimension
    if len(readings) != size or not 0 <= ones <= size:
        raise ValueError("invalid image size or phase count")
    if any(bit not in (0, 1, None) for bit in readings):
        raise ValueError("each pixel must be 0, 1 or None")
    nu = Fraction(nu)
    if not 0 <= nu < Fraction(1, 2):
        raise ValueError("need 0 <= nu < 1/2")
    base = list(readings)
    visible = [i for i, x in enumerate(base) if x is not None]
    k = size-len(visible)
    if k <= 1 and size*nu < 1:
        missing = ones-sum(x for x in base if x is not None)
        yield 1, tuple(int(missing == 1) if x is None else x for x in base)
        return

    u = Fraction(k, size)
    if 2*n*u > 1 or (n+1)*nu > 1:
        raise ValueError("insufficient coverage or signal for these levels")
    if k:
        # Binomial(2u) count conditional on at least k omissions. Only
        # the count is redrawn; the observed subset is thinned uniformly.
        miss = 2*u
        count = 0
        while count < k:
            count = sum(_coin(rng, miss) for _ in range(size))
        for i in rng.sample(visible, count-k):
            base[i] = None

    for level in range(1, n+1):
        erase, flip = _extra_rates(u, nu, level)
        mask = []
        for start in range(0, size, side):
            row = [
                None if x is None or _coin(rng, erase) else x ^ _coin(rng, flip)
                for x in base[start:start+side]
            ]
            mask.extend(_fill(row, n))
        weight = (-1)**(level-1)*math.comb(n, level)
        yield weight, tuple(mask)


def estimate(
    readings: Sequence[int | None], side: int, dimension: int, ones: int,
    nu: Fraction | float, solve: Callable[[tuple[int, ...]], Response],
    *, rng: Random, n: int = 2,
) -> Response:
    """Apply the supplied solver to at most n masks from the same image."""
    masks = extrapolated_masks(readings, side, dimension, ones, nu, rng=rng, n=n)
    return sum(weight*solve(mask) for weight, mask in masks)
