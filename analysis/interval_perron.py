"""Interval Collatz--Wielandt bounds for compiled nonnegative transfers.

The transfer tables are finite and fixed.  A positive IEEE test vector is
treated as an exact real vector; each multiply and addition is rounded
outwards with ``nextafter``.  The resulting spectral-radius interval is a
rigorous finite-width certificate.  It does not include a cylinder-to-plane
error.
"""

from fractions import Fraction
import math

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs


def _down(value):
    return math.nextafter(value, 0.0) if value else 0.0


def _up(value):
    return math.nextafter(value, math.inf) if value else 0.0


def _add_down(array, index, value):
    if value:
        old = array[index]
        array[index] = value if not old else _down(old + value)


def _add_up(array, index, value):
    if value:
        old = array[index]
        array[index] = value if not old else _up(old + value)


def _mul_down(value, probability):
    if not value or not probability:
        return 0.0
    return _down(value * _down(float(probability)))


def _mul_up(value, probability):
    if not value or not probability:
        return 0.0
    return _up(value * _up(float(probability)))


def _test_vector(transfer, p):
    """Obtain a positive floating test vector; it is verified separately."""
    size = transfer.size
    if size <= 4:
        matrix = np.column_stack([transfer.apply(v, p) for v in np.eye(size)])
        values, vectors = np.linalg.eig(matrix)
        vector = vectors[:, np.argmax(values.real)].real
    else:
        operator = LinearOperator(
            (size, size), matvec=lambda v: transfer.apply(v, p), dtype=np.float64)
        _, vectors = eigs(operator, k=1, which="LR", tol=1e-11,
                          v0=np.ones(size), maxiter=4_000)
        vector = vectors[:, 0].real
    vector = np.abs(vector)
    floor = np.finfo(float).tiny
    return np.maximum(vector, floor)


def _apply_one(transfer, vector, p, upper):
    """Directed evaluation of M vector, retaining the exact test vector."""
    p = p if isinstance(p, Fraction) else Fraction(str(p))
    one_minus = 1 - p
    current = np.asarray(vector, dtype=float)
    for step in transfer.steps:
        size, table = step[:2]
        is_site = bool(step[2]) if len(step) > 2 else False
        result = np.zeros(size, dtype=float)
        branches = table.shape[0]
        for source, value in enumerate(current):
            if not value:
                continue
            for branch in range(branches):
                destination = int(table[branch, source])
                if destination >= size:
                    continue
                if branches == 1:
                    contribution = value
                else:
                    probability = p if branch else one_minus
                    contribution = (_mul_up(value, probability) if upper
                                    else _mul_down(value, probability))
                if upper:
                    _add_up(result, destination, contribution)
                else:
                    _add_down(result, destination, contribution)
        current = result
    return current


def certify(transfer, p, vector=None):
    """Return rigorous spectral-radius and finite-width rate bounds."""
    p = p if isinstance(p, Fraction) else Fraction(str(p))
    vector = (_test_vector(transfer, float(p)) if vector is None
              else np.asarray(vector, dtype=float))
    vector = np.maximum(np.abs(vector), np.finfo(float).tiny)
    if vector.shape != (transfer.size,) or not np.all(np.isfinite(vector)):
        raise ArithmeticError("invalid Perron test vector")
    lower_image = _apply_one(transfer, vector, p, upper=False)
    upper_image = _apply_one(transfer, vector, p, upper=True)
    if (not np.all(np.isfinite(lower_image))
            or not np.all(np.isfinite(upper_image))):
        raise ArithmeticError("non-finite interval transfer image")
    lower_ratios = [_down(x / y) for x, y in zip(lower_image, vector)]
    upper_ratios = [_up(x / y) for x, y in zip(upper_image, vector)]
    rho_lower = max(0.0, min(lower_ratios))
    rho_upper = max(0.0, max(upper_ratios))
    if rho_lower > rho_upper:
        raise ArithmeticError("invalid Collatz interval")
    tau_lower = -math.log(rho_upper) if rho_upper > 0 else math.inf
    tau_upper = -math.log(rho_lower) if rho_lower > 0 else math.inf
    return dict(
        states=int(transfer.size),
        total_states=int(transfer.total_states),
        rho_lower=rho_lower,
        rho_upper=rho_upper,
        rho_lower_hex=rho_lower.hex(),
        rho_upper_hex=rho_upper.hex(),
        tau_lower=tau_lower,
        tau_upper=tau_upper,
        vector_min=float(vector.min()),
        vector_max=float(vector.max()),
        vector_hex=[value.hex() for value in vector],
    )
