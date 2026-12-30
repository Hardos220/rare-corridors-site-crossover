"""Numba implementation of the packed site frontier upper bound."""

import numpy as np
from numba import float64, njit, uint64
from numba.typed import Dict


LABEL_MASK = np.uint64(31)
CLOSED = 31


@njit
def _label(state, position):
    return int((state >> (position * 5)) & LABEL_MASK)


@njit
def _put(value, position):
    return np.uint64(value) << (position * 5)


@njit
def _canonical(state, length):
    names = np.full(32, -1, dtype=np.int64)
    names[0] = 0
    names[1] = 1
    count = 2
    result = np.uint64(0)
    for position in range(length):
        value = _label(state, position)
        if value == CLOSED:
            result |= _put(CLOSED, position)
        else:
            if names[value] < 0:
                names[value] = count
                count += 1
            result |= _put(names[value], position)
    return result


@njit
def _new_label(state, length):
    largest = 1
    for position in range(length):
        value = _label(state, position)
        if 2 <= value < CLOSED and value > largest:
            largest = value
    return largest + 1


@njit
def _live(state, length, tag):
    for position in range(length):
        if _label(state, position) == tag:
            return True
    return False


@njit
def _merge(state, length, left, right):
    a = _label(state, left)
    b = _label(state, right)
    if a == CLOSED or b == CLOSED or a == b:
        return state, False
    if (a == 0 and b == 1) or (a == 1 and b == 0):
        return state, True
    if a > b:
        a, b = b, a
    result = np.uint64(0)
    for position in range(length):
        value = _label(state, position)
        if value == b:
            value = a
        result |= _put(value, position)
    return _canonical(result, length), False


@njit
def _mark(state, length, position, tag):
    old = _label(state, position)
    if old == CLOSED or old == tag:
        return state, False
    if (old == 0 and tag == 1) or (old == 1 and tag == 0):
        return state, True
    result = np.uint64(0)
    for index in range(length):
        value = _label(state, index)
        if value == old:
            value = tag
        result |= _put(value, index)
    return _canonical(result, length), False


@njit
def _up(value):
    return np.nextafter(value, np.inf)


@njit
def _product(value, probability):
    if value == 0.0 or probability == 0.0:
        return 0.0
    return _up(value * probability)


@njit
def _add(table, state, value):
    if value == 0.0:
        return
    old = table.get(state, 0.0)
    table[state] = value if old == 0.0 else _up(old + value)


@njit
def packed_upper(roots, weights, incoming, incoming_count, keeps,
                 keep_count, open_probability, closed_probability,
                 max_states):
    values = Dict.empty(key_type=uint64, value_type=float64)
    values[np.uint64(0)] = 1.0
    answer = 0.0
    length = 0
    root_seen = False
    peak = 1

    for step in range(len(roots)):
        added = length
        length += 1
        next_values = Dict.empty(key_type=uint64, value_type=float64)
        for state, mass in values.items():
            _add(next_values, state | _put(CLOSED, added),
                 _product(mass, closed_probability))
            _add(next_values, state | _put(_new_label(state, added), added),
                 _product(mass, open_probability))
        values = next_values

        for incoming_index in range(incoming_count[step]):
            old_position = incoming[step, incoming_index]
            next_values = Dict.empty(key_type=uint64, value_type=float64)
            for state, mass in values.items():
                target, success = _merge(state, length,
                                         old_position, added)
                if success:
                    answer = mass if answer == 0.0 else _up(answer + mass)
                else:
                    _add(next_values, target, mass)
            values = next_values

        if roots[step]:
            root_seen = True
            next_values = Dict.empty(key_type=uint64, value_type=float64)
            for state, mass in values.items():
                target, success = _mark(state, length, added, 0)
                if success:
                    answer = mass if answer == 0.0 else _up(answer + mass)
                elif _label(state, added) != CLOSED:
                    _add(next_values, target, mass)
            values = next_values

        weight = weights[step]
        if weight != 0.0:
            next_values = Dict.empty(key_type=uint64, value_type=float64)
            for state, mass in values.items():
                if _live(state, length, 1):
                    _add(next_values, state, mass)
                    continue
                if _label(state, added) != CLOSED:
                    target, success = _mark(state, length, added, 1)
                    selected = _product(mass, weight)
                    if success:
                        answer = (selected if answer == 0.0
                                  else _up(answer + selected))
                    else:
                        _add(next_values, target, selected)
                _add(next_values, state, mass)
            values = next_values

        if keep_count[step] < length:
            next_values = Dict.empty(key_type=uint64, value_type=float64)
            for state, mass in values.items():
                target = np.uint64(0)
                for index in range(keep_count[step]):
                    target |= _put(_label(state, keeps[step, index]), index)
                target = _canonical(target, keep_count[step])
                if root_seen and not _live(target, keep_count[step], 0):
                    continue
                if (_live(state, length, 1)
                        and not _live(target, keep_count[step], 1)):
                    continue
                _add(next_values, target, mass)
            values = next_values
            length = keep_count[step]

        if len(values) > peak:
            peak = len(values)
        if peak > max_states:
            return answer, peak, False

    return answer, peak, True
