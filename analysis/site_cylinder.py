"""Frontier transfer matrix for independent site percolation on a cylinder."""

from collections import deque
from array import array
import math
import os
import pickle
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs

from bond_cylinder import CylinderStrip, canonical
from frontier_states import noncrossing


def site_canonical(labels, marked=True):
    """Canonicalize positive connectivity labels; -1 denotes a closed site."""
    names = {0: 0} if marked else {}
    result = []
    for label in labels:
        if label < 0:
            result.append(-1)
        else:
            result.append(names.setdefault(label, len(names)))
    return tuple(result)


def site_merge(state, a, b):
    if state[a] < 0 or state[b] < 0:
        return state
    x, y = sorted((state[a], state[b]))
    if x == y:
        return state
    return site_canonical((x if label == y else label for label in state))


def site_successors(operation, state, *, planar=False):
    name, args = operation
    if name == "permute":
        following = tuple(state[index] for index in args)
        return (following,) if not planar or noncrossing(following) else (None,)
    if name == "bond":
        return (site_merge(state, *args),)
    if name == "site":
        index = args[0]
        closed = list(state)
        closed[index] = -1
        return tuple(closed), state
    if name == "add":
        largest = max((label for label in state if label >= 0), default=0)
        return (state + (largest + 1,),)
    reduced = tuple(state[index] for index in args)
    following = site_canonical(reduced) if 0 in reduced else None
    if following is None or (planar and not noncrossing(following)):
        return (None,)
    return (following,)


PACK_BITS = 5
PACK_MASK = (1 << PACK_BITS) - 1
PACK_CLOSED = PACK_MASK


def packed_label(state, position):
    return (state >> (position * PACK_BITS)) & PACK_MASK


def packed_put(value, position):
    return value << (position * PACK_BITS)


def packed_canonical(state, length):
    """Canonicalize a packed site state while retaining the root label 0."""
    names = {0: 0}
    next_label = 1
    result = 0
    for position in range(length):
        value = packed_label(state, position)
        if value == PACK_CLOSED:
            canonical_value = PACK_CLOSED
        else:
            canonical_value = names.setdefault(value, next_label)
            if canonical_value == next_label:
                next_label += 1
        result |= packed_put(canonical_value, position)
    return result


def packed_new_label(state, length):
    largest = 0
    for position in range(length):
        value = packed_label(state, position)
        if value != PACK_CLOSED:
            largest = max(largest, value)
    return largest + 1


def packed_noncrossing(state, length):
    labels = tuple(
        -1 if packed_label(state, position) == PACK_CLOSED
        else packed_label(state, position)
        for position in range(length))
    return noncrossing(labels)


def packed_successors(operation, state, length, *, planar=False):
    """Return the same site branches as ``site_successors`` using packed keys."""
    name, args = operation
    if name == "add":
        return (state | packed_put(packed_new_label(state, length), length),)
    if name == "site":
        position = args[0]
        closed = (
            state & ~(PACK_MASK << (position * PACK_BITS))
        ) | packed_put(PACK_CLOSED, position)
        return closed, state
    if name == "bond":
        left, right = args
        first = packed_label(state, left)
        second = packed_label(state, right)
        if (first == PACK_CLOSED or second == PACK_CLOSED
                or first == second):
            return (state,)
        old, new = sorted((first, second))
        result = 0
        for position in range(length):
            value = packed_label(state, position)
            if value == new:
                value = old
            result |= packed_put(value, position)
        return (packed_canonical(result, length),)
    if name == "permute":
        result = 0
        for position, old in enumerate(args):
            result |= packed_put(packed_label(state, old), position)
        if planar and not packed_noncrossing(result, len(args)):
            return (None,)
        return (result,)
    if name == "keep":
        result = 0
        has_root = False
        for position, old in enumerate(args):
            value = packed_label(state, old)
            if value == 0:
                has_root = True
            result |= packed_put(value, position)
        if not has_root:
            return (None,)
        result = packed_canonical(result, len(args))
        if planar and not packed_noncrossing(result, len(args)):
            return (None,)
        return (result,)
    raise ValueError(f"unknown site operation {name!r}")


class SiteCylinderTransfer:
    """Compile the marked site-connectivity transfer operator."""

    def __init__(self, strip, max_states=400_000, *, progress=None,
                 planar_frontier=False, packed=False, checkpoint_path=None):
        ops = []
        for operation in strip.operations:
            if operation[0] == "add":
                ops.extend((operation, ("site", (None,))))
            else:
                ops.append(operation)
        # The site operation follows each add and needs the new position.
        current_size = len(strip.initial)
        normalized = []
        for operation in strip.operations:
            normalized.append(operation)
            if operation[0] == "add":
                normalized.append(("site", (current_size,)))
                current_size += 1
            elif operation[0] == "keep":
                current_size = len(operation[1])
        self.operations = normalized
        self.planar_frontier = planar_frontier
        self.packed = packed

        if packed:
            self._compile_packed(
                strip, max_states, progress, checkpoint_path=checkpoint_path)
            return

        states = [{} for _ in self.operations]
        jumps = [[] for _ in self.operations]
        initial = (0,) * len(strip.initial)
        states[0][initial] = 0
        pending = deque([(0, initial)])
        total = 1
        while pending:
            step, state = pending.popleft()
            next_step = (step + 1) % len(self.operations)
            destinations = []
            for following in site_successors(
                    self.operations[step], state,
                    planar=planar_frontier):
                table = states[next_step]
                if following is None:
                    destinations.append(-1)
                    continue
                if following not in table:
                    if total >= max_states:
                        raise ValueError(f"reached the limit of {max_states:,} site states")
                    table[following] = len(table)
                    total += 1
                    pending.append((next_step, following))
                destinations.append(table[following])
            assert states[step][state] == len(jumps[step])
            jumps[step].append(destinations)

        self.size = len(states[0])
        self.total_states = total
        self.max_frontier = strip.max_frontier
        self.steps = []
        for step, destinations in enumerate(jumps):
            n_next = len(states[(step + 1) % len(self.operations)])
            table = np.asarray(destinations, dtype=np.int32).T.copy()
            table[table < 0] = n_next
            self.steps.append((n_next, table, self.operations[step][0] == "site"))

    def _compile_packed(self, strip, max_states, progress, *,
                        checkpoint_path=None):
        """Compile with integer state keys and compact transition arrays."""
        lengths = []
        length = len(strip.initial)
        for operation in self.operations:
            lengths.append(length)
            if operation[0] == "add":
                length += 1
            elif operation[0] == "keep":
                length = len(operation[1])

        signature = (tuple(self.operations), tuple(lengths),
                     bool(self.planar_frontier))
        checkpoint_path = Path(checkpoint_path) if checkpoint_path else None
        states = None
        jumps = None
        pending = None
        total = None
        processed = 0
        if checkpoint_path is not None and checkpoint_path.is_file():
            try:
                with checkpoint_path.open("rb") as stream:
                    saved = pickle.load(stream)
                if (saved.get("version") == 1
                        and saved.get("signature") == signature):
                    states = saved["states"]
                    jumps = saved["jumps"]
                    pending = deque(saved["pending"])
                    total = saved["total"]
                    processed = saved.get("processed", 0)
            except (OSError, EOFError, pickle.UnpicklingError, KeyError,
                    ValueError, TypeError):
                states = jumps = pending = total = None

        if states is None:
            states = [{} for _ in self.operations]
            jumps = [
                [array("i") for _ in range(
                    2 if operation[0] == "site" else 1)]
                for operation in self.operations
            ]
            initial = 0
            states[0][initial] = 0
            pending = deque([(0, initial)])
            total = 1

        stop = os.environ.get("RMQ_STOP_FILE")

        def save_checkpoint():
            if checkpoint_path is None:
                return
            checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
            temporary = checkpoint_path.with_suffix(
                checkpoint_path.suffix + ".tmp")
            payload = dict(
                version=1,
                signature=signature,
                states=states,
                jumps=jumps,
                pending=list(pending),
                total=total,
                processed=processed,
            )
            with temporary.open("wb") as stream:
                pickle.dump(payload, stream, protocol=5)
            temporary.replace(checkpoint_path)

        while pending:
            step, state = pending.popleft()
            if stop and Path(stop).exists():
                pending.appendleft((step, state))
                save_checkpoint()
                raise RuntimeError("RMQ preemption requested during site compilation")
            next_step = (step + 1) % len(self.operations)
            following = packed_successors(
                self.operations[step], state, lengths[step],
                planar=self.planar_frontier)
            destination_arrays = jumps[step]
            if len(following) != len(destination_arrays):
                raise AssertionError("invalid packed site branch count")
            initial_lengths = [len(destination) for destination in destination_arrays]
            for branch, destination in enumerate(following):
                if destination is None:
                    destination_arrays[branch].append(-1)
                    continue
                table = states[next_step]
                if destination not in table:
                    if total >= max_states:
                        for target, initial_length in zip(
                                destination_arrays, initial_lengths):
                            del target[initial_length:]
                        pending.appendleft((step, state))
                        save_checkpoint()
                        raise ValueError(
                            f"reached the limit of {max_states:,} site states")
                    table[destination] = len(table)
                    total += 1
                    pending.append((next_step, destination))
                destination_arrays[branch].append(table[destination])
            assert states[step][state] == len(destination_arrays[0]) - 1
            processed += 1
            if checkpoint_path is not None and processed % 1_000_000 == 0:
                save_checkpoint()
            if progress and processed % 100_000 == 0:
                progress(f"compiled {total:,}/{max_states:,} packed states")

        self.size = len(states[0])
        self.total_states = total
        self.max_frontier = strip.max_frontier
        self.steps = []
        for step, destinations in enumerate(jumps):
            n_next = len(states[(step + 1) % len(self.operations)])
            table = np.vstack([
                np.frombuffer(destination, dtype=np.int32)
                for destination in destinations
            ]).copy()
            table[table < 0] = n_next
            self.steps.append((
                n_next, table, self.operations[step][0] == "site"))
        if checkpoint_path is not None:
            try:
                checkpoint_path.unlink()
            except FileNotFoundError:
                pass

    def apply(self, vector, p):
        for size, table, is_site in self.steps:
            if len(table) == 1:
                vector = np.bincount(table[0], vector, minlength=size + 1)[:size]
            elif len(table) == 2:
                first = np.bincount(table[0], vector, minlength=size + 1)[:size]
                second = np.bincount(table[1], vector, minlength=size + 1)[:size]
                vector = ((1 - p) * first + p * second) if is_site else first + second
            else:
                raise ValueError("site operation has an invalid branch count")
        return vector

    def rate(self, p):
        if self.size <= 4:
            matrix = np.column_stack([self.apply(v, p) for v in np.eye(self.size)])
            values, vectors = np.linalg.eig(matrix)
            idx = np.argmax(values.real)
            value, vector = values[idx], vectors[:, idx]
        else:
            operator = LinearOperator(
                (self.size, self.size),
                matvec=lambda v: self.apply(v, p),
                dtype=np.float64,
            )
            values, vectors = eigs(operator, k=1, which="LR", tol=1e-11,
                                   v0=np.ones(self.size), maxiter=2_000)
            value, vector = values[0], vectors[:, 0]
        residual = np.linalg.norm(self.apply(vector.real, p) - value.real * vector.real)
        if abs(value.imag) > 1e-12 or value.real <= 0 or residual > 1e-9 * value.real:
            raise ArithmeticError(f"invalid site Perron eigenpair: {value}, residual {residual:g}")
        return float(value.real)

    def survival(self, p, periods):
        vector = np.zeros(self.size)
        vector[0] = 1
        for _ in range(periods):
            vector = self.apply(vector, p)
        return float(vector.sum())


def site_cylinder_root(primal, dual, bracket=(0.1, 0.9)):
    """Root at which two site survival rates of a planar matching pair agree."""
    def score(p):
        return math.log(primal.rate(p)) - math.log(dual.rate(1 - p))

    from scipy.optimize import brentq
    root = brentq(score, *bracket, xtol=2e-13)
    return float(root), abs(score(root))
