"""Retain small integer histograms between the two H profile enumerations.

On Windows the temporary big integers used in the 16-site floods can
leave a large amount of storage attached to a cache of small counts.
Copy only the integer triples, check equality before dropping the original,
and leave the independent checker and all other calculations untouched.
"""
import gc
import json
import sys
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
from unittest.mock import patch

from site_exit_replay import require


def copy_histogram(rows):
    return tuple((i+0, j+0, n+0) for i, j, n in rows)


def batches(module, function, ports, size):
    """Run the original flood on disjoint batches of its port partitions."""
    original = module._partitions
    partitions = list(original(((),), ports))
    require(len(partitions) == len(set(partitions)), "repeated wiring")
    for start in range(0, len(partitions), size):
        subset = partitions[start:start+size]

        def selected(blocks, sites, subset=subset):
            require(blocks == ((),) and sites == ports, "changed port enumeration")
            return iter(subset)

        function.cache_clear()
        with patch.object(module, "_partitions", selected):
            raw = function(4)
        if isinstance(raw, dict):
            copy = {key: copy_histogram(values) for key, values in raw.items()}
            require(len(copy) == sum(bool(b[0]) for b in subset), "missing wiring")
        else:
            copy = tuple(map(copy_histogram, raw))
        require(copy == raw, "changed contact counts")
        function.cache_clear()
        del raw
        gc.collect()
        yield copy


def compact(function, *, size=256):
    module = sys.modules[function.__module__]

    @lru_cache(maxsize=4)
    def compute(kind):
        if kind != 4:
            return function(kind)
        import site_rim_bound as rim

        groups = batches(module, function, rim.patch_graph(kind)[3], size)
        if function.__name__ == "wiring_counts":
            result = {}
            for group in groups:
                require(result.keys().isdisjoint(group), "duplicate contact wiring")
                result.update(group)
            require(len(result) == 3263, "wrong number of contact wirings")
        else:
            result = tuple(sorted(set().union(*groups)))
            require(len(result) == 2838, "wrong number of contact profiles")
        return result

    return compute


@contextmanager
def compact_profiles():
    import site_inner_strip as strip
    import site_rim_bound as rim

    original = strip.wiring_counts, rim.interior_counts
    strip.wiring_counts, rim.interior_counts = map(compact, original)
    try:
        # Run the larger computation before any conditional price tables.
        require(tuple(sorted(set(strip.wiring_counts(4).values()))) == rim.interior_counts(4),
                "profile enumerations disagree")
        yield
    finally:
        strip.wiring_counts, rim.interior_counts = original


def proposal(path):
    doc = json.loads(path.read_bytes())
    require("verified" not in doc, "expected an unverified proposal")
    # The existing validators require the exact schema of a completed file.
    # This object stays in memory until both validators have accepted it.
    return dict(doc, verified=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--proposal", action="store_true")
    parser.add_argument("--independent", action="store_true")
    args = parser.parse_args()
    doc = proposal(args.path) if args.proposal else json.loads(args.path.read_bytes())
    if args.independent:
        from site_outer_crosscheck import verify

        verify(doc)
    else:
        from site_rim_certificate import build

        with compact_profiles():
            require(doc == build(Path(doc["certificate"]), [], saved=doc), "primary comparison failed")
        print("Rebuilt all primary rows from the stored coefficients", flush=True)
