"""Extract per-torus threshold estimates from the gpuq follow-up archives."""

import argparse
import csv
import io
import math
import re
import sys
import tarfile
from collections import defaultdict

from estimators import p_cross
from wrap import Hist


def read_archives(paths):
    seen = set()
    for path in paths:
        with tarfile.open(path, "r:*") as job:
            manifest = job.extractfile("manifest.txt").read().decode("ascii")
            runs = defaultdict(list)
            for line in manifest.splitlines():
                kind, name, cell, partner, mode, lx, ly, _, seed = line.split()
                batch = name.split("__", 1)[0]
                if seed in seen:
                    raise ValueError(f"duplicate seed {seed}: {name} in {path}")
                seen.add(seed)
                key = (batch, cell, partner, mode, int(lx), int(ly))
                runs[key].append((kind, name, seed))
            for key, blocks in sorted(runs.items()):
                texts = []
                for kind, name, seed in blocks:
                    data = io.BytesIO(job.extractfile(f"blocks/{name}.tgz").read())
                    with tarfile.open(fileobj=data, mode="r:gz") as block:
                        names = ["hist.txt"] if kind == "single" else [
                            f"hist__run{g:03d}_{side}.txt" for g in range(16) for side in "ES"
                        ]
                        for member in names:
                            text = block.extractfile(member).read().decode("ascii")
                            meta = re.search(r"N (\d+) samples ([1-9]\d*) seed (\d+)",
                                             text.split("\n", 1)[0])
                            if meta is None or meta[3] != seed:
                                raise ValueError(f"invalid histogram header: {path}/{name}/{member}")
                            texts.append(text)
                yield key, texts


def summarize(runs):
    for (batch, cell, partner, mode, lx, ly), texts in runs:
        paired = partner != "-"
        h = Hist(texts=texts[::2] if paired else texts)
        p, err = p_cross(h)
        row = dict(batch=batch, cell=cell, partner=partner, mode=mode, lx=lx, ly=ly,
                   elements=h.N, samples=h.M, p_torus=p, err=err,
                   R1=h.R(p, "h")[0], R2=h.R(p, "v")[0],
                   slope=h.dR(p, "e") + h.dR(p, "x"))
        if paired:
            other = Hist(texts=texts[1::2])
            p_other, s_other = p_cross(other)
            groups = []
            for ta, tb in zip(texts[::2], texts[1::2]):
                a, b = Hist(texts=[ta]), Hist(texts=[tb])
                if a.M != b.M or a.N != b.N:
                    raise ValueError(f"inconsistent coupled histograms: {batch} {lx}x{ly}")
                groups.append((a.M / h.M, p_cross(a)[0] - p_cross(b)[0]))
            mean = sum(w * d for w, d in groups)
            se = math.sqrt(sum(w * (d - mean) ** 2 for w, d in groups) / (len(groups) - 1))
            row.update(p_partner=p_other, err_partner=s_other, delta=p - p_other,
                       delta_err=se, groups=len(groups))
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", nargs="+")
    args = parser.parse_args()
    fields = ["batch", "cell", "partner", "mode", "lx", "ly", "elements", "samples", "p_torus",
              "err", "R1", "R2", "slope", "p_partner", "err_partner", "delta", "delta_err", "groups"]
    writer = csv.DictWriter(sys.stdout, fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(summarize(read_archives(args.archives)))
