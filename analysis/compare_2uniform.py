"""Pilot B: 2-uniform estimates (two sizes, 2-point extrapolation with omega = 2.75)
against Wikipedia bond values and Neher et al. (2008) site values."""
import glob, json, os, re, sys
sys.path.insert(0, os.path.dirname(__file__))
from estimators import p_cross  # noqa: E402
from wrap import Hist  # noqa: E402

rdir = sys.argv[1] if len(sys.argv) > 1 else 'results/pilot/B'
ref = {r['cell'][:-5]: r for r in json.load(open('reference/two_uniform_reference.json'))}


def val(s):
    return float(re.match(r'[\d.]+', s).group(0))


def err(s):
    m = re.match(r'([\d.]+)\((\d+)\)', s)
    return int(m.group(2)) * 10 ** -len(m.group(1).split('.')[1])


size = lambda f: int(re.search(r'__(\d+)x', f).group(1))
print(f"{'cell':24s} {'wiki#':8s} mode  p(L1)          p(L2)          extrapolated     reference:dev/sigma")
for tag in sorted(ref):
    for mode in ('site', 'bond'):
        fs = sorted(glob.glob(f'{rdir}/{tag}__{mode}__*.txt'), key=size)
        if len(fs) != 2:
            continue
        (p1, s1), (p2, s2) = [p_cross(Hist(f)) for f in fs]
        r = (size(fs[0]) / size(fs[1])) ** 2.75
        pinf = (p2 - r * p1) / (1 - r)
        sinf = (s2 ** 2 + (r * s1) ** 2) ** .5 / (1 - r)
        dev = ' '.join(f'{val(x):.8f}:{(pinf - val(x)) / (sinf ** 2 + err(x) ** 2) ** .5:+.1f}' for x in ref[tag][mode])
        print(f"{tag[4:]:24s} {str(ref[tag]['wiki']):8s} {mode} {p1:.6f}({s1*1e6:3.0f})  {p2:.6f}({s2*1e6:3.0f})  "
              f"{pinf:.6f}({sinf*1e6:3.0f})   {dev}")
