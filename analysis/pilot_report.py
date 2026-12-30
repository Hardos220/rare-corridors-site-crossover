"""Pilot report: estimators per lattice/mode/size, FSS extrapolation, comparison
with reference values, and the statistical cost  sigma * sqrt(cpu_seconds).

usage: python analysis/pilot_report.py RESULTS_DIR [REFERENCE_JSON]
"""
import collections
import glob
import json
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(__file__))
from estimators import fit_fss, p_cross, p_re, rinf, tau_of  # noqa: E402
from wrap import Hist  # noqa: E402


def main():
    rdir = sys.argv[1]
    ref = json.load(open(sys.argv[2])) if len(sys.argv) > 2 else {}
    secs = {}
    for jf in glob.glob('run/jobs_*.txt'):
        for line in open(jf):
            if line.strip():
                j = line.split()
                secs[os.path.basename(j[6])] = float(j[4])
    groups = collections.defaultdict(list)
    for f in glob.glob(os.path.join(rdir, '*.txt')):
        m = re.match(r'(.+)__(site|bond)__(\d+)x(\d+)\.txt$', os.path.basename(f))
        groups[(m.group(1), m.group(2))].append((int(m.group(3)), int(m.group(4)), f))
    out = []
    for (tag, mode), items in sorted(groups.items()):
        d = json.load(open(f'data/cells/{tag}.json'))
        items.sort()
        rows = []
        for Lx, Ly, f in items:
            H = Hist(f)
            pc, sc = p_cross(H)
            row = dict(Lx=Lx, Ly=Ly, N=H.N, M=H.M, p_cross=pc, s_cross=sc)
            if d['isotropic'] and Lx == Ly:
                t = tau_of(d, Lx, Ly)
                pe, se = p_re(H, rinf(t))
                row.update(p_re=pe, s_re=se, tau=[t.real, t.imag])
            T = secs.get(os.path.basename(f))
            if T:
                row['cost_cross'] = sc * math.sqrt(T)
                if 'p_re' in row:
                    row['cost_re'] = row['s_re'] * math.sqrt(T)
            rows.append(row)
        rec = dict(tag=tag, mode=mode, nv=d['nv'], isotropic=d['isotropic'], rows=rows)
        Ls = [r['Lx'] for r in rows]
        for est in ('cross', 're'):
            if all(f'p_{est}' in r for r in rows) and len(rows) >= 3:
                ps = [r[f'p_{est}'] for r in rows]
                ss = [r[f's_{est}'] for r in rows]
                rec[f'fit_{est}_fixed'] = fit_fss(Ls, ps, ss, omega=2.75)
                if len(rows) >= 4:
                    rec[f'fit_{est}_free'] = fit_fss(Ls, ps, ss)
                    rec[f'fit_{est}_fixed_big'] = fit_fss(Ls[1:], ps[1:], ss[1:], omega=2.75)
        rv = ref.get(tag, {}).get(mode)
        rec['ref'] = rv
        out.append(rec)
        name = ref.get(tag, {}).get('name', '')
        print(f'== {tag} {name} {mode}  nv={d["nv"]} iso={d["isotropic"]} ref={rv}')
        for r in rows:
            s = f'  {r["Lx"]:4d}x{r["Ly"]:<4d} M={r["M"]:9d} cross {r["p_cross"]:.7f}({r["s_cross"]*1e7:5.0f})'
            if rv is not None:
                s += f' d={(r["p_cross"]-rv)/r["s_cross"]:+6.1f}s'
            if 'p_re' in r:
                s += f'  Re {r["p_re"]:.7f}({r["s_re"]*1e7:5.0f})'
                if rv is not None:
                    s += f' d={(r["p_re"]-rv)/r["s_re"]:+6.1f}s'
            if 'cost_cross' in r:
                s += f'  cost x {r["cost_cross"]:.2e}'
                if 'cost_re' in r:
                    s += f' e {r["cost_re"]:.2e}'
            print(s)
        for k in sorted(rec):
            if k.startswith('fit_'):
                pcf, er, a, om, chi = rec[k]
                s = f'  {k:20s} p_c={pcf:.8f}({er*1e8:5.0f}) a={a:+.3e} omega={om:.2f} chi2/dof={chi:.2f}'
                if rv is not None:
                    s += f'  dev={(pcf-rv):+.2e} = {(pcf-rv)/er:+.1f}s'
                print(s)
    json.dump(out, open(os.path.join(rdir, '..', os.path.basename(rdir.rstrip('/')) + '_report.json'), 'w'),
              indent=1, default=float)


if __name__ == '__main__':
    main()
