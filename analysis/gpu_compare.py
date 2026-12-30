"""Compare GPU pilot (nz_gpu on A100) with single-core nz runs on the same configurations.

For each configuration: p_cross on GPU and CPU, deviation from the reference,
per-sample statistical cost sigma*sqrt(M) on both (must agree: same estimator),
and the speed ratio GPU samples/s : CPU samples/s per core = CPU-core equivalents.

usage: python analysis/gpu_compare.py GPU_DIR CPU_DIR CPU_SECONDS
"""
import glob
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(__file__))
from estimators import p_cross  # noqa: E402
from wrap import Hist  # noqa: E402

gdir, cdir, csec = sys.argv[1], sys.argv[2], float(sys.argv[3])
ref = json.load(open('reference/archimedean.json'))
perf = {}
for line in open(os.path.join(gdir, 'perf.txt')):
    if line.startswith('PERF'):
        kv = dict(x.split('=', 1) for x in line.split()[1:])
        perf[(os.path.basename(kv['cell'])[:-4], kv['mode'], kv['Lx'], kv['Ly'], kv['threads'])] = kv

print(f"{'config':44s} {'GPU p':>16s} {'CPU p':>16s} {'ref':>10s} {'dGPU':>6s} {'dGPU-CPU':>8s}"
      f" {'sd1 GPU/CPU':>11s} {'GPU smp/s':>10s} {'CPU smp/s':>10s} {'cores':>6s}")
rows = []
for f in sorted(glob.glob(os.path.join(gdir, '*__*__*.txt'))):
    name = os.path.basename(f)[:-4]
    m = re.match(r'(.+)__(site|bond)__(\d+)x(\d+)(_T(\d+))?$', name)
    if not m:
        continue
    tag, mode, Lx, Ly, _, T = m.groups()
    Hg = Hist(f)
    pg, sg = p_cross(Hg)
    kv = next((v for k, v in perf.items() if k[:4] == (tag, mode, Lx, Ly) and (T is None or k[4] == T)), None)
    gps = float(kv['samples_per_s']) if kv else float('nan')
    thr = kv['threads'] if kv else '?'
    cf = os.path.join(cdir, f'{tag}__{mode}__{Lx}x{Ly}.txt')
    if os.path.exists(cf):
        Hc = Hist(cf)
        pc, sc = p_cross(Hc)
        cps = Hc.M / csec
        sd_ratio = (sg * Hg.M ** .5) / (sc * Hc.M ** .5)
    else:
        pc = sc = cps = sd_ratio = float('nan')
    r = ref.get(tag, {}).get(mode)
    if r is None and tag in ('01__eu_4n_1', '01__eu_6a_1'):
        r = 0.5
    dg = (pg - r) / sg if r is not None else float('nan')
    dgc = (pg - pc) / (sg ** 2 + sc ** 2) ** .5
    label = f'{tag} {mode} {Lx}x{Ly}' + (f' T={thr}' if T else '')
    print(f'{label:44s} {pg:.7f}({sg*1e7:5.0f}) {pc:.7f}({sc*1e7:5.0f}) {r if r is not None else float("nan"):10.7f}'
          f' {dg:+6.1f} {dgc:+8.1f} {sd_ratio:11.2f} {gps:10.3g} {cps:10.3g} {gps/cps:6.0f}')
    rows.append(dict(tag=tag, mode=mode, Lx=int(Lx), Ly=int(Ly), threads=thr, T=T, p_gpu=pg, s_gpu=sg,
                     p_cpu=pc, s_cpu=sc, ref=r, gpu_sps=gps, cpu_sps=cps, cores=gps / cps, M_gpu=Hg.M))
json.dump(rows, open(os.path.join(gdir, 'compare.json'), 'w'), indent=1)
