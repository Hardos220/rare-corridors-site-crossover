# Site rare-corridor crossover

Public working archive for the proof-oriented site-percolation rare-corridor
problem on the honeycomb (`H`) and triangular matching (`T`) hosts.

The target constants satisfy

```text
?_H(p*) = ?_T(1 ? p*)
a* = 1 / ?_H(p*)
```

The primitive triangular transfer step carries the factor 3 when converted to
the macroscopic longitudinal unit. The T branch uses the site matching graph.

## What is included

- complete follow-up analysis source and tests;
- exact and interval certificate code, replay/check scripts, and C++ backends;
- Lean formalization source without generated `.lake` state;
- GPU/A100 generation and execution sources;
- all available `results/followup_a100` raw reports, archives, JSON outputs,
  binary checkpoints, and restart sweeps;
- corridor microstructure and stacking results;
- reports, research notes, paper drafts, and relevant geometry inputs.

Large numerical files are stored with Git LFS. Run `git lfs pull` after cloning.
The two omitted `*.pkl` files are generated compiler caches and are listed in
`DATA_POLICY.md`. The separate `EX12797` project is excluded.

## Current evidence status

The repository records the accepted H595/T405 baseline and later H596
candidates. The strict baseline interval is approximately
`p* ? (0.585053, 0.601971)` and `a* ? (3.665644514600, 4.220116245781)`.
These are proof-oriented finite-box/strip bounds documented in the reports;
they do not close the infinite-plane sign separation for the crossover.
Numerical navigation near `p* ? 0.5923`, `a* ? 3.76` is Level D/E evidence.

## Start here

1. Read `AGENTS.md` and `reports/site_crossover_certificate.md`.
2. Inspect `reports/rare_corridors_interval_narrowing_handoff_ru.md`.
3. Run the lightweight checks:

```bash
python -m unittest discover -s analysis -p test_followup.py
python -m unittest discover -s analysis -p test_site_certify.py
python -m unittest discover -s analysis -p test_algorithm_upgrades.py
```

4. Use exact rational inputs for new certificates and write new outputs under
   a new result path.

## Reproducibility

Python packages, a C/CUDA compiler, Lean/Mathlib, and a scheduler for long
runs remain external software prerequisites. The repository contains the
inputs and saved numerical evidence that can be reused to continue the work.
