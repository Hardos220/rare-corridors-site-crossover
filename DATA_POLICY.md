# Data policy

## Included

`results/followup_a100/` contains all available follow-up numerical reports,
raw A100 archives, quotient JSON files, restart sweeps, and binary replay data.
These files are retained because they can accelerate replay, auditing, and
continuation of the crossover bounds. Git LFS is required for them.

## Omitted generated state

Two `*.pkl` files under the original `results/followup_a100` tree are compiler
caches (`*.compile.pkl`). They are reproducible from the included source and
would add about 5 GB without adding numerical evidence. Lean `.lake` state is
also omitted and can be rebuilt from `formalization/rare_corridors`.

`EX12797` is a separate project and is not part of this repository. Original
k-uniform atlas/core result trees are outside the focused rare-corridor scope.
