import Lake
open Lake DSL

package "rare_corridors" where
  version := v!"0.1.0"

require mathlib from git
  "https://github.com/leanprover-community/mathlib4.git" @ "v4.37.1"

lean_lib RareCorridors
