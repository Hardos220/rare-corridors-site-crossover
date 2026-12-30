#!/usr/bin/env bash
# Generate just the cells needed in this shard, then reuse the checkpointed GPU runner.
set -euo pipefail
manifest=${1:?manifest required}
python -u run/make_log_corridors.py cells "$manifest"
bash run_followup.sh "$manifest"
