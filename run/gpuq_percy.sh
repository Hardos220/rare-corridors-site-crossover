#!/usr/bin/env bash
# Submit and inspect this project's A100 jobs under the percy identity.
export PATH="$HOME/.local/bin:$PATH"
exec gpuq --agent percy "$@"
