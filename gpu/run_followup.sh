#!/usr/bin/env bash
# Run a saved follow-up manifest. The per-block archives are atomic restart checkpoints.
set -euo pipefail
manifest=${1:?manifest required}
out=${GPUQ_OUT:?submit through gpuq}
mkdir -p "$out/blocks"
cp "$manifest" "$out/manifest.txt"
nvidia-smi -L
nvcc=/usr/local/cuda/bin/nvcc
if grep -q '^single ' "$manifest"; then
    "$nvcc" -O3 -arch=sm_80 -std=c++17 -o nz_gpu nz_gpu.cu
fi
if grep -q '^pair ' "$manifest"; then
    "$nvcc" -O3 -arch=sm_80 -std=c++17 -o nz_pair_gpu nz_pair_gpu.cu
fi

total=$(wc -l < "$manifest")
i=0
while read -r kind name cell partner mode lx ly seconds seed; do
    i=$((i + 1))
    checkpoint="$out/blocks/$name.tgz"
    if [ -s "$checkpoint" ]; then
        echo "[$i/$total] $name already saved"
        continue
    fi
    scratch="$out/.work-$name"
    mkdir -p "$scratch"
    if [ "$kind" = "single" ]; then
        cmd=(./nz_gpu "cells/$cell.txt" "$mode" "$lx" "$ly" "$seconds" "$seed" "$scratch/hist.txt")
        expected=1
    elif [ "$kind" = "pair" ]; then
        cmd=(./nz_pair_gpu "cells/$cell.txt" "cells/$partner.txt" "$mode" "$lx" "$ly"
             0 "$seconds" "$seed" "$scratch/hist" 16)
        expected=32
    else
        echo "Unknown run type: $kind" >&2
        exit 1
    fi
    for attempt in 1 2 3; do
        echo "[$i/$total] $name (attempt $attempt)"
        if "${cmd[@]}"; then
            break
        else
            rc=$?
        fi
        if [ "$rc" -ne 3 ] || [ "$attempt" -eq 3 ]; then
            exit "$rc"
        fi
        sleep 90
    done
    (
        cd "$scratch"
        shopt -s nullglob
        files=(hist*.txt)
        [ "${#files[@]}" -eq "$expected" ]
        for file in "${files[@]}"; do
            grep -qE '^# .* samples [1-9][0-9]* seed ' "$file"
        done
        tar -czf "$checkpoint.tmp" -- "${files[@]}"
        mv "$checkpoint.tmp" "$checkpoint"
        rm -- "${files[@]}"
    )
    rmdir "$scratch"
done < "$manifest"

# Do not recompress the already gzip-compressed blocks in the delivery archive.
tar -cf "$out/A_results.tar.tmp" -C "$out" manifest.txt blocks
mv "$out/A_results.tar.tmp" "$out/A_results.tar"
echo "Saved $total blocks in A_results.tar"
