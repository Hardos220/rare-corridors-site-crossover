#!/usr/bin/env bash
# Collect only these follow-up jobs; leave the server copies intact.
set -euo pipefail
export PATH="$HOME/.local/bin:$PATH"
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
output="$root/results/followup_a100"
pending=()
for id in "$@"; do
    [[ $id =~ ^[0-9]+$ ]]
    target="$output/$id"
    if [ ! -e "$target/verified" ] && [ ! -e "$target/checkpoints-saved" ]; then
        pending+=("$id")
    fi
done
[ "${#pending[@]}" -gt 0 ] || exit 0

agent=percy
q() { gpuq --agent "$agent" "$@"; }
verify_archive() {
    local entries manifest expected actual
    entries=$(tar -tf "$1") && manifest=$(tar -xOf "$1" manifest.txt) &&
        expected=$(awk '{print "blocks/" $2 ".tgz"}' <<< "$manifest" | sort) &&
        actual=$(grep -E '^blocks/.+\.tgz$' <<< "$entries" | sort) &&
        [ -n "$expected" ] && [ "$expected" = "$actual" ]
}

verify_result() {
    if [[ $1 == */cylinder.json ]]; then
        python3 -c 'import json,sys; d=json.load(open(sys.argv[1])); sys.exit(not d.get("widths"))' "$1"
    else
        verify_archive "$1"
    fi
}

status=$(q status --hours 168)
for id in "${pending[@]}"; do
    pattern="#${id}[[:space:]]+(COMPLETED|FAILED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL)[[:space:]]"
    pattern+=".*[[:space:]](percy[[:space:]]+perc-(fu|cylinder|window|log)-|maksim:percolation-(domains[[:space:]]+perc-fu-|cylinder[[:space:]]+perc-(cylinder|window)-))"
    line=$(grep -E "$pattern" <<< "$status") || continue
    target="$output/$id"
    case "$line" in
        *" maksim:percolation-domains "*) agent=maksim:percolation-domains ;;
        *" maksim:percolation-cylinder "*) agent=maksim:percolation-cylinder ;;
        *) agent=percy ;;
    esac
    artifact=out/A_results.tar
    if [[ $line == *perc-cylinder-* ]]; then
        artifact=out/cylinder.json
    fi
    archive="$target/$artifact"
    if [[ $line == *" COMPLETED "* ]]; then
        mkdir -p "$target"
        if { [ -s "$archive" ] && verify_result "$archive"; } ||
           { q pull "$id" -p "$artifact" -d "$target" && verify_result "$archive"; }; then
            touch "$target/verified"
            echo "$id: saved and verified $archive"
        else
            echo "$id: could not verify result; will retry" >&2
        fi
    elif [[ $artifact == out/A_results.tar ]]; then
        mkdir -p "$target"
        if q pull "$id" -p out/manifest.txt -p out/blocks -d "$target"; then
            touch "$target/checkpoints-saved"
            echo "$id: copied available checkpoints"
        fi
    else
        mkdir -p "$target"
        if q pull "$id" -p "$artifact" -d "$target" && verify_result "$archive"; then
            touch "$target/checkpoints-saved"
            echo "$id: copied available width checkpoints"
        fi
    fi
done
