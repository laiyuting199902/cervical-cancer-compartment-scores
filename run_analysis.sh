#!/usr/bin/env bash
# Produce analysis tables without requiring the two pre-rendered figures.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$root"
data="${1:-${MTOR_DATA_ROOT:-}}"
if [[ ! -d "$data" ]]; then
    echo "Usage: bash run_analysis.sh /path/to/prepared_inputs" >&2
    exit 2
fi
export MTOR_DATA_ROOT="$data" MTOR_R10_DIR="$root" MTOR_R9_DIR="$root" MTOR_R8_DIR="$root"
mkdir -p results logs cache
for script in scripts/0[1-4]_*.R; do
    label="$(basename "$script" .R)"
    echo "Running $label"
    Rscript "$script" >"logs/$label.log" 2>&1 || {
        echo "See logs/$label.log for details." >&2
        exit 1
    }
done
