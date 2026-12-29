#!/usr/bin/env bash
# Run supplementary checks after generating the study tables.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$root"
data="${1:-${MTOR_DATA_ROOT:-}}"
if [[ ! -d "$data" || ! -f results/04_tcga_cesc_scores_and_clinical.tsv ]]; then
    echo "Supply the prepared data path and generate the production tables first." >&2
    exit 2
fi
export MTOR_DATA_ROOT="$data" MTOR_R10_DIR="$root" MTOR_R9_DIR="$root" MTOR_R8_DIR="$root"
mkdir -p logs
for script in independent_validation/iv*.R; do
    label="$(basename "$script" .R)"
    echo "Checking $label"
    Rscript --vanilla "$script" >"logs/$label.log" 2>&1 || {
        echo "See logs/$label.log for details." >&2
        exit 1
    }
done
