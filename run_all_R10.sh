#!/usr/bin/env bash
# Run from a clean checkout with the prepared input tree as the first argument.
# The manuscript export is optional. See README_REPRODUCIBILITY.md.

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_ROOT="${1:-${MTOR_DATA_ROOT:-${MTOR_DATA_DOWNLOADS_DIR:-}}}"

if [[ -z "${DATA_ROOT}" || ! -d "${DATA_ROOT}" ]]; then
  echo "[FATAL] Usage: bash run_all_R10.sh /path/to/data_downloads (or set MTOR_DATA_ROOT)" >&2
  exit 2
fi

export MTOR_R10_DIR="${ROOT_DIR}"
export MTOR_R9_DIR="${ROOT_DIR}"
export MTOR_R8_DIR="${ROOT_DIR}"
export MTOR_DATA_ROOT="${DATA_ROOT}"
mkdir -p "${ROOT_DIR}/results" "${ROOT_DIR}/logs" "${ROOT_DIR}/figures/qa" "${ROOT_DIR}/cache" \
         "${ROOT_DIR}/submission_Human_Genomics/Figures" \
         "${ROOT_DIR}/submission_Human_Genomics/Graphical_Abstract" \
         "${ROOT_DIR}/submission_Human_Genomics/Additional_files"

echo "[R10] Starting Human Genomics R10 end-to-end production pipeline..."
echo "[R10] Project root : ${ROOT_DIR}"
echo "[R10] Data root    : ${DATA_ROOT}"

python3 "${ROOT_DIR}/verify_package_integrity_R10.py" --mode code-archive --root "${ROOT_DIR}"

echo "[R10 1/7] Running 01_perturbation_and_compartment_discovery_R10.R ..."
Rscript "${ROOT_DIR}/scripts/01_perturbation_and_compartment_discovery_R10.R" \
  > "${ROOT_DIR}/logs/01_perturbation_and_compartment_discovery_R10.log" 2>&1

echo "[R10 2/7] Running 02_scrna_umaps_spatial_and_cna_R10.R ..."
Rscript "${ROOT_DIR}/scripts/02_scrna_umaps_spatial_and_cna_R10.R" \
  > "${ROOT_DIR}/logs/02_scrna_umaps_spatial_and_cna_R10.log" 2>&1

echo "[R10 3/7] Running 03_ccrt_longitudinal_remodeling_R10.R ..."
Rscript "${ROOT_DIR}/scripts/03_ccrt_longitudinal_remodeling_R10.R" \
  > "${ROOT_DIR}/logs/03_ccrt_longitudinal_remodeling_R10.log" 2>&1

echo "[R10 4/7] Running 04_clinical_endpoints_and_myeloid_benchmarks_R10.R ..."
Rscript "${ROOT_DIR}/scripts/04_clinical_endpoints_and_myeloid_benchmarks_R10.R" \
  > "${ROOT_DIR}/logs/04_clinical_endpoints_and_myeloid_benchmarks_R10.log" 2>&1

echo "[R10 5/7] Running 05_draw_publication_figures_R10.py (with shuffle-invariance check) ..."
python3 "${ROOT_DIR}/scripts/05_draw_publication_figures_R10.py" \
  "${ROOT_DIR}/results" "${ROOT_DIR}/figures" "${ROOT_DIR}" --verify-shuffle-invariance \
  > "${ROOT_DIR}/logs/05_draw_publication_figures_R10.log" 2>&1

echo "[R10 6/7] Running 06_build_human_genomics_submission_R10.R ..."
Rscript "${ROOT_DIR}/scripts/06_build_human_genomics_submission_R10.R" \
  > "${ROOT_DIR}/logs/06_build_human_genomics_submission_R10.log" 2>&1

echo "[R10 7/7] Running 07_export_native_ooxml_docx_R10.py (builds DOCX when .md sources are present) ..."
python3 "${ROOT_DIR}/scripts/07_export_native_ooxml_docx_R10.py" \
  > "${ROOT_DIR}/logs/07_export_native_ooxml_docx_R10.log" 2>&1

echo "[R10 QA] Running post-production integrity verification ..."
python3 "${ROOT_DIR}/verify_package_integrity_R10.py" --mode post-production --root "${ROOT_DIR}" \
  > "${ROOT_DIR}/logs/verify_post_production_R10.log" 2>&1
cat "${ROOT_DIR}/logs/verify_post_production_R10.log"

echo "[R10 COMPLETE] Pipeline finished with zero errors."
