#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
py="${PYTHON:-python3}"
"$py" verify_inputs.py "$@"
"$py" inputs/external/age_external/validate.py
"$py" inputs/external/age_external/check_regions.py
"$py" inputs/external/age_external/sc/sorted_cells.py
"$py" intervention_followup.py
"$py" checks/analyze.py
"$py" checks/pair_sensitivity.py
"$py" checks/figures.py
mkdir -p art
"$py" tables_and_figures.py
"$py" thompson_age_sensitivity.py
"$py" overlap_audit.py
