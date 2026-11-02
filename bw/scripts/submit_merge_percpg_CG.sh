#!/bin/bash
# evoC-run/scripts/submit_merge_percpg_CG.sh
#
# Submit the 4 per-CpG merge jobs (merge_bedgraphs_percpg_CG.sb):
# CG mc and hmc, each for ctrl and mut.
#
# Usage: bash scripts/submit_merge_percpg_CG.sh
# Run from: evoC-run/
# One job only: sbatch --job-name=merge_percpg_<mod>_<condition> scripts/merge_bedgraphs_percpg_CG.sb <mc|hmc> <ctrl|mut>

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
MERGE_SCRIPT="${SCRIPT_DIR}/merge_bedgraphs_percpg_CG.sb"

mkdir -p logs/bigwig

for MOD in mc hmc; do
    for CONDITION in ctrl mut; do
        JOB_NAME="merge_percpg_${MOD}_${CONDITION}"
        JID=$(sbatch --parsable --job-name="$JOB_NAME" "$MERGE_SCRIPT" "$MOD" "$CONDITION")
        echo "Submitted ${JOB_NAME}: ${JID}"
    done
done

echo ""
echo "Monitor: squeue -u \$USER"
