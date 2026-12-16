#!/bin/bash
# bw/scripts/submit_merge_percpg_CG_adult.sh
#
# Submit the 4 per-CpG merge jobs for adult samples.
# Produces: .../exports/bigwig/merged_percpg_adult/CG_{mc,hmc}_{ctrl,mut}.bw
#
# Prerequisites: adult bedGraphs must exist at
#   .../exports/bedgraph/{mc,hmc}/evoC-Bap1-{ctrl,mut}-{M,F}{,-B2}.genome.{mc,hmc}_bedgraph.bdg.gz
# If they don't, re-run the bedgraph export first (exports all samples from the zarr).
#
# Usage: bash /expanse/lustre/projects/csd940/zalibhai/early-modality/bw/scripts/submit_merge_percpg_CG_adult.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
MERGE_SCRIPT="${SCRIPT_DIR}/merge_bedgraphs_percpg_CG_adult.sb"

mkdir -p /expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/logs

for MOD in mc hmc; do
    for CONDITION in ctrl mut; do
        JOB_NAME="merge_percpg_adult_${MOD}_${CONDITION}"
        JID=$(sbatch --parsable --job-name="$JOB_NAME" "$MERGE_SCRIPT" "$MOD" "$CONDITION")
        echo "${JOB_NAME}: ${JID}"
    done
done

echo ""
echo "Monitor: squeue -u \$USER"
echo "Output: .../exports/bigwig/merged_percpg_adult/CG_{mc,hmc}_{ctrl,mut}.bw"
