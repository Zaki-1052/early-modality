#!/bin/bash
# hpc/scripts/submit_adult_percpg_pipeline.sh
# Generate per-CpG fraction bigWigs for adult methylation, then rerun computeMatrix.
#
# Chain: export bedGraphs → merge into per-CpG bigWigs → computeMatrix (04e, 04f)
#
# Usage:
#   rsync -avP ~/early-modality/ expanse:/expanse/lustre/projects/csd940/zalibhai/early-modality/ --exclude='.git' --exclude='Results' --exclude='plots'
#   ssh expanse "bash /expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/scripts/submit_adult_percpg_pipeline.sh"

set -euo pipefail

HPC="/expanse/lustre/projects/csd940/zalibhai/early-modality/hpc"
BW="/expanse/lustre/projects/csd940/zalibhai/early-modality/bw/scripts"
mkdir -p "${HPC}/logs" "${HPC}/outputs"

# Step 1: export adult bedGraphs (mc and hmc in parallel)
J_MC=$(sbatch  --parsable "${BW}/export_bedgraph_CG_adult.sb" mc)
J_HMC=$(sbatch --parsable "${BW}/export_bedgraph_CG_adult.sb" hmc)

# Step 2: merge into per-CpG bigWigs (4 jobs, each after its export)
J_MERGE_MC_CTRL=$(sbatch --parsable --dependency=afterok:${J_MC}  --job-name=merge_percpg_adult_mc_ctrl  "${BW}/merge_bedgraphs_percpg_CG_adult.sb" mc ctrl)
J_MERGE_MC_MUT=$(sbatch  --parsable --dependency=afterok:${J_MC}  --job-name=merge_percpg_adult_mc_mut   "${BW}/merge_bedgraphs_percpg_CG_adult.sb" mc mut)
J_MERGE_HMC_CTRL=$(sbatch --parsable --dependency=afterok:${J_HMC} --job-name=merge_percpg_adult_hmc_ctrl "${BW}/merge_bedgraphs_percpg_CG_adult.sb" hmc ctrl)
J_MERGE_HMC_MUT=$(sbatch  --parsable --dependency=afterok:${J_HMC} --job-name=merge_percpg_adult_hmc_mut  "${BW}/merge_bedgraphs_percpg_CG_adult.sb" hmc mut)

MERGE_DEPS="${J_MERGE_MC_CTRL}:${J_MERGE_MC_MUT}:${J_MERGE_HMC_CTRL}:${J_MERGE_HMC_MUT}"

# Step 3: rerun computeMatrix with per-CpG bigWigs (after all 4 merges)
J_04E=$(sbatch --parsable --dependency=afterok:${MERGE_DEPS} "${HPC}/scripts/04e_computematrix_meth_reg_adult.sb")
J_04F=$(sbatch --parsable --dependency=afterok:${MERGE_DEPS} "${HPC}/scripts/04f_computematrix_meth_exon_adult.sb")

ALL="${J_MC},${J_HMC},${J_MERGE_MC_CTRL},${J_MERGE_MC_MUT},${J_MERGE_HMC_CTRL},${J_MERGE_HMC_MUT},${J_04E},${J_04F}"

echo "export mc bedgraphs         ${J_MC}"
echo "export hmc bedgraphs        ${J_HMC}"
echo "merge mc ctrl               ${J_MERGE_MC_CTRL}   after ${J_MC}"
echo "merge mc mut                ${J_MERGE_MC_MUT}    after ${J_MC}"
echo "merge hmc ctrl              ${J_MERGE_HMC_CTRL}  after ${J_HMC}"
echo "merge hmc mut               ${J_MERGE_HMC_MUT}   after ${J_HMC}"
echo "04e regulatory matrix       ${J_04E}   after merges"
echo "04f exon matrix             ${J_04F}   after merges"
echo ""
echo "Status: sacct -j ${ALL} --format=JobID,JobName%30,State,ExitCode,Elapsed,MaxRSS"
