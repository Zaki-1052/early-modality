#!/bin/bash
# hpc/scripts/submit_reruns.sh
# Phase 2: merge P12 ChIP/RNA bigwigs, then rerun the 3 computeMatrix jobs
# that used late-timepoint tracks (04a, 04b, 04c).
# Also reruns 05b (the 1 kb tiling fix).
# 04d is not rerun — it used P12 methylation only.
#
# Usage: bash /expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/scripts/submit_reruns.sh

set -euo pipefail

HPC="/expanse/lustre/projects/csd940/zalibhai/early-modality/hpc"
S="${HPC}/scripts"
mkdir -p "${HPC}/logs" "${HPC}/outputs/p12_merged"

J06=$(sbatch --parsable "${S}/06_merge_p12_chip_rna.sb")
J04A=$(sbatch --parsable --dependency=afterok:${J06} "${S}/04a_computematrix_meth_reg.sb")
J04B=$(sbatch --parsable --dependency=afterok:${J06} "${S}/04b_computematrix_rna_enhancer.sb")
J04C=$(sbatch --parsable --dependency=afterok:${J06} "${S}/04c_computematrix_k4me3_prom.sb")
J05B=$(sbatch --parsable "${S}/05b_tile_1kb_bins.sb")

echo "06  P12 merges           ${J06}"
echo "04a item 6 matrix        ${J04A}  after ${J06}"
echo "04b item 7 matrix        ${J04B}  after ${J06}"
echo "04c item 8 matrix        ${J04C}  after ${J06}"
echo "05b CG 1 kb windows      ${J05B}"
echo ""
echo "Status: sacct -j ${J06},${J04A},${J04B},${J04C},${J05B} --format=JobID,JobName%30,State,ExitCode,Elapsed,MaxRSS"
