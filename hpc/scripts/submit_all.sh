#!/bin/bash
# hpc/scripts/submit_all.sh
# Submit the HPC batch with SLURM dependencies.
#   No dependency:  01, 02, 03, 05a
#   After 02:       04a, 04b, 04c
#   After 03:       04d
#   After 05a:      05b
# Usage (from any directory on Expanse): bash /expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/scripts/submit_all.sh
# One job only: sbatch /expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/scripts/<script>.sb

set -euo pipefail

HPC="/expanse/lustre/projects/csd940/zalibhai/early-modality/hpc"
S="${HPC}/scripts"
mkdir -p "${HPC}/logs" "${HPC}/outputs"

J01=$(sbatch --parsable "${S}/01_merge_k119ub_bigwigs.sb")
J02=$(sbatch --parsable "${S}/02_generate_regulatory_beds.sb")
J03=$(sbatch --parsable "${S}/03_extract_exon_starts.sb")
J05A=$(sbatch --parsable "${S}/05a_export_bedgraph_CG.sb")

J04A=$(sbatch --parsable --dependency=afterok:${J02} "${S}/04a_computematrix_meth_reg.sb")
J04B=$(sbatch --parsable --dependency=afterok:${J02} "${S}/04b_computematrix_rna_enhancer.sb")
J04C=$(sbatch --parsable --dependency=afterok:${J02} "${S}/04c_computematrix_k4me3_prom.sb")
J04D=$(sbatch --parsable --dependency=afterok:${J03} "${S}/04d_computematrix_meth_exon.sb")
J05B=$(sbatch --parsable --dependency=afterok:${J05A} "${S}/05b_tile_1kb_bins.sb")

echo "01  k119ub merge        ${J01}"
echo "02  regulatory BEDs     ${J02}"
echo "03  exon starts         ${J03}"
echo "05a CG export (counts)  ${J05A}"
echo "04a item 6 matrix       ${J04A}  after ${J02}"
echo "04b item 7 matrix       ${J04B}  after ${J02}"
echo "04c item 8 matrix       ${J04C}  after ${J02}"
echo "04d item 12 matrix      ${J04D}  after ${J03}"
echo "05b CG 1 kb windows     ${J05B}  after ${J05A}"
echo ""
echo "Status: sacct -j ${J01},${J02},${J03},${J05A},${J04A},${J04B},${J04C},${J04D},${J05B} --format=JobID,JobName%30,State,ExitCode,Elapsed,MaxRSS"
