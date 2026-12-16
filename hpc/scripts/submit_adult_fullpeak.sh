#!/bin/bash
# hpc/scripts/submit_adult_fullpeak.sh
# Submit the adult regulatory, adult exon, and fullpeak DMR jobs.
#   No dependency:  02b, 04f, 07
#   After 02b:      04e
#
# Run from Expanse after rsync:
#   rsync -avP ~/early-modality/hpc/ expanse:/expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/
#   rsync -avP ~/early-modality/data/fullpeak/ expanse:/expanse/lustre/projects/csd940/zalibhai/early-modality/data/fullpeak/
#   ssh expanse "bash /expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/scripts/submit_adult_fullpeak.sh"

set -euo pipefail

HPC="/expanse/lustre/projects/csd940/zalibhai/early-modality/hpc"
S="${HPC}/scripts"
mkdir -p "${HPC}/logs" "${HPC}/outputs"

J02B=$(sbatch --parsable "${S}/02b_generate_regulatory_beds_adult.sb")
J04E=$(sbatch --parsable --dependency=afterok:${J02B} "${S}/04e_computematrix_meth_reg_adult.sb")
J04F=$(sbatch --parsable "${S}/04f_computematrix_meth_exon_adult.sb")
J07=$(sbatch  --parsable "${S}/07_modality_dmr_fullpeak.sb")

echo "02b regulatory BEDs (adult)      ${J02B}"
echo "04e item 6 matrix (adult)        ${J04E}  after ${J02B}"
echo "04f item 12 exon matrix (adult)  ${J04F}"
echo "07  fullpeak DMR (12 BEDs)       ${J07}"
echo ""
echo "Status: sacct -j ${J02B},${J04E},${J04F},${J07} --format=JobID,JobName%30,State,ExitCode,Elapsed,MaxRSS"
