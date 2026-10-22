#!/bin/bash
#SBATCH --job-name=fanout_bw
#SBATCH --output=logs/bigwig/fanout_%j.out
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --account=csd940

SCRIPT_DIR="$1"
BW_SCRIPT="${SCRIPT_DIR}/bedgraph_to_bigwig_single.sb"
BDG_DIR="/expanse/lustre/projects/csd940/zalibhai/biomodal/evoC-run/exports/bedgraph"

COUNT=0

for MOD in mc hmc; do
    for BDG in "${BDG_DIR}/${MOD}"/*.bdg.gz; do
        [[ -f "$BDG" ]] || continue

        SAMPLE=$(basename "$BDG" .bdg.gz)
        JOB_NAME="bw_${MOD}_${SAMPLE}"

        echo "Submitting: ${MOD} ${SAMPLE}"
        sbatch --job-name="$JOB_NAME" "$BW_SCRIPT" "$BDG"

        COUNT=$((COUNT + 1))
    done
done

echo ""
echo "Submitted ${COUNT} bigwig conversion jobs"
