#!/bin/bash
# evoC-run/scripts/submit_export_bigwig_CG.sh
#
# Submit the full CG export + bigwig + merge pipeline:
#   1. Two parallel export jobs (mC and hmC)
#   2. Per-sample bigwig conversions, each depending on its export job
#   3. Merge bigwigs into ctrl/mut group means (after all conversions)
#
# Usage: bash scripts/submit_export_bigwig_CG.sh
# Run from: evoC-run/

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
EXPORT_SCRIPT="${SCRIPT_DIR}/export_bedgraph_CG.sb"
BW_SCRIPT="${SCRIPT_DIR}/bedgraph_to_bigwig_single.sb"

BDG_DIR="/expanse/lustre/projects/csd940/zalibhai/biomodal/evoC-run/exports/bedgraph"

mkdir -p logs logs/bigwig

# =========================================
# Step 1: Submit parallel export jobs
# =========================================
echo "Submitting mC export..."
MC_JOB=$(sbatch --parsable --job-name=export_mc "$EXPORT_SCRIPT" mc)
echo "  Job ID: ${MC_JOB}"

echo "Submitting hmC export..."
HMC_JOB=$(sbatch --parsable --job-name=export_hmc "$EXPORT_SCRIPT" hmc)
echo "  Job ID: ${HMC_JOB}"

echo ""
echo "Export jobs submitted. BigWig jobs will be submitted after exports complete."
echo ""

# =========================================
# Step 2: Submit bigwig jobs with dependencies
# =========================================
# We need to wait for the exports to know which .bdg.gz files exist.
# Submit a lightweight "fan-out" job that depends on both exports,
# then submits the individual bigwig conversions.

FANOUT_SCRIPT=$(mktemp "${SCRIPT_DIR}/fanout_XXXXXX.sh")
cat > "$FANOUT_SCRIPT" << 'FANOUT_EOF'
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
MERGE_SCRIPT="${SCRIPT_DIR}/merge_bigwigs_CG.sb"
BDG_DIR="/expanse/lustre/projects/csd940/zalibhai/biomodal/evoC-run/exports/bedgraph"

COUNT=0
BW_JOBS=""

for MOD in mc hmc; do
    for BDG in "${BDG_DIR}/${MOD}"/*.bdg.gz; do
        [[ -f "$BDG" ]] || continue

        SAMPLE=$(basename "$BDG" .bdg.gz)
        JOB_NAME="bw_${MOD}_${SAMPLE}"

        echo "Submitting: ${MOD} ${SAMPLE}"
        JID=$(sbatch --parsable --job-name="$JOB_NAME" "$BW_SCRIPT" "$BDG")
        echo "  Job ID: ${JID}"

        if [[ -n "$BW_JOBS" ]]; then
            BW_JOBS="${BW_JOBS}:${JID}"
        else
            BW_JOBS="${JID}"
        fi

        COUNT=$((COUNT + 1))
    done
done

echo ""
echo "Submitted ${COUNT} bigwig conversion jobs"
echo ""

echo "Submitting merge job (depends on all bigwig conversions)..."
MERGE_JOB=$(sbatch --parsable --dependency=afterok:${BW_JOBS} "$MERGE_SCRIPT")
echo "  Merge Job ID: ${MERGE_JOB}"
FANOUT_EOF

echo "Submitting fan-out job (depends on both exports)..."
FANOUT_JOB=$(sbatch --parsable --dependency=afterok:${MC_JOB}:${HMC_JOB} "$FANOUT_SCRIPT" "$SCRIPT_DIR")
echo "  Job ID: ${FANOUT_JOB}"

echo ""
echo "========================================="
echo "Pipeline submitted:"
echo "  Export mC:   ${MC_JOB}"
echo "  Export hmC:  ${HMC_JOB}"
echo "  Fan-out:     ${FANOUT_JOB} (after exports)"
echo "  Merge:       submitted by fan-out (after all bigwigs)"
echo ""
echo "Monitor: squeue -u \$USER"
echo "========================================="
