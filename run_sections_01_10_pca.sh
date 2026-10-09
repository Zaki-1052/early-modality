#!/usr/bin/env bash
# run_sections_01_10_pca.sh
# Run visualization sections 01-10 plus PCA (85 + 85b) on early-modality Results.
# Execute from the early-modality/ directory.

set -euo pipefail

cd "$(dirname "$0")"
mkdir -p logs

SECTIONS=(
  section_01_qc_overview
  section_02_correlation
  section_03_dmr_statistics
  section_04_volcano_plots
  section_05_coordinated_changes
  section_06_top_genes
  section_07_effect_size
  section_08_enrichment
  section_09_summary
  section_10_chromatin_state
  section_10f_expanded_chip_heatmap
  section_11_mecp2_correlation
  section_14_h2ak119ub_correlation
  section_20_coordinated_rnaseq
  section_29_ab_compartment_methylation_mapping
  section_66_subcompartment_methylation
  section_89_subcompartment_pc1_crossvalidation
  section_90_5hmc_subcompartment_gradient_mechanism
  section_91_compartment_shift_stoichiometry
  section_85_qc_pca_sex
  section_85b_bioqc_pca
)

failed=()

for sec in "${SECTIONS[@]}"; do
  echo "========================================"
  echo "Running ${sec}..."
  echo "========================================"
  if Rscript "viz_sections/${sec}.R" 2>&1 | tee "logs/${sec}.txt"; then
    echo "${sec} OK"
  else
    echo "*** ${sec} FAILED ***"
    failed+=("${sec}")
  fi
  echo ""
done

echo "========================================"
if [ ${#failed[@]} -eq 0 ]; then
  echo "All sections completed successfully."
else
  echo "Failed sections: ${failed[*]}"
fi
echo "Logs in: logs/"
echo "Plots in: plots/visualizations/"
