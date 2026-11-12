#!/usr/bin/env bash
# run_viz_sections.sh
# Run the ported visualization sections on early-modality Results.
#
# Usage:
#   bash run_viz_sections.sh              # every section below, in order
#   bash run_viz_sections.sh 11 89 90     # only these section IDs
#
# A section ID is the text between "section_" and the next "_" in the script
# name (e.g. 01b, 10f, 22, 66e, 85b). Selected sections run in the order of the
# SECTIONS list, not the order given. An unknown ID stops the script before any
# section runs. A selected section reads the current outputs of sections it
# depends on (08, 11, 27 and 30 read section 22's table; 91 reads section 29's table;
# 79 reads the tables of sections 64 and 05). 14p12 reads data/k119ub_p12_limma_gb.tsv,
# which scripts/k119ub_p12_limma.R writes; run that script first.

set -euo pipefail

cd "$(dirname "$0")"
mkdir -p logs

ALL_SECTIONS=(
  section_01_qc_overview
  section_01b_upstream_qc_metrics
  section_64_global_methylation_levels
  section_02_correlation
  section_03_dmr_statistics
  section_04_volcano_plots
  section_05_coordinated_changes
  section_06_top_genes
  section_07_effect_size
  section_43_cg_exploratory_analysis
  section_79_methylation_phenotype
  section_22_demethylation_ratio
  section_23_baseline_hmc_predictor
  section_27_methylation_hic_loop_anchor_integration
  section_47_ctcf_anchor_methylation_overlay
  section_08_enrichment
  section_09_summary
  section_10_chromatin_state
  section_10f_expanded_chip_heatmap
  section_11_mecp2_correlation
  section_14_h2ak119ub_correlation
  section_14p12_h2ak119ub_signal
  section_20_coordinated_rnaseq
  section_2128_quadrant_characterization
  section_29_ab_compartment_methylation_mapping
  section_30_polycomb_target_enrichment
  section_66_subcompartment_methylation
  section_66e_bivalent_methylation
  section_89_subcompartment_pc1_crossvalidation
  section_90_5hmc_subcompartment_gradient_mechanism
  section_91_compartment_shift_stoichiometry
  section_85_qc_pca_sex
  section_85b_bioqc_pca
  section_94_tet_slc_expression
)

# Select sections: all, or the ones whose ID matches an argument
SECTIONS=()
if [ $# -eq 0 ]; then
  SECTIONS=("${ALL_SECTIONS[@]}")
else
  for id in "$@"; do
    found=0
    for sec in "${ALL_SECTIONS[@]}"; do
      if [[ "${sec}" == "section_${id}_"* ]]; then found=1; fi
    done
    if [ "${found}" -eq 0 ]; then
      echo "Unknown section ID: ${id}" >&2
      exit 1
    fi
  done
  for sec in "${ALL_SECTIONS[@]}"; do
    for id in "$@"; do
      if [[ "${sec}" == "section_${id}_"* ]]; then SECTIONS+=("${sec}"); fi
    done
  done
fi

echo "Sections to run: ${SECTIONS[*]}"
echo ""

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
