#!/usr/bin/env bash
# timecourse/run_timecourse_sections.sh
# Run P12-vs-P60 timecourse visualization sections for a given genotype
#
# Usage:
#   bash timecourse/run_timecourse_sections.sh <genotype> [section_ids...]
#
# Examples:
#   bash timecourse/run_timecourse_sections.sh mut
#   bash timecourse/run_timecourse_sections.sh mut 02 04 05
#   bash timecourse/run_timecourse_sections.sh ctrl 02 03
#
# Section 22 must run before 08 (08 reads 22's output table).
# The default order enforces this.

set -euo pipefail
cd "$(dirname "$0")/.."

GENOTYPE="${1:?Usage: $0 <genotype> [section_ids...]}"
shift

if [[ "$GENOTYPE" != "ctrl" && "$GENOTYPE" != "mut" ]]; then
  echo "Error: genotype must be 'ctrl' or 'mut', got '$GENOTYPE'" >&2
  exit 1
fi

OUTPUT_BASE="timecourse/outputs_CG_${GENOTYPE}_timecourse"
if [[ ! -d "$OUTPUT_BASE" ]]; then
  echo "Error: output directory not found: $OUTPUT_BASE" >&2
  echo "Is the $GENOTYPE timecourse run complete?" >&2
  exit 1
fi

ALL_SECTIONS=(
  section_64_global_methylation_levels
  section_02_correlation
  section_03_dmr_statistics
  section_04_volcano_plots
  section_05_coordinated_changes
  section_06_top_genes
  section_07_effect_size
  section_22_demethylation_ratio
  section_08_enrichment
  section_09_summary
)

# If section IDs given, filter to those; otherwise run all
if [[ $# -gt 0 ]]; then
  selected=()
  for id in "$@"; do
    found=0
    for sec in "${ALL_SECTIONS[@]}"; do
      sec_id="${sec#section_}"
      sec_id="${sec_id%%_*}"
      if [[ "$sec_id" == "$id" ]]; then
        selected+=("$sec")
        found=1
      fi
    done
    if [[ $found -eq 0 ]]; then
      echo "Error: unknown section ID '$id'" >&2
      echo "Available: ${ALL_SECTIONS[*]}" >&2
      exit 1
    fi
  done
else
  selected=("${ALL_SECTIONS[@]}")
fi

mkdir -p timecourse/logs

echo "========================================"
echo "Timecourse visualization: $GENOTYPE"
echo "Sections: ${selected[*]}"
echo "========================================"
echo ""

failed=()
for sec in "${selected[@]}"; do
  script="timecourse/scripts/${sec}.R"
  log="timecourse/logs/${sec}_${GENOTYPE}.txt"
  echo "--- Running $sec ($GENOTYPE) ---"
  if Rscript "$script" "$GENOTYPE" 2>&1 | tee "$log"; then
    echo "--- $sec complete ---"
  else
    echo "*** $sec FAILED ***" >&2
    failed+=("$sec")
  fi
  echo ""
done

echo "========================================"
if [[ ${#failed[@]} -gt 0 ]]; then
  echo "FAILURES (${#failed[@]}):"
  for f in "${failed[@]}"; do
    echo "  $f"
  done
  exit 1
else
  echo "All ${#selected[@]} sections completed successfully."
  echo "Plots: timecourse/plots/$GENOTYPE/visualizations/"
  echo "Tables: timecourse/plots/$GENOTYPE/visualizations/tables/"
fi
