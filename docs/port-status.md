# Port status: adult viz sections → P12 early-modality

Source of each script: `viz_sections/` (copied from `mariner_hi-c/biomodal/downstream/`). Details and decisions: `PLAN.md`.

## Ported (in `run_viz_sections.sh`)

33 sections. Run all with `bash run_viz_sections.sh`, or a subset by ID (for example `bash run_viz_sections.sh 30 64`).

| ID | Script | Notes |
|---|---|---|
| 01 | `section_01_qc_overview.R` | |
| 01b | `section_01b_upstream_qc_metrics.R` | New for P12 (upstream DUET QC metrics) |
| 64 | `section_64_global_methylation_levels.R` | No control–mutant pairing; Welch, rank-sum, lm with sex |
| 02 | `section_02_correlation.R` | |
| 03 | `section_03_dmr_statistics.R` | |
| 04 | `section_04_volcano_plots.R` | |
| 05 | `section_05_coordinated_changes.R` | |
| 06 | `section_06_top_genes.R` | |
| 07 | `section_07_effect_size.R` | |
| 43 | `section_43_cg_exploratory_analysis.R` | |
| 79 | `section_79_methylation_phenotype.R` | Panels A–E. Panel F (Tenm4 browser) is a separate config, see "Not finished" |
| 22 | `section_22_demethylation_ratio.R` | |
| 23 | `section_23_baseline_hmc_predictor.R` | Model A only (B/C not run) |
| 27 | `section_27_methylation_hic_loop_anchor_integration.R` | 27a, 27b, 27d (27c not run; 27e needs P12 shared-anchor tables) |
| 47 | `section_47_ctcf_anchor_methylation_overlay.R` | |
| 08 | `section_08_enrichment.R` | |
| 09 | `section_09_summary.R` | |
| 10 | `section_10_chromatin_state.R` | |
| 10f | `section_10f_expanded_chip_heatmap.R` | H2AK119ub/ATAC/H3K36 marks are late timepoint |
| 11 | `section_11_mecp2_correlation.R` | MeCP2 is late timepoint |
| 14 | `section_14_h2ak119ub_correlation.R` | H2AK119ub peaks are P51 |
| 14p12 | `section_14p12_h2ak119ub_signal.R` | New for P12: H2AK119ub signal from the P12 bigwigs. Reads `data/k119ub_p12_limma_gb.tsv`; run `scripts/preprocess_k119ub_p12_gene_signal.R`, then `scripts/k119ub_p12_limma.R`, first |
| 20 | `section_20_coordinated_rnaseq.R` | |
| 2128 | `section_2128_quadrant_characterization.R` | New script merging adult 21 and 28; the old 21 and 28 files are unchanged |
| 29 | `section_29_ab_compartment_methylation_mapping.R` | |
| 30 | `section_30_polycomb_target_enrichment.R` | |
| 66 | `section_66_subcompartment_methylation.R` | |
| 66e | `section_66e_bivalent_methylation.R` | |
| 89 | `section_89_subcompartment_pc1_crossvalidation.R` | |
| 90 | `section_90_5hmc_subcompartment_gradient_mechanism.R` | |
| 91 | `section_91_compartment_shift_stoichiometry.R` | |
| 85 | `section_85_qc_pca_sex.R` | |
| 85b | `section_85b_bioqc_pca.R` | |

## Not finished

- **79 panel F** (`viz_sections/browser_configs/79f_tenm4_methylation.yaml`): renders, but the merged bigwigs are 10 bp bin means, so the track values are not per-CpG fractions. Handoff: `docs/handoff-panel-f-bigwigs.md`.
- **P12 H2AK119ub**: section 14p12 is ported. Not done: the section 18 port (handoff: `docs/handoff-section-18-port.md`), the 10f K119ub mark (needs P12 peaks), 23 models B/C. Handoff: `docs/handoff-k119ub.md`; progress in `PLAN.md`, "P12 H2AK119ub bigwigs (open)".

## Still to port (portable now)

| ID | Script | Notes |
|---|---|---|
| 46 | `section_46_genome_browser_loci.R` | Next in order. Uses the merged tracks in `/Users/zakiralibhai/Documents/young-bws/` (per-sample tracks not kept) |
| 61a/b | `section_61_stoichiometry_mechanism.R` | Split the P12-portable panels into their own script |
| 74b–d | `section_74_geneset_overlap_methylation.R` | Split |
| 78a–c | `section_78_stoichiometry_broad_neuronal.R` | Split. 78d (TET-KO, external) excluded |
| 80 A/C/D | `section_80_k119ub_chromatin_geography.R` | Split |
| 81 A/C | `section_81_tet_mechanism.R` | Split |

## Skipped by your choice

- **36** permutation domains: skipped for now (long runtime). `PLAN.md`, "TODO: permutation tests (section 36)".
- **45** Field chr8 comparison: skipped ("we figured it out elsewhere").
- External datasets: 61f, 78d (TET-KO, GSE166423) excluded.

## Not ported: adult-specific (`PLAN.md` D2)

24, 26, 28 (folded into 2128), 42, 75, 77, 81/82/86/87 as written, 83, 84, 88, 92, 93, `poster_syt1_crop.R`, `compare_shallow_vs_deep.R`, the Expanse runners (`run_all_sections.sb`, `run_browser.sb`, `run_permutation.sb`).

## Not ported: needs P12 data that does not exist yet (`PLAN.md` D3)

| Missing P12 data | Sections |
|---|---|
| H2AK119ub peaks (the P12 gene signal exists: `data/k119ub_p12_limma_{gb,pr,body}.tsv`) | 17, 18, 23 B/C, 25, 48, 59, 61h–k, 67, 71, 72, 73, 76, 49 (K119ub arm) |
| MeCP2 mut-vs-ctrl DiffBind + bigwigs | 11 (P12 version), 15, 16, 31, 56–58, 59–63, 65, 67–71 |
| ATAC peaks / differential / bigwigs | 12, 13, 15, 16, 35 A/B, 73 |
| H3K27ac mutant peaks | 19, 49 (K27ac arm) |
| DiffBind for ATAC/K27ac/K27me3/K119ub | 33, 34, 37 (parts), 76 |
| H3K36me2 / H3K36me3 | 38, 39, 40, 41 |
| CHG/CHH DMRs and bigwigs | 32, 51, 53, 57, 58 |
| Allele-specific methylation outputs | 44 |
| HOMER on P12 DMR BEDs | 50, 49 (methylation arm) |
| Sub-gene-feature modality run | 52 |
| Early TAD methylation signal | 54, 55 |
| Early shared-anchor tables | 27e |
| P12 RNA-seq bigwigs | 46 RNA track, 79F RNA track |
