# Plan: Timecourse HTML Walkthrough

## Context

The P12 vs P60 timecourse analysis is complete for both genotypes and the cross-genotype comparison. The user wants an HTML walkthrough to present to their PI. Two requirements:

1. **First half**: per-genotype sections (64, 02, 03, 04, 05, 06, 07, 22, 08) shown **side by side** for ctrl and mut, so the PI can compare within the same screen.
2. **Second half**: cross-genotype sections (90, 92, 93, 94, 95), focusing on the focal question (genes not gaining hmC in mutant) and the K119ub/MeCP2 results.

The format copies the CSS and components from `early_modality_walkthrough.html`. Plots load via relative `src` paths from the repo root.

## Structure

### File

`timecourse_walkthrough.html` at the repo root. One Write call.

### Sidebar groups

| Group label | Sections |
|---|---|
| OVERVIEW | Introduction, Global methylation (64) |
| SAMPLE QC | Correlation (02), Ratio heatmap + PCA (95) |
| DMR OVERVIEW | DMR statistics (03), Volcanos (04), Effect sizes (07) |
| COORDINATED CHANGES | Coordinated scatter (05), Top genes (06), Demethylation ratio (22) |
| ENRICHMENT | GO/KEGG (08) |
| CROSS-GENOTYPE | Overlap (90), GO/KEGG of classes (91) |
| FOCAL: hmC RISE | hmC rise lost in mutant (94) |
| CHROMATIN MARKS | K119ub (92), MeCP2 aging (93) |

### Side-by-side layout

For per-genotype plots, use a CSS grid or flex row with two `.plot-wrap` elements side by side. Add a `.side-by-side` container class:

```css
.side-by-side {
  display: grid;
  grid-template-columns: 1fr 1fr;
  gap: 1rem;
  margin: 1.25rem 0;
}
.side-by-side .plot-wrap { margin: 0; }
@media (max-width: 900px) {
  .side-by-side { grid-template-columns: 1fr; }
}
```

Each pair gets a label ("Control" / "Mutant") in the caption or as a small header above the plot.

### What to show per section (first half)

Each section gets: a method tag, stat tiles with key numbers from the summary, and the main plots side by side. Secondary panels go in collapsible details.

| Section | Main plots (side by side) | Collapsible |
|---|---|---|
| 64 | `64_global_methylation_levels.jpg` | 64a, 64b, 64c individual panels |
| 02 | `02a_mc_correlation_heatmap.jpg`, `02b_hmc_correlation_heatmap.jpg` | 02c correlation comparison |
| 03 | `03b_direction_comparison.jpg` | 03a, 03 composite |
| 04 | `04a_volcano_mc.jpg`, `04b_volcano_hmc.jpg` | 04 composite |
| 05 | `05a_mc_hmc_scatter.jpg` | 05b top coordinated, 05e locus plots |
| 06 | `06a_top_dmrs.jpg` | 06b Venn |
| 07 | `07_effect_size_distributions.jpg` | (none) |
| 22 | `22b_p12_vs_p60_ratio.jpg`, `22f_delta_ratio_by_chromatin_state.jpg` | 22a, 22c, 22d, 22e, 22g, 22h |
| 08 | `08_compare_sets_go_bp.jpg` | per-set plots, decile plots |

For section 03b specifically (the direction comparison the user called out), ctrl and mut go side by side in the main view, not collapsed.

### What to show (second half: cross-genotype)

Cross-genotype plots are single images (not side by side). Focus on what the user cares about.

| Section | Main plots | Collapsible |
|---|---|---|
| 95 | `95a_ratio_correlation_heatmap.jpg`, `95b_pca_pc1_pc2.jpg` (5mC), `95c_pca_pc1_pc2.jpg` (5hmC) | 95a mC/hmC heatmaps, 95d ratio PCA, PC1 vs PC3 plots |
| 90 | `90a_venn_overlap.jpg`, `90b_summary_bar.jpg` | 90c, 90d, 90e |
| 91 | `91c_compare_classes_go_bp.jpg` | per-set GO/KEGG plots |
| 94 | `94a_mc_status_by_genotype.jpg`, `94b_mutant_vs_control_change.jpg`, `94d_forest.jpg`, `94e_k119ub_logfc_by_class.jpg` | 94c observed/expected, 94f top genes, 94g GO/KEGG |
| 92 | `92b_forest.jpg`, `92c_k119ub_logfc_by_class.jpg` | 92a observed/expected |
| 93 | `93b_forest.jpg` | 93a observed/expected |

### Key numbers to hard-code in stat tiles

From the summary statistics files:

**Control timecourse:**
- 20,966 genes tested
- 16,179 5mC significant (77.2%), 18,109 5hmC significant (86.4%)
- 10,907 mC decreased, 5,272 mC increased
- 18,022 hmC increased, 87 hmC decreased
- 10,814 coordinated mC down / hmC up (73.2% of genes sig in both)
- Mean mC change: -6.10%, mean hmC change: +7.96%

**Mutant timecourse:**
- 20,967 genes tested
- 15,439 5mC significant (73.6%), 17,784 5hmC significant (84.8%)
- 10,227 mC decreased, 5,212 mC increased
- 17,600 hmC increased, 184 hmC decreased
- 10,149 coordinated mC down / hmC up (73.0%)
- Mean mC change: -4.44%, mean hmC change: +6.74%

**Cross-genotype (from 90_overlap_counts.tsv):**
- 20,887 genes in both genotypes
- Coordinated mC down / hmC up: 9,660 shared, 489 mut-unique, 1,154 ctrl-unique
- hmC increased: 17,321 shared, 276 mut-only, 698 ctrl-only

**Section 94 (focal):**
- 698 genes with hmC rise in Control only
- 347/698 (49.7%) have 5mC increase in Mutant
- K119ub Gained: OR = 0.26 (depleted, p = 1e-6)
- MeCP2 Mutant-unique aging: OR = 0.40 (depleted, p = 2e-4)

**Section 92 (K119ub by coord class):**
- Control-unique mC down / hmC up x K119ub Gained: OR = 2.58 (p = 1.6e-21)
- Mutant-unique mC down / hmC up x K119ub Gained: OR = 1.19 (NS, p = 0.32)

**Section 93 (MeCP2):**
- Section 84 reproduced: OR = 1.876, p = 9e-26
- Late mC up / hmC down x timecourse Shared: OR = 22.07

**Section 95 (PCA):**
- 5mC PCA: PC1 57.9%, PC2 9.4%
- 5hmC PCA: PC1 from logs (need to read)

### Methods to describe

Each method tag comes from the script methodology report. Key points to include:

- **Section 64**: Per-sample mean gene-body CpG fractions from Extract regional-frac files. Welch t-test, Wilcoxon rank-sum, `lm(value ~ timepoint + sex)`. Not genome-wide.
- **Section 02**: Pre-computed Pearson correlation matrices from BioQC JSON. Not recomputed.
- **Section 03**: Counts of significant DMRs (q < 0.05) by genomic region. No tests.
- **Section 04**: x = mod_difference (P60 minus P12, percent), y = -log10(q). Bold labels for KEY_GENES_TIMECOURSE.
- **Section 05**: Genes significant in both marks, inner-joined. Coordinated = same direction as dominant. combined_effect = |mC change| + |hmC change|.
- **Section 22**: ratio = hmC/(mC + hmC). delta_ratio = ratio_P60 minus ratio_P12. Chromatin state from early-timepoint ChIP peaks (H3K27ac, H3K27me3, H3K4me1, H3K4me3, Bivalent, CTCF).
- **Section 08**: clusterProfiler enrichGO (BP/CC/MF, q < 0.05) and enrichKEGG (q < 0.1). BH correction. Universe = tested genes per mark.
- **Section 90**: Each gene classified as Shared, Mutant-unique, Control-unique or Neither, separately for three definitions (coordinated, any-sig, opposite). Gene must be in both genotypes' tables.
- **Section 94**: "Control only" = significant hmC increase in Control (q < 0.05, diff > 0) and no significant hmC increase in Mutant. Fisher exact tests against K119ub Gained, MeCP2 Mutant-unique aging, and late mC up / hmC down set.
- **Section 92**: K119ub from `data/k119ub_p12_limma_gb.tsv` (P12, Mutant vs Control, limma). Universe = genes with tested == TRUE.
- **Section 93**: MeCP2 aging genes re-derived from DiffBind files via ChIPseeker::annotatePeak. Mutant-unique = setdiff(mut_aging, ctrl_aging). Section 84 result reproduced before running new tests.
- **Section 95**: Raw Extract files from both genotypes, 16 samples. Pearson correlation of per-gene ratios. PCA via prcomp(center=TRUE, scale.=TRUE).

### Cross-genotype methods paragraph

The walkthrough needs a clear methods paragraph for the cross-genotype comparison, since this is new analysis the PI hasn't seen. Key points:

- Each genotype's timecourse was run independently (P12 vs P60, `--condition-order P12 P60`).
- "Mutant-unique" = a gene has the pattern (e.g., mC down / hmC up, q < 0.05 in both marks) in the Mutant timecourse and does not have it in the Control timecourse. This is a comparison of two q < 0.05 calls, not a direct test of genotype difference.
- The focal set (section 94) is genes with significant hmC increase in Control but not in Mutant. 588 of 698 have a positive Mutant hmC change that did not reach significance.
- K119ub data is P12 Mutant vs Control (limma on gene-body bigwig signal). MeCP2 aging data is from separate DiffBind (adult vs young ChIP, peaks annotated to nearest gene).

## Plot paths to verify

All paths come from the explorer inventory. I'll verify a sample of them before writing.

## File to create

`timecourse_walkthrough.html` in the repo root. Estimated 1,500-2,000 lines. CSS copied exactly from the reference walkthrough plus the side-by-side grid addition. JavaScript scroll-spy at the bottom.

## Verification

Open `timecourse_walkthrough.html` in a browser from the repo root. All plots should load (relative paths). Sidebar links should scroll to the right sections. Side-by-side panels should show ctrl and mut next to each other. Dark mode should work.
