# docs/more_analysis-done.md
#
# Completion status of Cole's analysis requests from more_analysis.pdf.
# Triaged in docs/pi_analysis_requests_triage.md.

# PI Analysis Requests: Completion

All 11 items from `more_analysis.pdf` are done. Items 9 and 11 were blank in the PDF; item 14 was a duplicate of 13.

## Item 1 — Multi-mark P12 locus plots (Syt1, Tenm4, Pawr)

- **Script:** `viz_sections/section_PI01_multimark_p12_browser.R`
- **Plots:** `plots/visualizations/PI01_multimark_p12/` (3 loci × jpg/pdf/svg)
- **Tracks:** 5mC, 5hmC, RNA-seq, H3K27ac, H3K27me3, H3K4me3, H2AK119ub (7 of the requested 8; H3K36me3 omitted, no P12 data)
- **Bigwigs:** P12 merged from `hpc/outputs/p12_merged/` and `hpc/outputs/k119ub/`
- **Notes:** H3K4me3 is control only (no P12 mutant)

## Item 2 — Pairwise timepoint comparisons

- **Script:** `viz_sections/section_100_timepoint_bigwig_profiles.R`
- **Plots:** `plots/visualizations/100_timepoint_profiles/`
  - Part A: genome-wide quantitative panels for 7 marks (scatter, violin, delta-delta, developmental change, cross-mark correlation, summary)
  - Part B: locus views for 23 genes (Syt1, Tenm4, Pawr compact + full; 20 others full)
- **Tables:** `plots/visualizations/tables/100_signal_per_gene_*.tsv` (one per mark), `100_developmental_change_summary.tsv`, `100_cross_mark_correlation.tsv`

## Item 3 — GSEA (5mC down, 5hmC up, coordinated)

- **Scripts:** `viz_sections/section_09_gsea_mc_hmc.R`, `viz_sections/section_08g_gsea_mc_hmc.R`
- **Plots:** `plots/visualizations/09_gsea_mc_hmc/` (GO BP/KEGG dotplots + running score plots, Spearman and test-statistic rankings), `plots/visualizations/08g_gsea_mc_hmc/` (custom epigenetic gene sets)
- **Tables:** `plots/visualizations/tables/09_gsea_*.tsv`, `tables/08g_gsea_*.tsv`

## Item 4 — GO-grouped expression heatmap + Math1

- **Script:** `viz_sections/section_98_go_grouped_expression_heatmap.R`
- **Plots:** `plots/visualizations/98_go_grouped_expression_heatmap/` (heatmap, direction summary, Atoh1 detail)
- **Tables:** `plots/visualizations/tables/98_go_category_gene_assignments.tsv`
- **Notes:** 2 timepoints (P12 and adult) instead of the 6 in the reference figure

## Item 5 — Genome-wide 1 kb bin modC composition (Mellen-style)

- **Script:** `viz_sections/section_PI05_modc_composition.R`
- **Plots:** `plots/visualizations/PI05_modc_composition/` (per-condition and combined composition curves)
- **Tables:** `plots/visualizations/tables/PI05_modc_composition_fractions.tsv`
- **HPC prerequisite:** `hpc/scripts/05a_export_bedgraph_CG.sb` (quant export) + `hpc/scripts/05b_tile_1kb_bins.sb` (1 kb window sums)
- **Notes:** CG only (5mCG, 5hmCG). No P12 non-CG data (EM-seq is adult only).

## Item 6 — 5mCG/5hmCG at regulatory elements vs RNA-seq

- **Script:** `viz_sections/section_06_regulatory_metagene.R`
- **Plots:** `plots/visualizations/06_regulatory_metagene/` (mc, hmc, delta, RNA profiles at active promoters, active enhancers, primed enhancers)
- **HPC prerequisite:** `hpc/scripts/02_generate_regulatory_beds.sb` (Cole's definitions: H3K4me3+K27ac for active promoters, H3K4me1+K27ac for active enhancers, H3K4me1 only for primed) + `hpc/scripts/04a_computematrix_meth_reg.sb`
- **Notes:** Regulatory element counts: 6,494 active promoters, 10,060 active enhancers, 64,461 primed enhancers

## Item 7 — Methylation quartiles vs eRNA and TSS RNA

- **Script:** `viz_sections/section_100_methylation_quartile_metagene.R`
- **Plots:** `plots/visualizations/100_methylation_quartile_metagene/` (8 panels: enhancer/TSS × mC/hmC quartiles × raw/delta)
- **Tables:** `plots/visualizations/tables/100_metagene_profiles.tsv.gz`, `100_methylation_quartile_summary.tsv`
- **HPC prerequisite:** `hpc/scripts/04b_computematrix_rna_enhancer.sb`

## Item 8 — H3K4me3 quartiles vs methylation at active promoters

- **Script:** `viz_sections/section_100_h3k4me3_quartile_promoter.R`
- **Plots:** `plots/visualizations/100_h3k4me3_quartile_promoter/` (quartile validation, mc, hmc, delta profiles, boxplot with Spearman)
- **Tables:** `plots/visualizations/tables/100_h3k4me3_quartile_promoter_*.tsv`
- **HPC prerequisite:** `hpc/scripts/04c_computematrix_k4me3_prom.sb`
- **Notes:** H3K4me3 control only (no P12 mutant); quartiles from control signal

## Item 10 — Tet and SLC expression heatmap (P12 vs P90)

- **Script:** `viz_sections/section_94_tet_slc_expression.R`
- **Plots:** `plots/visualizations/94a_tet_slc_expression_heatmap/` (heatmap), `94b_*` (fold change), `94c_*` and `94d_*` (trajectory)
- **Tables:** `plots/visualizations/tables/94_tet_slc_expression_summary.tsv`
- **Notes:** 2 timepoints (P12 and adult) instead of the 6 in the reference figure

## Item 12 — 5mC/5hmC at exon boundaries

- **Script:** `viz_sections/section_99_exon_metagene.R`
- **Plots:** `plots/visualizations/99_exon_metagene/` (mc quartile profiles, hmc quartile profiles, delta profiles, first vs internal exon comparison)
- **Tables:** `plots/visualizations/tables/99_exon_metagene_*.tsv`
- **HPC prerequisite:** `hpc/scripts/03_extract_exon_starts.sb` + `hpc/scripts/04d_computematrix_meth_exon.sb`
- **Notes:** 305,811 unique exon start sites; column 5 of exon BED distinguishes first exons from internal

## Item 13 — Euchromatin/heterochromatin ratio heatmap with methylation

- **Script:** `viz_sections/section_PI13_ec_hc_heatmap.R` (+ `scripts/preprocess_ec_hc_bins.R`)
- **Plots:** `plots/visualizations/PI13_ec_hc_heatmap/` (control heatmap, mutant heatmap, methylation profile by EC/HC ratio)
- **Tables:** `plots/visualizations/tables/PI13_ec_hc_summary.tsv`, `PI13_spearman_correlations.tsv`
- **Notes:** Uses H3K27ac/H3K27me3 (substituted for H3K9me3, which had no signal bigwigs). CG methylation only (5mCG, 5hmCG). P12 per-sample bigwigs from `~/early-tp/`.

---

## Items not in the PDF

- **Item 9:** not listed (numbers jump from 8 to 10)
- **Item 11:** blank in the PDF
- **Item 14:** duplicate numbering of item 13

## Data limitations across items

- **No P12 H3K36me3:** items 1 and 2 drop this track
- **No P12 non-CG methylation:** items 5, 7 and 13 are CG only. EM-seq exists for adult only. The P12 evoC CHG/CHH zarr stores exist but evoC has limited non-CG sensitivity.
- **H3K4me3 control only:** no P12 mutant H3K4me3 (items 1, 2, 8)
- **2 timepoints:** items 4 and 10 have P12 and adult only, vs 6 in the reference figures
