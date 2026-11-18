# Plan: Histone mods vs expression + CpG island methylation at escapers

## Context

Section 95 showed that B-compartment escaper loci have small but significant methylation changes (mC down / hmC up) that oppose the genome-wide pattern. The RNA correlation is real (rho=0.535 for hmC, p=5.4e-7) but the effect sizes are small (~0.5–1%). Jai's feedback: (1) compare histone modification changes vs RNA at the same loci — they likely drive expression more than methylation does; (2) look at CpG island methylation instead of gene bodies, since promoter/island methylation is more functionally relevant for gene expression. PCA at CpG islands first to check for batch effects (known issue with K119ub at islands).

Two new sections that reuse the escaper loci and follow the same plot format as section 95g (delta vs RNA_log2FC scatter with Spearman correlation).

## Data sources

### Histone bigwigs (adult, at /Users/zakiralibhai/bigwigs/)
Note: `_shared_config.R` HISTONE_BIGWIGS points to `/Users/zakiralibhai/sdsc/bigwigs/` but the actual files are at `/Users/zakiralibhai/bigwigs/`. New scripts use the correct paths directly.

Available marks (ctrl + mut merged bigwigs):
- H3K27ac: `H3K27acCtrl.bw`, `H3K27acMut.bw`
- H3K27me3: `H3K27me3Ctrl.bw`, `H3K27me3Mut.bw`
- H2AK119ub: `H2AK119ubCtrl.bw`, `H2AK119ubMut.bw`
- ATAC: `ATACctrl.bw`, `ATACmut.bw`
- H3K4me3: `H3K4me3Ctrl.bw`, `H3K4me3Mut.bw`
- H3K36me3: `H3K36me3Ctrl.bw`, `H3K36me3Mut.bw`
- H3K27me1: `H3K27me1Ctrl.bw`, `H3K27me1Mut.bw`
- MeCP2: `MeCP2Ctrl.bw`, `MeCP2Mut.bw`

No P12 histone bigwigs exist locally.

### DiffBind results (adult, formal fold changes at peaks)
At `/Users/zakiralibhai/Documents/GitHub/mariner_hi-c/peaks/diffbind/`:
- `ATAC_allATAC_diffbind_results_summit_appended_ap.txt`
- `K27ac_diffbind_results_summit_appended_ap.txt`
- `K27me3_diffbind_results_summit_appended_ap.txt`
- `K119ub_diffbind_results_summit_appended_ap.txt`

Format: Summit_Chr, Summit_Start, Summit_End, ..., Fold (log2FC), FDR

### CpG island DMRs
Adult: `/Users/zakiralibhai/Documents/GitHub/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.cpg_islands.annotation/DMR_20260402_190821/`
- `DMR_mc_control__mutant_20260402_190821.bed` (13 cols, no gene name — annotated by coordinate)
- `DMR_hmc_control__mutant_20260402_190821.bed`

P12: `Results/gencode.vM25.mouse.cpg_islands.annotation/DMR_20261008_100703/` (referenced in _shared_config as `DATA_PATHS$cpg_islands_mc/hmc`)

### Per-sample CpG island extracts (for PCA)
P12: `Results/gencode.vM25.mouse.cpg_islands.annotation/Extract_20261008_095319/`
- `Extract_mc_regional-frac_20261008_095319.tsv.gz` (8 per-sample columns + coords)
- `Extract_hmc_regional-frac_20261008_095319.tsv.gz`

Adult: `.../biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.cpg_islands.annotation/Extract_20260402_185402/`
- `Extract_mc_regional-frac_20260402_185402.tsv.gz`
- `Extract_hmc_regional-frac_20260402_185402.tsv.gz`

### Existing infrastructure
- `_shared_config.R`: `load_dmr_bed()`, `theme_biomodal()`, `extract_signal_at_peaks()` pattern (section 62), `DIFFBIND_FILES`, `load_diffbind_flex()`
- Section 48 (`section_48_cpg_island_ubiquitination.R`): demonstrates CpG island DMR + DiffBind integration
- Escaper data: `escapers_FINAL.csv` and `95_escaper_methylation_dmr_lookup.tsv`

---

## Section 96: Histone modifications vs expression at escapers

### Step 1: Extract histone bigwig signal at escaper peaks

- Load escaper peak GRanges (113 peaks, 400bp windows) from `escapers_FINAL.csv`
- Extract mean signal from each histone bigwig (ctrl and mut) at escaper peaks using the `extract_bw_signal()` pattern from section 95
- Compute delta (mut − ctrl) per peak per mark
- Checkpoint the extraction to TSV cache

Marks to extract: K27ac, K27me3, K119ub, ATAC, K4me3, K36me3, K27me1, MeCP2

### Step 2: Merge with RNA and methylation data

- Join bigwig-derived histone deltas with the escaper metadata (RNA_log2FC, gene_symbol, gene_length_kb)
- Also include the methylation deltas from section 95 for direct comparison
- Deduplicate to one row per gene (average across peaks for genes with multiple peaks, or take the peak nearest TSS)

### Step 3: Correlation analysis

- For each mark: Spearman correlation of delta vs RNA_log2FC
- Print a ranked summary: which mark correlates most strongly with expression change?
- Also compute partial correlations (each mark vs RNA, controlling for other marks) if informative

### Step 4: Visualizations

**Panel 96a — Multi-panel scatter: histone deltas vs RNA (the main deliverable)**
- One panel per mark (K27ac, K27me3, K119ub, ATAC, K4me3, K36me3 — skip K27me1 and MeCP2 unless interesting)
- Same format as 95g: x = mark delta, y = RNA_log2FC, Spearman rho annotated, gene labels on outliers
- 2×3 or 2×4 grid with facet_wrap

**Panel 96b — Correlation comparison bar chart**
- All marks (histone + methylation) ranked by |Spearman rho| with RNA
- Shows at a glance which epigenetic changes track most closely with expression
- Include adult mC and hmC from section 95 for direct comparison

**Panel 96c — Composite**

### Output
- Table: `96_escaper_histone_signal.tsv` — per-peak signal for all marks
- Table: `96_escaper_histone_rna_correlations.tsv` — summary of all mark-vs-RNA correlations

---

## Section 97: CpG island methylation — PCA and expression

### Step 1: PCA on per-sample CpG island methylation

For both adult and P12:
- Load the per-sample Extract files (mc and hmc regional fractions at CpG islands)
- Filter to CpG islands with sufficient coverage (non-NA in all 8 samples)
- Transpose to a samples × islands matrix
- Run PCA (prcomp, scaled)
- Plot PC1 vs PC2 colored by condition, shaped by sex
- Check for batch separation (adult has two batches)
- Repeat for hmC

This is the QC step Jai asked for — if batch effects dominate, the downstream CpG island analysis needs caution.

### Step 2: Load CpG island DMRs and annotate with nearest gene

- Load CpG island mC and hmC DMR BED files (adult and P12)
- CpG islands lack gene names (13-column format). Annotate each island with the nearest TSS using TxDb.Mmusculus.UCSC.mm10.knownGene + org.Mm.eg.db to get gene symbols
- Filter to islands within 2kb of a TSS (promoter CpG islands)
- Match to RNA-seq data by gene symbol

### Step 3: CpG island methylation vs RNA expression

- Compute the correlation between CpG island methylation delta and RNA_log2FC for promoter-overlapping islands
- Compare the correlation strength to the gene-body result from section 95
- Is promoter/island methylation a stronger predictor of expression than gene-body methylation?

### Step 4: Visualizations

**Panel 97a — PCA plots (QC)**
- 2×2 grid: (Adult mC | Adult hmC) / (P12 mC | P12 hmC)
- Points colored by condition, shaped by sex, labeled by sample name
- Report % variance per PC

**Panel 97b — CpG island methylation vs RNA scatter**
- Same format as 95g/96a: x = CpG island mC delta at promoter, y = RNA_log2FC
- Separate panels for mC and hmC, adult and P12

**Panel 97c — Comparison: gene body vs CpG island methylation correlation with RNA**
- Side-by-side bar chart: Spearman rho for gene-body mC, gene-body hmC, island mC, island hmC, each vs RNA
- Shows whether promoter methylation is a stronger predictor than gene-body methylation

**Panel 97d — Composite**

### Output
- Table: `97_cpg_island_pca_loadings.tsv`
- Table: `97_cpg_island_methylation_rna.tsv` — per-island DMR results annotated with nearest gene and RNA data

---

## Scripts

- `viz_sections/section_96_escaper_histone_vs_rna.R` — histone analysis
- `viz_sections/section_97_cpg_island_methylation.R` — CpG island analysis

Both source `_shared_config.R` and follow the established section pattern.

## Config fix: HISTONE_BIGWIGS paths

Update `_shared_config.R` lines 100–114: change the `HISTONE_BIGWIGS` base path from `/Users/zakiralibhai/sdsc/bigwigs/` to `/Users/zakiralibhai/bigwigs/`. Same for `MECP2_FILES` ctrl_bw/mut_bw (lines 75–76). The actual files live at `/Users/zakiralibhai/bigwigs/` — the sdsc path has only the methylation subdirectory. Both new sections and all existing sections that use these paths benefit from the fix.

## Verification

1. Section 96: Run `Rscript viz_sections/section_96_escaper_histone_vs_rna.R` — check that all bigwig extractions produce non-NA values, verify K27ac correlation is strong (it's the selection criterion for these peaks), compare correlation ranks across marks
2. Section 97: Run `Rscript viz_sections/section_97_cpg_island_methylation.R` — inspect PCA for batch separation (especially adult with two batches), check that CpG island → gene annotation finds reasonable matches, compare island vs gene-body correlation strengths
