# Plan: Methylation status at B-compartment escaper loci

## Context

The `escapers_FINAL.csv` file defines 113 K27ac peaks (90 gene-annotated, 23 intergenic) that sit deep in the B compartment (negative PC1) yet gain H3K27ac, ATAC accessibility, and expression upon Bap1 knockout. These correspond to neuronal long genes (median 177 kb), a class known to be regulated by DNA methylation. The question is whether these loci also show methylation changes — and whether those changes follow the genome-wide pattern (adult: mC up / hmC down in KO; P12: mC down / hmC up in KO) or deviate from it.

Answering this requires two complementary approaches:
1. **DMR table lookup** — the modality XPLR pipeline already called gene-body DMRs with formal statistical testing (binomial logistic regression on individual CpGs). We look up the escaper genes in these tables to get significance and effect size.
2. **Bigwig signal extraction** — extract mean CG mC and hmC at the 400 bp peak windows and at gene bodies from the merged group-averaged bigwigs. This gives peak-level resolution and covers the 23 intergenic peaks that have no gene-body DMR entry.

Both timepoints are analyzed. Late (adult/P60) is the primary focus. Early (P12) is secondary, checking whether the methylation relationship holds across development.

## Data sources

### Escaper loci
- `escapers_FINAL.csv` (project root) — 113 peaks, 90 with gene annotations

### Adult (P60) methylation
- **Bigwigs**: `/Users/zakiralibhai/sdsc/bigwigs/methylation/merged/CG_{mc,hmc}_{ctrl,mut}.bw` (confirmed present, ~200 MB each, referenced by `METHYLATION_BIGWIGS` in `_shared_config.R`)
- **Gene-body DMRs**: `/Users/zakiralibhai/Documents/GitHub/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results/gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/`
  - `DMR_mc_control__mutant_20260402_191818.bed` (~21K genes)
  - `DMR_hmc_control__mutant_20260402_191818.bed`
  - Columns: Chromosome, Start, End, num_contexts, mean_coverage, mean_mod_group1 (ctrl), mean_mod_group2 (mut), mod_fold_change, mod_difference, test_statistic, dmr_pvalue, dmr_qvalue, Annotation, Name

### P12 (early) methylation
- **Bigwigs**: `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw` (in-repo, ~220–240 MB each, per-CpG resolution)
- **Gene-body DMRs**: `Results/gencode.vM25.mouse.genes.annotation/DMR_20261008_101358/`
  - `DMR_mc_control__mutant_20261008_101358.bed` (~21K genes)
  - `DMR_hmc_control__mutant_20261008_101358.bed`
  - Same column format as adult

### Existing infrastructure
- `_shared_config.R` — loads rtracklayer, GenomicRanges, defines `METHYLATION_BIGWIGS` paths, plotting utilities
- `extract_signal_at_peaks()` pattern from section 62 — `import.bw()` → `coverage(weight="score")` → `Views()` → `viewMeans()`

## Analysis design

### Step 1: Load and prepare loci

- Read `escapers_FINAL.csv`
- Build two GRanges objects:
  - **Peak GRanges**: all 113 peaks from `peak_chrom`, `peak_start`, `peak_end` (400 bp windows)
  - **Gene-body GRanges**: 90 annotated loci from `gene_start`, `gene_end` (deduplicated by gene, since some genes have multiple peaks — e.g., Nkain3 ×2, Chrm3 ×2, Wwc1 ×2, Pam ×2, Ppargc1a ×3, Adgrl3 ×2, Mtpn ×2, Amotl1 ×2, Fat3 ×2)

### Step 2: Gene-body DMR lookup

For each timepoint (adult, P12):
- Load the mC and hmC gene-body DMR BED files
- Match escaper gene symbols to the `Name` column
- Extract: `mean_mod_group1` (ctrl level), `mean_mod_group2` (mut level), `mod_difference` (mut − ctrl), `dmr_qvalue`
- Compile into a merged table with columns per timepoint and mark

Also compute genome-wide reference stats:
- Fraction of all ~21K genes with significant (q < 0.05) mC and hmC changes
- Median mod_difference genome-wide
- These serve as the background for enrichment testing

### Step 3: Bigwig signal extraction at peaks

For each of the 8 bigwigs (adult mC ctrl/mut, adult hmC ctrl/mut, P12 mC ctrl/mut, P12 hmC ctrl/mut):
- Use the section 62 `extract_signal_at_peaks()` pattern
- Import bigwig signal overlapping the 113 peak GRanges
- Compute `viewMeans()` per peak
- Result: 113 × 8 matrix of mean methylation signal at peak windows

Compute per-peak deltas:
- `adult_mC_delta` = mut − ctrl
- `adult_hmC_delta` = mut − ctrl
- `p12_mC_delta` = mut − ctrl
- `p12_hmC_delta` = mut − ctrl

### Step 4: Bigwig signal extraction at gene bodies

Same as Step 3 but using gene-body GRanges (deduplicated, ~70 unique genes). This provides a bigwig-based cross-check against the DMR table values and lets us visualize full gene-body methylation levels.

### Step 5: Genome-wide background from DMR tables

For the comparison plots, we need genome-wide context:
- Distribution of `mod_difference` for all ~21K genes (for density background on scatter)
- Median mC and hmC levels for all genes and for B-compartment genes (PC1 < 0) specifically
- Significance rates: what fraction of all genes vs B-compartment genes have significant DMRs?

The B-compartment background is the more meaningful control — it asks whether escapers differ from their chromosomal neighbors, not just from the genome average.

To define B-compartment background genes, we can use the adult gene-body DMR table (which covers ~21K genes) cross-referenced with PC1 values from a compartment score file if available, or we can use the escapers' own PC1 range (all < −0.5) as the threshold.

### Step 6: Visualizations

**Panel A — DMR significance enrichment (bar chart)**
- For adult and P12, separately for mC and hmC:
  - Bar height = fraction of escaper genes with q < 0.05
  - Reference line = genome-wide fraction with q < 0.05
  - Fisher's exact test p-value annotated
- Shows whether escapers are enriched for methylation changes

**Panel B — Methylation levels at escaper gene bodies (violin + box)**
- Four panels (adult mC, adult hmC, P12 mC, P12 hmC)
- Each shows: ctrl vs mut, for escapers vs genome-wide (or B-compartment background)
- Paired points for individual escaper genes connected by lines
- Shows both the absolute methylation level and the direction of change

**Panel C — mC vs hmC change scatter (adult, primary)**
- x = mC mod_difference, y = hmC mod_difference at escaper genes
- Points colored by K27ac log2FC (from the escaper table)
- Genome-wide density contours or hexbin in background
- Dashed lines at x = 0 and y = 0 to show quadrants
- Shows whether escapers cluster in a specific methylation-change quadrant

**Panel D — Per-peak methylation heatmap**
- Rows = 113 peaks, sorted by gene length (longest on top)
- Columns: mC ctrl, mC mut, mC delta, hmC ctrl, hmC mut, hmC delta (adult)
- Optional: side columns for K27ac FC, ATAC delta, RNA FC from the escaper table
- Shows the per-locus pattern and whether long genes behave differently

**Panel E — Timepoint comparison (adult vs P12)**
- Scatter: x = adult mC delta, y = P12 mC delta (and same for hmC) at matched gene bodies
- Shows whether the same genes change in the same or opposite direction across development
- Diagonal = concordant change; anti-diagonal = developmental reversal

**Panel F — Composite summary**
- Patchwork assembly of panels A–E

### Step 7: Output tables

Write to `plots/visualizations/tables/`:
- `escaper_methylation_dmr_lookup.tsv` — per-gene DMR results for both timepoints (gene, adult_mC_ctrl, adult_mC_mut, adult_mC_diff, adult_mC_qval, adult_hmC_ctrl, adult_hmC_mut, adult_hmC_diff, adult_hmC_qval, same for P12, plus original escaper columns)
- `escaper_methylation_peak_signal.tsv` — per-peak bigwig signal for all 113 peaks (peak coords, gene if any, 8 signal columns, 4 delta columns)

## Script

New file: `viz_sections/section_95_escaper_methylation.R`
- Sources `_shared_config.R`
- Follows the established section pattern (header comment, config block, data loading, analysis, plotting, saving)
- Uses `METHYLATION_BIGWIGS` from config for adult paths
- Defines P12 bigwig paths explicitly pointing to `bw/merged_percpg/`
- Uses `extract_signal_at_peaks()` function (defined locally, matching the section 62 pattern)
- Outputs to `plots/visualizations/95_escaper_methylation/`

## Verification

1. Run the script: `Rscript viz_sections/section_95_escaper_methylation.R` (handed to you as a command)
2. Check that the DMR lookup matches all annotated escaper genes — report any genes that fail to match
3. Verify bigwig signal is non-NA for all peaks — NA values would indicate coordinate system mismatches
4. Sanity-check: compare the gene-body DMR `mod_difference` values against the bigwig-derived deltas — they should be directionally consistent (the DMR caller uses a different method, so exact values will differ, but sign should agree)
5. Confirm that genome-wide mC-up/hmC-down pattern is visible in the background, and then assess whether escapers follow or deviate from it
6. Inspect the output tables and plots
