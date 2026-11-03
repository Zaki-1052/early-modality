# Plan: Cross-Genotype Timecourse Comparison + H2AK119ub Enrichment

## Status

Sections 90-93 ran. Section 93 reproduced the stored section 84 result (a=543, b=739, c=5526, d=14107, OR=1.876). Section 94 is written and has not run.

## Focus

Zara's words: "that 0.5% that's increasing in the control but not increasing in the mutant, those are the subset of genes that have inhibited TET activity" and "we want the loci that are NOT increasing in hmc in the mutant". Also: "the any sig are not helpful to me".

Section 94 implements this. `Control only` means q < 0.05 with a positive 5hmC change in Control, and no such call in Mutant. That reading of "not increasing" is an AI proposal.

## Differences between the accepted text and the code

These are AI proposals found during implementation. Zara has not confirmed them.

The accepted text below had these errors:
- It says the section 84 result used a P12 coordinated set. The set comes from the late-timepoint `control__mutant` DMR files, with mC higher and hmC lower in Mutant.
- It says the config loads `ChIPseeker`. The config does not load it. Section 93 calls `ChIPseeker::annotatePeak`, as section 84 does.
- Some lines still use the old panel names (85a to 85h) and "section 85".

The code differs from the accepted text in these ways:
- K119ub universe: genes with `tested == TRUE`, as in section 14p12. The accepted text used all genes in the K119ub table, and that counts 5,256 "Not tested" genes as not gained.
- MeCP2 universe: section 90 genes whose symbol has a gene in `TxDb.Mmusculus.UCSC.mm10.knownGene`. This is the code's reading of "annotatable".
- Added `opposite_class` (mC↑/hmC↓) to section 90, with counts, control-status, class-summary and chromatin-state tables.
- Added any-sig versions of panels 90c and 90e.
- Section 91 also runs Shared, Control-unique and any-sig gene sets, and adds a KEGG compareCluster.
- Section 92 runs all five classes against both Gained and Lost, and adds panel 92c (K119ub logFC by class).
- Section 93 adds a reproduction of the stored section 84 result, MeCP2 Control-unique rows, a Mutant-unique mC↑/hmC↓ row and `Late DMR set` rows.
- The two per-genotype blocks in `_timecourse_config.R` have `if (GENOTYPE != "cross") {` guards and are not re-indented.

## Open questions

- Section 84 reference: the odds ratio of 1.876 is a late Mutant vs Control mC↑/hmC↓ set, and the timecourse classes are P60 vs P12 mC↓/hmC↑. Which row answers "the odds ratios we'd expect" is not settled.
- A class compares two q < 0.05 calls, and no test compares the genotypes directly. Control has more significant genes than Mutant, so the unique lists may partly reflect power. Not measured.
- Gene length is not adjusted in the Fisher tests. `90_class_summary.tsv` reports median gene length per class.

## Context

The timecourse pipeline (P12 vs P60) has been run and visualized independently for both ctrl and mut genotypes, producing identical table sets in `timecourse/plots/{genotype}/visualizations/tables/`. Both genotypes show the same dominant pattern (mC↓ / hmC↑), but the specific genes involved differ. The user wants to know:

1. Which genes change across timepoints in the mutant that **don't** change in the control ("mutant-unique timecourse genes")?
2. How many are there, and what are they?
3. Are those mutant-unique timecourse genes enriched for H2AK119ub marks (ubiquitination)?

The biological hypothesis: BAP1 is a deubiquitinase. Genes that gain H2AK119ub at P12 in the mutant (because BAP1 is lost) may age differently — showing P12→P60 methylation changes that don't occur in control mice. This links the ubiquitination defect to abnormal aging-related methylation trajectories.

This is modeled on `viz_sections/section_84_mecp2_aging_methylation_overlay.R`, which uses Fisher exact tests to ask whether mutant-unique MeCP2 aging genes overlap with coordinated DMR genes.

## What we're building

### 1. Config extension: `_timecourse_config.R`

Add a cross-genotype mode and supporting functions.

**Cross-genotype mode**: When `GENOTYPE == "cross"`, the config loads packages, defines helper functions (theme, save_multiformat_ggplot, etc.), and sets up output paths (`timecourse/plots/cross/visualizations/`) but skips the per-genotype data loading (DMR BEDs, BioQC JSON, SAMPLES, gene sets). The new section handles its own data loading from pre-computed tables.

**New helper function** — `load_genotype_summary(genotype)`:
- Reads `timecourse/plots/{genotype}/visualizations/tables/demethylation_ratio_all_genes.tsv`
- Reads `timecourse/plots/{genotype}/visualizations/tables/coordinated_changes.tsv`
- Reconstructs gene sets from the table columns:
  - `mc_sig_genes` = genes where `mc_sig == TRUE`
  - `hmc_sig_genes` = genes where `hmc_sig == TRUE`
  - `mc_hypo_genes` = mc_sig AND mc_diff < 0
  - `mc_hyper_genes` = mc_sig AND mc_diff > 0
  - `hmc_hyper_genes` = hmc_sig AND hmc_diff > 0
  - `hmc_hypo_genes` = hmc_sig AND hmc_diff < 0
  - `coord_dominant_genes` = from `coordinated_changes.tsv`, genes with the dominant pattern (mC↓/hmC↑ based on direction of mc_diff and hmc_diff)
- Returns a named list with `all_genes` (the full table), `coordinated` (the coordinated table), and all gene set vectors

**New path** — `K119UB_P12_LIMMA`:
- Points to `data/k119ub_p12_limma_gb.tsv` (P12 gene-body K119ub limma results, 20,972 genes)
- Columns: `gene`, `k119ub_class` (Gained/Lost/Not significant/Not tested), `logFC`, `adj.P.Val`, etc.

**New paths** — `MECP2_AGING_FILES`:
- `ctrl_aging` → `<MARINER_ROOT>/biomodal/downstream/peaks/MeCP2_ctrl_adultvsyoung_diffbind_results.txt` (397k peaks)
- `mut_aging` → `<MARINER_ROOT>/biomodal/downstream/peaks/MeCP2_mut_adultvsyoung_diffbind_results.txt` (396k peaks)
- Format: TSV with `seqnames`, `start`, `end`, `Fold`, `FDR` — peaks need ChIPseeker annotation to genes
- `MARINER_ROOT` discovered from existing `REPO_ROOT` pattern or set to `~/Documents/GitHub/mariner_hi-c`

**Runner script update**: Accept `"cross"` as a valid genotype for section 85 only.

### 2. Section 90: Cross-genotype timecourse overlap (`section_90_cross_genotype_overlap.R`)

The core comparison. Sources `_timecourse_config.R` with `GENOTYPE = "cross"`. Calls `load_genotype_summary("ctrl")` and `load_genotype_summary("mut")`.

**Panel 90a** — Venn overlap (3 diagrams via patchwork):
1. mC significant DMR genes: ctrl-timecourse vs mut-timecourse
2. hmC significant DMR genes: ctrl-timecourse vs mut-timecourse
3. Coordinated dominant genes (mC↓/hmC↑): ctrl-timecourse vs mut-timecourse

**Panel 90b** — Summary bar: grouped bar showing shared / mut-unique / ctrl-unique counts per category (mC hypo, mC hyper, hmC hyper, hmC hypo, coordinated dominant).

**Panel 90c** — Effect size comparison: violin/boxplot of mc_diff and hmc_diff for mut-unique vs shared vs ctrl-unique coordinated genes.

**Panel 90d** — Top 20 mutant-unique coordinated genes: horizontal bar ranked by combined significance/effect. Shows both mC and hmC change magnitude.

**Panel 90e** — Scatter: mc_diff_mut (x) vs mc_diff_ctrl (y) for all genes, colored by uniqueness category. Analogous scatter for hmc_diff.

**Tables**:
- `90_cross_genotype_gene_table.tsv`: full gene-level table with ctrl and mut statistics, uniqueness classification
- `90_mutant_unique_coordinated_genes.tsv`: filtered list of mut-unique coordinated genes
- `90_mutant_unique_any_sig_genes.tsv`: broader mut-unique (any-sig) gene list

### 3. Section 91: Mutant-unique GO/KEGG enrichment (`section_91_mutant_unique_enrichment.R`)

Sources config with `GENOTYPE = "cross"`. Reads the `90_mutant_unique_coordinated_genes.tsv` table (or recomputes from the same tables).

**Panel 91a** — `enrichGO()` dot plots (BP, CC, MF) for mut-unique coordinated genes. Universe = all genes tested in both genotypes.

**Panel 91b** — `enrichKEGG()` dot plot for mut-unique coordinated genes.

**Panel 91c** — `compareCluster()`: mut-unique vs shared coordinated genes across GO BP terms. Shows which processes are specific to the mutant-unique set.

**Tables**: per-ontology enrichment TSVs, compareCluster TSV.

### 4. Section 92: H2AK119ub × timecourse enrichment (`section_92_k119ub_timecourse_enrichment.R`)

Sources config with `GENOTYPE = "cross"`. Loads K119ub P12 limma table and cross-genotype gene classification.

**Fisher tests** (section 84 pattern):
- Mut-unique coordinated × K119ub Gained
- Mut-unique coordinated × K119ub Lost (control)
- Shared coordinated × K119ub Gained (comparison)
- Mut-unique any-sig × K119ub Gained (secondary, broader definition)

Each test: 2×2 contingency table, `fisher.test()`, OR with CI, p-value. Universe = intersection of genes in both timecourses AND the K119ub table.

**Panel 92a** — Observed vs expected bar plots (one per test, composed via patchwork).

**Panel 92b** — Forest plot of all ORs with CIs side by side.

**Table**: `92_k119ub_fisher_results.tsv` (one row per test).

### 5. Section 93: MeCP2 aging × timecourse sanity check (`section_93_mecp2_aging_timecourse.R`)

Sources config with `GENOTYPE = "cross"`. Validates section 84's finding (OR = 1.876, p = 8.99e-26) with real timecourse data.

**Derivation** (same as section 84's `aging_up_genes()`):
1. Load MeCP2 aging DiffBind files
2. Negate Fold (raw = young/adult → adult/young), filter FDR < 0.05 & Fold > 0
3. Annotate peaks to nearest genes via `ChIPseeker::annotatePeak`
4. `mut_unique_aging <- setdiff(mut_aging_genes, ctrl_aging_genes)` (~1,282 genes)

**Fisher tests**:
- Mut-unique MeCP2 aging × mut-unique timecourse coordinated
- Mut-unique MeCP2 aging × shared timecourse coordinated (comparison)

Universe = genes present in both the timecourse all-genes table AND annotatable from the DiffBind peaks.

**Panel 93a** — Observed vs expected bars with OR annotation, plus reference line or label showing section 84's OR = 1.876 for comparison.

**Table**: `93_mecp2_aging_fisher_results.tsv`.

### Definitions (layered)

**Primary — "Mutant-unique coordinated"**: A gene that is a significant coordinated DMR (mC↓/hmC↑, the dominant direction, q < 0.05 in both marks) in the mut P12→P60 timecourse, AND is NOT a significant coordinated DMR in the ctrl P12→P60 timecourse. This is the strict `setdiff()` definition matching section 84's approach. Used for the Fisher enrichment tests (85e), top genes (85d), GO enrichment (85g), and as the headline number.

**Secondary — "Mutant-unique any-sig"**: A gene that has ANY significant DMR (mC or hmC, either direction, q < 0.05) in the mut timecourse, AND has NO significant DMR in either mark in the ctrl timecourse. Broader net. Reported in the summary tables and Venn breakdowns. Used as a secondary Fisher test row (K119ub × any-sig mut-unique).

The Venn diagrams (85a) and summary bar (85b) show both layers and the individual-mark breakdowns. The effect size violin (85c) and scatter (85f) use coordinated-dominant as the primary coloring with any-sig as a secondary annotation.

**"K119ub Gained"**: From `k119ub_p12_limma_gb.tsv`, genes where `k119ub_class == "Gained"` (significant increase in H2AK119ub signal in mut vs ctrl at P12). This is the P12 early-timepoint measurement — the same timepoint where the timecourse comparison begins.

### Files to create or modify

| File | Action | Est. lines |
|------|--------|-----------|
| `timecourse/scripts/_timecourse_config.R` | Add `load_genotype_summary()`, K119UB/MeCP2 paths, cross-genotype mode | +80 |
| `timecourse/scripts/section_90_cross_genotype_overlap.R` | New — Venns, bars, violins, scatter, top genes | ~300 |
| `timecourse/scripts/section_91_mutant_unique_enrichment.R` | New — GO/KEGG enrichment of mut-unique genes | ~180 |
| `timecourse/scripts/section_92_k119ub_timecourse_enrichment.R` | New — K119ub Fisher tests | ~160 |
| `timecourse/scripts/section_93_mecp2_aging_timecourse.R` | New — MeCP2 aging Fisher sanity check | ~130 |
| `timecourse/run_timecourse_sections.sh` | Accept `"cross"` genotype, add sections 90-93 | +20 |
| `timecourse/CONTEXT.md` | Update with sections 90-93 descriptions | +30 |

### Existing code to reuse

- `theme_biomodal()` from `_timecourse_config.R` — plot theme
- `save_multiformat_ggplot()` from `utils/multi_format_output.R` — multi-format output
- Section 84 Fisher test pattern — 2×2 table, `fisher.test()`, observed/expected bar
- `ggVennDiagram` (already loaded in config) — Venn diagrams
- `patchwork` (already loaded) — panel composition

### Data dependencies

Must be run AFTER both ctrl and mut timecourses complete (sections 22 minimum, since the all_genes table comes from section 22). Pre-computed tables required:
- `timecourse/plots/ctrl/visualizations/tables/demethylation_ratio_all_genes.tsv` (20,907 genes)
- `timecourse/plots/ctrl/visualizations/tables/coordinated_changes.tsv` (14,779 genes)
- `timecourse/plots/mut/visualizations/tables/demethylation_ratio_all_genes.tsv` (20,903 genes)
- `timecourse/plots/mut/visualizations/tables/coordinated_changes.tsv` (13,901 genes)
- `data/k119ub_p12_limma_gb.tsv` (20,972 genes, already exists)
- `~/Documents/GitHub/mariner_hi-c/biomodal/downstream/peaks/MeCP2_{ctrl,mut}_adultvsyoung_diffbind_results.txt` (already exist)

Additional packages needed for 85h (MeCP2 panel): `ChIPseeker`, `TxDb.Mmusculus.UCSC.mm10.knownGene` — both already loaded by the config for section 22's chromatin annotation.

## How to run

```bash
cd /Users/zakiralibhai/early-modality

# All cross-genotype sections
bash timecourse/run_timecourse_sections.sh cross 2>&1 | tee timecourse/logs/run_all_cross.txt

# Individual sections
bash timecourse/run_timecourse_sections.sh cross 90 2>&1 | tee timecourse/logs/section_90_cross.txt
bash timecourse/run_timecourse_sections.sh cross 91 2>&1 | tee timecourse/logs/section_91_cross.txt
bash timecourse/run_timecourse_sections.sh cross 92 2>&1 | tee timecourse/logs/section_92_cross.txt
bash timecourse/run_timecourse_sections.sh cross 93 2>&1 | tee timecourse/logs/section_93_cross.txt
```

Section order: 90, 91, 92, 93. Section 91 reads section 90's output table (mut-unique gene list), so 90 must run first. Sections 92 and 93 also read 90's classification but could reconstruct it independently. The default order enforces 90 first.

## Verification

- All 4 sections complete without error
- Venn diagram counts are internally consistent (ctrl-unique + shared + mut-unique = total per genotype)
- Fisher test p-values are plausible (not NaN or degenerate)
- K119ub table joins without dropping too many genes (the K119ub table has 20,972 genes; timecourse has ~20,900; overlap should be >19,000)
- MeCP2 aging gene derivation produces ~1,282 mut-unique aging genes (matching section 84)
- Output tables in `timecourse/plots/cross/visualizations/tables/`
- Plots in `timecourse/plots/cross/visualizations/90_cross_genotype_overlap/`, `91_*/`, `92_*/`, `93_*/`
