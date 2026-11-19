# timecourse/: P12 vs P60 Methylation Timecourse

## What this analysis is

This directory compares CG methylation between P12 (early) and P60 (late) timepoints using biomodal DUET evoC data, run separately for control and mutant BAP1 genotypes. The main pipeline in `viz_sections/` compares ctrl vs mut within P12. This timecourse compares P12 vs P60 within each genotype.

Each genotype has 8 samples: 4 P12 and 4 P60 (2 female + 2 male per timepoint). The modality pipeline was run on Expanse (SDSC) with `--condition-order P12 P60`, so `mod_difference = P60 − P12` in the DMR BEDs. Positive values mean higher methylation at P60.

## Dominant pattern

Both genotypes show the same dominant timecourse pattern: **mC↓ / hmC↑** (P60 relative to P12). The mC decrease and hmC increase at the same loci are coordinated in ~73% of genes significant in both marks.

### Mutant timecourse

- 20,967 genes tested
- 5mC: 10,227 decreased vs 5,212 increased (15,439 significant, 73.6%)
- 5hmC: 17,600 increased vs 184 decreased (17,784 significant, 84.8%)
- Coordinated mC↓/hmC↑: 10,149 genes
- KEY_GENES_TIMECOURSE (mut): Pde7a, Ppp2r2d, Ubp1, Zfp654, Abca3, Cdan1, 1700025G04Rik, 1810013L24Rik, 6430548M08Rik, AC166256.1

### Control timecourse

- 20,966 genes tested
- 5mC: 10,907 decreased vs 5,272 increased (16,179 significant, 77.2%)
- 5hmC: 18,022 increased vs 87 decreased (18,109 significant, 86.4%)
- Coordinated mC↓/hmC↑: 10,814 genes
- KEY_GENES_TIMECOURSE (ctrl): computed from the data; see `plots/ctrl/visualizations/tables/summary_statistics.txt`

## Sample IDs

### Mutant timecourse (8 samples)

| Sample ID | Timepoint | Sex |
|-----------|-----------|-----|
| evoC-Bap1-mut-M | P60 | Male |
| evoC-Bap1-mut-F | P60 | Female |
| evoC-Bap1-mut-M-B2 | P60 | Male |
| evoC-Bap1-mut-F-B2 | P60 | Female |
| evoC-Bap1-P12-mut-M-1 | P12 | Male |
| evoC-Bap1-P12-mut-M-2 | P12 | Male |
| evoC-Bap1-P12-mut-F-1 | P12 | Female |
| evoC-Bap1-P12-mut-F-2 | P12 | Female |

### Control timecourse (8 samples)

| Sample ID | Timepoint | Sex |
|-----------|-----------|-----|
| evoC-Bap1-ctrl-M | P60 | Male |
| evoC-Bap1-ctrl-F | P60 | Female |
| evoC-Bap1-ctrl-M-B2 | P60 | Male |
| evoC-Bap1-ctrl-F-B2 | P60 | Female |
| evoC-Bap1-P12-ctrl-M-1 | P12 | Male |
| evoC-Bap1-P12-ctrl-M-2 | P12 | Male |
| evoC-Bap1-P12-ctrl-F-1 | P12 | Female |
| evoC-Bap1-P12-ctrl-F-2 | P12 | Female |

The P12 samples are the same animals as in the main P12 ctrl-vs-mut pipeline. The P60 samples are from the adult/late-timepoint cohort.

## Ported sections

All sections are parameterized by genotype. The config (`scripts/_timecourse_config.R`) auto-discovers DMR directories, Extract files, and BioQC JSON by latest timestamp.

| Section | Description | Notes |
|---------|-------------|-------|
| 64 | Global gene-body CpG methylation (5mC, 5hmC, modC) | Per-sample means from Extract regional-frac files (gene-body, not genome-wide). Welch t-test and lm(value ~ timepoint + sex). Panel 64b: each P60 minus same-sex P12 mean. |
| 02 | Sample correlation heatmaps | BioQC JSON correlation matrices. Within-P12 / Within-P60 / Between grouping. |
| 03 | DMR statistics by region | 3 panels: region bar, mC vs hmC, direction comparison. No baseline methylation panel (no upstream CSV in timecourse output). |
| 40 | CpG island developmental changes | Nearest-TSS annotation via TxDb. 40a: significance overview (island vs gene body); 40b: direction bars; 40c: volcanos; 40d: coordinated scatter; 40e: island vs gene-body concordance; 40f: top coordinated islands. Exports `40_cpg_island_dmr_annotated.tsv`, significant and coordinated island lists. |
| 04 | Volcano plots | KEY_GENES_TIMECOURSE in bold. |
| 05 | Coordinated changes | Four-quadrant scatter (05a), top 20 bar (05b), locus plots for KEY_GENES_TIMECOURSE (05e). No 05f (adult key genes not applicable). |
| 06 | Top DMR genes + Venn overlap | |
| 07 | Effect size distributions | |
| 22 | 5hmC/(5mC+5hmC) demethylation ratio | Per-gene ratio, delta_ratio = ratio_p60 − ratio_p12. Chromatin state annotation uses early-timepoint ChIP peaks. Exports `demethylation_ratio_all_genes.tsv`. |
| 08 | GO/KEGG enrichment | GO BP/CC/MF + KEGG per direction gene set, compareCluster across sets, delta-ratio decile analysis (08e–08h). |
| 09 | Summary statistics | Text summary of all key numbers. |

### Sections not ported

| Section | Reason |
|---------|--------|
| 01 | Needs upstream summary CSV (sequencing QC metrics), absent from timecourse output |
| 01b | Same reason |
| 10+ | Chromatin state, cross-timepoint marks, H2AK119ub, RNA-seq, compartments, PCA — beyond the scope of this high-level overview |

## Cross-genotype sections

These sections are new to the timecourse. They compare the ctrl and mut timecourses gene by gene. They read the per-genotype output tables, so sections 05 and 22 must have run for both genotypes.

| Section | Description | Notes |
|---------|-------------|-------|
| 90 | Shared and genotype-unique timecourse genes | Venns (90a), counts (90b), effect sizes (90c), top Mutant-unique genes (90d), Mutant vs Control scatter (90e). Writes the gene table that 91, 92 and 93 read. |
| 91 | GO and KEGG enrichment per class | 91a GO, 91b KEGG, 91c compareCluster across the three mC↓/hmC↑ classes. Universe: all section 90 genes. |
| 92 | Classes x H2AK119ub DiffBind | Fisher tests against K119ub Gained and Lost at P12, adult and dev timepoints (92a, 92b). K119ub class composition per timecourse class (92c). Universe per timepoint: section 90 genes with any K119ub peak. |
| 93 | Classes x MeCP2 aging genes | Re-derives the stored section 84 result and stops on a mismatch. Then runs Fisher tests against the timecourse classes (93a, 93b). |
| 94 | Genes that gain 5hmC in Control and not in Mutant | The focused analysis. 5mC status per genotype (94a), Mutant vs Control change (94b), Fisher tests against K119ub Gained, MeCP2 Mutant-unique aging genes and the late DMR set (94c, 94d), K119ub logFC (94e), top genes (94f), GO BP and KEGG (94g). Reads the section 92 and 93 gene tables. |
| 96 | CpG island cross-genotype comparison | Reads section 40 output from both genotypes. 96a: Venn overlaps (mC sig, hmC sig, coordinated); 96b: effect-size scatter (ctrl vs mut per island); 96c: summary bar of shared/unique counts. Exports `96_cpg_island_cross_genotype.tsv`. |

### Class definitions

Section 90 gives each gene one class per definition, in `90_cross_genotype_gene_table.tsv`. The classes are `Mutant-unique`, `Control-unique`, `Shared` and `Neither`.

| Column | A genotype counts a gene as a member when |
|--------|------------------------------------------|
| `coord_class` | The gene has q < 0.05 in both marks, with mC↓ and hmC↑. |
| `any_sig_class` | The gene has q < 0.05 in mC or hmC, in either direction. |
| `opposite_class` | The gene has q < 0.05 in both marks, with mC↑ and hmC↓. |

A class compares q < 0.05 calls from two separate tests. It does not test the difference between genotypes. A `coord_class` Mutant-unique gene can still have a significant change in Control in one mark. `90_mutant_unique_coordinated_control_status.tsv` gives the Control status of those genes.

### Section 94 gene sets

Section 94 gives each gene an `hmc_rise_class`, from q < 0.05 and a positive 5hmC change in each genotype. The focal set is `Control only`: a significant 5hmC increase in Control and none in Mutant. `Mutant only` is the comparison set. The concordant subset is `Control only` genes with a significant 5mC increase in Mutant.

`Control only` means the Mutant 5hmC increase did not reach q < 0.05. The Mutant estimate can still be above 0. `94_focal_mutant_hmc_status.tsv` gives this split.

### Section 84 reference

The stored section 84 result is in `mariner_hi-c/biomodal/downstream/plots/visualizations/tables/84_aging_methylation_overlap.tsv`. Its coordinated set comes from the late-timepoint `control__mutant` DMR files in that repo, with mC higher and hmC lower in Mutant (`mod_difference` = Mutant − Control). The timecourse classes are P60 vs P12 within one genotype, with mC↓/hmC↑ as the dominant pattern. Section 93 reports both, and their odds ratios do not measure the same comparison.

That pipeline uses the same eight sample IDs as the P60 samples listed above. The `Late DMR set` rows in section 93 therefore compare two results that share samples, so those two results are not independent. The MeCP2 aging genes come from separate ChIP data.

## Data sources

### Modality pipeline output

- **Mutant**: `outputs_CG_mut_timecourse/Results/` (run completed, all DMR and Extract directories have duplicate timestamps; the config uses the latest)
- **Control**: `outputs_CG_ctrl_timecourse/Results/` (same structure)

Each contains:
- Gene-body DMRs: `gencode.vM25.mouse.genes.annotation/DMR_*/DMR_{mc,hmc}_P12__P60_*.bed` (14 columns with gene Name)
- Regional DMRs: CpG islands (13 columns), shores, shelves, promoters, TSS regions
- Extract regional-frac: `gencode.vM25.mouse.genes.annotation/Extract_*/Extract_{mc,hmc}_regional-frac_*.tsv.gz`
- BioQC JSON: `BioQC_*/biological_qc_report_8_samples_*.json` (sample groups: P12/P60)

No upstream summary CSV exists in the timecourse output.

### Early-timepoint ChIP peaks (for section 22 chromatin state)

Same peaks as the main pipeline, from `mariner_hi-c/peaks/beds/`: H3K27ac, H3K27me3, H3K4me1, H3K4me3, Bivalent (Early), CTCF.

### Cross-genotype inputs

- `data/PI/p12/`: P12 H2AK119ub DiffBind peak BEDs from the PI. Up = gained in mutant. 3-column BED, no gene annotation. Peaks annotated to nearest gene via ChIPseeker in sections 92 and 94.
- `data/PI/adult/`: Adult H2AK119ub DiffBind peak BEDs. Variable-width full peaks.
- `data/PI/dev/`: Developmental H2AK119ub DiffBind (P12 vs adult) peak BEDs.
- `mariner_hi-c/biomodal/downstream/peaks/MeCP2_{ctrl,mut}_adultvsyoung_diffbind_results.txt`: MeCP2 aging DiffBind results.
- `mariner_hi-c/biomodal/downstream/plots/visualizations/tables/`: `84_aging_methylation_overlap.tsv`, `mecp2_coordinated_genes.tsv` and `demethylation_ratio_all_genes.tsv` from section 84.

## How to run

```bash
cd /Users/zakiralibhai/early-modality

# All sections for one genotype
bash timecourse/run_timecourse_sections.sh mut 2>&1 | tee timecourse/logs/run_all_mut.txt
bash timecourse/run_timecourse_sections.sh ctrl 2>&1 | tee timecourse/logs/run_all_ctrl.txt

# Specific sections
bash timecourse/run_timecourse_sections.sh mut 64 02 04 2>&1 | tee timecourse/logs/run_partial.txt

# Cross-genotype sections (after sections 05 and 22 have run for ctrl and mut)
bash timecourse/run_timecourse_sections.sh cross 2>&1 | tee timecourse/logs/run_all_cross.txt
```

Per-genotype section order: 64, 02, 03, 40, 04, 05, 06, 07, 22, 08, 09. Section 22 must run before 08. Section 40 is independent. All others are independent.

Cross-genotype section order: 90, 91, 92, 93, 94, 96. Section 90 must run before 91, 92 and 93. Sections 92 and 93 must run before 94. Section 40 (ctrl and mut) must run before 96.

## Output locations

```
timecourse/plots/{genotype}/visualizations/       — plot directories (PDF + SVG + JPG)
timecourse/plots/{genotype}/visualizations/tables/ — TSV tables and summary text
timecourse/plots/cross/visualizations/             — cross-genotype plot directories, one per section
timecourse/plots/cross/visualizations/tables/      — cross-genotype TSV tables
timecourse/logs/                                   — per-section per-genotype logs
```

## Scripts

```
timecourse/scripts/_timecourse_config.R            — shared config, parameterized by genotype or "cross"
timecourse/scripts/section_02_correlation.R
timecourse/scripts/section_03_dmr_statistics.R
timecourse/scripts/section_40_cpg_island_developmental.R
timecourse/scripts/section_04_volcano_plots.R
timecourse/scripts/section_05_coordinated_changes.R
timecourse/scripts/section_06_top_genes.R
timecourse/scripts/section_07_effect_size.R
timecourse/scripts/section_08_enrichment.R
timecourse/scripts/section_09_summary.R
timecourse/scripts/section_22_demethylation_ratio.R
timecourse/scripts/section_64_global_methylation_levels.R
timecourse/scripts/section_90_cross_genotype_overlap.R
timecourse/scripts/section_91_mutant_unique_enrichment.R
timecourse/scripts/section_92_k119ub_timecourse_enrichment.R
timecourse/scripts/section_93_mecp2_aging_timecourse.R
timecourse/scripts/section_94_hmc_rise_lost_in_mutant.R
timecourse/scripts/section_96_cpg_island_cross_genotype.R
timecourse/run_timecourse_sections.sh              — runner script
```

## Design: `_timecourse_config.R`

The config takes `GENOTYPE` ("ctrl" or "mut") as its first command-line argument. It auto-discovers the latest DMR directory, Extract directory, and BioQC JSON per annotation type (each has 2 duplicate directories with identical data; the latest timestamp is used). Sample metadata (sample_id, timepoint, sex) is built from the BioQC JSON rather than hardcoded.

Key variables available to section scripts:
- `GENOTYPE`, `GENOTYPE_LABEL` ("Control" / "Mutant")
- `GROUP_LABELS` = list(group1 = "P12", group2 = "P60")
- `mc_dmr`, `hmc_dmr`, `region_dmrs` — loaded and deduplicated DMR data
- `bioqc` — parsed BioQC JSON
- `SAMPLES` — data.frame with sample_id, timepoint, sex, genotype, short_name
- `EXTRACT_PATHS` — per-sample regional-frac TSV paths
- `DIRECTION_GENE_SETS`, `KEY_GENES_TIMECOURSE`, `COORD_ARROW_LABEL`, etc.
- `COLORS$timepoint` = c("P12" = "#2166AC", "P60" = "#B2182B")
- All chromatin state helpers for section 22

With `GENOTYPE <- "cross"`, the config loads packages and defines helpers and paths. It skips directory discovery, DMR loading and `SAMPLES`. Output goes to `timecourse/plots/cross/visualizations/`. Sections 90-94 use these additions:
- `load_genotype_summary(genotype)` — reads one genotype's section 22 and section 05 tables and returns its gene sets. It stops if the dominant pattern is not mC↓/hmC↑, or if the two tables disagree.
- `load_cross_genotype_table()` — reads section 90's gene table.
- `fisher_overlap()`, `plot_observed_vs_expected()`, `plot_fisher_forest()` — the Fisher test and its plots.
- `K119UB_P12_LIMMA`, `MECP2_AGING_FILES`, `SECTION_84_TABLES` — input paths.
- `COLORS$genotype`, `COLORS$cross_class`
