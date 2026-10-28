# early-modality: P12 Early Timepoint Methylation Visualization

## What this project is

This project runs the BAP1-KO differential methylation visualization pipeline on **P12 early-timepoint** data from biomodal's DUET evoC platform. The scripts in `viz_sections/` come from the adult/late-timepoint pipeline in `mariner_hi-c/biomodal/downstream/`. The P12 dataset has a different directory layout, different sample IDs, and the **opposite dominant methylation pattern**.

## Dominant pattern

- Adult/late timepoint: **mC↑ / hmC↓**.
- P12: **mC↓ / hmC↑**. Jai's working hypothesis: these are neurodevelopmental transcription factor genes that should switch off as neurons become postmitotic; in the mutant they stay demethylated and expressed longer.

P12 gene-body counts (q < 0.05, from `logs/section_05_coordinated_changes.txt`):
- 5mC: 4549 decreased vs 531 increased (5080 of 20972 genes, 24.2%)
- 5hmC: 2516 increased vs 252 decreased
- Significant in both marks: 1586 genes
  - mC↓/hmC↑ (dominant, `coord_dominant`): 1404 (88.5%)
  - mC↑/hmC↓ (`coord_opposite`, the adult pattern): 96
  - mC↑/hmC↑: 70
  - mC↓/hmC↓: 16
- Adult key genes Syt1, Trpm3, Cntnap2, Mcu, Cdh8 and Dlgap1 are mC↑/hmC↓ at P12 (figure 05f).

## Ported sections

All sections below run from `run_viz_sections.sh` (the last full run completed with no failures).

### QC, DMR statistics, and coordinated changes

| Section | Description | Notes |
|---------|-------------|-------|
| 01 | Sequencing QC overview | From the upstream summary CSV. |
| 01b | Upstream DUET QC metrics | Spike-in controls, genetic accuracy, coverage, read funnel, context rates, ASM counts. Thresholds parsed from the metric definitions CSV. `tables/01b_upstream_qc_failures.tsv` lists metrics below threshold (0 rows in the last run). |
| 64 | Global autosomal CpG 5mC/5hmC/modC per sample | From the upstream summary CSV. No control–mutant pairing (none is recorded). Welch t-test, Wilcoxon rank-sum, and `lm(value ~ condition + sex)` per mark. 64b: each mutant minus the mean of its 2 same-sex controls. Writes `tables/64_global_methylation_summary.tsv` and `tables/64_statistics.tsv` (read by section 79, not yet ported). |
| 02 | Sample correlation heatmaps | BioQC JSON correlation matrices (all CpGs, not gene bodies). |
| 03 | DMR statistics by region and context | Context baselines from the upstream CSV. CHG/CHH DMRs are shown as "not tested". |
| 43 | DMRs by chromosome | Per-chromosome Fisher's tests for 5mC and 5hmC gene-body DMRs and for each regional mC DMR set (43i), direction per chromosome, chrX removal, top 50 mC genes. |
| 04 | Volcano plots | Bold labels: `KEY_GENES_P12`. Plain labels: top 10 per direction by q-value. |
| 05 | Coordinated changes | Four-quadrant scatter; 05e locus plots for `KEY_GENES_P12`; 05f locus plots for the adult `KEY_GENES`, each subtitle printing the gene's quadrant. |
| 06 | Top DMR genes + Venn overlap | |
| 07 | Effect size distributions | Subtitles report the dominant direction per mark. |
| 08 | GO/KEGG enrichment | GO BP/CC/MF + KEGG for each of the six `DIRECTION_GENE_SETS`, universe = tested genes; `compareCluster` across sets. 08e–08h: top (D10, highest `delta_ratio`) vs bottom (D1, lowest) decile, universe = genes in `demethylation_ratio_all_genes.tsv`. Needs section 22. |
| 09 | Summary statistics | Text from data; CHG/CHH reported as not tested. |
| 23 | Baseline 5hmC vs hmC DMR status (model A only) | `wt_hmc` = mean of the 4 control hmC regional fractions (columns matched by name). Logistic regression `significant ~ wt_hmc` (hmC DMR, either direction); Spearman of `wt_hmc` vs hmC `mod_difference`, overall and per two-window chromatin state. Adult models B/C (H2AK119ub) not run. 23c (model comparison) removed. |
| 79 | Composite of panels A–E (64, 03, 04, 05, 07) | Reads `64_*.tsv` and `coordinated_changes.tsv`. No pairing lines in panel A. Panel F is separate: `viz_sections/browser_configs/79f_tenm4_methylation.yaml`, run with `mariner_hi-c/poster/pub_browser/pub_browser.R`; track scale not verified. |
| 22 | 5hmC/(5mC+5hmC) ratio | Per-gene ratio and `delta_ratio`; per-sample columns matched to `SAMPLES` by name. Writes `tables/demethylation_ratio_all_genes.tsv` (read by 08, 11 and 30). |

### Chromatin state

| Section | Description | Data source | Notes |
|---------|-------------|-------------|-------|
| 10 | Chromatin state (6 marks), 5mC and 5hmC DMRs | Early peaks | Two-window classification (see below). 10d: `coord_dominant` genes; 10d2: `coord_opposite` genes; 10g/10h: 5hmC. 10c/10h heatmaps use whole-gene overlaps. |
| 10f | Expanded 10-mark heatmap, 5mC and 5hmC | Early peaks + late K119ub/ATAC/H3K36 | Subtitle notes late-timepoint marks. |
| 66e | Bivalent methylation (H3K4me3+H3K27me3) | Early peaks | Fisher's test of the dominant direction per mark (5mC: decrease, 5hmC: increase). |
| 30 | Polycomb target genes vs DMR sets | Section 22 table + early H3K27me3 peaks | Universe: the 20,902 genes in `demethylation_ratio_all_genes.tsv`. Three Polycomb definitions: Chromatin State (Repressed_Promoter + Polycomb + Bivalent_Promoter, 3569 genes), Strict (no Bivalent, 3082), H3K27me3 gene-body overlap (3791). Fisher's tests for each definition and each chromatin state against all four DMR sets (mC hyper/hypo, hmC hyper/hypo); BH over all 40 tests. 30d: one facet per DMR set, dominant set first. |

Two-window chromatin state (`annotate_gene_body_chromatin()` in `_shared_config.R`): each gene-body DMR is matched to its own TSS from `GENE_ANNOTATION_FILES$tss_region`. Promoter states (Active/Repressed/Bivalent Promoter) use marks in TSS ± `TSS_THRESHOLD` (2 kb). Distal states (Polycomb, Active/Poised Enhancer) use marks in the rest of the gene body. The priority order and mark rules are the same as `classify_chromatin_state()`.

### Cross-timepoint marks (late-timepoint data, noted in subtitles)

| Section | Description | Data source |
|---------|-------------|-------------|
| 11 | MeCP2 correlation, incl. 11f/11g `delta_ratio` regressions (need section 22) | Adult MeCP2 DiffBind |
| 14 | H2AK119ub correlation | P51 K119ub peaks |

### H2AK119ub on P12 bigwigs

| Section | Description | Data source |
|---------|-------------|-------------|
| 14p12 | H2AK119ub signal at DMR genes (14p12a–e). 14p12b: Gained / Lost at adj.P.Val < 0.05; 14p12e: sign of logFC, no FDR cut. | `data/k119ub_p12_limma_gb.tsv` |

`data/k119ub_p12_limma_gb.tsv` comes from two scripts, run in this order before section 14p12:

1. `scripts/preprocess_k119ub_p12_gene_signal.R`: mean bigwig score per bp per sample over each `mc_dmr` gene (`gb_`), TSS ± 2 kb (`pr_`) and body window (`body_`), with no normalization. Writes `data/k119ub_p12_gene_signal_per_sample.tsv`.
2. `scripts/k119ub_p12_limma.R`: one median-ratio size factor per sample from `gb_`, applied to all three windows; limma on log2(value + 0.69) with `~ batch + condition` and `eBayes(trend = TRUE)` for genes ≥ 0.69 in at least 4 samples. Writes `data/k119ub_p12_limma_{gb,pr,body}.tsv`.

### RNA-seq

| Section | Description | Data source |
|---------|-------------|-------------|
| 20 | Expression of coordinated-pattern genes | `data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx` (P12) |
| 2128 | Quadrant characterization (merged port of 21 and 28): dominant vs other quadrants, opposite vs dominant, all four; effect size, RNA-seq, two-window chromatin state, early loop anchors (own TSS ± 5 kb), GO BP (universe = both groups). Monte Carlo Fisher, `set.seed(42)`. | P12 RNA-seq + early peaks + `LOOP_FILES$early_characterized` |

### Compartments and subcompartments

| Section | Description | Data source |
|---------|-------------|-------------|
| 29 | A/B compartment methylation mapping; mC and hmC shift tests | Early Homer diffcompartments (`inputs/new/`) |
| 66 | Subcompartment methylation | Early CALDER2 labels (250831) |
| 89 | Subcompartment–PC1 cross-validation | Early CALDER2 + early Homer PC1 |
| 90 | 5hmC subcompartment gradient, PC1 regression, mediation comparison | Early CALDER2 + early Homer PC1 |
| 91 | Compartment shift stoichiometry | Early CALDER2 + section 29 output |
| 47 | Regional mC/hmC DMRs at CTCF-anchored early loop anchors (lost vs gained vs background) | `LOOP_FILES$early` (CTCF overlap columns) + regional mC/hmC BEDs (`dedup_by_coordinates`). Dominant-direction tests; every test runs at its own n (no small-n skips); empty groups get an NA row with a reason. |
| 27 | Methylation at early differential loop anchors (27a, 27b, 27d) | `LOOP_FILES$early_characterized` (165 early loops) + section 22 table. GREAT-style and nearest-gene anchor genes. Outcome for 27b/27d: significant mC decrease (dominant direction). `anchor_type` "Other" is its own model level. 27c (H2AK119ub) and 27e (shared anchors) not run. |

### PCA

| Section | Description | Data source |
|---------|-------------|-------------|
| 85 | De novo PCA from regional fractions (condition + sex) | Extract TSVs from `Results/` |
| 85b | BioQC pre-computed PCA | BioQC JSON `pca_data` |

## Data sources

### P12 data in this repo

- **Gene body DMRs**: `Results/gencode.vM25.mouse.genes.annotation/DMR_20261008_101358/`
- **Regional DMRs**: CpG islands (100703), shores (101136), shelves (100903), promoters (101604), TSS (101802). Loaded into `region_dmrs` one row per coordinate set (`dedup_by_coordinates()`; the run stops if repeated coordinates carry different statistics).
- **BioQC JSON**: `Results/BioQC_20261008_095131/biological_qc_report_8_samples_20261008_095131.json`
- **Extract regional fractions**: `Results/gencode.vM25.mouse.genes.annotation/Extract_20261008_100042/` (per-sample mC + hmC gene-body fractions)
- **Upstream QC**: `upstream/reports/evoC_Bap1_run_duet-evoC_Summary.csv` and `evoC_Bap1_run_duet-evoC_Metrics_Definitions.csv`
- **RNA-seq**: `data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx` (DESeq2, 5 ctrl + 5 mut)
- **H2AK119ub bigwigs** (outside the repo, for size): 8 per-sample P12 bigwigs in `/Users/zakiralibhai/bigwigs/k119ub/`, listed in `data/k119ub_p12_samples.tsv` (batches 230815 and 241206, 2 ctrl + 2 mut each). Scores are stored with 2 decimals (`logs/probe_bigwig_score_step_fit.txt`).
- **BigWigs** (outside the repo): merged group CG mC/hmC (`CG_{mc,hmc}_{ctrl,mut}.bw`) in `/Users/zakiralibhai/Documents/young-bws/`. Used by `viz_sections/browser_configs/79f_tenm4_methylation.yaml`. The repo has no `bw/` directory.

### Early Hi-C and annotation (from `mariner_hi-c/`)

- **Homer diffcompartments**: `tads/tad-pc-analysis/inputs/new/diffcompartments.txt`
- **Homer PC1 annotated**: `tads/tad-pc-analysis/output/compartment_analysis_early/compartment_all_annotated.tsv`
- **CALDER2 subcompartments**: `ML/cmpts/outputs/calder2/early/250831_subcompartment_labels_100kb.tsv`
- **Loop annotations**: `peaks/loop_annotation_extended/early/extended_characterized_loops.tsv`
- **Gencode vM25 TSS regions**: `biomodal/downstream/modality/mm10/gencode.vM25.mouse.tss_region.annotation.bed.gz`

### Early ChIP-seq peaks (from `mariner_hi-c/peaks/beds/`)

- H3K27ac: `H3K27acCerebellumEarly2.bed`
- H3K27me3: `H3K27me3CerebellumEarly1.bed`
- H3K4me1: `H3K4me1CerebellumEarly1.bed`
- H3K4me3: `H3K4me3CerebellumEarly2.bed`
- Bivalent: `Bivalent_Cerebellum_Early.bed`
- CTCF: `mariner_hi-c/peaks/CTCF.bed` (no timepoint variant)

### Late-timepoint data (timepoint mismatch, noted in subtitles)

- **MeCP2 DiffBind**: `mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt` (adult)
- **H2AK119ub peaks**: `mariner_hi-c/peaks/intersect/P51_K119ub_{ctrl,mut}_intersect.bed` (P51; used by sections 14 and 10f)
- **ATAC-seq**: `mariner_hi-c/peaks/atac_seq/` (late)
- **H3K36me2/me3**: `mariner_hi-c/biomodal/downstream/peaks/03_2026_H3K36me{2,3} files/` (late)

## Data-driven variables (`_shared_config.R`)

| Variable | Purpose | P12 value |
|----------|---------|-----------|
| `MC_INCREASES` / `HMC_INCREASES` | Is the dominant direction up? | `FALSE` / `TRUE` |
| `COORD_MC_SIGN` / `COORD_HMC_SIGN` | Signs of the coordinated pattern | `-1` / `+1` |
| `MC_DIR_WORD` / `HMC_DIR_WORD` | "increases" or "decreases" | "decreases" / "increases" |
| `COORD_ARROW_LABEL` | Arrow label | "mC↓/hmC↑" |
| `COORD_TEXT_LABEL` | Text label | "mC decreases + hmC increases" |
| `MC_VS_HMC_COMPARISON` | Which mark has more DMRs | "5mC shows more differential genes than 5hmC" |
| `DIRECTION_GENE_SETS` | `mc_hypo`, `mc_hyper`, `hmc_hyper`, `hmc_hypo`, `coord_dominant`, `coord_opposite` | 4549, 531, 2516, 252, 1404, 96 genes |
| `KEY_GENES_P12` | Top 10 `coord_dominant` genes by −log10(mC q) − log10(hmC q) | Tenm4, Sgcz, Galnt2l, Ntn1, Fgfr2, Zfhx3, Agap1, Pard3, Wwox, Shb |
| `KEY_GENES` | Adult-timepoint key genes | Syt1, Zbtb20, Trpm3, Epha3, Mcu, Cntnap2, Lpp, Dlgap1, Arhgap26, Cdh8 |

Section 22 sets `DELTA_RATIO_DOMINANT_SIGN = COORD_HMC_SIGN` (P12: "increased") for its ordering and labels.

Figure titles, subtitles and log lines in the ported sections describe measurements only; they carry no mechanism interpretation (for example "TET impediment" or "DNMT3A recruitment").

## Sample IDs

8 samples. The `-1` / `-2` suffix is a replicate number, not a batch. All samples are batch 3 in the upstream sample sheet; `_shared_config.R` stops if `SAMPLES$batch` disagrees with the upstream CSV.

| Sample ID | Condition | Sex | Batch |
|-----------|-----------|-----|-------|
| evoC-Bap1-P12-ctrl-F-1 | Control | Female | 3 |
| evoC-Bap1-P12-ctrl-M-1 | Control | Male | 3 |
| evoC-Bap1-P12-mut-F-1 | Mutant | Female | 3 |
| evoC-Bap1-P12-mut-M-1 | Mutant | Male | 3 |
| evoC-Bap1-P12-ctrl-F-2 | Control | Female | 3 |
| evoC-Bap1-P12-ctrl-M-2 | Control | Male | 3 |
| evoC-Bap1-P12-mut-F-2 | Mutant | Female | 3 |
| evoC-Bap1-P12-mut-M-2 | Mutant | Male | 3 |

## How to run

```bash
cd /Users/zakiralibhai/early-modality
bash run_viz_sections.sh 2>&1 | tee logs/run_all.txt
```

To rerun only some sections, pass their IDs (the text after `section_` up to the next `_`):

```bash
bash run_viz_sections.sh 11 89 90 2>&1 | tee logs/run_partial.txt
```

Run order matters in two places: section 22 runs before 08, 11 and 30, and section 29 runs before 91. The run script keeps that order, also for a partial run. A partial run reads the current outputs of sections it depends on.

PDFs are written with `cairo_pdf`, which needs XQuartz on macOS.

Logs go to `logs/`, plots to `plots/visualizations/`, tables to `plots/visualizations/tables/`.

## Not yet ported

`PLAN.md` section D lists every unported script in one of three groups: portable now (D1), too adult-specific (D2), and needs P12 data that does not exist yet (D3, with the exact data each one needs). No unported script is ported with late-timepoint data until P12 ChIP data exist.
