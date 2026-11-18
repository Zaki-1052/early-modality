# P12 early-modality: review of ported scripts, gene sets, QC, and port triage

## Context

The `viz_sections/` scripts came from the adult run (`mariner_hi-c/biomodal/downstream/`). The adult data showed mC↑/hmC↓. The P12 data shows the opposite: mC↓/hmC↑. `_shared_config.R` sets the direction variables from the data (`COORD_MC_SIGN`, `COORD_HMC_SIGN`, `MC_DIR_WORD`, `MECHANISM_TEXT`, and others), but several ported scripts still hardcode the adult direction. This plan does four things:

- (A) It lists every remaining adult-direction reference and code bug in the 22 ported scripts.
- (B) It defines which gene sets each analysis runs on, GO/KEGG first.
- (C) It wires in the upstream QC CSV and adds a QC panel set.
- (D) It sorts every unported script into one of three groups: portable now, too adult-specific, or needs young data. Group D names the exact data each script needs.

The review was read-only. I ran no R. Every number below comes from your existing logs (`logs/*.txt`) or tables (`plots/visualizations/tables/`).

On approval, step 1 is to copy this plan to `PLAN.md` in the repo root.

---

## A. Review of the ported scripts: findings

### A1. Documents disagree with the logs (the "96 genes" claim)

- `CONTEXT.md` line 16 says "96 genes show the coordinated mC↓/hmC↑ pattern (~6%)". `early_modality_walkthrough.html` says the same in 4 places.
- The current log (`logs/section_05_coordinated_changes.txt:49`) says **1404 of 1586 (88.5%)** genes are mC↓/hmC↑.
- The 96 comes from commit `3278f66`. Its log line reads "96 genes show coordinated mC↑/hmC↓ pattern (6.1%)". That was the adult quadrant, from the run before the direction became data-driven.
- Quadrant counts in `coordinated_changes.tsv` (a subagent re-derived these from the BEDs):

  | Quadrant | Genes |
  |---|---|
  | mC↓/hmC↑ | 1404 |
  | mC↑/hmC↓ | 96 |
  | mC↑/hmC↑ | 70 |
  | mC↓/hmC↓ | 16 |

- The walkthrough also says GO/KEGG ran "on mC-hypomethylated gene set". The code runs it on the mC-hypermethylated set (see A2).

### A2. Code that hardcodes the adult direction or adult claims

The fix column below is what I propose. Items marked **(bug)** are wrong output today.

| Script:line | Problem | Evidence | Proposed fix |
|---|---|---|---|
| `section_08_enrichment.R:16-22` **(bug)** | GO/KEGG runs only on `mod_difference > 0` mC genes (531 genes, the P12 minority). The subtitle says "Hypermethylated genes". You asked for hmC-hyper; neither hmC-hyper nor mC-hypo is run. | code | Replace with the gene-set loop in section B. |
| `section_08_enrichment.R:25,124` | `tryCatch` turns any enrichment error into a `cat()` line and continues. This is a swallowed error (your rule decides this one). | code | Remove the `tryCatch`; let errors stop the script. |
| `section_08_enrichment.R` (all `enrichGO`/`enrichKEGG` calls) | No `universe =` argument, so the background is all annotated mouse genes, not the ~21k genes tested. | code | Universe choice. **NEEDS YOU** (question 1). |
| `section_10_chromatin_state.R:28` **(bug)** | `coordinated_pattern = (mc_diff > 0 & hmc_diff < 0)` is hardcoded. So 10d and 10e plot the 96 mC↑/hmC↓ genes and call them "coordinated". | code; walkthrough line "Chromatin state distribution for the 96 coordinated mC↓/hmC↑ genes" | Use `sign(mc_diff) == COORD_MC_SIGN & sign(hmc_diff) == COORD_HMC_SIGN`, the same as section 05. |
| `section_10_chromatin_state.R:331,356` | Titles "Coordinated mC↑/hmC↓ Genes" and "Genes showing mC increase + hmC decrease pattern" are hardcoded. | code | Use `COORD_ARROW_LABEL` / `COORD_TEXT_LABEL`. |
| `section_10_chromatin_state.R:171` | The subtitle says "(Late timepoint)". The config now loads early peaks (`H3K27acCerebellumEarly2.bed`, etc.). | config lines 60-67 | Change to "Early (P12) peaks". |
| `section_10_chromatin_state.R:205` | The subtitle "Do hypermethylated genes have specific chromatin signatures?" is adult framing. | code | Neutral wording, or name the dominant direction with `MC_DIR_WORD`. |
| `section_66e_bivalent_methylation.R:88,90` **(bug)** | `build_direction_bar()` tests the "dominant direction" with `COORD_MC_SIGN` (−1) for both marks. For hmC this tests hmC decrease, the minority (252 genes), so the hmC odds ratio is inverted. | code | Pass the sign as an argument: `COORD_MC_SIGN` for mC, `COORD_HMC_SIGN` for hmC. |
| `section_91_compartment_shift_stoichiometry.R:330-372` **(wrong claim)** | Panel 91e has a hardcoded subtitle: "Genes with more 5hmC substrate show larger decreases — production blocked, not active removal". The annotation adds "TET impediment prediction: higher baseline → larger loss". The P12 log says Spearman rho = **+0.0948**, so higher baseline goes with a larger hmC increase, which is the opposite of the claim. | `logs/section_91…txt:140` | Neutral title. Annotation shows rho and p only. The mechanism wording goes to question 4. |
| `section_07_effect_size.R:27-32,46-51` | Subtitles hardcode "Hyper-only" for mC and "Hypo-only" for hmC. These are the adult dominant directions, so the P12 figure shows the minority sets. | code | Report the dominant direction from `COORD_MC_SIGN` / `COORD_HMC_SIGN`. Labels come from `MC_DIR_WORD` / `HMC_DIR_WORD`. |
| `section_05_coordinated_changes.R:178,207-224` **(wrong label)** | The locus plots for Syt1, Zbtb20, Trpm3 and Cntnap2 all carry the subtitle "Coordinated pattern". The 05 composite says "mC decreases + hmC increases pattern". In P12, Syt1, Trpm3, Cntnap2, Mcu, Cdh8 and Dlgap1 are all **mC↑/hmC↓**, the minority quadrant. Zbtb20 and Lpp have non-significant mC. | `coordinated_changes.tsv` rows; `logs/section_04…txt` | Compute each gene's quadrant and significance and print it in the subtitle. Gene choice goes to question 3. |
| `section_09_summary.R:108,111` **(wrong claim)** | Two hardcoded "KEY FINDINGS" lines are not checked against the data. Line 111, "NON-CpG: No significant changes in CHG/CHH contexts", is untested: P12 has no CHG/CHH DMR run. Line 108 is "Gene bodies (NOT promoters or CpG islands)". Line 121 names a script that no longer exists. | config lines 41-56 | Line 111: "CHG/CHH: not tested for P12". Line 108: build it from the `region_dmrs` counts. Line 121: replace with the real script name. |
| `section_03_dmr_statistics.R:96-125` **(will become wrong)** | When `upstream` loads (part C), this block draws CHG/CHH as "0 significant DMRs / No Signal" with the subtitle "No significant changes in non-CpG methylation". Those zeros are placeholders, not results. | code | Keep the baseline-by-context panel (real values from the CSV). Replace the DMR-by-context panel with a CG-only bar; CHG/CHH are labelled "not tested". |
| `section_29_ab_compartment_methylation_mapping.R:653-670` | The printed interpretation is the adult chain ("BAP1 loss -> TET impairment -> DNMT3A redistribution"). The four Fisher tests themselves cover both directions, so the statistics are fine. The shift tests (`:282-295`) cover mC only. | code; log lines 172-186 | Neutral interpretation text. Add the matching hmC shift tests (B->A → hmC hyper, A->B → hmC hypo). This is additive. |
| `section_90_5hmc_subcompartment_gradient_mechanism.R:536-538,886,937,1037-1040` | Tables and titles label results "TET impediment" vs "DNMT3A recruitment", which is the adult dichotomy. `90_mechanism_summary.tsv` and `90_gradient_steepness_bootstrap.tsv` store these words in their `favors`/`interpretation` columns. | code | **NEEDS YOU** (question 4). |
| `section_20_coordinated_rnaseq.R:5-7,108-113` | The header comment says "coordinated mC up/hmC down genes". Variables `q4_genes`, `q4_rna`, `n_q4` and `bar_q4` are named after the adult quadrant (Q4 = mC up/hmC dn in this same file, line 74), but they now hold the dominant quadrant (Q2 for P12). The logic is correct, because it uses `coordinated_pattern`. | code | Rename to `coord_genes`, `coord_rna`, `n_coord`, `bar_coord` and fix the comments. No output changes. |
| `section_20_coordinated_rnaseq.R:394-395` | 20d draws black borders on "predicted" cells: mC Up→Expr Down and mC Down→Expr Up. That is the promoter-methylation expectation. These are gene-body DMRs. The P12 table is mC Down: 178 down / 245 up, and mC Up: 161 down / 5 up. | log | **NEEDS YOU** (open question O2). |
| `section_11_mecp2_correlation.R:4-9`, `section_14_h2ak119ub_correlation.R:4-11` | Header comments state the adult hypothesis ("hypermethylated DMRs should show INCREASED MeCP2"). The code itself is symmetric and uses COORD signs. | code | Rewrite the header comments to state what the code computes. |
| `section_85_qc_pca_sex.R:5-6` | The header comment claims "PC1=condition and PC2=sex", which is not verified for P12. `batch` is computed (line 62) but not plotted. | code | Comment states only what the code does. Batch display depends on open question O1. |
| `section_02_correlation.R:68,88` | Titles say "(Gene Bodies)". The BioQC JSON (`zarr_summary.context = CG`, 21,908,008 contexts; the command runs on the whole CG zarr store) shows the correlation is over all CpGs, not gene bodies. | JSON | Title: "(all CpGs, BioQC)". |
| `section_01_qc_overview.R:93` | The subtitle adds "(excellent)", which is commentary. | code | Remove the word. |

### A3. Output bug in every section that prints ↑/↓/→

- `utils/multi_format_output.R:65` calls `ggsave(pdf_path, …)` with the default `pdf()` device.
- Six logs show `conversion failure on 'mC↓/hmC↑' in 'mbcsToSbcs'`: sections 05, 07, 10, 90, 91, and `run_all.txt`. In those PDFs the arrows are lost or replaced. The SVG and JPG are not affected.
- Fix: `device = cairo_pdf` in `save_multiformat_ggplot`. Also check `save_multiformat_base` and `save_multiformat_pheatmap` in the same file.
- Before I edit, you run this check: `Rscript -e 'print(capabilities("cairo"))'`

### A4. Code that hides failures (your rules decide these fixes)

- `utils/multi_format_output.R:24-28`: it auto-installs `svglite` when it is missing. Fix: plain `library(svglite)`.
- `_shared_config.R:280-284` (`load_dmr_bed`) and `:361-364` (`load_chip_peaks`): on a missing file they `warning()` and return NULL. Callers then skip work. Fix: `stop()`.
- `_shared_config.R:595-601`: a missing upstream CSV sets `upstream <- NULL`. Sections 01 and 03 then skip their panels. Fix: once part C sets the real path, use `stopifnot(file.exists(...))`. Remove the `if (!is.null(upstream))` branches in 01 and 03.
- `section_10_chromatin_state.R:54-56`: "Some histone mark peak files not found. Skipping Section 10." Fix: `stop()`.

These are shared-config changes, so they affect every section. If a currently-ported section depended on a silent skip, it will now stop loudly. That is the intended outcome.

### A5. Things I found that are surprises, not fixes. **NEEDS YOU**

1. **Batch metadata.**
   - `_shared_config.R:189` sets `batch = c(1,1,1,1,2,2,2,2)`, keyed on the `-1` / `-2` sample suffix.
   - The upstream CSV and the BioQC `sample_sheet` give `batch = 3` for all 8 samples.
   - I do not know whether `-1` / `-2` is a real batch or only a replicate number. See O1.
2. **Section 10 TSS distance.**
   - The log says "DMRs <= 2kb from TSS: 5009 (98.6%)".
   - The DMR interval is the whole gene body, so it contains its own TSS and the distance is 0.
   - So `classify_chromatin_state()` gives almost every gene-body DMR a "promoter" class. Active_Promoter is 55.4%, and that comes from how the intervals are built.
   - The adult run had the same issue. I propose no fix here; this is for you to decide.
3. **Coverage.**
   - BioQC `sample_coverages` shows ctrl-M-1 at 30.2x.
   - The other seven samples are 16.9–20.9x.
   - This is a raw value only.
4. **Adult key genes go in the adult direction at P12.**
   - Syt1, Trpm3, Cntnap2, Mcu, Cdh8 and Dlgap1 are all mC↑/hmC↓ at P12. Syt1: mC +1.30%, hmC −0.70%.
   - This is a raw observation. It drives question 3.

---

## B. Gene sets per analysis

Six sets are defined once, in a new helper in `_shared_config.R`: `build_direction_gene_sets()`. It returns named character vectors of genes (q < `Q_THRESHOLD`).

| Set name | Definition | P12 n |
|---|---|---|
| `mc_hypo` | mC sig, `mod_difference < 0` | 4549 |
| `mc_hyper` | mC sig, `mod_difference > 0` | 531 |
| `hmc_hyper` | hmC sig, `mod_difference > 0` | 2516 |
| `hmc_hypo` | hmC sig, `mod_difference < 0` | 252 |
| `coord_dominant` | sig in both, signs = `COORD_MC_SIGN` / `COORD_HMC_SIGN` | 1404 |
| `coord_opposite` | sig in both, signs = `-COORD_MC_SIGN` / `-COORD_HMC_SIGN` | 96 |

Each name describes the data, not the timepoint, so the same code is correct on adult data.

**Section 08 (rewrite, additive outputs)**
- For each selected set (question 2), run `enrichGO` for BP, CC and MF, plus `enrichKEGG`, with the universe from question 1.
- Outputs go to `plots/visualizations/08_enrichment_<set>/08_<set>_{go_bp,go_cc,go_mf,kegg}` and `tables/enrichment_<set>_{go_bp,…}.tsv`.
- One `compareCluster` dotplot across all selected sets for GO BP and for KEGG: `08_enrichment_compare_sets`.
- The old `08a`–`08d` files stay on disk unchanged. The new code does not write those names.
- 08e–08h (delta-ratio deciles) stay as they are until section 22 is ported. Their "TET-impaired" labels get fixed then.

**Other sections, same sets**
- 10 and 10f: add an hmC block beside the existing mC block. It covers chromatin state of sig hmC DMRs by `hmc_hyper` / `hmc_hypo`, as new figures `10g_hmc_chromatin_state_distribution` and `10h_hmc_chip_mark_overlap_heatmap`. Today sections 10 and 10f use only mC DMRs.
- 10d and 10e: `coord_dominant`, after the A2 fix. Add `10d2` for `coord_opposite` so the 96 adult-pattern genes are still shown, now under the correct label.
- 20: unchanged sets. 20a–c already use `coord_dominant`.
- 66e: unchanged sets; only the A2 sign fix.

---

## C. Upstream QC (`upstream/reports/`)

1. **Config.** `DATA_PATHS$upstream_csv` changes to `upstream/reports/evoC_Bap1_run_duet-evoC_Summary.csv`.
   - That CSV has every column sections 01 and 03 read: `bamlet_mapped_reads_genome`, `bamlet_mapped_bases_cigar_genome`, `bamlet_prop_duplicated_reads_genome`, `bamlet_mean_phred_genome`, `condition` (lowercase `control`), and `modality_summary_{cg,chg,chh}_autosomes_*`.
   - Its sample IDs match `SAMPLES$sample_id`.
   - Add `metrics_definitions_csv` for `evoC_Bap1_run_duet-evoC_Metrics_Definitions.csv`.
2. **Sections 01 and 03** then draw their skipped panels, with the A2/A4 fixes applied.
3. **New `section_01b_upstream_qc_metrics.R`** (additive). Every panel is per sample, coloured by condition, with the metric `name` from the definitions CSV as the title:
   - **01b-a, spike-in controls.**
     - Metrics: `dqs_lambda_modc_sensitivity`, `dqs_lambda_mc_sensitivity`, `dqs_puc19_modc_specificity`, `dqs_lambda_hmc_specificity`, `dqs_puc19_mc_specificity`, `dqs_puc19_hmc_specificity`, `dqs_ss_sq2hmc_percent_hmc_at_hmc`.
     - Dashed threshold lines where the definitions CSV states one: ≥95%, ≥93%, ≥99%, ≥95%.
     - The thresholds are parsed from the `definition` text by regex. The script stops if a stated threshold cannot be parsed.
   - **01b-b, genetic accuracy.** `gen_acc_long_ctrl_overall_accuracy` (≥99.9% line) and the A/C/G/T accuracies.
   - **01b-c, coverage.** `qlmap_mean_cov_excl_ns`, the `qlmap_perc_cov_*` curve (1x–30x), `cpg_cov_to_gw_cov_incl_ns` (0.5 reference line) and `tss_coverage_bias_ratio` (1.0 reference line).
   - **01b-d, read funnel.** From `prelude_general_stats_total_reads_processed` through trimmed (`prelude_naive_resolve_attempted_resolve_reads`), resolved (`prelude_general_stats_total_reads_retained`) and mapped with duplicates (`bamlet_inc_duplicates_reads_genome`), to deduplicated (`bamlet_mapped_reads_genome`).
   - **01b-e, context rates.** CG/CHG/CHH autosome modC, plus the `modality_summary_*_MT_c` mitochondrial C rates.
   - **01b-f, ASM counts.** Every `asm_*_count`.
   - Tables:
     - `tables/01b_upstream_qc_long.tsv`, with all numeric metrics in long format and a `threshold`/`passes` column where a threshold exists.
     - `tables/01b_upstream_qc_failures.tsv`, with the rows that fail a threshold. The script prints them to the log.
4. **Global CG mC/hmC/modC per sample** is section 64's job. Section 64 is in the "portable now" list (D1), so 01b does not duplicate it.

---

## D. Port triage of the unported scripts

Two read-only agents read every unported script. Problems that affect all of them:

- They source `scripts/viz_sections/_shared_config.R`, which is the adult layout.
- Sections 13, 21, 28, 31, 35, 47 and `poster_syt1_crop.R` use `LOOP_FILES$late`, which is no longer defined.
- No unported script uses the COORD variables.

### D1. Portable now (P12 or early-matched data exists)

| Section | What changes | Notes |
|---|---|---|
| 22 demethylation ratio | **(silent bug if ported as-is)** Lines 107-116 rename extract columns 4:7 in adult order (ctrl-M, mut-M, ctrl-F, mut-F). The P12 order is ctrl-M-1, ctrl-M-2, ctrl-F-1, ctrl-F-2, mut-M-1, … The per-sample block would compare ctrl with ctrl and not error. Map columns by name, as section 85 does. Make the direction text and the top-N ordering use the COORD signs. | Unblocks 08e–h, 30, 27, 61a/b, 68–70, 78a–c and 81 A/C. |
| 30 Polycomb target enrichment | Runs after 22. Reframe 30d/30f around the dominant direction; drop the DNMT3A text. | Directly tests Jai's neurodevelopmental-TF / Polycomb idea. |
| 36 permutation domains | Use the early `tads/tad-pc-analysis/inputs/new/diffcompartments.txt`. Pick the dominant set in 36c. | regioneR/regioneReloaded install status not verified. |
| 43 CG exploratory | Source path, line 665 conclusion text, header. | All P12. |
| 45 Field chr8 comparison | Swap the RNA xlsx to P12. Make the trisomy text at lines 776-777 data-driven. | Cross-species reference. |
| 47 CTCF anchor methylation | Use `LOOP_FILES$early` and the COORD signs. | Only 105 CTCF+ differential early loops (67 lost / 38 gained), so power is low. |
| 64 global methylation levels | Uses the part C CSV. Make the subtitles at lines 272, 316 and 335 data-driven. Compute the zoom ranges at lines 140-143 from the data. | All P12. |
| 79 Figure-1 composite A–E | After 64. COORD-drive lines 294-315 and 426. Panel F needs a new browser YAML on `bw/bigwig/{mc,hmc}`. | |
| 21 (merged with 28) coordinated-vs-other characterization | Use `coord_dominant`. Port the effect-size, P12 RNA, early chromatin, early-loop and GO dimensions. Adult ATAC/K119ub/H3K27ac/MeCP2 dimensions stay off unless you choose mismatch ports. | 28 is the same analysis aimed at the adult quadrant. |
| 23 Model A only | Baseline-hmC predictor; fix the column parsing (same bug as 22). | Models B/C need P12 K119ub. |
| 27 a, b, d | Early loops at `loops/outputs/250831-early_outputs/merged_loops/characterized_loops.tsv` plus 22. | 165 early differential loops. |
| 46 genome browser | P12 per-sample bigwigs exist in `bw/bigwig/`. CpG annotation is at `mariner_hi-c/biomodal/downstream/modality/mm10/`. | No P12 RNA bigwig; adult histone tracks are mismatch-optional. |
| Partial panels | 61a/b, 74b–d, 78a–c, 80 A/C/D, 81 A/C. All P12 methylation only, after 22. | Mechanism wording follows question 4. |

### D2. Too adult-specific; no port

- **24 DNMT3A prediction:** predicts hypermethylation, which is the P12 minority.
- **26 TET-KO attenuation:** assumes hmC loss.
- **28 as written:** folded into 21.
- **42:** no P12 gene reaches q < 1e-300. Min q is 3.6e-233 for mC and 3.8e-120 for hmC.
- **75:** adult MeCP2 internal consistency.
- **77, 83, 84:** MeCP2 aging trajectories. 83 also hardcodes adult `stopifnot` values, such as `fisher_or == 5.13`; P12 is 3.905.
- **81, 82, 86, 87 as written:** adult mechanism figures.
- **88:** adult supplemental figure with asserted adult stats.
- **92:** WGBS/EM-seq method comparison.
- **93:** grant figures.
- **`poster_syt1_crop.R`.**
- **`compare_shallow_vs_deep.R`:** run-4 vs run-5.
- **Runners** `run_all_sections.sb`, `run_browser.sb`, `run_permutation.sb`: Expanse paths. Use the root `run_viz_sections.sh` pattern instead.

### D3. Good in principle; needs P12 data that does not exist yet

| Missing P12 data (exact) | Sections it unblocks |
|---|---|
| **P12 H2AK119ub**: ctrl/mut condition peak BEDs (the `*_intersect.bed` equivalents), differential peaks, merged ctrl/mut bigwigs → `data/k119ub_gene_signal.tsv` via `preprocess_k119ub_bigwig.R` | 14 (matched rerun), 17, 18, 23 B/C, 25, 48, 59, 61h–k, 67, 71, 72, 73, 76, 49 (K119ub arm) |
| **P12 MeCP2 CUT&RUN**: mut-vs-ctrl DiffBind table plus ctrl/mut bigwigs. Young P12/P13 counts already exist in `mariner_hi-c/biomodal/downstream/peaks/MeCP2_{ctrl,mut}_adultvsyoung_normalized_counts.csv`; no young mut-vs-ctrl contrast has been run. | 11 (matched rerun), 15, 16, 31, 56–58, 59–63, 65, 67–71 |
| **P12 ATAC**: consensus ctrl/mut peaks, up/down differential peaks, bigwigs | 12, 13, 15, 16, 35 A/B, 73 |
| **P12 H3K27ac mut condition peaks** (only ctrl exists) | 19, 49 (K27ac arm) |
| **P12 DiffBind** for ATAC/K27ac/K27me3/K119ub. `peaks/new/P12_H3K27me3_{up,down}.bed` exists and could drive a K27me3-only arm. | 33, 34, 37 (parts), 76 |
| **P12 H3K36me2 / H3K36me3** DiffBind + up/down BEDs | 38, 39, 40, 41 |
| **P12 CHG/CHH**: modality DMR + regional extracts for CHG and CHH, CHG/CHH merged bigwigs. Ecker bigwigs are not found locally. | 32, 51, 53, 57, 58; also the 03 context-DMR panel and the 09 non-CpG line |
| **P12 allele-specific methylation** outputs (`{sample}.mC.asm.csv` / `.hmC.asm.csv` from the DUET run) | 44 |
| **HOMER** on P12 DMR BEDs (`mc_hypo`, `hmc_hyper`, `coord_dominant` vs discordant) | 50, 49 (methylation A-series) |
| **P12 modality run** on the sub-gene-feature / metagene BEDs (`prepare_section52_beds.R`) | 52 |
| **Early TAD methylation signal** `tad_methylation_signal_early.tsv` from `compute_tad_methylation.R` with early TADs (`tads/results/early/tadcompare/`) and `bw/merged/` | 54 (CG part); 55 also needs P12 MeCP2 bigwigs |
| **Early shared-anchor tables** (`shared_anchor_analysis.R --timepoint early`) | 27e |
| **P12 RNA-seq bigwigs** | 46 RNA track, 79 F RNA track |

**Mismatch-port option.** You can port these now with adult data and a "late timepoint" subtitle, like 11 and 14: 12, 15, 16, 17, 18, 19, 56, 65, 68, 69, 70, and the adult arms of 21, 27c and 46. I do not port these unless you ask.

---

## Decisions from the 2026-10-10 questions (your answers, quoted)

- **GO universe:** "Tested genes (Recommended)".
  - mC sets use `universe = mc_dmr$gene`.
  - hmC sets use `hmc_dmr$gene`.
  - Coordinated sets use `intersect(mc_dmr$gene, hmc_dmr$gene)`.
  - Each universe is converted to ENTREZID with the same `bitr()` call as the genes.
- **GO sets:** "Dominant: mc_hypo + hmc_hyper, Coordinated: coord_dominant, Minority: mc_hyper + hmc_hypo, Adult-pattern: coord_opposite". That is all six sets in section B. The `compareCluster` figure covers all six.
- **Key genes:** "Data-driven top coord".
  - New config value `KEY_GENES_P12`: the top `N_KEY_GENES_P12` `coord_dominant` genes by `combined_effect`.
  - It is computed in `_shared_config.R` after direction detection. `N_KEY_GENES_P12 <- 10` is my proposed default; you change it in the config.
  - Sections 04, 05, 11, 14 and 20 switch their labels to `KEY_GENES_P12`.
  - The adult `KEY_GENES` list stays. It feeds one new additive panel, `05f_adult_key_genes_at_p12`. Its locus plots print each gene's real quadrant and q-values.
  - The 05 locus plots become one per `KEY_GENES_P12` gene, in `05e_p12_key_gene_loci/`. The old `05c_syt1_detail` / `05d_zbtb20_detail` code moves into the 05f panel.
- **Mechanism wording:** "Neutral descriptive (Recommended)".
  - In 29, 90 and 91, titles, subtitles, printed interpretation lines and the TSV `favors`/`interpretation` columns describe the measurement only, for example "5hmC gradient steeper", "TET-first path larger mediated share" and "rho = +0.095".
  - The 90 TSV column values change; the column names stay.
  - `MECHANISM_TEXT` in `_shared_config.R` is the same kind of interpretive label, and 05, 09, 11, 14, 66, 66e and 91 print it. Changing it is not covered by this answer. **NEEDS YOU:** open question O5.

## Progress

- [x] Phase 0: `PLAN.md` copied. A4 fixes: `load_dmr_bed`, `load_chip_peaks` and `load_mecp2_annotated` now call `stop()`. The svglite auto-install is removed. The skip branches in 01, 03, 10, 11 and 14 are removed. `upstream_csv` and `metrics_definitions_csv` are set, and the CSV `sample_id` values are checked against `SAMPLES`.
- [x] Phase 0, A3: `cairo_pdf` device in all three `save_multiformat_*` functions. Your `capabilities("cairo")` output was TRUE.
- [x] Phase 1: fixes in 01, 02, 03, 04, 05, 07, 09, 10, 11/14 headers, 20, 29, 66e, 85 header and 91.
  - Not done: the 09 `MECHANISM_TEXT` lines (O5), the 85 batch display (O1) and the 20d boxes (O2).
- [x] Phase 2: `join_significant_mc_hmc()`, `build_direction_gene_sets()`, `DIRECTION_GENE_SETS` and `KEY_GENES_P12` are in `_shared_config.R`.
  - Section 08 is rewritten. Its delta-ratio `tryCatch` is also removed.
  - Section 10 now has 10d2, 10g, 10h and `dmr_chromatin_state_annotation_hmc.tsv`.
  - Section 10f now has `10f_expanded_chip_heatmap_hmc`.
- [x] Phase 3: `section_01b_upstream_qc_metrics.R` is written and added to `run_viz_sections.sh`.
- [x] Phase 4: neutral wording in 29, 90 and 91. The output file names `90k_mechanism_composite`, `90_mediation_tet_first.tsv` and `90_mediation_dnmt3a_first.tsv` are unchanged.
- [x] Phase 5: `CONTEXT.md` rewritten from the 2026-10-13 logs.
  - `early_modality_walkthrough.html` updated:
    - New sections: upstream QC (01b) and the 5hmC/(5mC+5hmC) ratio (22).
    - Rewritten: 05, 08 and 10.
    - Every other section corrected against a read-only audit of the scripts, logs and TSVs. All 132 image paths exist.
  - The same audit led to neutral subtitles in 66 (66a, 66d), 89 (89a, 89b, 89d, 89f) and 91a. 91a also had stale hardcoded percentages.
  - Section 20's printed "Biological Interpretation" lines are replaced by plain counts.
  - These four scripts (20, 66, 89, 91) need a rerun.
- [x] Audit bugs. Your words: "you can fix them all". Fixed:
  - `89_switching_concordance.tsv` and `90_b_compartment_contingency.tsv` now label counts from the table's dimnames (`as.data.frame(table)`).
  - The section 11 logistic summary uses `tidy(conf.int = TRUE)`.
  - Manual-scale colour names: `c("x" = COLORS$...["x"])` produced names like "5mC.5mC"; it now uses `[[ ]]` in 11, 14, 90 and 91.
- [x] `run_viz_sections.sh` takes optional section IDs to run a subset, in pipeline order.
- [x] After the 2026-10-13 partial run:
  - The 89/90 TSV labels are correct (TRUE/TRUE = 946 and 270).
  - The section 11 OR line prints.
  - Two remaining scale warnings fixed:
    - 90e used fill levels "Hyper"/"Hypo"; they are now "Hypermethylated"/"Hypomethylated", matching `COLORS$direction`.
    - 01b added an empty linetype layer on panels with no threshold or reference line; the layer is now added only when there are lines.
- [ ] Phase 6: D1 ports. Separate approval.
  - [x] Section 22 ported. Per-sample columns are matched by name to `SAMPLES`. Ordering and text follow `DELTA_RATIO_DOMINANT_SIGN` (= `COORD_HMC_SIGN`). The per-sample table is now one `ratio_<short_name>` column per sample. The swallowed `tryCatch` in 22f is removed.
  - [x] 08e–h. Your words: "A is fine". Labels are now neutral and match the data: D10 = highest `delta_ratio`, D1 = lowest.
    - A `stopifnot` checks that D10 min > D1 max.
    - The "section 22 missing → skip" branch is now a `stopifnot`.
    - Section 22 is added to `run_viz_sections.sh` before 08 and 11.
  - [x] 08e–h universe. Your words: "I agree with your rec". All four calls use `universe = decile_universe`, built from the genes in `demethylation_ratio_all_genes.tsv`.
  - [x] Section 30 ported. Your run passed with 0 warnings ("it passed"). `CONTEXT.md` and the walkthrough (new "Polycomb target genes" section) are updated from `logs/section_30_polycomb_target_enrichment.txt`.
    - Source path, header and neutral text. The verdict block ("CONFIRMED"/"UNEXPECTED", DNMT3A wording) and the 30f "dual-mechanism" subtitle are removed.
    - The `data/polycomb_gene_lists/` hook is removed (your words: "yes drop it").
    - Fisher's tests cover all four DMR sets for each Polycomb definition and each chromatin state. BH correction is over all 40 tests (adult: 19).
    - 30d is now `30d_per_state_dmr_rate`, one facet per DMR set, dominant set first. The old `30d_per_state_hypermethylation_rate` name is not written.
    - Skip branches with too few genes (step 5, 30e) now call `stop()`.
    - Added to `run_viz_sections.sh` after 29.
  - [x] Section 64 ported. Your run passed with 0 warnings ("it passed"). `CONTEXT.md` and the walkthrough (new "Global CpG methylation" section) are updated from `logs/section_64_global_methylation_levels.txt`.
    - Done: source path, condition/sex/short_name taken from `SAMPLES` by `sample_id`, y-axis zoom from the data, and neutral 64c and combined subtitles. The combined subtitle prints the mean deltas.
    - Pairing: nothing in the data records one (batch = 3 for all samples; `mice_pooled` and `original_sample_name` are empty in the upstream CSV). Your words: "C and remove the unused code".
      - Stats: Welch t-test, Wilcoxon rank-sum, `lm(value ~ condition + sex)` conditionMutant coefficient, Cohen's d. `64_statistics.tsv` keeps `modality`, `delta_mean` and `cohens_d` (section 79 reads them). The paired `wilcox_p`/`wilcox_V`/`ttest_p` columns are gone.
      - 64b is now `64b_mutant_vs_sex_control_mean`: each mutant minus the mean of its 2 same-sex controls. New table `64_mutant_vs_sex_control_mean.tsv`.
    - Removed: unused `p_64a`, `p_annot` and `legend_plot`.
    - Added to `run_viz_sections.sh` after 01b.
    - For section 79: it builds its own `pair = paste(sex, batch)` key from `64_global_methylation_summary.tsv`. With batch = 3 for all samples, that key does not identify pairs. This comes up again when 79 is ported.
    - Found: the 64b labels "F-B1, M-B1, F-B2, M-B2" assume a row order that P12 data does not have. The rows sort F-1, F-2, M-1, M-2, so the second label would name the wrong pair.
    - Found: the adult zoom ranges (5mC 71.5–73.0, 5hmC 9.4–10.5, modC 82.0–83.0) are outside every P12 value. P12 values: 5mC 74.0–74.8, 5hmC 4.63–4.94, modC 79.2–79.7.
    - Found: `p_64a` and `p_annot` are built but never saved or used.
  - [x] Section 79 (panels A–E) ported. Your run passed with 0 warnings. `CONTEXT.md` and the walkthrough are updated from `logs/section_79_methylation_phenotype.txt`.
  - [ ] Panel F (`79f_tenm4_browser`): the render ran (`logs/79f_tenm4_browser.txt`), but the track values are not per-CpG fractions. See "TODO: per-CpG merged bigwigs" below. Your words: "B but write a todo for it because i wont do it right now".
    - Source paths (`viz_sections/_shared_config.R`, `viz_sections/_figure_config.R`); stale adult paths fixed in `_figure_config.R` comments and its stop message.
    - Panel A: the `pair = paste(sex, batch)` lines are removed. This follows your section 64 choice of no pairing ("C").
    - Panels C/D: `KEY_GENES_P12`. Panel D quadrants and colours come from `COORD_MC_SIGN`/`COORD_HMC_SIGN`. A `stopifnot` checks that the dominant quadrant equals section 05's `coordinated_pattern`.
    - Header, comments, panel A title and composite title are neutral (no "TET-block" text).
    - Panel F is removed from the script. As written, it ran `poster/pub_browser/syt1_pawr_methylation.yaml` in `mariner_hi-c` (adult Syt1 tracks). It discarded the exit status and printed "Saved" either way, and it skipped with only a warning if a file was missing.
    - Panel F is now a separate config. Your words: "A, top key gene in p12 but use the one in documents since i just deleted the one in the repo".
      - `viz_sections/browser_configs/79f_tenm4_methylation.yaml`: Tenm4 at chr7:96130000-96950000, merged 5mC and 5hmC tracks from `/Users/zakiralibhai/Documents/young-bws/`, with difference tracks.
      - You run it with `pub_browser.R`; section 79 does not call it. Output: `plots/visualizations/79_methylation_phenotype/79f_tenm4_browser/`.
      - Not verified: whether the merged bigwig values are fractions (0–1) or percent. `pub_browser.R` multiplies sparse difference tracks by 100.
    - The repo's `bw/` directory is gone, including the per-sample `bw/bigwig/{mc,hmc}/` tracks. Your words: "just use the merged tracks, per sample takes too much space". Section 46 uses the merged tracks in `young-bws`.
    - Walkthrough: "Methylation phenotype composite" section added before the run finished, at your request. Its captions carry no values. Check `logs/section_79_methylation_phenotype.txt` and the browser log, then add values.
    - Added to `run_viz_sections.sh` after 07.
  - [x] Section 23 (model A only) ported. Your run passed. `CONTEXT.md` and the walkthrough (new "Baseline 5hmC and hmC DMR status" section) are updated from `logs/section_23_baseline_hmc_predictor.txt`. Warnings in the log: Seqinfo merge (chrY vs chrUn contigs, also in the section 10 and 22 logs) and Spearman "Cannot compute exact p-value with ties".
    - Control columns matched by name. `wt_hmc` = mean of the 4 control `<sample_id>_num_hmc_region_frac` columns. The adult code renamed columns 4:7 by position, which in P12 order would have averaged ctrl-M-1 with ctrl-F-1 under the labels "ctrl_M"/"ctrl_F" and ignored ctrl-M-2/ctrl-F-2.
    - Models B and C (K119ub) and figure 23c (model comparison) removed. With one model, 23c compared nothing. 23a shows one ROC curve. `baseline_hmc_model_comparison.tsv` keeps its name, with one row.
    - Chromatin state for 23e: two-window classification (`annotate_gene_body_chromatin`), replacing `classify_chromatin_state()` with TxDb nearest-TSS distance.
    - The `tryCatch(..., NA)` around the per-state Spearman tests in 23e is removed. An error now stops the run.
    - 23d labels: the 10 largest changes in the dominant hmC direction (`COORD_HMC_SIGN`), the 5 largest in the other direction, and `KEY_GENES_P12`. Adult version: 10 most negative, 5 most positive, adult `KEY_GENES`.
    - Neutral text: the "Interpretation" block, the "higher baseline → more hmC loss" subtitle and the TET wording are removed.
    - Added to `run_viz_sections.sh` after 22.
  - [x] Section 27 (27a, 27b, 27d) ported. Your rerun passed; all 378 anchor-gene pairs used in both 27d models. `CONTEXT.md` and the walkthrough ("Methylation at early differential loop anchors") are updated from `logs/section_27_methylation_hic_loop_anchor_integration.txt`.
    - Loops: new `LOOP_FILES$early_characterized` (`loops/outputs/250831-early_outputs/merged_loops/characterized_loops.tsv`, 165 loops: 92 down_in_mutant, 73 up_in_mutant). `LOOP_FILES$early` (the extended annotation, same 165 loop_ids) lacks the nearest-gene Entrez, `loop_distance`, `logFC` and `anchor{1,2}_type` columns that 27 uses.
    - `coordinated` uses COORD signs (any significance, as in the adult code). The 27b/27d outcome `is_hyper` became `is_mc_dominant`: mC significant in the `COORD_MC_SIGN` direction.
    - 27c (adult H2AK119ub) and 27e (late shared-anchor tables) removed.
    - `tryCatch` fallbacks to reduced models in 27d removed (rule). Gained-vs-background Wilcoxon tests added (the adult table had NA there).
    - Fail-fast check: the TSS join by symbol must not duplicate anchor-gene pairs.
    - `anchor_type` "Other" is not in `CHROMATIN_STATE_ORDER`, so the factor step makes it NA and glm/lm drop those rows. In the loop file, 61 anchor1 and 59 anchor2 values are "Other". You first chose B ("B is fine"), then changed to A: "actually change to a first". "Other" is now its own factor level (levels = `CHROMATIN_STATE_ORDER` + "Other"), so all pairs stay in both 27d models. Any other value outside these levels stops the run. The log prints the `anchor_type` counts and `nobs()` for each model.
  - [x] Sections 21 + 28 merged into new `viz_sections/section_2128_quadrant_characterization.R` (runner ID `2128`). Your run passed. `CONTEXT.md` and the walkthrough ("mC/hmC quadrant characterization") are updated from `logs/section_2128_quadrant_characterization.txt`. The old 21 and 28 scripts are unchanged. Your words: "fix both yes all three".
    - Comparisons: dominant quadrant vs other quadrants (adult 28), opposite vs dominant (adult 21), all four quadrants.
    - Dimensions: |mc_diff|, |hmc_diff|, P12 RNA-seq log2FC and up/down counts (padj < 0.05), two-window chromatin state, early loop involvement, GO BP. ATAC, H2AK119ub, H3K27ac and MeCP2 dropped (O4).
    - Bug fix 1: the GO universe was the other group only, so no test gene was in the universe. It is now both compared groups. GO tables are written even with 0 terms.
    - Bug fix 2: loop involvement used gene `start` as the TSS (wrong end for minus-strand genes). It now uses each gene's own Gencode TSS from `build_gene_body_windows()`, with early loop anchors (`LOOP_FILES$early_characterized`, anchor coordinates) ± 5 kb.
    - All 18 `tryCatch(..., NA)` blocks removed. GO stops if fewer than 5 genes map to Entrez.
    - Monte Carlo Fisher tests use `set.seed(42)`. The adult code was not seeded.
    - Checked: the P12 RNA-seq column `ensembl_gene_id` holds gene symbols (210 of 15,704 rows are ENSMUSG IDs), so the join by symbol is correct. The script stops if the RNA-seq table has duplicate symbols.
  - [x] Section 43 ported. Your rerun of 03, 09, 43 and 79 passed. Rows removed by `dedup_by_coordinates` (from the log): shores 942, shelves 456, promoters 13, TSS 12, islands 0. The earlier counts of 850 and 430 were duplicated coordinate sets, not rows. Walkthrough: new "DMRs by chromosome" section; the section 03 region counts are updated.
    - Done: source path, header, neutral subtitles. "-- minimal impact" is removed from 43m, and the question-style subtitles from 43k and 43l. 43f is saved with `save_multiformat_pheatmap` (pdf/svg/jpg in a subfolder) instead of raw `pdf()`/`png()`. The silent "< 10 significant → skip region" in 43i is removed, and each region's counts are printed. Added to `run_viz_sections.sh` after 07.
    - Bug fixed: 43i deduped significant regional rows with `distinct(gene)`. For CpG islands, shores and shelves, the BEDs have 13 columns, so `load_dmr_bed` sets `gene` = `annotation` ("CpG_island", "CpG_shore", "CpG_shelf") for every row. All significant rows of those regions collapsed to 1 row, while the denominator kept every row.
    - Your words: "no, B and fix it if we forgot to dedup elsewhere". New `dedup_by_coordinates()` in `_shared_config.R` is applied to the five regional BEDs in `region_dmrs`. It keeps one row per (chr, start, end) and stops if rows with the same coordinates have different DMR statistics. Duplicate-coordinate rows before the fix: CpG islands 0 of 7,626; shores 850 of 32,416; shelves 430 of 29,064; promoters 13 of 20,286; TSS regions 12 of 12,999. 43i no longer dedupes by gene.
    - `region_dmrs` users that counted the duplicates: section 03 (region table), section 09 (region counts), section 79 panel B, and the config's own loading printout. Gene bodies (`mc_dmr`, `hmc_dmr`) were already one row per gene (`dedup_by_gene`). No other ported section reads the regional BEDs.
    - Section 45 skipped. Your words: "also you can skip the chr8 thing we figured it out elsewhere so the question is no longer relevant".
    - Section 36 skipped for now; see "TODO: permutation tests (section 36)".
  - [x] Section 47 ported. Your run (2026-10-15) passed; no group was empty, so no NA rows. Walkthrough: new "Regional DMRs at CTCF loop anchors" section.
    - Skip thresholds: your words "B is fine sure". The 11 adult "skip if n < 5 / 10 / 20" branches and the CMH `tryCatch` are removed. Every test runs at its own n, and n is printed and stored. A test that cannot compute stops the run (for example `cor.test` with n < 3).
    - Two cases get an NA row with a reason instead of a stop, because there is nothing to test: a 47b region/mark or a 47d distance bin with 0 regions on the lost or gained side. The CMH test needs at least 2 tested bins and prints why when it is not computed.
    - Inputs: `LOOP_FILES$early` (has `anchor{1,2}_CTCF_overlap` / `_CTCF_motif_overlap`). All 8 regional mC/hmC BEDs go through `dedup_by_coordinates`.
    - Direction: tests use `MC_DOM_DIR` / `HMC_DOM_DIR` from the COORD signs (P12: mC decrease, hmC increase); the adult code tested mC hyper / hmC hypo. 47c "coordinated" uses the COORD signs. `*_hyper` / `*_hypo` names renamed to `*_dom` / `mC_dominant` / `hmC_dominant`.
    - Added: 47e Spearman for gained loops only (adult had lost only).
    - Neutral text: IDH-glioma framing, "constitutively unmethylated / expected null", "(TET blockade)" and "Methylation Enrichment at Lost CTCF Anchors" removed.
    - Added to `run_viz_sections.sh` after 27.
  - [x] Neutral wording (O5). Your words: "Yes it should".
    - `MECHANISM_TEXT` is removed from `_shared_config.R`. Its uses in 05, 09, 11, 14, 66, 66e and 91 now print `COORD_TEXT_LABEL` or are dropped.
    - 11f/11g labels and log lines describe the regression only.
    - Also fixed: two hardcoded adult arrows in section 14 (`14:389` title, `14:594` log line) and the adult comments in 11d/11h/11i/14c.
- [x] O1. Your words: "no not a batch". `SAMPLES$batch` is now `rep(3, 8)`, which matches the sample sheet. A check stops the run if it differs from the upstream CSV. Section 85 no longer builds a batch factor.
- [x] O2. Your words: "remove the classification boxes". The 20d "predicted" borders and the subtitle text are removed.
- [x] O3. Your words: "B for O3". Gene-body DMRs are now classified with two windows, using new `_shared_config.R` functions:
  - `build_gene_body_windows()` finds each gene's own TSS from `GENE_ANNOTATION_FILES$tss_region` (gencode vM25 TSS-region BED; the region center is the TSS).
  - The promoter states use marks in TSS ± `TSS_THRESHOLD`. The distal states use marks in the rest of the gene body.
  - The priority order and mark rules are the same as `classify_chromatin_state()`.
  - The script stops unless each DMR row matches exactly one TSS row whose center equals the row's start or end.
  - Used in section 10 (mC and hmC) and section 22. The 10c/10h heatmaps still show whole-gene overlaps, and their subtitles say so.
  - The old `classify_chromatin_state()` is kept for the unported scripts.
- [x] O4. Your words: "wait on O4". No mismatch ports until P12 ChIP data exist.
- [x] Section 22 TSS match. Your words: "agreed about the deduplication". `build_gene_body_windows()` collapses identical `(gene, chr, tss)` rows, as for Gm28040 and Zfp91.
- [x] PDFs: XQuartz is installed (you ran the Homebrew install), so `cairo_pdf` should now load. You declined the stop-if-not-written check: "thats not needed, move on".

## TODO: per-CpG merged bigwigs (panel F, section 46)

Your words: "B but write a todo for it because i wont do it right now. you can include fixing the rule violation in the todo".

Why: `/Users/zakiralibhai/Documents/young-bws/CG_{mc,hmc}_{ctrl,mut}.bw` come from `bw/scripts/merge_bigwigs_CG.sb`, which runs deepTools `bigwigAverage --binSize 10`. `logs/probe_bigwig_intervals.txt` (`scripts/verify/probe_bigwig_intervals.R`, chr7:96,500,000-96,505,000) shows:

- 10 bp scored intervals with zero-score intervals between them, covering 100% of the window
- 5mC control max 0.177 and non-zero mean 0.063, against 74.6% global 5mC (section 64)
- `pub_browser.R` `sparse: true` value 0.0064, because it divides by all covered bp, zeros included

Steps:

- [x] What `--skip-rows-zero-counts` drops. `modality export bedgraph --help` says only "Skip rows with zero counts". `scripts/verify/probe_bigwig_intervals.R` on one per-sample bigwig (`evoC-Bap1-P12-ctrl-F-1.genome.mc_bedgraph.bw`, chr7:96,130,000-96,950,000, `logs/probe_bigwig_per_sample.txt`):
  - 7,480 intervals, all 1 bp; 557 (7.4%) score 0; mean 0.675
  - so the flag does not drop CpGs with `mc` = 0
  - not verified: that it drops rows with `total_c` = 0
- [x] Merge rule: unweighted mean of the samples that have a row for the CpG. Your words: "sure im fine with A". The other option (B) was a pooled sum(`mc`) / sum(`total_c`). B needs a new export with `--additional-columns total_c`.
- [ ] New scripts, written, not run (`merge_bigwigs_CG.sb` stays as the record of the current files):
  - `bw/scripts/merge_bedgraphs_percpg_CG.sb <mc|hmc> <ctrl|mut>`: one job per mark and condition. Per sample: "chr" prefix, the chr[0-9XYM]+ filter from `bedgraph_to_bigwig_single.sb`, stop on a row without 4 columns, `sort -k1,1 -k2,2n`. The script uses `set -eo pipefail`. Your words: "#1 is fine". Then `bedtools unionbedg -filler NA`, the mean of the non-NA values, and `bedGraphToBigWig`. The log prints the row count by the number of samples with a value.
  - output: `exports/bigwig/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`; the 10 bp files in `exports/bigwig/merged/` are kept
  - stops on any missing input bedGraph or a missing `mm10.chrom.sizes`
  - no `rm`: sorted and mean bedGraphs go in `exports/scratch/merge_percpg_CG_<mod>_<condition>_<job id>/`, and the log prints the path
  - `bw/scripts/submit_merge_percpg_CG.sh`: submits the 4 jobs
  - not verified: the input name `<sample>.genome.<mod>_bedgraph.bdg.gz`. It is inferred from the fan-out glob `*.bdg.gz` and the per-sample bigwig name `<sample>.genome.mc_bedgraph.bw`
  - not verified: that `mariner_env` has `bedtools`
- [x] Rule fix in `bw/scripts/bedgraph_to_bigwig_single.sb` (repo copy): the three `rm -f "$TMP_BDG"` lines are removed. `TMP_BDG` is now in `exports/scratch/bedgraph_to_bigwig_<mod>_<sample>_<job id>/`, and the log prints the path.
- [ ] Copy the 4 new files to `young-bws/` (or a new folder) and point `viz_sections/browser_configs/79f_tenm4_methylation.yaml` at them. Rerun the browser, then rerun `scripts/verify/probe_bigwig_intervals.R` on the new files. Expect 1–2 bp intervals and 5mC values near 0.75.
- [ ] Section 46 uses the same new merged files.

## P12 H2AK119ub bigwigs (open)

Your words: "A and (ii), i ran the probe - my main goal is to have the k119ub plots that currently use late timepoint stuff in @early_modality_walkthrough.html now use the proper early data (the stuff at the end mainly)".

- Data: 8 per-sample P12 bigwigs in `/Users/zakiralibhai/bigwigs/k119ub/`. Batch 230815 (2 ctrl, 2 mut, suffix `_norm_rnorm_rnorm.bw`) and batch 241206 (2 ctrl, 2 mut, suffix `_norm_rnorm.bw`). The meaning of the suffixes is not known.
- Probe (`logs/probe_k119ub_bigwigs.txt`, chr6:52,150,000–52,160,000): all 8 files are 50 bp bins covering every base, with scores 0 to 26.6. Mean score per interval (not weighted by width): ctrl 7.12, 9.95, 6.87, 6.83; mut 5.14, 4.67, 4.40, 3.80. Mean score per bp (`sparse_value`): ctrl 7.05, 9.99, 6.30, 6.72; mut 5.04, 4.52, 4.04, 3.57. Order in both lists: 230815 rep 1, rep 2, then 241206 rep 1, rep 2. One window only.
- Chosen: A (port the adult bigwig path, section 18) and (ii) (per-sample preprocess with 8 replicate columns).
- The walkthrough's K119ub plots (section 14: 14a–14e; section 10f: the H2AK119ub mark) use P51 peak BEDs (`K119UB_FILES`), not bigwigs. A alone does not change them.
- Your words: "sure your reccs are fine". Decided:
  - Section 14: signal route (S) now, as a new P12 script; the P51 section 14 stays. Peak route (P) later if P12 K119ub BAMs or peak calls exist (not answered yet). Section 10f's K119ub column stays P51 until P12 peaks exist.
  - Gained/lost per gene: per-gene replicate test (limma on log2 signal with `batch` as a covariate); model details to confirm before writing.
  - Order: (1) per-sample preprocess script, (2) P12 section 14, (3) section 18 port.
- Second planning session (plan file `~/.claude/plans/docs-handoff-k119ub-md-nifty-pie.md`). The items below are my proposals, not your decisions, unless quoted. Your words: "im mostly agreeing with whatever youre saying because i want to move on already", "just do the simplest correct thing that works", and "you shouldnt cite my clicks as my decisions because i am putting little to no thought into them".
  - Step 1 regions: gene, promoter and body windows from `build_gene_body_windows()` (`gb_`, `pr_`, `body_` columns).
  - Score step: checked by a separate probe, `scripts/verify/probe_bigwig_score_step.R`.
  - P12 BAMs and peaks, your words: "they exist im sure, we'll get them eventually ill need to ask someone". The peak route waits; section 10f keeps P51.
  - Bigwig suffixes: not known.
  - limma runs in its own script, `scripts/k119ub_p12_limma.R`, with per-gene tables for `gb`, `pr` and `body`. The gene window drives the figures.
  - New `viz_sections/section_14p12_h2ak119ub_signal.R` (14p12a–e), mapped as in the plan file, with no "predicted" borders or labels.
  - Walkthrough: P12 first; the P51 plots and numbers go in a collapsed `<details>` block.
- Probe observation (10 printed rows per file, one window; not verified genome-wide): every score is a whole multiple of one step per file. Steps read from the 2-decimal values: 230815 ctrl1 0.691, ctrl2 0.648, mut1 0.432, mut2 0.691; 241206 ctrl1 0.864, ctrl2 0.546, mut1 0.741, mut2 0.943.
- No local P12 K119ub BAM or peak file: a name search of `/Users/zakiralibhai` (Library excluded) for `*k119ub*` / `*h2aub*` found none.
- Your words: "fix all those things yes" and "make a [New] marker in the sidebar of the html for any section that wasnt an original port from when it was first written":
  - Observed/expected tiles are labeled "Obs/Exp" (sections 11e, 12, 14e, 20d).
  - Peak-overlap Fisher tests count each DMR once: they use DMRs that overlap one category only (14a control-only / mutant-only, 14b gained-only / lost-only, 11a up-only / down-only, 12a up-only / down-only, 19f control-only / mutant-only). Sections 12 and 19 are not ported. Sections 11, 14 and 20 rerun (`logs/run_11_14_20.txt`): 11a OR = 7.62, p = 6.81e-16; 14a OR = 0.51, p = 9.71e-03; 14b OR = 2.86, p = 3.85e-11. The walkthrough quotes these.
  - The run script name is `run_viz_sections.sh` in every doc that points at the file.
  - The walkthrough's H2AK119ub section and sidebar link sit under Chromatin Context, after Polycomb targets.
  - Sidebar "[New]" = sections absent from the first version of the walkthrough (Write in session `9eeb4774`, 2026-10-09 08:08 UTC, 18 sections). 10 sections have it: upstream-qc, global-methylation, chromosomes, phenotype-composite, ratio, baseline-hmc, polycomb, quadrants, loop-anchors, ctcf-anchors.
- Steps:
  - [ ] Phase 1: `data/k119ub_p12_samples.tsv`, `scripts/verify/probe_bigwig_score_step.R`, `scripts/preprocess_k119ub_p12_gene_signal.R`. You run the probe and the preprocess.
  - [x] Phase 1 ran (`logs/probe_bigwig_score_step.txt`, `logs/preprocess_k119ub_p12_gene_signal.txt`). Your words: "fix the probe first". The probe tests whether every distinct positive score equals `round(k × step, 2)` for one step per file (`logs/probe_bigwig_score_step_fit.txt`, chr19). Scores are stored with 2 decimals (`max_dev_from_decimals` ≤ 5.9e-05). No file fits exactly: the 230815 files fail at the 2nd–7th distinct score (k ≤ 7); the 241206 files fit their first 67–140 distinct scores (k up to 124–736), then fail.
  - [x] Phase 2 (`logs/k119ub_p12_limma.txt`, `logs/run_14p12_logfc_sign.txt`): `scripts/k119ub_p12_limma.R` and `viz_sections/section_14p12_h2ak119ub_signal.R`, with 14p12 in `run_viz_sections.sh`. limma settings (my proposal, simplest version): one median-ratio size factor per sample from gb, applied to all windows; `log2(x + 0.69)`; tested if ≥ 0.69 in ≥ 4 samples; `~ batch + condition`; `eBayes(trend = TRUE)`; Gained / Lost at adj.P.Val < 0.05. 14p12e uses the sign of logFC for all tested significant mC genes, with no FDR cut (your words: "sure wtv use the sign of logFC for 14p12e"); it stops if its 2×2 table has an empty row or column. You run the two commands.
  - [x] Phase 3: walkthrough section `k119ub` (P12 first, P51 in a collapsed "P51 peaks" block), the warning box above MeCP2, and `CONTEXT.md` (14p12 table, P12 bigwig data source).
  - [ ] Phase 4: section 18 port (separate approval). Handoff: `docs/handoff-section-18-port.md`.

## TODO: permutation tests (section 36)

Your words: "you can skip permutation tests for now but write a short todo doc note for them, they take a long tim". Section 36 is skipped in the Phase 6 order for now. Sections 34, 35 and 37 are also permutation scripts, but they are in D3 (they need P12 data).

Known from reading `viz_sections/section_36_permutation_domains.R` (not ported, not run):

- [ ] It tests DMR direction × A/B compartments + shifts (36A, checks section 29) and DMR direction × Polycomb domains (36B, checks section 30) with regioneReloaded permutations. Figures 36a–36d; table `permutation_36_comparison.tsv`.
- [ ] Input to change: `COMPARTMENT_FILE` points at the late `tads/tad-pc-analysis/inputs/late/diffPC/diffcompartments.txt`. The early file is `tads/tad-pc-analysis/inputs/new/diffcompartments.txt` (as in section 29).
- [ ] Packages not verified as installed: `regioneR`, `regioneReloaded`, `BSgenome.Mmusculus.UCSC.mm10`.
- [ ] Rule fix: lines 31–38 exit with status 0 ("skipping") when `tables/permutation_36_domains.rds` exists, unless `FORCE_RERUN` is set. A rerun can report success without running anything.
- [ ] `ntimes` comes from the command line. `viz_sections/run_permutation.sb` is the Expanse runner (64 CPUs, 48 h, `mariner_env`, usage `sbatch ... run_permutation.sb 36 5000`). Decide where to run and how many permutations.
- [ ] Wording: the header frames it as answering "reviewer concerns"; port to neutral text and COORD signs like the other sections.

## Decision changes (2026-10-10)

- Key genes. Your words: "A for both, port section 22 and rank by significance". `KEY_GENES_P12` is now ranked by `combined_neg_log10_q` = −log10(mC q) − log10(hmC q). This replaces `combined_effect`, which picked only short genes (16–94 CpG contexts; median 156).
- Section 11 failure. Same message. Fixed by porting section 22, not by moving 11f/11g.

## Phase 6 decisions (2026-10-13)

Your words: "sure im fine with your recommendation though. yes all of d1. a is fine. mrge them. split the existing scripts. no not external datasets"

- Scope: all of D1.
- Order (option A): 30 → 64 → 79 (A–E) → 23 model A → 27 a/b/d → 21+28 merged → 43 → 45 → 36 → 47 → 46 → partial panels. One script per rerun.
- Sections 21 and 28: merge into one coordinated-vs-other script using COORD signs.
- Partial panels (61a/b, 74b–d, 78a–c, 80 A/C/D, 81 A/C): split the existing scripts so the P12-portable panels stand alone.
- No external reference datasets. This excludes 61f/78d (TET-KO, GSE166423).
- Section 30's optional `data/polycomb_gene_lists/` hook: drop it when porting (your words: "yes drop it"). The folder never existed in either repo, and a published list would be an external dataset.

## Found while porting 22: 08e–h decile labels inverted (open)

- `section_08_enrichment.R:173-176` uses `cut()` with ascending breaks, so D1 holds the most negative `delta_ratio` and D10 the most positive.
- The labels and comments say the reverse: "D10 = most negative (most TET-impaired)".
- The adult log `mariner_hi-c/biomodal/downstream/logs/down/run.txt:513-516` confirms it:
  - D10 ("most TET-impaired") has a range of [0.010, 0.423].
  - D1 ("least impaired") has a range of [-0.543, -0.044].

## Implementation phases (after approval)

You run every command. I edit with the Edit tool and show the changed lines.

- **Phase 0.** Copy this plan to `PLAN.md`. Rule-decided fixes from A4. Device fix from A3, after your `capabilities("cairo")` output.
- **Phase 1.** A2 fixes in 05, 07, 09, 10, 11/14 comments, 20 renames, 29, 66e, 85 comment, 91e, 02, 01, 03.
- **Phase 2.** Config: `upstream_csv`, `metrics_definitions_csv`, `build_direction_gene_sets()`. Section 08 rewrite. hmC blocks 10g/10h and 10d2.
- **Phase 3.** New `section_01b_upstream_qc_metrics.R`. Add 01b to `run_viz_sections.sh`.
- **Phase 4.** Wording in 90/91/29 per question 4.
- **Phase 5.** Fix `CONTEXT.md` and `early_modality_walkthrough.html` from the new logs you paste back. Nothing gets written before those logs exist.
- **Phase 6** (separate approval). D1 ports, starting with 22 → 30 → 64 → 79.

## Verification (commands for you)

```
cd /Users/zakiralibhai/early-modality
Rscript -e 'print(capabilities("cairo"))'
Rscript viz_sections/section_05_coordinated_changes.R 2>&1 | tee logs/section_05_coordinated_changes.txt
Rscript viz_sections/section_08_enrichment.R 2>&1 | tee logs/section_08_enrichment.txt
Rscript viz_sections/section_10_chromatin_state.R 2>&1 | tee logs/section_10_chromatin_state.txt
Rscript viz_sections/section_66e_bivalent_methylation.R 2>&1 | tee logs/section_66e.txt
Rscript viz_sections/section_01b_upstream_qc_metrics.R 2>&1 | tee logs/section_01b_upstream_qc_metrics.txt
bash run_viz_sections.sh 2>&1 | tee logs/run_all.txt
grep -l "conversion failure" logs/*.txt
```

Expected checks:

- The 10d subtitle reads n = 1404 mC↓/hmC↑ genes, and 10d2 reads n = 96.
- The 66e log prints the hmC Fisher result on hmC-increase genes.
- The 91e annotation shows rho = 0.095 with no "loss" claim.
- The final `grep` returns nothing.
- `08_enrichment_hmc_hyper` exists.
- `01b_upstream_qc_failures.tsv` lists any metric below its stated threshold.

## Open questions not covered by the 4 prompts. **NEEDS YOU**

- **O1. Batch.** Is the `-1` / `-2` suffix a batch? The sample sheet says batch 3 for all 8. If it is not a batch, `SAMPLES$batch` changes to one value, and section 85 drops the batch factor.
- **O2. 20d "predicted" quadrant.** Resolved: the boxes are removed. Your note: the lab's RNA-seq shows increased mC with decreased expression. The P12 20d table agrees: mC Up has 161 down / 5 up, and mC Down has 245 up / 178 down.
- **O3. Section 10 TSS-distance classification** (A5.2). Leave as is, or classify by promoter-window overlap instead of gene-body distance?
- **O4. Mismatch ports** (D3 last paragraph). Which, if any?
- **O5. `MECHANISM_TEXT`.** Its value is "active TET-mediated conversion of 5mC to 5hmC", and it is printed in subtitles across 7 sections. Should it follow the same neutral rule? For example, drop it from subtitles, or replace it with `COORD_TEXT_LABEL`.
