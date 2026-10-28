# Context handoff — P12 H2AK119ub (K119ub) bigwigs

## Goal

Make the H2AK119ub plots in `early_modality_walkthrough.html` use P12 data instead of late-timepoint (P51) data. The user's words: "my main goal is to have the k119ub plots that currently use late timepoint stuff in @early_modality_walkthrough.html now use the proper early data (the stuff at the end mainly)". The plots at the end are the "H2AK119ub correlation" section (`id="k119ub"`), made by section 14.

## State

- **Done:**
  - The user added 8 per-sample P12 K119ub bigwigs (listed under Gotchas).
  - A read-only probe of their raw scores ran (`logs/probe_k119ub_bigwigs.txt`).
  - Decisions are recorded in `PLAN.md`, section "P12 H2AK119ub bigwigs (open)".
- **Not started:** no K119ub code has been written. The user stopped this in the main session: "wait no dont start the k119ub code. that needs to be in a separate session just write a context doc."
- **Blocked:** nothing. The questions under "Open questions" need the user's answers before code is written.

## How the current K119ub plots work (read from the code)

- **Section 14** (`viz_sections/section_14_h2ak119ub_correlation.R`, ported, in `run_viz_sections.sh`) reads `K119UB_FILES` in `_shared_config.R`. These are peak BEDs: `peaks/intersect/P51_K119ub_{ctrl,mut}_intersect.bed` under `REPO_ROOT` (mariner_hi-c).
  - **14a:** % of significant hyper/hypo mC DMR genes that overlap a control peak vs a mutant peak, with a Fisher test.
  - **14b:** "gained" = mutant peaks with no control overlap, and "lost" = control peaks with no mutant overlap (`derive_differential_peaks`). It plots the % of hyper/hypo DMRs that overlap each, with a Fisher test.
  - **14c:** peaks annotated to genes with `ChIPseeker::annotatePeak`. It compares mutant peak counts per gene at coordinated genes vs other genes (Wilcoxon), and shows the top 20 coordinated genes with net K119ub.
  - **14d:** mC change vs `net_k119ub` (mutant − control peak count per gene), with Spearman, for significant genes with net ≠ 0.
  - **14e:** 2×2 table of mC direction × net K119ub direction, observed/expected, Fisher test. It draws black "predicted" borders: mC Up × K119ub Gained and mC Down × K119ub Lost.
- **Section 10f** (`section_10f_expanded_chip_heatmap.R`) adds `c(K119UB_FILES$ctrl, K119UB_FILES$mut)` as one peak mark, "H2AK119ub", in its expanded heatmap.
- **Walkthrough:**
  - A `<div class="warn">` before the MeCP2 section says the H2AK119ub data are P51.
  - The section 14 method text, table and captions quote P51 numbers: n = 1,724; Fisher OR 0.39; and others.
  - 10f captions say "late-timepoint H2AK119ub (P51)".
- **Adult bigwig path (not ported):**
  - `mariner_hi-c/biomodal/downstream/scripts/preprocess_k119ub_bigwig.R` (and `.sb`) takes one merged control and one merged mutant bigwig (`--ctrl`, `--mut`, `--output`).
  - It computes the mean signal over TxDb genes (≥ 500 bp, standard chromosomes) and promoters (TSS ± 2 kb of the first transcript per gene). It median-ratio scales the mutant to the control, uses an adaptive pseudocount for log2FC, and writes `data/k119ub_gene_signal.tsv`.
  - That table has `symbol`, `gb_ctrl_signal`, `gb_mut_signal`, `gb_log2fc`, `gb_signal_class`, `pr_*`, and so on.
  - Section 18 (`viz_sections/section_18_k119ub_bigwig_signal.R`, not ported) reads it. So did the adult 21/28, 23 (models B/C), 59, 67, 71, 72, 73 and 76.

## Key decisions (the user's words are in `PLAN.md`)

- **"A and (ii)", then "sure your reccs are fine":**
  - **A:** port the adult bigwig path (section 18).
  - **(ii):** a per-sample preprocess (8 replicate columns), not merging the bigwigs first. Why: the two batches have different file suffixes, so per-sample values should be visible before any averaging.
  - **Section 14, signal route (S):** a new P12 script built on bigwig signal. The P51 section 14 stays as it is.
  - **Peak route (P):** call P12 peaks, then point `K119UB_FILES` at them. This comes later, only if P12 BAMs or peak calls exist. Section 10f's K119ub column stays P51 until then, because a peak-overlap mark cannot come from signal without making up a threshold.
  - **Gained/lost per gene:** a per-gene replicate test, limma on log2 signal with `batch` (230815 vs 241206) as a covariate. Each batch has 2 controls and 2 mutants.
  - **Order:**
    1. per-sample preprocess
    2. P12 section 14 (signal route)
    3. section 18 port
- **Proposed step 1 design (the user has not approved it yet):**
  - **Sample sheet:** `data/k119ub_p12_samples.tsv` (`sample_id`, `condition`, `batch`, `replicate`, `bigwig`; absolute paths).
  - **Script:** `scripts/preprocess_k119ub_p12_gene_signal.R`. It uses optparse `--samples` and `--output`, and sources `viz_sections/_shared_config.R`.
  - **Genes:** the `mc_dmr` gene bodies.
  - **Promoter:** each gene's own TSS ± 2 kb, from `build_gene_body_windows()`.
  - **Value:** the mean score per bp over each region, for each sample. No normalization.
  - **Output:** `data/k119ub_p12_gene_signal_per_sample.tsv`, one row per gene: `gene`, `chr`, `start`, `end`, `strand`, `tss`, then `gb_<sample_id>` and `pr_<sample_id>`.
  - **Runs:** locally.
- **Standing rules from the user (global CLAUDE.md):**
  - Never run the user's scripts. Hand over the full command with `2>&1 | tee logs/<name>.txt`.
  - Never run syntax checks (R `parse()`, `bash -n`, YAML parse) yourself.
  - Explain before editing any existing script, then wait.
  - Edit only with the Edit/Write tools.
  - Show any bug before fixing it.
  - Neutral, descriptive wording in figures and logs.
  - Every test runs at its own n, with no silent skips.
  - Report what changed in the user's own outputs plainly, with raw values.

## Files touched (K119ub only)

- `PLAN.md`: section "P12 H2AK119ub bigwigs (open)". It holds the data description, probe values, decisions with the user's words, and the order of steps.
- This file.
- No code file has been changed for K119ub.

## Open questions (ask the user first)

1. Do P12 K119ub BAM files or peak calls exist anywhere? The bigwig names contain `aligned_reads.bam`. A yes enables the peak route (P) for sections 14 and 10f.
2. What do the suffixes `_norm_rnorm_rnorm.bw` (230815) and `_norm_rnorm.bw` (241206) mean? Did the 230815 batch go through an extra normalization step?
3. Approve or change the step 1 design above.
4. Before writing the P12 section 14, confirm the limma model with the user:
   - the design (condition + batch)
   - how values are normalized and logged before limma (raw per-bp means are on the bigwigs' own scale)
   - the FDR cutoff for "gained" and "lost"
   - whether 14a–14e keep their layout with signal-based definitions, and whether the 14e "predicted" borders stay. Section 20d's similar boxes were removed at the user's request (O2).
5. Script name for the P12 section 14 (for example `section_14p12_...`). It must be additive: the P51 `section_14_h2ak119ub_correlation.R` and its outputs stay.

## Gotchas

- **Bigwig files** (outside the repo for size; ~73–133 MB each), in `/Users/zakiralibhai/bigwigs/k119ub/`:
  - `sorted_230815index7P12ctrl1H2AK119ub_S11_L004_aligned_reads.bam_norm_rnorm_rnorm.bw`
  - `sorted_230815index9P12ctrl2H2AK119ub_S13_L004_aligned_reads.bam_norm_rnorm_rnorm.bw`
  - `sorted_230815index8P12mut1H2AK119ub_S12_L004_aligned_reads.bam_norm_rnorm_rnorm.bw`
  - `sorted_230815index10P12mut2H2AK119ub_S14_L004_aligned_reads.bam_norm_rnorm_rnorm.bw`
  - `sorted_241206_index_25_Bap1_P12_ctrl_1_H2AK119ub_S25_L004_aligned_reads.bam_norm_rnorm.bw`
  - `sorted_241206_index_27_Bap1_P12_ctrl_2_H2AK119ub_S27_L004_aligned_reads.bam_norm_rnorm.bw`
  - `sorted_241206_index_26_Bap1_P12_mut1_H2AK119ub_S26_L004_aligned_reads.bam_norm_rnorm.bw`
  - `sorted_241206_index_28_Bap1_P12_mut_2_H2AK119ub_S28_L004_aligned_reads.bam_norm_rnorm.bw`
- **Probe result** (`scripts/verify/probe_bigwig_intervals.R`, chr6:52,150,000–52,160,000, one window only; summary TSV in `scripts/verify/output/probe_k119ub_bigwigs/`):
  - All 8 files are continuous 50 bp bins that cover every base, with scores from 0 to 26.6.
  - Mean score per interval: controls 7.12, 9.95 (230815) and 6.87, 6.83 (241206); mutants 5.14, 4.67 (230815) and 4.40, 3.80 (241206).
  - In this one window the batches look similar in scale. Not verified genome-wide.
- **These are ChIP coverage tracks, not CpG point data.** The `pub_browser.R` `sparse: true` dilution problem (see `PLAN.md`, "TODO: per-CpG merged bigwigs") does not apply to them. Averaging over bins is valid for these files.
- **`build_gene_body_windows()`** (in `_shared_config.R`) stops unless each input row matches exactly one TSS-region row whose center equals the row's start or end. It collapses identical (gene, chr, tss) rows. It has worked on `mc_dmr` rows in sections 10, 22, 23 and 2128.
- **Gene keys:** `mc_dmr` and `hmc_dmr` are one row per gene (`dedup_by_gene`, lowest q). Join to them by gene symbol.
- **Section 23 models B/C** (K119ub signal) were dropped from the P12 port because no P12 K119ub data existed. They could come back once the P12 gene-signal table exists; ask the user.
- **Two other places describe the K119ub data as P51:**
  - The walkthrough's late-timepoint warning block, and the section 14 / 10f text.
  - `CONTEXT.md` ("Cross-timepoint marks" table, and the "Late-timepoint data" list: `P51_K119ub_{ctrl,mut}_intersect.bed`).

  Both need updating when the P12 version lands.
- **Other open work in the repo** (not K119ub) is tracked in `PLAN.md`: Phase 6 ports, section 46 next, the panel F TODO for per-CpG merged bigwigs, and the permutation tests TODO. `docs/handoff-main-port.md` covers the main port session.
