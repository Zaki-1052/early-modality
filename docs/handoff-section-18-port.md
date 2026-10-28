<!-- docs/handoff-section-18-port.md -->
# Context handoff: section 18 port (P12 H2AK119ub bigwig signal)

## Goal

Port `viz_sections/section_18_k119ub_bigwig_signal.R` (adult, not ported, never run in this repo) to the P12 H2AK119ub signal. It is phase 4 of `PLAN.md`, section "P12 H2AK119ub bigwigs (open)", and needs its own approval from the user before any code is written.

## State

- Done (phases 1–3 of that `PLAN.md` section):
  - `data/k119ub_p12_samples.tsv`: 8 P12 bigwigs (batches 230815, 241206; 2 ctrl + 2 mut each).
  - `scripts/preprocess_k119ub_p12_gene_signal.R` → `data/k119ub_p12_gene_signal_per_sample.tsv`: per-sample mean score per bp for each `mc_dmr` gene: `gb_<sample_id>` (gene), `pr_` (TSS ± 2 kb), `body_` (gene beyond TSS + 2 kb; NA when `has_body` is FALSE). No normalization.
  - `scripts/k119ub_p12_limma.R` → `data/k119ub_p12_limma_{gb,pr,body}.tsv`. Columns: `gene`, `tested`, `ctrl_mean_norm`, `mut_mean_norm`, `logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `k119ub_class` (Gained / Lost / Not significant / Not tested).
  - `viz_sections/section_14p12_h2ak119ub_signal.R` (14p12a–e) runs, and the walkthrough shows it.
- Not started: section 18. No code is written.
- Blocked: nothing. The open questions below need the user's answers first.

## What section 18 does now (read from the adult script)

- Reads `data/k119ub_gene_signal.tsv` (adult merged-bigwig table from `mariner_hi-c/biomodal/downstream/scripts/preprocess_k119ub_bigwig.R`). This file does not exist in this repo. Columns used: `symbol`, `gb_ctrl_signal`, `gb_mut_signal`, `gb_log2fc`, `gb_signal_class` ("quantifiable").
- Groups: mC Up, mC Down, hmC Down, hmC Up (significant genes from `mc_dmr` / `hmc_dmr`), plus "All DMR Genes" as background.
- 18a: ctrl vs mut gene-body signal per group (violin + box, log10 axis, genes with signal > 0). Paired Wilcoxon (mut vs ctrl) per group.
- 18b: `gb_log2fc` per group plus background. One-sample Wilcoxon vs 0, and rank-sum vs background.
- 18c: `mod_difference` vs `gb_log2fc`, faceted 5mC / 5hmC. Spearman, lm line, adult `KEY_GENES` labels.
- 18d: waterfall of all quantifiable genes ranked by `gb_log2fc`, coloured by DMR group (fixed priority overwrite: mC Up > hmC Down > mC Down > hmC Up).
- Console tests: rank-sum vs background, one-sample Wilcoxon, Spearman, Cliff's delta.
- Writes `tables/k119ub_bigwig_signal_summary.tsv`.

## Changes the port needs that the user's rules already decide

- Source path: `source("scripts/viz_sections/_shared_config.R")` → `viz_sections/_shared_config.R` (run from the repo root).
- `tryCatch(wilcox.test(...), error = function(e) NA_real_)` (3 places) swallows errors. Remove it, so a failure stops the run.
- `cliffs_delta()` is hand-rolled. The rule says to use a real package. Whether `effsize` (or another package with Cliff's delta) is installed is not verified. Ask the user to check, or ask which package.
- Adult `KEY_GENES` labels → `KEY_GENES_P12`.
- The missing-input `stop()` message names HPC and `scp`. Replace it with the local command that writes the P12 table.
- Wording: neutral, descriptive subtitles; "K119ub: P12".
- Every test runs at its own n and prints it. No silent skips.

## Open questions (ask the user before writing code)

1. In place or a new file? Section 14 got a new file (`section_14p12_...`) because the P51 version stays. The adult section 18 never ran here. Other ports (22, 23, 30, …) were edited in place. Additive rule: ask.
2. Input: the limma `gb` table (`logFC`, `ctrl_mean_norm`, `mut_mean_norm`, `tested`) is the direct swap for `gb_log2fc`, `gb_*_signal` and "quantifiable", and matches 14p12. Confirm, or name another table (for example the per-sample table, or `pr` / `body`).
3. Keep the 18a–18d layout and the four groups as they are? The group order and the 18d priority are fixed in the adult code. P12's dominant pattern is mC↓ / hmC↑ (`COORD_*` in `_shared_config.R`).

Keep the questions short. The user's words this session: "just do the simplest correct thing that works", and "you shouldnt cite my clicks as my decisions because i am putting little to no thought into them". Propose the simplest correct version with a one-line reason. Do not offer menus for each setting.

## Key decisions and standing preferences (this session)

- The limma settings are my proposals, accepted without review (user's words above): one median-ratio size factor per sample from `gb`; `log2(x + 0.69)`; tested if ≥ 0.69 in ≥ 4 samples; `~ batch + condition`; `eBayes(trend = TRUE)`; FDR 0.05.
- "fix the probe first": verify an assumption before building on it. Do not continue past an unverified claim.
- New walkthrough sections get "[New]" in the sidebar (user's words: "make a [New] marker in the sidebar of the html for any section that wasnt an original port from when it was first written"). A section 18 walkthrough entry would get it.
- Global rules apply: hand the user every command (with `2>&1 | tee logs/<name>.txt`); never run scripts; explain before editing an existing script; Edit/Write tools only; show bugs before fixing them.

## Files touched this session (K119ub work)

- New: `data/k119ub_p12_samples.tsv`, `scripts/verify/probe_bigwig_score_step.R`, `scripts/preprocess_k119ub_p12_gene_signal.R`, `scripts/k119ub_p12_limma.R`, `viz_sections/section_14p12_h2ak119ub_signal.R`.
- Edited: `run_viz_sections.sh` (14p12 entry, name in header); `section_14_h2ak119ub_correlation.R`, `section_11_mecp2_correlation.R`, `section_12_atac_correlation.R`, `section_19_h3k27ac_peak_analysis.R` (Fisher tests count each DMR once); `section_11`, `section_12`, `section_14`, `section_20` (Obs/Exp tile label); `section_2128`, `section_27` (header comments).
- Docs: `early_modality_walkthrough.html` (H2AK119ub section under Chromatin Context, P12 first, P51 collapsed; [New] tags), `CONTEXT.md`, `PLAN.md`, `docs/port-status.md`.

## Next actions

1. Ask open questions 1–3, and check for a Cliff's delta package.
2. Write the port. Add it to `ALL_SECTIONS` in `run_viz_sections.sh` after `section_14p12_h2ak119ub_signal`, and give the user the rerun command (`bash run_viz_sections.sh <id> 2>&1 | tee logs/<name>.txt`).
3. After the user pastes the log: add a walkthrough section with a "[New]" sidebar tag, next to H2AK119ub under Chromatin Context; update `CONTEXT.md` (the "H2AK119ub on P12 bigwigs" table), `docs/port-status.md` and `PLAN.md` (phase 4).

## Gotchas

- Join key: the P12 tables use `gene` (Gencode symbol from `mc_dmr`, one row per gene). The adult table used `symbol` with possible duplicate Entrez rows (hence `distinct()` in the adult code); the P12 table has none.
- 5,256 of 20,972 genes are "Not tested" in `gb` (value < 0.69 in more than 4 samples). They have NA `logFC`.
- Counts in the current data: mC 531 up / 4,549 down; hmC 2,516 up / 252 down; `gb` limma 1,172 Gained, 124 Lost (`logs/k119ub_p12_limma.txt`).
- Bigwig scores: stored with 2 decimals. No file fits one exact step: the 230815 files fail within k ≤ 7; the 241206 files fit up to k = 124–736 (`logs/probe_bigwig_score_step_fit.txt`). The analysis uses per-bp means, not counts. What `_norm` / `_rnorm` did is not known.
- Not verified: whether `plots/visualizations/18*` outputs already exist in this repo.
- Related work, not part of this port: section 23 models B/C, the 2128 H2AK119ub dimension and 27c also could use the P12 tables. Each is "not run" now.
