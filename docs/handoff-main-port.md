# Context handoff — 2026-10-13

## Goal

Adapt the adult-timepoint BAP1-KO methylation visualization pipeline (`viz_sections/*.R`, from `mariner_hi-c/biomodal/downstream/`) to the P12 early dataset, whose dominant pattern is the opposite (mC↓/hmC↑). Then port the remaining unported scripts that P12 data supports. `CONTEXT.md` describes the project as it is now. `PLAN.md` is the approved plan with progress checkboxes and decision log.

## State

- **Done** (`PLAN.md` Phases 0–5, all checked):
  - Adult-direction hardcodes and code bugs fixed in the 22 ported sections.
  - Missing inputs now stop the run instead of being skipped.
  - Six direction gene sets and `KEY_GENES_P12` in `_shared_config.R`.
  - Section 08 GO/KEGG on all six sets with the tested-gene universe; 08e–h decile labels corrected (D10 = highest `delta_ratio`).
  - Section 10: two-window chromatin state (own TSS ± 2 kb promoter window + rest of gene body), plus hmC figures.
  - New `section_01b_upstream_qc_metrics.R`.
  - Section 22 ported.
  - All figure, log and TSV wording neutral (no mechanism interpretation); `MECHANISM_TEXT` removed.
  - Batch set to 3 for all samples.
  - `cairo_pdf` for PDFs (XQuartz installed).
  - `CONTEXT.md` and `early_modality_walkthrough.html` corrected against the 2026-10-13 logs.
  - Audit bugs fixed: 89/90 TSV labels, section 11 `tidy(conf.int=TRUE)`, colour-scale names.
  - `run_viz_sections.sh` takes optional section IDs.
- **Last full run:** 2026-10-13, all 24 sections passed. A partial run (11 14 20 66 89 90 91) after it also passed.
- **Last two fixes rerun and verified.** The 90e fill levels and the 01b empty linetype layer were rerun with `bash run_sections_01_10_pca.sh 01b 90` on 2026-10-13. Both passed, with 0 "No shared levels" warnings.
- **Not started:** `PLAN.md` Phase 6 (D1 ports beyond section 22). The user has not yet said which D1 sections or what order.
- **Blocked:** nothing. D3 sections wait on P12 data that does not exist (listed in `PLAN.md` D3). The user chose to wait rather than port with late-timepoint data (O4).

## Key decisions & standing preferences

User's words are in `PLAN.md` "Decisions" and "Progress"; summary:

- **GO universe:** tested genes ("Tested genes (Recommended)"). 08e–h too ("I agree with your rec").
- **GO sets:** all six `DIRECTION_GENE_SETS`.
- **Key genes:** `KEY_GENES_P12` = top 10 `coord_dominant` genes by −log10(mC q) − log10(hmC q). The user chose significance over the first ranking, combined effect, which picked only short genes. The adult `KEY_GENES` list is kept for the 05f panel.
- **Wording:** neutral and descriptive everywhere, including `MECHANISM_TEXT` and 11f/g ("Yes it should").
- **O1:** `-1`/`-2` sample suffixes are replicates, not batches ("no not a batch").
- **O2:** 20d "predicted" boxes removed. The user noted their RNA-seq shows mC up → expression down.
- **O3:** two-window chromatin classification ("B for O3").
- **O4:** no mismatch ports with late-timepoint ChIP ("wait on O4").
- **Section 11 failure:** fixed by porting section 22 ("A for both").
- **PDFs:** the user does not care about PDFs. A stop-if-not-written check in `utils/multi_format_output.R` was declined ("thats not needed, move on").
- **Reruns:** the user wants partial reruns, not the whole pipeline, after small fixes; use the section-ID argument.
- **Reporting:** the user gave wide leeway this session and says they have a poor grasp of the current state. After each port, report done / open / next in plain terms. Flag any surprise found in code (optional inputs, silent skips, hardcoded data) as its own line at the top, never inside a long list.

## Files touched

- `viz_sections/_shared_config.R`
  - New inputs: `upstream_csv`, `metrics_definitions_csv`, `GENE_ANNOTATION_FILES$tss_region`.
  - Loaders call `stop()` on missing files; batch check against the upstream CSV.
  - New functions/values: `join_significant_mc_hmc`, `build_direction_gene_sets`, `DIRECTION_GENE_SETS`, `KEY_GENES_P12`.
  - Two-window chromatin functions (`build_gene_body_windows`, which dedupes TSS rows; `window_chip_overlaps`; `classify_chromatin_state_gene_windows`; `annotate_gene_body_chromatin`). The old `classify_chromatin_state()` is kept for unported scripts.
  - `MECHANISM_TEXT` removed.
- `utils/multi_format_output.R`: svglite auto-install removed; `cairo_pdf` in all three save functions.
- `viz_sections/section_01_qc_overview.R`, `section_02_correlation.R`, `section_03_dmr_statistics.R`: upstream CSV used, skip branches removed, wording corrected; 01 and 02 were whole-file rewrites.
- `viz_sections/section_01b_upstream_qc_metrics.R`: new.
- `viz_sections/section_04_volcano_plots.R`, `section_05_coordinated_changes.R`, `section_07_effect_size.R`, `section_09_summary.R`: `KEY_GENES_P12`, locus plots 05e/05f, dominant-direction subtitles, data-driven summary.
- `viz_sections/section_08_enrichment.R`: rewritten for the six sets; 08e–h labels and universe fixed.
- `viz_sections/section_10_chromatin_state.R`: COORD signs, two-window states, 10d2/10g/10h. Bodies of 10/11/14 keep an extra 2-space indent from removed wrappers.
- `viz_sections/section_10f_expanded_chip_heatmap.R`: hmC heatmap added.
- `viz_sections/section_11_mecp2_correlation.R`, `section_14_h2ak119ub_correlation.R`: skip branches removed, neutral wording, hardcoded adult arrows fixed, colour names fixed.
- `viz_sections/section_20_coordinated_rnaseq.R`: `q4_*` renamed `coord_*`, 20d boxes removed, neutral summary.
- `viz_sections/section_22_demethylation_ratio.R`: ported.
- `viz_sections/section_29_ab_compartment_methylation_mapping.R`: neutral text, hmC shift tests added.
- `viz_sections/section_66_subcompartment_methylation.R`, `section_89_subcompartment_pc1_crossvalidation.R`, `section_90_5hmc_subcompartment_gradient_mechanism.R`, `section_91_compartment_shift_stoichiometry.R`: neutral subtitles and mechanism labels, TSV label fixes, colour fixes. 90 output file names (`90k_mechanism_composite`, `90_mediation_tet_first.tsv`, `90_mediation_dnmt3a_first.tsv`) are unchanged.
- `viz_sections/section_66e_bivalent_methylation.R`: hmC Fisher uses `COORD_HMC_SIGN`.
- `viz_sections/section_85_qc_pca_sex.R`: batch factor removed, header comment.
- `run_viz_sections.sh`: 01b and 22 added; optional section-ID arguments.
- `CONTEXT.md`: rewritten (current-state project doc).
- `PLAN.md`: plan, progress and decision log.
- `early_modality_walkthrough.html`: updated and audited; all 132 image paths exist.

## Next actions

1. Phase 6 scope and order are decided (`PLAN.md` "Phase 6 decisions"): all of D1, in order 30 → 64 → 79 (A–E) → 23 model A → 27 a/b/d → 21+28 merged → 43 → 45 → 36 → 47 → 46 → partial panels (split out of their scripts). No external reference datasets. When porting 30, drop its optional published-Polycomb-list hook (`data/polycomb_gene_lists/`, which never existed); the user said "yes drop it". Start Phase 6 with section 30.
2. For each port, follow the section 22 pattern:
   - Source path `viz_sections/_shared_config.R`.
   - Match samples by name, not by position.
   - COORD signs, neutral wording, `KEY_GENES_P12`.
   - Add the section to `run_viz_sections.sh`.
   - Hand the user a section-ID rerun command.
   - Then update `CONTEXT.md`, the walkthrough and `PLAN.md`.

## Gotchas

- **Unported scripts** source `scripts/viz_sections/_shared_config.R` (the adult layout). Several also use `LOOP_FILES$late`, which is no longer defined; the early file is `LOOP_FILES$early`.
- **Sections 22, 23 and 24 (adult)** rename extract columns by position. The P12 column order differs (ctrl-M-1, ctrl-M-2, ctrl-F-1, ctrl-F-2, mut-…), so positional code silently compares controls with controls. Match by name.
- **`capabilities("cairo")` is not a sufficient check.** It returned TRUE while the cairo DLL failed to load (XQuartz was missing). `ggsave` only warns when a device fails, so old PDFs stay on disk.
- **Single-bracket colour names.** `c("x" = COLORS$...["x"])` names the colour "x.x". Use `[[ ]]`.
- **Gencode duplicates.** Some genes have two entries with one TSS (Gm28040, Zfp91); `build_gene_body_windows()` dedupes them. Its exactly-one-match check stops the run on any other ambiguity.
- **Old outputs stay on disk** because outputs are additive:
  - 08a–08d (old mc_hyper-only GO).
  - 05c/05d.
  - 10 old 05e locus plots from the combined-effect ranking (Gm6133, Fhl3, …).
  - 22g only exists as `22g_top30_increased_ratio`.
  - Cleanup is the user's job; do not delete or propose deleting.
- **Unresolved observations, reported, no action requested:**
  - Six5, Cnfn and Gsx1 have control ratio ≈ 0, so `delta_ratio` up to 1.000. Section 22 drops a gene only if both totals are below 0.01.
  - The BioQC 5mC PCA was hand-read by the audit agent as PC1 ≈ sex, PC2 ≈ condition. That is not logged; the walkthrough captions make no separation claim.
- **The MeCP2 DiffBind age is not recorded in the pipeline.** Call it "late timepoint" only. H2AK119ub peaks are P51.
- **User rules (global CLAUDE.md):**
  - Never run the user's scripts. Hand commands with `2>&1 | tee`.
  - R `parse()` and `bash -n` checks are fine.
  - Edit with Edit/Write only.
  - Show bugs before fixing them, unless a rule or the user's instruction already decides the fix.
