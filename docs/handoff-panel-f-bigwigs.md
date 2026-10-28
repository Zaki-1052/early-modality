# Context handoff — per-CpG merged methylation bigwigs (section 79 panel F, section 46)

## Goal

Rebuild the merged P12 CG 5mC/5hmC bigwigs so that each value is a per-CpG methylation fraction. Then the Tenm4 genome browser (section 79 panel F) and the section 46 browser loci show real methylation levels. The user chose this fix ("B") and asked for it to be a TODO for a later session. The TODO is `PLAN.md`, "TODO: per-CpG merged bigwigs (panel F, section 46)".

## State

- **Done:**
  - Panel F config: `viz_sections/browser_configs/79f_tenm4_methylation.yaml`. It covers Tenm4, chr7:96,130,000–96,950,000: 5mC and 5hmC, control and mutant, each with a difference track. It reads the merged bigwigs in `/Users/zakiralibhai/Documents/young-bws/`.
  - The render ran with `mariner_hi-c/poster/pub_browser/pub_browser.R` and wrote `plots/visualizations/79_methylation_phenotype/79f_tenm4_browser/`.
  - The walkthrough caption for panel F says the track values are not per-CpG fractions.
- **Wrong today:** the track axes read 0–0.05 for 5mC and 0–0.01 for 5hmC. Global autosomal CpG levels are about 74.6% 5mC and 4.6% 5hmC (section 64).
- **Not started:** the new merge script, and the rule fix in `bedgraph_to_bigwig_single.sb`.

## Why the values are wrong (from the probe and the scripts)

- **How the merged files were made** (scripts in `bw/scripts/`, run on Expanse):
  1. `export_bedgraph_CG.sb`: `modality export bedgraph --modification-count-column mc|hmc --denominator-column total_c --skip-rows-zero-counts --tabix`. This writes one bedGraph per sample, for each CpG position.
  2. `bedgraph_to_bigwig_single.sb`: `bedGraphToBigWig`, one file per sample. These are point data. They are at `/expanse/lustre/projects/csd940/zalibhai/biomodal/evoC-run/exports/bigwig/{mc,hmc}/` and are not kept locally (too large).
  3. `merge_bigwigs_CG.sb`: deepTools `bigwigAverage --binSize 10` over the 4 samples of each condition. This made `CG_{mc,hmc}_{ctrl,mut}.bw` (now in `young-bws/`).
- **The probe** (`scripts/verify/probe_bigwig_intervals.R`, window chr7:96,500,000–96,505,000, log `logs/probe_bigwig_intervals.txt`, summary TSV in `scripts/verify/output/probe_bigwig_intervals/`) shows:
  - The merged files cover all 5,001 bp: 10 bp scored intervals with zero-score intervals between them. About 90% of bases score zero (5mC control: 4,491 of 5,001 bp).
  - 5mC control: maximum 0.177, mean of non-zero intervals 0.063.
  - 5hmC control: maximum 0.0325, mean of non-zero intervals 0.0118.
- **Cause 1, confirmed by the numbers:** `pub_browser.R` with `sparse: true` (`import_bigwig_binned`) divides each bin's score sum by the bp covered by any interval, zeros included. This gives 0.0064 in the window, about 10 times below the mean of the scored intervals.
- **Cause 2, inferred and not verified:** `bigwigAverage` turns each 10 bp bin into the mean over all bases, counting uncovered bases as 0. A CpG at 0.75 then reads about 0.075–0.15, which fits the 5mC maximum of 0.177. This was not checked against deepTools documentation.

## Key decisions (the user's words are in `PLAN.md`)

- **Fix B:** rebuild the merged tracks at single-CpG resolution, and do it in a separate session.
- **Merged tracks only:** the per-sample tracks take too much space locally ("just use the merged tracks, per sample takes too much space"). Section 46 uses the merged tracks too.
- **No dates in file or directory names** (global CLAUDE.md and memory). Name output folders for what they hold.
- **Standing rules:**
  - Never run the user's scripts, including `sbatch`, `ssh` and `rsync`. Hand over complete commands with `2>&1 | tee logs/<name>.txt`.
  - Never run syntax checks yourself.
  - Explain before editing an existing script, then wait.
  - Edit only with the Edit/Write tools.
  - No `rm` in scripts.
  - No silent skips; stop on missing inputs.

## Steps (from `PLAN.md`)

1. The user runs `modality export bedgraph --help 2>&1 | tee logs/modality_export_bedgraph_help.txt` in the `modality` conda env. Read what `--skip-rows-zero-counts` drops:
   - rows with `total_c` = 0: harmless
   - rows with a modification count of 0: the per-sample bedGraphs hold only CpGs with some signal, so any per-CpG mean is biased upward, most of all for 5hmC
2. Decide with the user how to merge a CpG that some samples of a condition lack: the mean of the samples present, or missing counted as 0. This depends on step 1.
3. Write a new sbatch script. `merge_bigwigs_CG.sb` stays as the record of the current files.
   - For each mark (mc, hmc) and condition (ctrl, mut): `bedtools unionbedg` on the 4 per-sample bedGraphs in `exports/bedgraph/{mc,hmc}/`, then the per-CpG mean, then `bedGraphToBigWig`.
   - Output names `CG_{mc,hmc}_{ctrl,mut}.bw` in a new directory, so the 10 bp files are kept.
   - Stop on a missing input. The current script prints "WARNING: missing" and "SKIP ... fewer than 2 input files" and keeps going.
   - No `rm`. Temporary files go in a fresh scratch directory, and the script prints its path (global CLAUDE.md `rm` rule).
   - Sample IDs: control = `evoC-Bap1-P12-ctrl-{M,F}-{1,2}`, mutant = `evoC-Bap1-P12-mut-{M,F}-{1,2}` (as in `merge_bigwigs_CG.sb`).
4. Rule fix in `bw/scripts/bedgraph_to_bigwig_single.sb`: three `rm -f "$TMP_BDG"` lines. Replace them with a fresh scratch directory for `TMP_BDG`, and print its path (global CLAUDE.md `rm` rule). The user included this fix in the TODO ("you can include fixing the rule violation in the todo").
5. The user copies the 4 new files locally (to `young-bws/` or a new folder). Point `79f_tenm4_methylation.yaml` at them, rerun the browser, and rerun the probe on the new files.
   - Expect 1–2 bp intervals and 5mC values near 0.75.
   - Update the walkthrough panel F caption (it now says the values are not per-CpG fractions) and `PLAN.md`.
6. Section 46 (genome browser loci, next in the port order) uses the same new merged files.

## Files

- `bw/scripts/`: `export_bedgraph_CG.sb`, `bedgraph_to_bigwig_single.sb`, `merge_bigwigs_CG.sb`, `submit_export_bigwig_CG.sh`, `fanout_jIC5RY.sh`. These are copies of the Expanse pipeline scripts (`evoC-run/scripts/`). Expanse base: `/expanse/lustre/projects/csd940/zalibhai/biomodal/evoC-run/`.
- `viz_sections/browser_configs/79f_tenm4_methylation.yaml`: the panel F config.
- `scripts/verify/probe_bigwig_intervals.R`: the read-only probe. It takes `--region`, repeated `--bigwig`, `--out-dir` and `--n-show`.
- `PLAN.md`: section 79 progress entry and "TODO: per-CpG merged bigwigs (panel F, section 46)".

## Gotchas

- **`pub_browser.R` is a shared lab tool** in `mariner_hi-c/poster/pub_browser/`. Fix the data, not its binning. Changing the binning to ignore zero-score intervals was considered and not chosen. It would remove only cause 1, and it would change a shared tool.
- **The merged files are fine for ChIP-style averaging but not for CpG point data.** The P12 H2AK119ub bigwigs (separate session, `docs/handoff-k119ub.md`) are continuous 50 bp coverage, and the same problem does not apply to them.
- **The panel F labels** are the upstream CSV `genotype` values: "control" and "Bap1-ff-cre". The cre line is not recorded in the P12 data.
- **Colours** are the repo's `COLORS$methylation`: 5mC #E41A1C, 5hmC #377EB8.
