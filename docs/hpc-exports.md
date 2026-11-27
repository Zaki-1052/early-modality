# HPC Batch: PI Analysis Prerequisites

## Context

Cole's PI analysis requests (docs/pi_analysis_requests_triage.md) require several compute-heavy prerequisites that must run on Expanse before the downstream R analyses can proceed locally. This plan batches all HPC work into a single submission with SLURM dependency chains: parallel first-tier jobs produce BED files and bigwigs, then second-tier computeMatrix jobs consume them.

## Scripts to create

Everything lives under a single `hpc/` directory for one-shot rsync.

```
hpc/
  scripts/
    01_merge_k119ub_bigwigs.sb
    02_generate_regulatory_beds.sb
    03_extract_exon_starts.sb
    04a_computematrix_meth_reg.sb
    04b_computematrix_rna_enhancer.sb
    04c_computematrix_k4me3_prom.sb
    04d_computematrix_meth_exon.sb
    05a_export_bedgraph_CG.sb
    05b_tile_1kb_bins.sb
    submit_all.sh
  logs/       (SLURM log files land here)
  outputs/
    k119ub/
    regulatory_beds/
    exon_beds/
    computematrix/
    tiled_bins/
```

Rsync the whole thing: `rsync -avP expanse:/expanse/.../early-modality/hpc/ ~/early-modality/hpc/`

### Job 1: `01_merge_k119ub_bigwigs.sb` — P12 K119ub merge

Merge 8 per-sample P12 H2AK119ub bigwigs (4 ctrl + 4 mut) into two group-mean bigwigs.

- **Env:** `calder2_env` | **Resources:** 16 CPU, 128G, 24h
- **Template:** `bw/scripts/merge_bigwigs_CG.sb`
- **Input:** 8 files at `/expanse/.../sdsc/bigwigs/k119ub/` (filenames from `data/k119ub_p12_samples.tsv`)
- **Output:** `hpc/outputs/k119ub/H2AK119ub_P12_ctrl.bw`, `H2AK119ub_P12_mut.bw`
- **Command:** `bigwigAverage --bigwigs <list> --binSize 10 --numberOfProcessors 16 --outFileName <out>`
- **Unlocks:** Items 1, 2 (multi-mark locus/pairwise plots)

### Job 2: `02_generate_regulatory_beds.sb` — Enhancer/promoter BEDs

Generate three regulatory element BED files using Cole's definitions with bedtools intersections.

- **Env:** `mariner_env` | **Resources:** 4 CPU, 16G, 2h
- **Template:** `mariner_hi-c/loops/scripts/generate_bivalent_peaks.sb`
- **Input peaks** at `/expanse/.../mariner_hi-c/peaks/beds/`:
  - H3K4me1CerebellumEarly1.bed (93,859 peaks)
  - H3K4me3CerebellumEarly2.bed (10,370 peaks)
  - H3K27acCerebellumEarly2.bed (18,178 peaks)
  - H3K27me3CerebellumEarly1.bed (12,473 peaks)
- **TSS reference:** `/expanse/.../mariner_hi-c/abc/reference/mm10_tss.bed` (BED8 with header, has `gene_type` column for protein-coding filtering)

**Algorithm — Cole's definitions:**

1. **Active Promoters** = H3K4me3 AND H3K27ac, within 2 kb of TSS
   - `bedtools intersect -a H3K4me3 -b H3K27ac -u` → then `-a <result> -b <tss_2kb_window> -u`

2. **Active Enhancers** = H3K4me1 AND H3K27ac, NOT H3K4me3, distal from TSS
   - `intersect -a H3K4me1 -b H3K27ac -u` → `intersect -v H3K4me3` → `intersect -v <tss_2kb_window>`

3. **Primed Enhancers** = H3K4me1 only: NOT H3K27ac, NOT H3K27me3, NOT H3K4me3, distal from TSS
   - `intersect -a H3K4me1 -b H3K27ac -v` → `intersect -v H3K27me3` → `intersect -v H3K4me3` → `intersect -v <tss_2kb_window>`

Peak files are cut to BED3 and sorted before intersecting. Intermediate files from each step stay in `hpc/outputs/regulatory_beds/intermediate/`, and the log prints the row count after each step.

TSS 2 kb window: expand mm10_tss.bed midpoints ±2000 bp (skip header, filter to protein_coding).

**Side output:** `tss_proteincoding.bed` — midpoint BED of protein-coding TSS (used by computeMatrix 04b).

- **Output:** `hpc/outputs/regulatory_beds/{active_promoters,active_enhancers,primed_enhancers,tss_proteincoding}.bed`
- **Unlocks:** Items 6, 7, 8 (via computeMatrix jobs 4a-4c)

### Job 3: `03_extract_exon_starts.sb` — Exon start BED

Extract unique exon start coordinates from gencode vM25 for protein-coding genes.

- **Env:** none needed (zcat, awk, sort) | **Resources:** 4 CPU, 16G, 2h
- **Input:** `/expanse/.../mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz`
- **Algorithm:** Filter to `exon` features with `protein_coding` gene_type on chr[0-9XYM]. Exon start = 5' end in transcript orientation (+ strand: GTF col 4; − strand: GTF col 5), written as 1 bp BED6. Exons from different transcripts with the same start site and strand collapse to one row.
- **Columns:** chr, start, start+1, gene_name, smallest exon_number at that site (1 = first exon, at a TSS), strand.
- **Output:** `hpc/outputs/exon_beds/exon_starts.bed`
- **Unlocks:** Item 12 (via computeMatrix job 4d)

### Jobs 4a–4d: `04{a,b,c,d}_computematrix_*.sb` — deeptools metagene matrices

Four parameterized `computeMatrix reference-point` runs. Same template, different BEDs/bigwigs/flanking.

- **Env:** `calder2_env` | **Resources:** 32 CPU, 128G, 24h each (04d: 48h)
- **Blacklist:** `/expanse/.../mariner_hi-c/tads/mm10-blacklist.v2.bed`
- **Shared flags:** `--referencePoint center --numberOfProcessors 32 --sortRegions keep`
- **No `--missingDataAsZero`:** methylation bigwigs have values only at CpGs, so bins without data stay NaN instead of reading as 0% methylated.
- **Output dir:** `hpc/outputs/computematrix/`
- **Each produces:** `<name>.gz` (deepTools matrix), `<name>_values.tab` (text values), `<name>_regions.bed` (regions in matrix row order, with the group label; R needs this to assign quartiles)

| Script | Item | BED regions | Bigwigs (labels) | Flanking | Bin |
|--------|------|-------------|------------------|----------|-----|
| 04a | 6 | active_promoters, active_enhancers, primed_enhancers | mC, hmC, RNA (ctrl, mut each) | ±10 kb | 50 bp |
| 04b | 7 | active_enhancers, tss_proteincoding | RNA, mC, hmC (ctrl, mut each) | ±2 kb | 10 bp |
| 04c | 8 | active_promoters | H3K4me3, mC, hmC (ctrl, mut each) | ±5 kb | 25 bp |
| 04d | 12 | exon_starts | mC, hmC (ctrl, mut each) | ±4 kb | 20 bp |

Every run has 400 bins across its window. TSS and exon rows are stranded, so minus-strand rows are flipped.

**Bigwig paths on HPC:**
- CG methylation (P12): `/expanse/.../biomodal/evoC-run/exports/bigwig/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`. The `sdsc/bigwigs/methylation/merged/` copies are adult.
- H3K4me3: `/expanse/.../mariner_hi-c/peaks/bws/H3K4me3{Ctrl,Mut}.bw`
- RNA: `/expanse/.../mariner_hi-c/peaks/bws/RNA{ctrl,mut}.bw`

**Timepoint correction (phase 2):** The batch 1 runs of 04a, 04b and 04c used late-timepoint RNA and H3K4me3 from `mariner_hi-c/peaks/bws/`. Phase 2 (job 06 + reruns via `submit_reruns.sh`) merges the P12 per-sample bigwigs from `/expanse/.../early-tp/` into `hpc/outputs/p12_merged/` and reruns 04a, 04b and 04c with P12 data. The rerun overwrites the batch 1 output files (same names).

**P12 merged bigwigs** (from job 06, in `hpc/outputs/p12_merged/`):
- `H3K27ac_P12_{ctrl,mut}.bw` (4+4 per-sample, batches 230815 + 241206)
- `H3K27me3_P12_{ctrl,mut}.bw` (4+4)
- `RNA_P12_{ctrl,mut}.bw` (6 ctrl + 5 mut; mut_4 excluded for PCA)
- `H3K4me3_P12_ctrl.bw` (2 ctrl replicates averaged; no P12 mutant exists)

**Dependencies:** 4a, 4b, 4c depend on Job 2. 4d depends on Job 3. All 4 run in parallel once their BED dependency is met.

**Quartile stratification** (items 7, 8, 12) happens downstream in R, not in computeMatrix. The matrices cover all features; R splits by methylation or H3K4me3 signal level afterward.

### Job 5a: `05a_export_bedgraph_CG.sb` — CG per-CpG counts (`modality export quant`)

Export exact per-CpG counts from the zarr store. The existing bedgraphs at `.../exports/bedgraph/{mc,hmc}/` have fractions only, so they cannot support the ≥20 reads filter. `modality export bedgraph` accepts only one `--additional-columns` value per run (a quoted list or repeated flags do not work), so it cannot carry mc, hmc and coverage together. `quant` writes all counts in one file.

- **Env:** `modality` | **Resources:** 127 CPU, 200G, 48h
- **Zarr:** `/expanse/.../biomodal/evoC-run/output/early-output/sample_outputs/zarr_store/CG/evoC_Bap1_run.genome.GRCm38_primary_assembly.dedup.CG.zarrz`
- **Output dir:** `/expanse/.../biomodal/evoC-run/exports/quant_CG/`, one `<sample>.genome.modc_quant.tsv.gz` per sample
- **Row layout (from a probe on 1:3000000-3010000):** header `# Chrom Start num_modC num_mC num_hmC num_C num_total strand`. Start is 1-based. Coverage (the bedgraph `total_c`) is `num_modC + num_C`. `num_total` also counts n/other reads, so `num_total ≥ num_modC + num_C` (chr1:3006782: 10 + 8 = 18, `num_total` 20, bedgraph `total_c` 18). `num_modC` includes uncertain calls (not resolved between mC and hmC), so `num_modC ≥ num_mC + num_hmC`.

**Command:**
```
modality export quant \
  --zarr-path "$ZARR" \
  --tag genome \
  --skip-rows-zero-counts \
  --tabix \
  --output-dir "$OUT_DIR"
```

### Job 5b: `05b_tile_1kb_bins.sb` — 1 kb window sums (item 5, CG only)

Sum per-CpG counts from the 05a quant files into 1 kb genome windows, per sample.

- **Env:** `mariner_env` (bedtools) | **Resources:** 16 CPU, 128G, 24h
- **Depends on:** Job 5a
- **Windows:** `bedtools makewindows -w 1000` on `.../biomodal/evoC-run/exports/mm10.chrom.sizes`, chr[0-9XYM] only
- **Per sample:** skip the `#` header, add the `chr` prefix, keep chr[0-9XYM], and write each CpG as a 1 bp BED interval (Start − 1, Start). Stop on a row that is not 8 columns, or where `num_modC + num_C > num_total` or `num_mC + num_hmC > num_modC`. Sort, then `bedtools map -o sum` for modC, mC, hmC and total_c (`num_modC + num_C`), plus `count` for the CpG count. `num_total` is not used.
- **No coverage filter in the script.** The ≥20 reads threshold and its grouping (per sample or pooled per condition) are applied in R from the sums. The uncertain share per window is `modc − mc − hmc`.
- **Output:** `hpc/outputs/tiled_bins/CG_1kb_bins.tsv.gz`, one row per window: chr, start, end, then `<sample>_modc`, `<sample>_mc`, `<sample>_hmc`, `<sample>_total_c`, `<sample>_n_cpg` for each of the 8 samples
- **Work files:** sorted per-sample BEDs and per-sample window sums stay in `hpc/outputs/tiled_bins/work_<job id>/`

**Non-CG:** not included. There is no P12 non-CG data: EM-seq exists for the adult timepoint only, and the `CHG_mc_*`/`CHH_mc_*` bigwigs are adult. Item 5 is CG-only (5mCG, 5hmCG) for now. If that looks incomplete, try the P12 evoC CHG/CHH zarr stores (`.../zarr_store/{CHG,CHH}/`) for modCH. evoC has limited non-CG sensitivity, so check its signal first.

### Submission driver: `submit_all.sh`

Chains all jobs with SLURM `--dependency=afterok` and creates output directories.

**Dependency graph:**
```
Parallel (no deps):  Job 1, Job 2, Job 3, Job 5a

After Job 2:         Job 4a, 4b, 4c  (regulatory BEDs ready)
After Job 3:         Job 4d           (exon BED ready)
After Job 5a:        Job 5b           (bedgraphs with coverage ready)
```

## HPC path reference

All paths under `/expanse/lustre/projects/csd940/zalibhai/`:

| Shorthand | Full path |
|-----------|-----------|
| `early-modality/` | `.../early-modality/` |
| `mariner_hi-c/` | `.../mariner_hi-c/` |
| `sdsc/bigwigs/` | `.../sdsc/bigwigs/` |
| `emseq/bigwigs/` | `.../emseq/bigwigs/bigwigs/` |
| K119ub per-sample | `.../sdsc/bigwigs/k119ub/` |
| CG zarr store | `.../biomodal/evoC-run/output/early-output/sample_outputs/zarr_store/CG/evoC_Bap1_run.genome.GRCm38_primary_assembly.dedup.CG.zarrz` |

## Run

```bash
rsync -avP ~/early-modality/hpc/ expanse:/expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/
bash /expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/scripts/submit_all.sh 2>&1 | tee /expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/logs/submit_all.txt
```

`submit_all.sh` creates `hpc/logs/` and `hpc/outputs/`, submits every job, and prints the job IDs and a ready `sacct` command. To submit one job only: `sbatch /expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/scripts/<script>.sb` (`hpc/logs/` must exist first).

## Rsync back

After all jobs complete:
```bash
rsync -avP expanse:/expanse/lustre/projects/csd940/zalibhai/early-modality/hpc/ ~/early-modality/hpc/
```

## Verification

For each job, check the SLURM log for completion banners and expected output counts:

| Job | Success indicator | Expected output |
|-----|-------------------|-----------------|
| 1 (K119ub) | `ls -lh` of the output dir at the end of the log | `H2AK119ub_P12_{ctrl,mut}.bw` |
| 2 (Reg BEDs) | Row count after each intersect step | 4 BEDs in `regulatory_beds/`; counts are unverified until the run |
| 3 (Exons) | "unique exon start sites written" and the first-exon count | `exon_starts.bed` |
| 4a-4d (computeMatrix) | `ls -lh` of `<name>*` at the end of the log | `.gz`, `_values.tab`, `_regions.bed` per run; `_regions.bed` rows = `_values.tab` data rows |
| 5a (quant export) | `ls -lh` of the output dir | 8 `.modc_quant.tsv.gz` in `quant_CG/` |
| 5b (1kb bins) | Per-sample "CpG rows kept" lines and the final row count | `CG_1kb_bins.tsv.gz` (header + 1 row per window) |

Batch check: `sacct -j <job_ids> --format=JobID,JobName,State,ExitCode,Elapsed`

## TODO (future session)

- Replace 400bp peak data with fullpeak BEDs in `data/fullpeak/` (P12 H3K27me3 and H3K27ac, up/down/invariant)
