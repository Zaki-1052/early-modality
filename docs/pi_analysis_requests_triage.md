# docs/pi_analysis_requests_triage.md
#
# PI analysis requests from more_analysis.pdf, triaged against
# available data in early-modality/ and mariner_hi-c/biomodal/.
# Ordered from most to least intensive.

# PI Analysis Requests: Triage

Cole's requests from `more_analysis.pdf`, transcribed and ordered from the most intensive to the least intensive analysis. Each entry states what the request asks for, what data already exists, what is missing, and the main bottleneck.

---

## Tier 1: Heavy compute, new pipeline work

### 5. Genome-wide 1 kb bin modC composition plot

**Request:** Divide the genome into 1 kb bins, require at least 20 reads per bin. X-axis: modC/C ratio (0-100%). Y-axis: fraction of total methylation at that level contributed by each modification type. The Mellen paper predicts that at high-modC bins the majority of modC is 5mCG, while at low-modC bins 5hmCG and modCH dominate. Plot the composition breakdown across the modC spectrum.

**Data available:**

- CG methylation bigwigs (merged per-CpG): `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`
- No P12 non-CG data. Non-CG methylation comes from EM-seq (evoC has limited non-CG sensitivity), and EM-seq exists for the adult timepoint only: merged `nonCG_{ctrl,mut}-emseq.bw` at `mariner_hi-c/biomodal/emseq/`, per-sample at `/expanse/lustre/projects/csd940/zalibhai/emseq/bigwigs/bigwigs/noncg/`. The `CHG_mc_*`/`CHH_mc_*` bigwigs at `~/sdsc/bigwigs/methylation/merged/` and `downstream/data/` are also adult.
- The adult CG bigwigs at `~/sdsc/bigwigs/methylation/merged/CG_*` are not the P12 ones. P12 merged CG bigwigs: `bw/merged_percpg/` locally, `/expanse/lustre/projects/csd940/zalibhai/biomodal/evoC-run/exports/bigwig/merged_percpg/` on HPC.
- Per-CpG Extract files from modality pipeline: `Results/gencode.vM25.mouse.genes.annotation/Extract_*/`
- Zarr stores on the cluster (P12, 6-base):
  - CG: `/expanse/lustre/projects/csd940/zalibhai/biomodal/evoC-run/output/early-output/sample_outputs/zarr_store/CG/evoC_Bap1_run.genome.GRCm38_primary_assembly.dedup.CG.zarrz`
  - CHG: `.../zarr_store/CHG/evoC_Bap1_run.genome.GRCm38_primary_assembly.dedup.CHG.zarrz`
  - CHH: `.../zarr_store/CHH/evoC_Bap1_run.genome.GRCm38_primary_assembly.dedup.CHH.zarrz`

**Missing / bottleneck:**

- Needs per-cytosine resolution across the whole genome. The bigwigs store per-CpG fraction, not raw counts per C. The raw read-level data (coverage + fraction per C, split by context) lives in the zarr stores on the cluster.
- CH context cannot distinguish 5mC from 5hmC (strand chemistry limitation), so non-CG enters the composition plot as total modCH rather than separate 5mCH and 5hmCH curves. CG context retains full 5mC vs 5hmC separation.
- Genome tiling at 1 kb, coverage filtering (>=20 reads), then summing modification types per bin, then plotting composition by total-modC level. Compute-heavy, cluster-scale.
- The Mellen-style figure becomes three curves: 5mCG, 5hmCG, and total modCH. Still shows the main prediction (high-modC bins dominated by 5mCG).
- The modCH curve has no P12 source (see above). The P12 run is CG-only (5mCG, 5hmCG) for now. If the CG-only plot looks incomplete, try the P12 evoC CHG/CHH zarr stores for modCH (evoC has limited non-CG sensitivity, so check its signal first).

**Intensity:** Very high. Genome-wide, single-C resolution, multi-context. Needs a cluster script to extract and tile the DUET evoC per-cytosine output from the zarr stores.

---

### 7. Methylation quartiles vs eRNA and TSS RNA (metagene profiles)

**Request:** Split 5mC and 5hmC each into 4 quartiles (by gene-level methylation). For each quartile, plot two metagene profiles: (1) eRNA (enhancer RNA) vs methylation enrichment, centered on enhancer core, +/- 2 kb flanking; (2) TSS RNA vs methylation enrichment, centered on TSS, +/- 2 kb flanking. Color each quartile differently. Compute Spearman rho for each. The reference figure shows 5mCG, 5hmCG, and modCA quartiles (CH context cannot distinguish 5mC from 5hmC).

**Data available:**

- CG methylation bigwigs: `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`
- P12 RNA-seq bigwigs: per-sample only, at `~/early-tp/` (see "P12 bigwigs" under Cross-cutting dependencies). `mariner_hi-c/peaks/bws/RNA{ctrl,mut}.bw` is the late timepoint.
- P12 gene-level RNA-seq: `mariner_hi-c/data/upstream/rna_seq/young_rnaseq_results.xlsx`
- Gene-body DMR tables with per-gene methylation from modality pipeline
- TSS coordinates from gencode vM25

**Missing / bottleneck:**

- Enhancer coordinates: need to define enhancers from ChIP peaks (H3K4me1+H3K27ac for active, H3K4me1 alone for primed). Peak BEDs exist in `mariner_hi-c/peaks/beds/` for H3K4me1 and H3K27ac at Early and Late timepoints.
- eRNA quantification: RNA-seq signal specifically at enhancers (distal from TSS). The RNA bigwigs exist, so signal can be extracted at enhancer coordinates.
- Non-CG methylation bigwigs: CH context cannot distinguish 5mC from 5hmC, so CA quartiles use total modCA. CG quartiles (5mCG, 5hmCG) retain full separation. No P12 non-CG data exists (EM-seq is adult only), so modCA quartiles have no P12 source.
- Quartile computation genome-wide: needs to bin genes by methylation level, then compute RNA signal metagene profiles per quartile. Moderate compute.

**Intensity:** High. Requires enhancer calling and two-panel metagene computation per quartile per modification context.

---

### 6. 5mCG/5hmCG at regulatory elements vs RNA-seq (enhancer/promoter metagene profiles)

**Request:** Look at 5mCG/5hmCG at enhancers relative to RNA-seq at P12. Split into three regulatory classes: active promoters (H3K4me3 + H3K27ac, black), active enhancers (H3K4me1 + H3K27ac, green), primed enhancers (H3K4me1 only, orange). Center on the element core (enhancer midpoint or TSS), flank +/- 10 kb. Plot metagene profiles for 5mCG and 5hmCG at each class. Reference figure shows a dip at enhancers/TSS with flanking methylation.

**Data available:**

- CG methylation bigwigs: `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`
- ChIP peak BEDs (P12): `mariner_hi-c/peaks/beds/H3K4me1CerebellumEarly1.bed`, `H3K4me3CerebellumEarly2.bed`, `H3K27acCerebellumEarly2.bed`
- These are the same peaks used in section 22 (chromatin state annotation)
- P12 RNA-seq bigwigs: per-sample only, at `~/early-tp/`. `mariner_hi-c/peaks/bws/` is the late timepoint.

**Missing / bottleneck:**

- Intersecting peaks to define the three classes: active promoters (K4me3 AND K27ac), active enhancers (K4me1 AND K27ac, NOT K4me3), primed enhancers (K4me1 only, NOT K27ac). Straightforward with bedtools.
- Computing metagene profiles over +/- 10 kb flanking regions from the methylation bigwigs. Requires deeptools `computeMatrix` or equivalent, which is cluster-side.
- The reference figure also shows boxplots for non-regulatory regions. That needs genome-wide background.

**Intensity:** High. Needs peak intersection logic, deeptools-style metagene computation, and multi-panel plotting. Cluster compute for the matrix step.

---

### 12. 5mC and 5hmC profiling at exons

**Request:** Within gene bodies, profile 5mC and 5hmC at exons. Center on the exon start site ("0"), +/- 4 kb flanking. Split by quartiles (low, medium, high, or regular quartiles). Reference figure shows 5hmC piling up at exon boundaries.

**Data available:**

- CG methylation bigwigs: `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`
- Gencode vM25 annotation (used throughout the pipeline) provides exon coordinates

**Missing / bottleneck:**

- Exon coordinate extraction from the GTF
- Metagene matrix computation: deeptools `computeMatrix reference-point` over all exon start sites, split by methylation quartile
- Quartile assignment: gene-level or exon-level methylation binning

**Intensity:** High. Genome-wide exon-level computation, quartile stratification, metagene profiling. Cluster-scale.

---

### 8. H3K4me3 quartiles vs methylation at active promoters

**Request:** Divide H3K4me3 into 4 quartiles (by coverage). At active promoters (H3K4me3 + H3K27ac), plot H3K4me3 signal and methylation levels for each quartile. The idea: H3K4me3 blocks DNMT3A, so high-H3K4me3 promoters should be hypomethylated. Reference figure splits by H3K4me3 coverage (>50%, 25-50%, 5-25%, <5%).

**Data available:**

- P12 H3K4me3 bigwigs: `~/early-tp/H3K4me3CerebellumEarly{1,2}.bw`. The file names do not say ctrl or mut. Not resolved.
- P12 H3K27ac bigwigs: per-sample, at `~/early-tp/`
- `mariner_hi-c/peaks/bws/H3K4me3{Ctrl,Mut}.bw` and `H3K27ac{Ctrl,Mut}.bw` are the late timepoint.
- Peak BEDs for both marks (P12, `*CerebellumEarly*`)
- CG methylation bigwigs

**Missing / bottleneck:**

- Quantifying H3K4me3 signal at active promoters and binning into quartiles
- Computing methylation levels per promoter per quartile
- Multi-panel metagene/barplot figure

**Intensity:** High. Requires signal quantification at promoters, quartile binning, then methylation profiling per group. Cluster compute for the matrix.

---

## Tier 2: Moderate work, existing data covers most requirements

### 13. Euchromatin/heterochromatin ratio heatmap with methylation marks

**Request:** Plot a heatmap showing the change in euchromatin/heterochromatin ratio (H3K27ac/H3K27me3) alongside each methylation mark (5mCG, 5hmCG, modCH). Reference figure shows a sorted heatmap with Spearman rho values per mark, with 3 replicates each. The EC/HC enrichment axis runs from -1 to +1.

**Data available:**

- P12 H3K27ac and H3K27me3 bigwigs: per-sample only, 8 each (4 ctrl, 4 mut; batches 230815 and 241206), at `~/early-tp/`. `mariner_hi-c/peaks/bws/H3K27{ac,me3}{Ctrl,Mut}.bw` is the late timepoint.
- CG methylation bigwigs: `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw` (merged only; per-sample CG bedgraphs are on HPC at `biomodal/evoC-run/exports/bedgraph/{mc,hmc}/`)
- Non-CG bigwigs: adult only (EM-seq `nonCG_{ctrl,mut}-emseq.bw`, `downstream/data/CH{G,H}_mc_{ctrl,mut}.bw`). No P12 non-CG data, so the modCH column has no P12 source.

**Missing / bottleneck:**

- CH context cannot distinguish 5mC from 5hmC, so the methylation columns are 5mCG, 5hmCG, and total modCH (three columns instead of four).
- Per-replicate computation: the reference figure shows R.1, R.2, R.3 per mark. The P12 H3K27ac and H3K27me3 per-sample bigwigs support this.
- Genome-wide binning, signal ratio computation, then sorting and heatmap rendering.

**Intensity:** Moderate-high. P12 H3K27ac and H3K27me3 exist as per-sample bigwigs. Main work is genome-wide binning, ratio computation, and per-replicate handling.

---

### 2. Pairwise timepoint comparisons (multi-mark bigwig profiles)

**Request:** Once H2Aub data is in hand, make pairwise comparisons between timepoints for H3K27ac, H3K27me3, H3K4me3, H3K36me3, H2Aub, 5mC, 5hmC, and RNA-seq.

**Data available:**

- **Adult/late merged bigwigs** at `~/bigwigs/`: H3K27ac, H3K27me3, H3K4me3, H3K36me3, H2AK119ub, MeCP2, ATAC, RNA-seq, CTCF, DNAmethylation, H3K27me1 — ctrl and mut for each.
- **Late merged bigwigs** at `mariner_hi-c/peaks/bws/`: H3K27ac, H3K27me3, H3K4me3, RNA-seq, ATAC, DNAmethylation, H3K27me1 — ctrl and mut. These are not P12.
- **P12 per-sample bigwigs** at `~/early-tp/`: H3K27ac, H3K27me3, RNA-seq; H3K4me3 as 2 files without ctrl/mut labels (see "P12 bigwigs" under Cross-cutting dependencies).
- **P12 merged H2AK119ub**: `hpc/outputs/k119ub/H2AK119ub_P12_{ctrl,mut}.bw` (from 8 per-sample files at `~/bigwigs/k119ub/`)
- H2AK119ub DiffBind peaks exist for P12, adult, and dev (P12 vs adult) in `data/PI/{p12,adult,dev}/`
- CG methylation bigwigs for P12 only (merged ctrl/mut)
- Timecourse DMR data covers P12 vs P60 methylation

**Missing / bottleneck:**

- **P12 merged H3K27ac, H3K27me3, RNA-seq**: only per-sample bigwigs exist.
- **P12 H3K4me3**: ctrl/mut assignment of `H3K4me3CerebellumEarly{1,2}.bw` not known.
- **P12 H3K36me3**: none.

**Intensity:** Moderate. P12 merges and the H3K4me3 labels are the gaps. Plotting is straightforward once those are done.

---

### 1. Multi-mark bigwig profile plot for syt1, tenm4, pawr at P12

**Request:** When bigwigs are done merging, make a bigwig plot overlapping H3K27ac, H3K27me3, H3K4me3, H3K36me3, H2Aub, 5mC, 5hmC, and RNA-seq for syt1, tenm4, and pawr. P12 only. 8 tracks total.

**Data available:**

- H3K27ac: P12 merged at `hpc/outputs/p12_merged/H3K27ac_P12_{ctrl,mut}.bw`; late merged at `peaks/bws/` and `~/bigwigs/`
- H3K27me3: P12 merged at `hpc/outputs/p12_merged/H3K27me3_P12_{ctrl,mut}.bw`; late merged at `peaks/bws/` and `~/bigwigs/`
- H3K4me3: P12 ctrl only at `hpc/outputs/p12_merged/H3K4me3_P12_ctrl.bw` (2 replicates averaged, no P12 mutant); late merged at `peaks/bws/` and `~/bigwigs/`
- H3K36me3: adult only, `~/bigwigs/H3K36me3{Ctrl,Mut}.bw`. No P12.
- H2AK119ub: P12 merged at `hpc/outputs/k119ub/H2AK119ub_P12_{ctrl,mut}.bw`; adult merged at `~/bigwigs/H2AK119ub{Ctrl,Mut}.bw`
- RNA-seq: P12 merged at `hpc/outputs/p12_merged/RNA_P12_{ctrl,mut}.bw`; late merged at `peaks/bws/` and `~/bigwigs/`
- 5mC/5hmC: CG bigwigs at `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`
- Genome browser locus scripts exist: `section_46_genome_browser_loci.R`

**Missing / bottleneck:**

- **P12 H3K4me3**: ctrl only (2 replicates averaged into `hpc/outputs/p12_merged/H3K4me3_P12_ctrl.bw`). No P12 mutant.
- **P12 H3K36me3**: none. 7 tracks instead of 8.

**Intensity:** Low. P12 merged bigwigs for H3K27ac, H3K27me3, RNA-seq and K119ub all exist at `hpc/outputs/p12_merged/` and `hpc/outputs/k119ub/`. The locus plotting itself is straightforward; `section_46` already handles multi-track locus plots with Gviz.

---

### 4. GO-grouped expression heatmap with Math1 prediction

**Request:** Group differentially methylated genes into categories by GO terms (Transcription factor, Adult cerebellum, Ion channel, Ligand-gated ion channel, Synapse, Axon guidance). Plot a heatmap of expression for P12 and adult. For the "Transcription factor" row, use Math1 (Atoh1) expression. Cole predicts Math1 is still highly expressed in mut vs ctrl at P12, with no transcription in the adult. The reference figure shows a multi-timepoint heatmap (P0 through P56) with gene clusters C1_7, C2_7, C7_7.

**Data available:**

- Gene-body DMR data: per-gene 5mC and 5hmC changes, full gene tables in `plots/visualizations/tables/`
- GO/KEGG enrichment already run: section 08 in both main and timecourse pipelines
- RNA-seq expression data: `coordinated_rnaseq_expression.tsv` has log2FC, padj, baseMean for P12 ctrl vs mut
- Gene-level RNA-seq: adult `mariner_hi-c/data/upstream/rna_seq/adult_rnaseq_results.xlsx`; P12 `young_rnaseq_results.xlsx` (same folder)
- Coordinated gene sets already defined

**Missing / bottleneck:**

- The reference figure spans P0-P56 (6 timepoints). We have P12 and adult (P60/P90), so only 2 timepoints. Cole says "only 2 dots but it's ok" for item 10, and the same constraint applies here.
- GO term grouping: needs to assign DM genes to the listed GO categories. The GO enrichment infrastructure exists in section 08; this would filter to specific terms and pull their member genes.
- Math1 (Atoh1) expression at P12 and adult: need to check if Atoh1 is in the RNA-seq tables.
- Heatmap rendering: existing heatmap code in the pipeline (sections 20, 63, etc.) can be adapted.

**Intensity:** Moderate. The GO grouping, expression extraction, and heatmap plotting are all feasible with existing infrastructure. The 2-timepoint limitation is acknowledged.

---

### 10. Tet and SLC expression heatmap (P12 vs P90)

**Request:** Make a heatmap of Tet1/Tet2/Tet3 and Slc2a1/Slc2a3/Slc23a1/Slc23a2 expression for P12 vs P90. For the line plots, only 2 timepoints. The reference figure from a published dataset spans P0-P56 with 6 timepoints.

**Data available:**

- RNA-seq expression: P12 expression in `coordinated_rnaseq_expression.tsv`; adult expression in `mariner_hi-c/data/upstream/rna_seq/adult_rnaseq_results.xlsx`
- Tet mechanism analysis already done: `section_81_tet_mechanism.R` and mediation results in `plots/visualizations/tables/90_mediation_tet_first.tsv`
- Timecourse section 22 covers the 5hmC/(5mC+5hmC) demethylation ratio

**Missing / bottleneck:**

- Need to extract Tet1/2/3 and SLC gene expression from both the P12 DESeq2 results and the adult RNA-seq XLSX
- The adult RNA-seq data is in Excel format, needs parsing
- Only 2 timepoints (P12, adult) vs the 6 in the reference — Cole acknowledges this

**Intensity:** Moderate-low. Mostly data extraction and a heatmap + line plot. Could adapt existing section 81 code.

---

### 3. GSEA for 5mC down, 5hmC up, and coordinated genes

**Request:** Run GSEA for three gene sets: 5mC decreased, 5hmC increased, and the coordinated (5mC down + 5hmC up) set.

**Data available:**

- Coordinated gene sets already computed: `plots/visualizations/tables/coordinated_changes.tsv`
- RNA-seq ranked gene list (log2FC, padj): `coordinated_rnaseq_expression.tsv`
- GO/KEGG over-representation already run in section 08
- GSEA code exists: `section_61k_gsea_mecp2_k119ub.R` (uses clusterProfiler GSEA)
- Gene-body DMR tables with per-gene mC and hmC changes

**Missing / bottleneck:**

- Need to run proper GSEA (not just over-representation analysis). The existing section 08 uses `enrichGO`/`enrichKEGG` (ORA), not `gseGO`/`gseKEGG`. Section 61k does use GSEA.
- Need to define ranked gene lists (by RNA-seq log2FC or by methylation effect size) and the three gene sets as custom gene sets for GSEA
- Alternatively, use the methylation-ranked list with MSigDB gene sets

**Intensity:** Moderate-low. The infrastructure exists in clusterProfiler. Main work is defining the three gene sets and running `gseGO`/`gseKEGG` with the RNA-seq ranking.

---

## Tier 3: Light work, mostly leveraging existing results

### 11. (Empty item in the PDF)

The PDF lists item 11 without a description. Either it was accidentally blank or the content was in an image that did not carry text. No action needed until Cole clarifies.

---

### 9. (Not explicitly listed in the PDF)

Items jump from 8 to 10 in the PDF. Either item 9 was omitted or merged into another item.

---

### 14. (Duplicate number in the PDF)

The PDF shows two items numbered 14. The second appears to be blank or a continuation. Only the first (item 13, the EC/HC heatmap) carries content.

---

## Summary table

| # | Request | Tier | Main bottleneck |
|---|---------|------|-----------------|
| 5 | 1 kb bin modC composition (Mellen-style) | 1 | Per-C resolution from zarr stores, cluster compute |
| 7 | Methylation quartiles vs eRNA/TSS RNA | 1 | Enhancer calling, metagene compute |
| 6 | 5mCG/5hmCG at regulatory elements vs RNA | 1 | Peak intersection (local), deeptools metagene (cluster) |
| 12 | 5mC/5hmC at exon boundaries | 1 | Exon extraction, deeptools metagene, cluster |
| 8 | H3K4me3 quartiles vs methylation | 1 | Signal quantification, promoter quartile binning |
| 13 | EC/HC ratio heatmap (H3K27ac/H3K27me3) | 2 | Genome-wide binning + per-replicate handling (P12 per-sample bigwigs exist) |
| 2 | Pairwise timepoint multi-mark comparison | 2 | P12 H3K27ac/H3K27me3/RNA merges; H3K4me3 ctrl/mut labels; no P12 H3K36me3 |
| 1 | Multi-mark locus plot (syt1, tenm4, pawr) | 2 | P12 H3K27ac/H3K27me3/RNA merges; H3K4me3 ctrl/mut labels; no P12 H3K36me3 |
| 4 | GO-grouped expression heatmap + Math1 | 2 | GO grouping + adult expression parsing |
| 10 | Tet/SLC heatmap (P12 vs P90) | 2 | Adult XLSX parsing, 2-timepoint limitation |
| 3 | GSEA (5mC down, 5hmC up, coordinated) | 2 | Define gene sets + run GSEA (infrastructure exists) |

---

## Cross-cutting dependencies

Several requests share upstream dependencies. Resolving these unlocks multiple items:

1. **P12 bigwigs.** `mariner_hi-c/peaks/bws/` and `~/bigwigs/` are the late timepoint. P12 sources:

   | Mark | P12 files | Merged? |
   |------|-----------|---------|
   | CG 5mC, 5hmC | `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw` (HPC: `biomodal/evoC-run/exports/bigwig/merged_percpg/`) | Yes |
   | H2AK119ub | `hpc/outputs/k119ub/H2AK119ub_P12_{ctrl,mut}.bw`, from 8 per-sample files at `~/bigwigs/k119ub/` | Yes |
   | H3K27ac | `~/early-tp/sorted_*P12*H3K27ac*.bw`: 8 per-sample (230815: ctrl1, ctrl2, mut1, mut2; 241206: ctrl_1, ctrl_2, mut1, mut_2) | No |
   | H3K27me3 | `~/early-tp/sorted_*P12*H3K27me3*.bw`: 8 per-sample (same layout as H3K27ac) | No |
   | RNA-seq | `~/early-tp/250920_*_Bap1Math1_P12_*Aligned.sortedByCoord.out.bam.bw`: 11 per-sample (ctrl 1, 2, 4, 5, 6, 8; mut 1, 2, 5, 6, 8) | No |
   | H3K4me3 | `~/early-tp/H3K4me3CerebellumEarly{1,2}.bw`: 2 files; ctrl/mut not in the names | Not known |
   | H3K36me3 | none | — |
   | Non-CG | none (EM-seq is adult only) | — |

   P12 peak BEDs: `mariner_hi-c/peaks/beds/*CerebellumEarly*.bed`. P12 gene-level RNA-seq: `young_rnaseq_results.xlsx`. HPC location: `/expanse/lustre/projects/csd940/zalibhai/early-tp/`. Merged P12 bigwigs: `hpc/outputs/p12_merged/`.

   The batch 1 computeMatrix runs 04a (RNA columns), 04b and 04c used late `peaks/bws/` tracks. Phase 2 (`submit_reruns.sh`) merges the P12 per-sample files and reruns those three jobs with P12 data. 04c uses H3K4me3 control only.

2. **Enhancer/promoter coordinate sets**: items 6, 7, 8 all need regulatory element definitions from ChIP peak intersections. H3K4me1 peak BEDs exist at both timepoints (sufficient for region definition — signal bigwigs not needed). The intersection logic needs to be written once. Can be done locally with bedtools.

3. **deeptools metagene computation**: items 6, 7, 8, 12 all need metagene profiles computed from bigwigs over genomic features. This is a common pattern: `computeMatrix reference-point` with the appropriate BED and bigwig inputs. A single parameterized SLURM script could serve all four.

4. **DUET evoC per-cytosine extraction**: item 5 needs genome-wide per-C data from the CG zarr store on the cluster. The `modality export bedgraph` command pattern exists in `bw/scripts/export_bedgraph_CG.sb`. Non-CG (modCH) comes from EM-seq rather than the evoC CHG/CHH zarr stores (evoC has limited non-CG sensitivity), and EM-seq exists for the adult timepoint only. The HPC batch (`hpc/scripts/05a`, `05b`) exports the CG zarr with `modality export quant` (per-CpG modC, mC, hmC, C and total counts) and sums them into 1 kb windows per sample. In evoC, modC also includes uncertain calls (not resolved between mC and hmC), so the composition plot has an uncertain share: modC − mC − hmC.
