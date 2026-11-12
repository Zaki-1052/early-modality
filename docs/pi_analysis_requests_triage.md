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

**Request:** Divide the genome into 1 kb bins, require at least 20 reads per bin. X-axis: modC/C ratio (0-100%). Y-axis: fraction of total methylation at that level contributed by each modification type. The Mellen paper predicts that at high-modC bins the majority of modC is 5mCG, while at low-modC bins 5hmCG/5mCH/5hmCH dominate. Plot the composition breakdown across the modC spectrum.

**Data available:**

- CG methylation bigwigs (merged per-CpG): `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`
- Non-CG bigwigs exist in `mariner_hi-c/biomodal/emseq/` and `wgbs/` (e.g. `nonCG_ctrl-emseq.bw`)
- Context-split non-CG bigwigs: `mariner_hi-c/biomodal/downstream/data/CHG_mc_{ctrl,mut}.bw` and `CHH_mc_{ctrl,mut}.bw` (5mC only, no 5hmC separation in non-CG)
- Per-CpG Extract files from modality pipeline: `Results/gencode.vM25.mouse.genes.annotation/Extract_*/`

**Missing / bottleneck:**

- Needs per-cytosine resolution across the whole genome. The bigwigs store per-CpG fraction, not raw counts per C. The raw read-level data (coverage + fraction per C, split by context: CG vs CH, and by modification: 5mC vs 5hmC) lives on the cluster, not locally.
- Non-CG at single-base resolution with 5mC vs 5hmC separation (not just modC) would need the DUET evoC output directly, which distinguishes 5mC from 5hmC in non-CG context.
- Genome tiling at 1 kb, coverage filtering (>=20 reads), then summing modification types per bin, then plotting composition by total-modC level. Compute-heavy, cluster-scale.
- The plot in the PDF references a Mellen-style figure that splits modCG, 5mCH, 5hmCG, 5hmCH as separate curves. Biomodal DUET evoC provides 5mC vs 5hmC in both CG and CH contexts, so the separation is possible in principle, but the raw per-C output is needed.

**Intensity:** Very high. Genome-wide, single-C resolution, multi-context. Needs a cluster script to extract and tile the raw DUET evoC per-cytosine output.

---

### 7. Methylation quartiles vs eRNA and TSS RNA (metagene profiles)

**Request:** Split 5mC and 5hmC each into 4 quartiles (by gene-level methylation). For each quartile, plot two metagene profiles: (1) eRNA (enhancer RNA) vs methylation enrichment, centered on enhancer core, +/- 2 kb flanking; (2) TSS RNA vs methylation enrichment, centered on TSS, +/- 2 kb flanking. Color each quartile differently. Compute Spearman rho for each. The reference figure shows 5mCA, 5hmCA, 5mCG, 5hmCG quartiles.

**Data available:**

- CG methylation bigwigs: `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`
- RNA-seq bigwigs: `mariner_hi-c/peaks/bws/RNA{ctrl,mut}.bw`
- Gene-body DMR tables with per-gene methylation from modality pipeline
- TSS coordinates from gencode vM25

**Missing / bottleneck:**

- Enhancer coordinates: need to define enhancers from ChIP peaks (H3K4me1+H3K27ac for active, H3K4me1 alone for primed). Peak BEDs exist in `mariner_hi-c/peaks/beds/` for H3K4me1 and H3K27ac at Early and Late timepoints.
- eRNA quantification: RNA-seq signal specifically at enhancers (distal from TSS). The RNA bigwigs exist, so signal can be extracted at enhancer coordinates.
- Non-CG methylation bigwigs: the reference figure shows 5mCA and 5hmCA quartiles, which would need non-CG bigwigs split by modification type. Only total nonCG bigwigs exist (`nonCG_ctrl-emseq.bw`), not split into 5mC vs 5hmC in non-CG context.
- Quartile computation genome-wide: needs to bin genes by methylation level, then compute RNA signal metagene profiles per quartile. Moderate compute.

**Intensity:** High. Requires enhancer calling, non-CG methylation separation, and two-panel metagene computation per quartile per modification context.

---

### 6. 5mCG/5hmCG at regulatory elements vs RNA-seq (enhancer/promoter metagene profiles)

**Request:** Look at 5mCG/5hmCG at enhancers relative to RNA-seq at P12. Split into three regulatory classes: active promoters (H3K4me3 + H3K27ac, black), active enhancers (H3K4me1 + H3K27ac, green), primed enhancers (H3K4me1 only, orange). Center on the element core (enhancer midpoint or TSS), flank +/- 10 kb. Plot metagene profiles for 5mCG and 5hmCG at each class. Reference figure shows a dip at enhancers/TSS with flanking methylation.

**Data available:**

- CG methylation bigwigs: `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`
- ChIP peak BEDs: `mariner_hi-c/peaks/beds/H3K4me1CerebellumEarly1.bed`, `H3K4me3CerebellumEarly2.bed`, `H3K27acCerebellumEarly2.bed`
- These are the same peaks used in section 22 (chromatin state annotation)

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

- H3K4me3 bigwigs: `mariner_hi-c/peaks/bws/H3K4me3{Ctrl,Mut}.bw`
- H3K27ac bigwigs: `mariner_hi-c/peaks/bws/H3K27ac{Ctrl,Mut}.bw`
- Peak BEDs for both marks
- CG methylation bigwigs

**Missing / bottleneck:**

- Quantifying H3K4me3 signal at active promoters and binning into quartiles
- Computing methylation levels per promoter per quartile
- Multi-panel metagene/barplot figure

**Intensity:** High. Requires signal quantification at promoters, quartile binning, then methylation profiling per group. Cluster compute for the matrix.

---

### 13. Euchromatin/heterochromatin ratio heatmap with methylation marks

**Request:** Plot a heatmap showing the change in euchromatin/heterochromatin ratio (H3K27ac/H3K9me3) alongside each methylation mark (5mCG, 5hmCG, 5mCA, 5hmCA). Reference figure shows a sorted heatmap with Spearman rho values per mark, with 3 replicates each. The EC/HC enrichment axis runs from -1 to +1.

**Data available:**

- H3K27ac bigwigs: `mariner_hi-c/peaks/bws/H3K27ac{Ctrl,Mut}.bw`
- H3K9me3 peak BEDs: `mariner_hi-c/peaks/h3k9/H3K9me3CerebellumEarly{1,2}.bed` and consensus BEDs
- CG methylation bigwigs
- Non-CG bigwigs: total nonCG (`nonCG_{ctrl,mut}-emseq.bw`), plus context-split CHG and CHH 5mC bigwigs (`downstream/data/CH{G,H}_mc_{ctrl,mut}.bw`). No 5hmC non-CG bigwigs.

**Missing / bottleneck:**

- H3K9me3 bigwigs: only peak BEDs exist, not signal bigwigs. Would need to compute signal from BAMs or find/generate bigwigs.
- Non-CG methylation split by modification (5mCA vs 5hmCA): CHG and CHH 5mC bigwigs exist in `downstream/data/`, but no 5hmC-specific non-CG bigwigs. The DUET evoC output can distinguish these, but the split was not exported.
- Per-replicate computation: the reference figure shows R.1, R.2, R.3 per mark. Would need per-sample bigwigs, not merged.
- Genome-wide binning, signal ratio computation, then sorting and heatmap rendering.

**Intensity:** High. H3K9me3 bigwig generation is a blocker. Non-CG split is a second blocker. Per-replicate data needed.

---

## Tier 2: Moderate work, existing data covers most requirements

### 2. Pairwise timepoint comparisons (multi-mark bigwig profiles)

**Request:** Once H2Aub data is in hand, make pairwise comparisons between timepoints for H3K27ac, H3K27me3, H3K4me1, H3K4me3, H3K36me2/3, H2Aub, 5mC, 5hmC, and RNA-seq.

**Data available:**

- **Adult/late merged bigwigs** at `~/bigwigs/`: H3K27ac, H3K27me3, H3K4me3, H3K36me3, H2AK119ub, MeCP2, ATAC, RNA-seq, CTCF, DNAmethylation, H3K27me1 — ctrl and mut for each.
- **P12/early merged bigwigs** at `mariner_hi-c/peaks/bws/`: H3K27ac, H3K27me3, H3K4me3, RNA-seq, ATAC, DNAmethylation, H3K27me1 — ctrl and mut.
- **Per-sample P12 K119ub bigwigs** at `~/bigwigs/k119ub/` (8 files, 2 batches).
- H2AK119ub DiffBind peaks exist for P12, adult, and dev (P12 vs adult) in `data/PI/{p12,adult,dev}/`
- CG methylation bigwigs for P12 only (merged ctrl/mut)
- Timecourse DMR data covers P12 vs P60 methylation
**Missing / bottleneck:**

- **H3K4me1 bigwigs**: peak BEDs exist at both timepoints, but no merged signal bigwig at either `peaks/bws/` or `~/bigwigs/`.
- **H3K36me2 bigwigs**: H3K36me3 merged bigwigs exist at `~/bigwigs/`, but H3K36me2 only has per-sample narrowPeaks. No merged me2 bigwig.
- **P12 merged H2AK119ub bigwig**: only per-sample bigwigs exist in `~/bigwigs/k119ub/`. The adult merged H2AK119ub bigwigs exist at `~/bigwigs/H2AK119ub{Ctrl,Mut}.bw`. Merging the P12 per-sample files is straightforward.

**Intensity:** Moderate. Most marks already have merged bigwigs at both timepoints. H3K4me1 and H3K36me2 merged bigwigs are the remaining gaps. Plotting is straightforward once those are generated.

---

### 1. Multi-mark bigwig profile plot for syt1, tenm4, pawr at P12

**Request:** When bigwigs are done merging, make a bigwig plot overlapping H3K27ac, H3K27me3, H3K4me1, H3K4me3, H3K36me2/3, H2Aub, 5mC, 5hmC, and RNA-seq for syt1, tenm4, and pawr. P12 only.

**Data available:**

- H3K27ac: P12 bigwigs at `peaks/bws/`, adult at `~/bigwigs/`
- H3K27me3: P12 bigwigs at `peaks/bws/`, adult at `~/bigwigs/`
- H3K4me3: P12 bigwigs at `peaks/bws/`, adult at `~/bigwigs/`
- H3K36me3: adult bigwigs at `~/bigwigs/H3K36me3{Ctrl,Mut}.bw` (no P12 merged)
- H2AK119ub: adult merged at `~/bigwigs/H2AK119ub{Ctrl,Mut}.bw`, P12 per-sample at `~/bigwigs/k119ub/` (8 files)
- RNA-seq: P12 at `peaks/bws/RNA{ctrl,mut}.bw`, adult at `~/bigwigs/RNA{ctrl,mut}.bw`
- 5mC/5hmC: CG bigwigs at `bw/merged_percpg/CG_{mc,hmc}_{ctrl,mut}.bw`
- Genome browser locus scripts exist: `section_46_genome_browser_loci.R`

**Missing / bottleneck:**

- **H3K4me1 bigwigs**: peak BEDs exist, but no merged signal bigwig at either timepoint.
- **H3K36me2 bigwigs**: only per-sample narrowPeaks. H3K36me3 has adult merged bigwigs but no P12 merged.
- **P12 merged H2AK119ub**: per-sample bigwigs exist; need to merge ctrl and mut.
- Cole's phrasing "when bigwigs are done merging" suggests these merges are expected. CG methylation merge scripts exist (`bw/scripts/merge_bigwigs_CG.sb`); ChIP merges need similar scripts.

**Intensity:** Moderate-low for P12 only (the request). Most P12 marks have bigwigs. H3K4me1, H3K36me2/3, and a merged P12 K119ub are the gaps. The locus plotting itself is straightforward; `section_46` already handles multi-track locus plots with Gviz.

---

### 4. GO-grouped expression heatmap with Math1 prediction

**Request:** Group differentially methylated genes into categories by GO terms (Transcription factor, Adult cerebellum, Ion channel, Ligand-gated ion channel, Synapse, Axon guidance). Plot a heatmap of expression for P12 and adult. For the "Transcription factor" row, use Math1 (Atoh1) expression. Cole predicts Math1 is still highly expressed in mut vs ctrl at P12, with no transcription in the adult. The reference figure shows a multi-timepoint heatmap (P0 through P56) with gene clusters C1_7, C2_7, C7_7.

**Data available:**

- Gene-body DMR data: per-gene 5mC and 5hmC changes, full gene tables in `plots/visualizations/tables/`
- GO/KEGG enrichment already run: section 08 in both main and timecourse pipelines
- RNA-seq expression data: `coordinated_rnaseq_expression.tsv` has log2FC, padj, baseMean for P12 ctrl vs mut
- Adult RNA-seq: `mariner_hi-c/data/upstream/rna_seq/adult_rnaseq_results.xlsx` and `young_rnaseq_results.xlsx`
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
| 5 | 1 kb bin modC composition (Mellen-style) | 1 | Per-C resolution, all contexts, cluster compute |
| 7 | Methylation quartiles vs eRNA/TSS RNA | 1 | Enhancer calling, non-CG split, metagene compute |
| 6 | 5mCG/5hmCG at regulatory elements vs RNA | 1 | Peak intersection, deeptools metagene, cluster |
| 12 | 5mC/5hmC at exon boundaries | 1 | Exon extraction, deeptools metagene, cluster |
| 8 | H3K4me3 quartiles vs methylation | 1 | Signal quantification, promoter quartile binning |
| 13 | EC/HC ratio heatmap with methylation | 1 | H3K9me3 bigwigs missing, non-CG split missing |
| 2 | Pairwise timepoint multi-mark comparison | 2 | H3K4me1 + H3K36me2 bigwigs missing; P12 K119ub needs merging |
| 1 | Multi-mark locus plot (syt1, tenm4, pawr) | 2 | H3K4me1, H3K36me2 bigwigs missing; P12 K119ub needs merging |
| 4 | GO-grouped expression heatmap + Math1 | 2 | GO grouping + adult expression parsing |
| 10 | Tet/SLC heatmap (P12 vs P90) | 2 | Adult XLSX parsing, 2-timepoint limitation |
| 3 | GSEA (5mC down, 5hmC up, coordinated) | 2 | Define gene sets + run GSEA (infrastructure exists) |

---

## Cross-cutting dependencies

Several requests share upstream dependencies. Resolving these unlocks multiple items:

1. **P12 merged H2AK119ub bigwig**: items 1, 2 need a merged P12 ctrl and mut K119ub bigwig. Per-sample bigwigs exist at `~/bigwigs/k119ub/` (8 files). Adult merged K119ub bigwigs already exist at `~/bigwigs/`. Merging the P12 per-sample files is a single bigwigMerge or deeptools command.

2. **H3K4me1 bigwigs**: items 1, 2, 6 need merged H3K4me1 signal bigwigs. Peak BEDs exist at both timepoints, but no signal bigwig was generated. Needs BAM-to-bigwig on the cluster.

3. **H3K36me2 bigwigs**: items 1, 2 list H3K36me2/3. H3K36me3 merged bigwigs exist at `~/bigwigs/`. H3K36me2 only has per-sample narrowPeaks. Needs BAM-to-bigwig or, if BAMs are unavailable, the analysis may be limited to me3.

4. **Non-CG methylation split by modification type (5mC vs 5hmC in CH context)**: items 5, 7, 13 reference 5mCA and 5hmCA separately. CHG/CHH 5mC bigwigs exist (`downstream/data/`), but no 5hmC non-CG bigwigs. The raw DUET evoC output distinguishes these, but the 5hmC split was not exported.

5. **Enhancer/promoter coordinate sets**: items 6, 7, 8 all need regulatory element definitions from ChIP peak intersections. The peak BEDs exist; the intersection logic needs to be written once.

6. **deeptools metagene computation**: items 6, 7, 8, 12 all need metagene profiles computed from bigwigs over genomic features. This is a common pattern: `computeMatrix reference-point` with the appropriate BED and bigwig inputs. A single parameterized script could serve all four.
