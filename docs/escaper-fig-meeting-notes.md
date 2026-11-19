# Ferguson Lab Meeting

Wed, 18 Nov 26

## Escaper Analysis (~80 Genes)

- Escapers: genes in heterochromatic (B compartment) loci that gain K27 acetylation and increase expression despite heterochromatic localization
- Predominant pattern: MC decreasing, HMC increasing vs. genome-wide trend
  - Effect sizes small but improve substantially when subsetted to RNA-seq-correlated genes
- Key validated subset (N=26): significantly increased HMC + significantly upregulated RNA-seq
  - Cleaner effect sizes despite smaller N
  - Familiar genes: CNT, NAP5A, FA5, FAT3, HPCAL1 (hippocalcin, neuron-specific calcium binding)

## Key Finding: 5-HMC as Top Predictor of Expression

- Spearman rho analysis: 5-HMC is the strongest predictor of expression changes among all epigenetic marks
  - Holds for escapers and confirmed in prior all-gene adult analysis
  - Ubiquitination negatively correlated (rho ~-0.111), weaker than methylation
  - All repressive marks cluster on negative side, consistent with expectations
- Ferguson called this “extraordinary”: BAP1, a histone deubiquitinase, primarily regulates DNA methylation, which has the biggest effect on transcription
- EvoC experiment credited as critical: standard methylation assay alone would have missed this entirely

## Control Time Course (P12 to Adult)

- Volcano plots show striking, opposite-direction effects between time points: extremely high significance, no need to tease out results
- No one has characterized 5-MC and 5-HMC across P12-P60 in cerebellar granule neurons
  - One human prefrontal cortex study found; nothing comparable for this system
- Time points (P12, adult) validated as well-chosen: epigenetically maximally divergent despite similar tissue appearance
- Plan: use this as introductory/backdrop figure for the paper

## BAP1 Mutant Phenotype and Developmental Trajectory

- Core mechanistic framing: BAP1 loss interferes with normal developmental HMC deposition and MC removal
  - Focal subset: loci that increase HMC and decrease MC in control only, not mutant
- Interpretive caution: BAP1 function vs. TET vs. ubiquitin pathway contributions remain unresolved
- Proposed paper framing:
  - Entry point: normal developmental methylation in granule neurons (understudied)
  - Perturbation: BAP1 mutant chosen for its known interactions with TET enzymes and histone ubiquitination
  - Mirrors H2AZ paper structure (map normal development, then perturb)

## Figures and Visualization

- New plot format (ggplot): contour background for genome-wide distribution, overlay of subset as labeled dots, color = gene length
  - Ferguson enthusiastic; flagged as potential final-figure format
  - Works best for small subsets (~80 genes); less effective for hundreds
- CpG islands: near-zero Spearman rho with expression (rho ~0.0); strong negative data, worth including for story completeness
- 5-HMC conversion ratio (HMC / total methylation): normalized metric, striking histogram, potential use in GO analysis and chromatin state comparisons
- Heatmaps and time course scatter plots still exploratory; many copied from other papers may not translate directly to final figures

## Upcoming Plans and Paper Status

- Next Wednesday: final batch of figures focused on cross-timepoint histone mark comparisons
  - After that, main analyses largely complete; can begin assembling paper
- Need a dedicated session (Zara + Cole + Jai) to decide paper scope and figure selection
  - Thursday morning meetings flagged as important to keep; Jai traveling this week
- Cell Reports paper: with editor, response delayed due to high AI-paper submission volumes; 5-day turnaround quoted but uncertain
- BigWig files: Cole to provide updated K27ac and K27me3 bigWigs (both time points) to replace remaining 400 bp peak files

## Next Steps

- **Re-export methylation bigWigs using updated peak sizes**
- **Provide updated K27ac and K27me3 bigWig files** (Cole)
- **Prepare final cross-timepoint histone mark figure batch for next Wednesday**

---

Chat with meeting transcript: https://notes.granola.ai/t/ee144bde-6bd1-4c8f-ae89-d3e85918168c-00demib2

---

5-HMC emerged as the strongest predictor of BAP1-loss expression changes among escaper genes. CpG islands showed no correlation (negative data to include). Final analysis figures are due next Wednesday.



GO and TET Expression Analyses

GO analysis at the early time point returned expected neuronal terms: postsynaptic for MC, axon guidance for HMC, plus synapse and axon terms.

TET expression plots were copied from a published paper; all TETs appear down-regulated, though only two time points exist versus many in the paper.



Escaper Genes

Escapers: about 77 to 80 genes in heterochromatic (B compartment) loci that still gain K27 acetylation and expression in the mutant.

Genome-wide median shows MC increasing and HMC decreasing; escapers show the opposite (MC slightly down, HMC up), consistent with RNA-seq.

Effect sizes are small, but a validated subset (n=26) with significantly increased HMC and RNA-seq reveals much larger deltas.

Zakir Alibhai plans to apply this HMC plus RNA-seq filter to future subsets, e.g. synaptic genes

Familiar genes recur among escapers: CNT, NAP5A, FA5, FAT3; HPCAL1 (neuron-specific calcium binding protein) was an outlier.



Visualization Formats

New ggplot contour plot shows genome-wide DMR distribution with highlighted subset, colored by gene length and sized by K27ac change.

Works for small subsets, not hundreds of genes; could be reused for other histone marks, RNA-seq changes, synaptic genes, or time course subsets.

Per-peak methylation heat map of 113 peaks (adult vs P12) was not compelling to Speaker 2 since changes are very small.

Many figures copied from other papers are better treated as exploratory; a paper-scope reckoning is expected in the next couple of weeks.



Bigwig Resolution Issue

Several histone bigwigs still use the old 400 base pair bins; only ubiquitination or MeCP2 were switched.

Priority marks: K27 acetyl and K27 trimethyl, both time points



Epigenetic Marks vs Expression

Among escapers, 5-HMC is the biggest predictor of expression change; ubiquitination correlates negatively and weakly (rho -0.111).

Earlier all-gene adult analysis also found HMC a better predictor than ubiquitination

Repressive marks all fall on the negative side

Speaker 2 sees this as a final-figure result: BAP1, a histone deubiquitinase, may act mainly via DNA methylation. EvoC was essential to detect it.



CpG Islands and Sample Clustering

CpG islands show no correlation with expression (rho values of essentially zero), viewed as strong negative data.

Samples appear to cluster by sex, especially adult MC; the X chromosome may still be included in the analysis, likely driving this.

Cerebellum is considered one of the least sex-dependent brain regions, per Bruce Hamilton's Journal Club discussion.



Other Checks

MAP1 (possibly BAP1) expression increases at P12 but is undetected in adult, matching expectations about Cre timing.

Transcription factor and GO category expression plots (from Allen Brain Atlas search) showed little for adult cerebellum.



Control Time Course and Paper Framing

No prior study found examining 5-MC and 5-HMC over a P12 to adult time course in cerebellar granule neurons; only human prefrontal cortex.

P12 and adult time points show near-opposite epigenetic states, making them a strong choice and a possible introductory figure.

Key subset: loci where HMC normally rises and MC falls in development but BAP1 loss prevents it.

Proposed framing, like the H2AZ paper: map normal developmental methylation, then perturb with BAP1 mutation. Not settled.

Claims must be careful: effects could stem from TET interaction or ubiquitination; only BAP1 involvement is known.



5-HMC Conversion Metric

Ratio of 5-HMC to combined MC plus HMC normalizes for roughly constant total methylation; histogram shows most genes slightly up, some strongly.

Idea: split genes into quartiles or deciles by 5-HMC gain and test which are most BAP1-dependent, as done in the Hi-C paper.



Scheduling and Publication

Thursday morning meeting likely off since Jai is at a conference; Speaker 2 wants to keep the three-way Thursday meetings going.

Submitted report is still with the editor; journals are backed up by a surge of AI-generated submissions.



Next Steps

(Zakir Alibhai) Re-export methylation bigwigs without the 400 base pair bins

(Zakir Alibhai) Deliver last batch of figures on histone signal extraction and cross-timepoint comparisons by next Wednesday

(Speaker 2) Provide updated K27 acetyl and K27 trimethyl bigwigs (or BAM files) for both time points



Decisions Made

CpG islands will not be studied further but their null result will be included as negative data