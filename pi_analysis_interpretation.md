# pi_analysis_interpretation.md
#
# What each PI analysis request showed, whether it matched
# Cole's predictions, and what's worth noticing.

# PI analysis requests: what the results mean

All 11 items from more_analysis.pdf are done. Here's what each one showed.

---

## Item 1: multi-mark P12 loci (Syt1, Tenm4, Pawr)

Three genome browser views, 7 tracks each. These are visual confirmation plots, not quantitative analyses.

The tracks look as expected: 5mC shows a clear ctrl-vs-mut difference at all three loci, with the mutant generally lower. 5hmC shows the complementary pattern, mutant higher. RNA, H3K27ac, and H3K27me3 tracks are there for context. H3K4me3 is ctrl only because there's no P12 mutant data for that mark.

Nothing surprising here. These are the same three genes Cole highlighted in the reference figures, and they behave as the gene-body DMR data already told us.

## Item 2: pairwise timepoint comparisons (P12 vs adult)

This is the biggest analysis. Part A is genome-wide quantitative signal for 7 marks, Part B is 23 locus browser views.

The standout finding is the cross-mark correlation table. RNA (rho = 0.948), H3K27ac (0.908), H3K4me3 (0.914), and H2AK119ub (0.904) are all highly correlated between P12 and adult. The gene expression program and histone landscape are mostly conserved across this developmental window.

5mC is the exception. rho = 0.059 in ctrl, 0.043 in mut. Essentially uncorrelated between timepoints. The methylome is being rewritten wholesale between P12 and adult, while everything else stays put. 5hmC sits in the middle at 0.653, which makes sense: it's the intermediate in the rewriting process.

The K119ub developmental overlap analysis is also interesting. Genes gaining K119ub between P12 and adult strongly overlap with genes gaining H3K27me3 (53.9% overlap, Fisher p = 6.2e-33). And K119ub developmental gains overlap with H3K4me3 developmental gains at 27.7% (p = 3.0e-155). The Polycomb and active-mark systems are coordinating their developmental transitions.

## Item 3: GSEA

Two scripts ran GSEA with different ranking metrics. The main result: the coordinated mC-down/hmC-up gene set is significantly enriched among upregulated genes (NES = 1.706, p = 4.7e-19). Genes that lose 5mC and gain 5hmC in the mutant tend to be transcriptionally upregulated. That's the expected direction for a loss-of-BAP1 phenotype where Polycomb derepression leads to inappropriate gene activation.

The GO term enrichment is dominated by neuronal categories: axonogenesis, neuron migration, nervous system development, motor neuron axon guidance, postsynaptic membrane organization. All of that fits the cerebellar context.

One note: the 08g script used raw mod_difference as the ranking metric and found almost nothing significant (most tables are header-only). The signed -log10(p) and test_statistic rankings from section 09 worked much better. This is good to know if Cole asks why there are two GSEA scripts.

## Item 4: GO-grouped expression heatmap + Atoh1

148 genes from the coordinated-dominant set, grouped into 6 GO categories. The heatmap shows log2FC at P12 and adult for each gene.

Cole's specific prediction: Math1 (Atoh1) would be highly expressed in mutant at P12 and absent in adult. The data partially matches. Atoh1 has a P12 log2FC of 0.878 (mutant > ctrl, so yes, higher in mutant), but padj = 0.33, so it's not statistically significant. In the adult, baseMean = 0: no expression at all. So the direction is right (upregulated in P12 mutant, gone in adult), but the P12 effect doesn't survive multiple testing correction.

Whether that matters depends on how Cole reads it. The gene is barely expressed in either condition at P12 (baseMean = 68), so the fold change is noisy. The qualitative pattern matches his prediction even if the statistics are soft.

## Item 5: Mellen-style modC composition

This tests the Mellen et al. prediction about how 5mCG and 5hmCG are distributed across the genome. At windows with high total modification (>75% modC), 5mCG dominates (~77% of all modC). At the lowest-modification windows (0.5% modC), 5hmCG makes up ~40% and 5mCG drops to ~59%.

That matches the prediction: heavily methylated regions are mostly 5mCG, while lightly methylated regions have proportionally more 5hmCG. The uncertain fraction (modC that evoC can't resolve between mC and hmC) stays below 1% across most of the spectrum.

This is CG context only. There's no P12 non-CG data to add the modCH curve that Cole's reference figure showed. The P12 evoC CHG/CHH zarr stores exist on the cluster but evoC has limited non-CG sensitivity, so they weren't used.

## Item 6: methylation at regulatory elements

Metagene profiles centered on three classes of regulatory elements: active promoters (6,328), active enhancers (9,908), and primed enhancers (63,710).

Active promoters have the lowest mean 5mCG (0.535), active enhancers are slightly higher (0.562), and primed enhancers are highest (0.652). The expected dip at the element center is visible in the metagene profiles.

5hmCG at active enhancers (0.087) is higher than at active promoters (0.051) and primed enhancers (0.070). Active enhancers are enriched for hydroxymethylation, consistent with TET activity at active regulatory elements.

Ctrl-vs-mut differences are small in the metagene averages. The delta plots show the mutant has slightly lower 5mCG and slightly higher 5hmCG, consistent with the genome-wide mC-down/hmC-up pattern, but the effect at regulatory elements is subtle.

## Item 7: methylation quartiles vs RNA

The strong result here is the TSS mC correlation: rho = -0.652 (ctrl). Genes in the lowest mC quartile (Q1, 0-69% methylation) have mean RNA signal of 11.03, while Q2-Q4 (69-99%) cluster around 4.3-5.0. The separation between Q1 and the rest is sharp. At TSSes, low methylation tracks with high transcription.

At enhancers, the mC-RNA relationship is essentially flat (rho = 0.047). Enhancer methylation level doesn't predict nearby RNA signal the way TSS methylation does.

5hmCG tells a different story at enhancers. rho = 0.195, and the quartile means show a clear gradient: Q1 (lowest hmC) has mean RNA of 7.5, Q4 (highest) has 12.2. Enhancer hydroxymethylation positively correlates with transcription. This is consistent with TET-mediated demethylation at active enhancers.

## Item 8: H3K4me3 quartiles at promoters

This directly tests whether H3K4me3 blocks DNMT3A. The answer: yes, clearly. Q1 promoters (lowest H3K4me3, mean signal 7.14) have mean 5mCG of 10.4%. Q4 promoters (highest K4me3, mean signal 32.30) have 2.3%. A 4.5x reduction in methylation as H3K4me3 increases.

The monotonic inverse relationship holds across all four quartiles. 5hmCG shows the same pattern but weaker (Q1 = 2.0%, Q4 = 0.8%). The ctrl-vs-mut differences per quartile are negligible, which is interesting: H3K4me3-mediated DNMT3A exclusion seems to operate the same way in both genotypes at this resolution.

H3K4me3 is ctrl only, so we can't directly compare mutant H3K4me3 quartiles.

## Item 10: Tet and SLC expression

6 of 7 genes are higher in P12 than adult. The exception is Slc2a1/GLUT1 (the main blood-brain barrier glucose transporter), which is higher in adult.

Tet1 shows the largest P12 enrichment (log2 ratio = -1.88, so ~3.7x higher in P12). Tet3 is the most highly expressed TET at P12 (baseMean 5,100) but also shows substantial adult expression (2,328). Tet2 barely differs between timepoints (ratio = -0.29).

The vitamin-C transporters (SVCT1, SVCT2) are both higher in P12, which matters because vitamin C is a TET cofactor. If TET enzymes and their cofactor supply are both enriched at P12, that fits the picture of active hydroxymethylation during this developmental window.

For the ctrl-vs-mut comparison at P12: Tet1 is the only gene with a significant genotype effect (log2FC = 0.310, padj = 5.0e-4, higher in mutant). Slc2a3/GLUT3 is also significant (log2FC = -0.502, padj = 0.004, lower in mutant). The others aren't significantly different between genotypes.

Cole acknowledged this would only have 2 timepoints instead of the 6 in the reference figure.

## Item 12: exon boundary profiles

294,779 exon start sites from gencode vM25, stratified by gene-level 5mCG quartile.

The profiles show the expected pattern: a dip in 5mCG at the exon boundary, with the dip more pronounced in lower-methylation quartiles. Q1 genes (mean mC = 0.426) show a clear boundary dip; Q4 genes (mean mC = 0.786) show a flatter profile where the exon boundary structure is obscured by high background methylation.

5hmCG shows a small peak at exon boundaries rather than a dip, particularly in Q1 and Q2 genes. That's consistent with the idea that TET oxidation occurs preferentially at exon-intron boundaries.

The first-vs-internal exon comparison shows first exons have lower 5mCG and higher 5hmCG than internal exons, consistent with proximity to typically unmethylated promoters.

## Item 13: EC/HC ratio heatmap

The EC/HC ratio uses H3K27ac/H3K27me3 as a proxy for euchromatin/heterochromatin (H3K9me3 had no signal bigwigs). Control has a positive EC/HC median (0.108), meaning the genome is slightly biased toward euchromatin at P12. The mutant shifts negative (-0.037), suggesting a mild shift toward the heterochromatin side.

5hmCG correlates with EC/HC ratio in control (rho = 0.207, p = 0), meaning euchromatic regions have more hydroxymethylation. 5mCG barely correlates (rho = 0.040 in ctrl). In the mutant, the pattern flips: 5mCG now shows a stronger correlation (rho = 0.144) while 5hmCG drops (rho = 0.036).

This genotype-dependent swap is worth noting. It may reflect altered TET activity in the mutant, where the relationship between chromatin state and hydroxymethylation breaks down.

---

## Cross-cutting themes

**5mCG is rewritten between P12 and adult; everything else is mostly stable.** The rho = 0.059 for 5mCG vs rho > 0.9 for histone marks and RNA is the most striking finding from Item 2. The methylome is the developmental variable.

**Neurodevelopmental GO terms dominate everywhere.** GSEA, the GO-grouped heatmap, and the running score examples all point to the same gene categories: axon guidance, synapse, neuron migration, nervous system development. The methylation changes are concentrated at neurodevelopmental genes.

**H3K4me3 blocks DNMT3A at promoters, as predicted.** The monotonic inverse relationship across quartiles is clean. And it's the same in both genotypes.

**Enhancer hmC correlates with transcription; TSS mC anti-correlates.** Two different mechanisms at two different element types. TET activity at enhancers tracks with transcription. CpG methylation at TSSes blocks it.

---

## Data limitations

- No P12 H3K36me3 (dropped from items 1, 2)
- No P12 non-CG methylation (items 5, 7, 13 are CG only)
- H3K4me3 control only; no P12 mutant (items 1, 2, 8)
- 2 timepoints for items 4 and 10 vs 6 in the reference figures
