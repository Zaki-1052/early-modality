Good, I have a clear picture now. Here's what comes out of the meeting crossed with what exists locally:

---

## Chat

### Next steps from the Dec 10 meeting

Each item is tagged with its data status.

**1. Redo violin plots: all methylation values at K119ub sites, not just significant DMRs**

Cole flagged the bimodal, hollowed-out shape in the current violin plots. The problem is that only significant DMRs feed the y-axis, which creates a gap in the center. The fix is to use the full distribution of methylation values (from the regional-frac extract) at every K119ub peak, not just peaks that pass the DMR significance threshold.

`LOCAL` — the per-sample regional-frac extracts already exist at `Results/k119ub_adult_peaks.annotation/Extract_20261209_173002/` (mc and hmc tsv.gz files). The K119ub BEDs with gained/lost/invariant annotation are at `data/PI/adult/`. An R script can join these and produce the corrected violins without any new HPC computation.

**2. BioModal annotation overlay at K119ub peaks**

Cole wants to know where K119ub peaks fall relative to BioModal's genomic element categories (gene bodies, CpG islands, shores, shelves, etc.). The existing walkthrough section 102 doesn't break K119ub peaks down by annotation class. This would show whether the methylation-ubiquitin co-change is concentrated in gene bodies or distributed more broadly.

`LOCAL` — the K119ub BED files exist locally. The BioModal annotation categories are available from the gencode vM25 annotation sets already in `Results/` (genes, CpG islands, shores, shelves, promoters, TSS regions). A bedtools intersect or GenomicRanges overlap in R would produce the breakdown. No new HPC run needed.

**3. Gene-body-restricted K119ub methylation analysis**

Cole concluded that 5hmC should only really be examined at gene bodies, not genome-wide at K119ub peaks, because gene bodies showed better 5hmC odds ratios than 5mC in the prior analysis. The existing section 102 analysis is genome-wide. A version restricted to gene-body-overlapping K119ub peaks would sharpen the 5hmC story.

`LOCAL` — same data as items 1 and 2. Filter the K119ub peaks by overlap with gene body BEDs, then repeat the enrichment/concordance from section 102. All inputs exist locally.

**4. Scatter plot color fix: purple vs gray**

Cole noted the purple and gray are too close in the mC-vs-hmC concordance scatter (102f). He suggested richer purple or black.

`LOCAL` — this is a one-line color change in `viz_sections/section_102_k119ub_peak_methylation.R`.

**5. Run BisulfiteSeq setup**

You mentioned setting up WGBS next week in the meeting.

`HPC` — this is a new library prep / pipeline run, not a local analysis task.

**6. Add walkthrough section for the new K119ub results**

The current `downstream_analyses_walkthrough.html` already has section 102 with the existing K119ub peak-level DMR analysis. Once items 1-4 produce updated plots, the walkthrough needs to be updated with the corrected violins, the annotation overlay, and the gene-body-restricted analysis.

`LOCAL` — depends on items 1-4 finishing first. HTML editing from existing outputs.

---

### Items that are done or already exist

- **DMR enrichment at K119ub peaks (Fisher's exact, odds ratios)** — section 102 in the walkthrough. The OR ~3.12 for mC hyper at K119ub gained is there. Done.
- **Volcano plots colored by K119ub category** — 102b plots exist. Cole liked these. Done.
- **mC/hmC concordance scatter at K119ub peaks** — 102f exists (needs the color fix from item 4, but the analysis is done).
- **Regulatory element metagene profiles (adult)** — section 06b in the walkthrough. Active enhancers, promoters, primed enhancers all plotted. Done.
- **Exon boundary profiles by methylation quartile (adult)** — section 99b in the walkthrough. The 5hmC exon-boundary result Cole called "extraordinary" is there. Done.

---

### Priority order (my read)

Items 1 and 2 are the ones Cole specifically asked for in the meeting. Item 3 is the analytical conclusion he drew (restrict 5hmC to gene bodies). Item 4 is cosmetic but fast. Item 5 is on you to schedule on the cluster. Item 6 follows after the others.

All four R-based items (1-4) can be done from local data with no new HPC computation.