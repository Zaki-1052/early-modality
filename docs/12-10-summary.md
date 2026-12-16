# Ferguson group meeting

Thu, 10 Dec 26

#### DMR Enrichment Analysis

- Combined 3 BED files to generate ubiquitination universe (invariant, gained, lost)
- Key result: hypermethylated 5-MC co-occurring with ubiquitination gained shows odds ratio of ~3
  - Strongest and most anticipated finding
  - Hypomethylated 5-MC with ubiquitination lost also trends correctly
- 5-HMC odds ratios weaker overall
  - Hypothesis: 5-MC regulated by ubiquitination; 5-HMC regulated by BAP1-TET interaction
  - BAP1 loss likely not recruiting TET enzymes to correct locations
  - Separating these mechanisms would require a catalytic BAP1 mutant (inducible, ~2 years in mice)

#### Methylation at Regulatory Elements

- 5-MC higher in mutant at active enhancers, active promoters, and primed enhancers
  - Most dramatic effect at active enhancers
  - Central dip in methylation profile suggests elements are correctly defined (orthogonal to CUT&RUN data)
- 5-HMC higher at active enhancers in mutant, but mostly lower within these regions overall
- Developmental control comparison (P12 vs. adult): 5-HMC at active enhancers higher in adult
  - Considered a cleaner comparison than BAP1 mutant (incomplete knockout confound avoided)

#### Exon Boundary Analysis

- HMC shows striking deficits at exon boundaries, stratified by gene-level methylation quartiles
  - Quartiles defined by gene-level methylation abundance, not per-exon (less noisy)
  - Result described as “extraordinary” and consistent with prior Mellon lab papers
- MC delta at exon boundaries also visible but less compelling; not well-supported in literature

#### Ubiquitination vs. Methylation Scatter Analysis

- Volcano-style plot of MC within ubiquitination peaks: gained (green) vs. lost (purple) clearly segregated
  - Visually strong; worth preserving in paper
- HMC equivalent plot: less clean, more mixed signal
- Quadrant breakdown (ubiquitination gained sites):
  - MC up + HMC up: 945 peaks
  - MC up + HMC down: 1,164 peaks
  - MC down + HMC up: 728 peaks
  - Roughly equal distribution, no dominant quadrant
- Conclusion: MC and ubiquitin trend together clearly; HMC analysis should be restricted to gene bodies
  - Gene bodies showed better HMC odds ratios than MC in prior analysis
  - Ubiquitin-DNMT3A link likely explains MC trend

#### Next Steps and Logistics

- Violin plots to be redone: use all methylation values at ubiquitination sites, not just significant DMRs
- Breakdown plot needed: BioModal annotations overlaid with ubiquitination peak locations
- Narrative structure: start with gene body analysis, then move to ubiquitination-specific analysis
- Paper target: submit ~summer 2027, possibly spring; Cell Reports paper expected out by then
- Jai to handle proteomics mouse collection tomorrow at 9 AM (Cole out with COVID)
  - One cage, yellow card labeled “proteomics,” 2 mice (mutant + control) plus a 3rd ear-tagged mouse
- Practice presentation run-through planned for Monday

#### Next Steps

- **Redo violin plots using all methylation values at ubiquitination sites**
  - Current version filters to significant DMRs only, creating a hollow bimodal distribution; use full distribution instead.
- **Add BioModal annotation overlay to ubiquitination peak plots**
  - Show breakdown of where ubiquitin peaks fall (gene bodies, islands, etc.) to clarify where MC and ubiquitin co-change.
- **Run BisulfiteSeq setup next week**
- **Collect proteomics mice tomorrow at 9 AM** (Jai)
  - One cage, yellow card labeled with tomorrow's date; 3rd mouse is ear-tagged and can be culled.
- **Add slides to shared presentation and run practice talk Monday** (Jai)
  - Slides mostly done; add speaker notes before Monday's run-through.

---

Chat with meeting transcript: https://notes.granola.ai/t/ddff684a-268a-4d1f-9c45-5d12ece432cb-00demib2