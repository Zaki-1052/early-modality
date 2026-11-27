# Ferguson Lab Meeting

Wed, 25 Nov 26

## BAP1/TET2 Finding from Anjana Lab Meeting

- Jen Dong (Anjana’s postdoc) found that BAP1 loss causes TET2 loss in embryonic stem cells
  - Two possible mechanisms:
    - BAP1 acts as a binding partner stabilizing TET2 (loss of partner = degradation)
    - BAP1 deubiquitinates TET2, protecting it from proteasomal degradation
  - Either way: BAP1 mutant = essentially no TET2, which could explain the missing hydroxymethylation signal
- Western blots planned for next week: TET1, TET2, BAP1, and OGT (potential interactor)
  - Jai has limited Western blot experience; Cole will lead

## Epigenomic Data Requests

- Cole shared RNA-seq bigWigs for P12: 6 controls, 5 mutants (some excluded due to PCA outliers)
- Additional bigWigs shared: H3K4me3, H3K27ac, H3K27me3 for P12
  - Naming is messy for K27 marks; unlabeled files are likely adult, P12 ones are labeled
  - Files sent in bundles by modification: check filenames carefully before merging
- No early K36me3 data available

## Exon Boundary Methylation Analysis

- Ran 5-MC and 5-HMC at exon boundaries, quartiled by gene-level methylation
  - Both MC and HMC show a dip at exon-intron boundaries
  - Contradicts a paper (possibly the TET paper) showing an increase at boundaries; need to find and send that paper
  - Cole’s interpretation: genotype effect is diminished at exon boundaries, more pronounced outside them
  - Lowest-methylation quartiles show the biggest genotype effects; highly methylated regions appear more robust or saturated
- Delta methylation plots (yellow/red) confirm same pattern, early time point
  - Need to make equivalent plots for the late time point
- Still need to rerun with full peaks from the BED files Cole provided earlier

## Ubiquitinated Histone Regions: Next Analysis Direction

- Gene-level analysis is likely the wrong lens; peak-region level preferred
  - Shown to Anjana yesterday: relationship not clear at gene level
- Plan: combine the 3 BED files (ubiquitin up, ubiquitin down, invariant) via BEDtools
  - Run differential methylation across all ~40,000 combined ubiquitinated histone peak regions
  - Also measure overall methylation separately within up vs. down ubiquitination sites
- Modality exports for custom regions use credits (not laptop-runnable); may need to request a larger compute allocation soon

## AWS and Documentation

- Permanent AWS keys not possible; SSO required daily for CLI scripting
  - Addison’s access key was a workaround because she’s not at UCSD
- Recommendation: most lab members should just use the AWS dashboard (old way); SSO script available for those who prefer CLI
  - Cole agreed: “people will always do what they know how to do”
- Zara will update the CUT&RUN doc with AWS sign-in instructions and point people there instead of the code of conduct

## Next Steps

- **Find and send the exon boundary methylation paper to Cole**
- **Make late time point exon boundary delta methylation plots**
- **Run differential methylation on combined ubiquitinated histone peaks**
- **Update CUT&RUN doc with AWS dashboard sign-in instructions**
- **Return hard drive to Cole after break**

---

Chat with meeting transcript: https://notes.granola.ai/t/ebf32575-a126-4c7e-9068-e3f96695aa40-00demib2