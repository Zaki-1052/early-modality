# Ferguson Lab Meeting

Wed, 02 Dec 26

#### DNA Methylation Correlation Analysis

- Pairwise time point cross-correlation table shows 5-MC has near-zero correlation between P12 and adult
  - 5-HMC sits in the middle as an intermediate
  - RNA-seq and histone marks correlate well across time points
- Ubiquitination gaining between P12 and adult strongly overlaps with gains in K27 trimethyl and K4 trimethyl
  - Both overlaps show very low p-values, flagged as worth including
  - K27 trimethyl co-deposition at promoters considered plausible explanation
- Euchromatin/heterochromatin enrichment score (K27 acetyl minus K27 trimethyl over sum, bin-level)
  - Control: 5-HMC correlates with euchromatin; 5-MC does not
  - Mutant: flips, 5-MC correlates with euchromatin; 5-HMC drops
  - Cole noted this is striking if it holds; validates existing thinking on hydroxymethylation as euchromatic

#### Regulatory Element Analysis (P12)

- Active promoters, active enhancers, and primed enhancers defined from ChIP/RNA-seq bigWigs
  - Active promoters: K4 trimethyl + K27 acetyl
  - Active enhancers: K27 acetyl (Cole prefers dropping K4 trimethyl from this definition)
  - Primed enhancers: K4 monomethyl
- 5-MC lowest at active promoters, higher at active enhancers, highest at primed enhancers
- 5-HMC highest at active enhancers: notable positive result
- Differences at regulatory elements smaller than at gene bodies: flagged as interesting negative result
- Cole’s direction: prioritize adult time point first, then revisit P12; run adult analyses with updated enhancer definition

#### H2AZ and Methylation Paper Strategy

- Current H2AZ data uses a single time point from a database; plan to use own data for methylated/unmethylated CpG islands
- Comparing differentially methylated regions to H2AZ changes (genotype-dependent) would be compelling
  - Risk: would scoop the upcoming methylation paper
- Two options discussed:
  - Publish H2AZ/methylation comparison as a separate second paper
  - Roll H2AZ analysis into the methylation paper
- Decision deferred; Cole noted this pattern of papers waiting on each other is recurring

#### Biomodal Presentation Prep

- Two agenda goals for the presentation:
  1. Get feedback on the project from attendees
  2. Strengthen the Biomodal collaboration (free resources, advice)
- Zara’s suggested coverage: QC readouts, pipeline installation, ease of use, Biomodal’s UI for QC visualization
- Draft needed from Zara and Jai; Cole wants it ready after finals (Zara’s end Wednesday 10th Dec)
- Presentation likely a webinar; Zara on campus until 18th Dec
- Meeting tomorrow at 2 PM to align on agenda with Jai
- HPC allocation: ~100K credits remaining; apply for larger Discovery allocation after presentation, targeting winter break

#### Next Steps

- **Run regulatory element analysis on adult time point** (Zara)
  - Redefine active enhancers as K27 acetyl only (no K4 trimethyl); use adult BED files and bigWigs throughout.
- **Prepare Biomodal presentation draft with Jai** (Zara)
  - Cover QC readouts, pipeline installation, and ease of use; draft ready after finals end Wednesday 10th Dec.
- **Apply for larger HPC Discovery allocation**
  - Current Explore allocation has ~100K credits left; target application over winter break after the presentation.

---

Chat with meeting transcript: https://notes.granola.ai/t/85022e2f-8982-4634-b554-6d702f389f51-00demib2