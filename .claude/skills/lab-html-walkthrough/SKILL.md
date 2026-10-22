---
name: lab-html-walkthrough
description: Use when creating an HTML walkthrough document for presenting pipeline results, section analyses, or new downstream results to the PI or a collaborator. Use when the user says "make a walkthrough", "HTML for the meeting", "walk Cole through", or asks for a visual summary of results.
---

# Lab HTML walkthrough

Create a self-contained HTML document that presents differential methylation results with embedded plots, data tables, methodology annotations, and a navigable sidebar. The document is opened locally from the repo root. Plots load via relative `src` paths.

## Design system

Copy the CSS from the emseq project's `pipeline_walkthrough.html` lines 7-355 exactly. The token system, layout, and components are fixed. Do not redesign them. If no existing walkthrough exists in this repo yet, copy the full CSS block from `/Users/zakiralibhai/emseq/pipeline_walkthrough.html`.

### Tokens

Light palette on `:root`. Dark palette under `@media (prefers-color-scheme: dark)` guarded as `:root:not([data-theme="light"])`, and again under `:root[data-theme="dark"]`.

| Token | Light | Dark | Use |
|-------|-------|------|-----|
| `--surface` | #F7F8FA | #1A1D23 | Page background |
| `--surface-raised` | #FFFFFF | #22262E | Cards, tables, plot wrappers |
| `--text` | #1E2328 | #E1E4E8 | Body text |
| `--text-secondary` | #4A5568 | #9CA3AF | Captions, labels |
| `--accent` | #2E6B8A | #5BA3C9 | Headers, sidebar, method tags |
| `--emphasis` | #D4713B | #E8935A | Highlighted stat tiles, key numbers |
| `--loss` | #2C7BB6 | #5BA3C9 | Hypomethylated direction (majority in P12) |
| `--gain` | #D7191C | #E07060 | Hypermethylated direction |

### Components

**Stat tiles** (`.stats > .stat`): 2-4 per row. Large monospace number (`.value`) + small label. Add `.highlight` class for the most important number (amber border + tinted background).

**Method tags** (`.method > .tag`): One per section. Short description of what the script does, which data it reads, which tests it runs. Include package names and key parameters from the actual script.

**Tables** (`.table-wrap > table`): Sticky headers, alternating rows, monospace right-aligned numbers (`td.num`). Render from TSV results files. Hard-code the values (the pipeline is complete, data is stable).

**Plot wrappers** (`.plot-wrap > img + .plot-caption`): Relative `src` path to the JPG in plots/visualizations/. Short caption in the `.plot-caption` div.

**Sidebar** (`nav.sidebar`): Sticky, 220px, scroll-highlight via JavaScript at the bottom of the file. Group links by theme with `.nav-group` and `.nav-group-label`.

**Direction bar** (`.dir-bar > .loss + .gain`): Proportional bar showing hypomethylated vs hypermethylated counts.

**Collapsible details** (`details > summary + .inner`): For secondary content.

## Content rules

### What to write

- Every number comes from a results file in the repo. If a number is not in a TSV, it does not appear in the HTML.
- Method descriptions come from reading the actual R script, not from memory or inference. Name the input files, the statistical tests, the packages.
- Captions are **short reference titles**. They say what the plot shows and where the data comes from. One to two sentences. Not paragraphs.
- Where methodology is non-obvious (chromatin state classification, compartment shift thresholds, bivalent definitions), add a brief blurb the user can read aloud when the PI asks "how did you do this?"

### What not to write

- No biological interpretation. Report what the data shows. The PI knows the biology.
- No overclaiming. When you don't know something, write less. A wrong claim is worse than a missing sentence.
- No banned AI vocabulary per any anti-AI writing style guide. No em dashes. No negative parallelisms. Sentence case headers. Short paragraphs. Active voice. Contractions allowed.
- No "preliminary" banner unless the pipeline is actually still running.

### Direction convention

The dominant methylation direction is data-driven, computed in `_shared_config.R`. For the P12 early timepoint: 5mC decreases (4549 hypo vs 531 hyper), 5hmC increases (2516 up vs 252 down). The coordinated pattern is mC down / hmC up. Use the computed labels from the config, not hardcoded direction text.

## Process

### 1. Explore results

Launch Explore agents to inventory plots, TSVs, and summary files. For each section group, list every plot subdirectory under `plots/visualizations/` and every summary TSV in `plots/visualizations/tables/` with its column headers.

### 2. Read the actual scripts

**Do not skip this step.** Launch Explore agents to read every R script that produced the results. For each script, extract:
- What data files are loaded (the actual `read.table` / `read.csv` / `fromJSON` calls)
- What statistical tests are run (Fisher, Wilcoxon, Spearman, Chi-squared, etc.)
- What packages are used
- How key variables and axes are computed
- What collapse rules or aggregation methods are applied

The methodology descriptions in the HTML come from the scripts, not from guessing. The user's career depends on accuracy.

**Common mistakes to avoid:**
- Confusing the pre-computed bivalent BED file (from `peaks/beds/Bivalent_Cerebellum_Early.bed`) with the H3K4me3+H3K27me3 co-overlap definition used in section 66e
- Saying "late timepoint" when the methylation data is P12 early (the ChIP and Hi-C data have mixed timepoints; check CONTEXT.md)
- Assuming the adult-timepoint biology (mC up / hmC down) when the P12 data shows the opposite

### 3. Read key summary TSVs

Read the small summary TSVs (under 5 KB) that will be rendered as HTML tables. Hard-code the values.

### 4. Verify plot paths

Before writing the HTML, verify every JPG path exists:
```bash
for p in "plots/visualizations/04a_volcano_mc/04a_volcano_mc.jpg" ...; do
  [ -f "$p" ] && echo "OK" || echo "MISSING: $p"
done
```

### 5. Adversarial review

Launch a Plan agent to review the draft plan for errors. The agent should:
- Spot-check every methodology claim against the actual script
- Verify every plot path exists
- Flag any claim that cannot be verified
- Flag any caption that might be wrong about axes

### 6. Write the HTML

One Write call. The file goes in the repo root. Include the sidebar scroll-highlight JavaScript at the bottom.

### 7. Update for new results

When a script is rerun or a new section completes, read the new log and results, then Edit the HTML to add or update the section. Verify the new plot paths exist first.

## Debugging rules

When fixing a bug in a pipeline script:
1. Read the full error log
2. Identify the root cause
3. **Grep the entire file** for every instance of the same pattern before writing any edit
4. Fix all instances in one edit
5. Check whether other scripts in the pipeline have the same pattern

Never patch just the errored line and hand it back. The resync cost (commit, push, pull, rsync, resubmit, wait) is far higher than spending more time to find all instances.

## File locations

| File | Purpose |
|------|---------|
| `CONTEXT.md` | Project context: what was ported, data sources, timepoint notes |
| `viz_sections/_shared_config.R` | Shared data loading, helper functions, constants, direction detection |
| `viz_sections/_figure_config.R` | Publication theme and save utilities (sections 79-88) |
| `viz_sections/section_*.R` | Individual analysis scripts |
| `plots/visualizations/` | Per-section plot subdirectories (each contains .jpg, .pdf, .svg) |
| `plots/visualizations/tables/` | Per-section result TSVs |
| `Results/` | Raw pipeline output (DMR BEDs, BioQC JSON, Extract TSVs) |
| `data/` | RNA-seq DESeq2 results |
| `logs/` | Per-section run logs |
| `run_sections_01_10_pca.sh` | Batch run script |

## Sidebar JavaScript

Paste this at the bottom of the HTML, before `</body>`:

```javascript
(function() {
  var links = document.querySelectorAll('nav.sidebar a');
  var sections = [];
  links.forEach(function(a) {
    var id = a.getAttribute('href');
    if (id && id.startsWith('#')) {
      var el = document.getElementById(id.slice(1));
      if (el) sections.push({ el: el, link: a });
    }
  });
  function update() {
    var scrollY = window.scrollY + 80;
    var current = null;
    for (var i = sections.length - 1; i >= 0; i--) {
      if (sections[i].el.offsetTop <= scrollY) { current = sections[i]; break; }
    }
    links.forEach(function(a) { a.classList.remove('active'); });
    if (current) current.link.classList.add('active');
  }
  window.addEventListener('scroll', update, { passive: true });
  update();
})();
```
