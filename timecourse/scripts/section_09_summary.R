# timecourse/scripts/section_09_summary.R
# Section 9: Summary Statistics — Timecourse (P12 vs P60)
#
# Run from the repo root:
#   Rscript timecourse/scripts/section_09_summary.R mut

GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
source("timecourse/scripts/_timecourse_config.R")

# =============================================================================
# Re-compute coordinated changes for summary
# =============================================================================

mc_sig <- mc_dmr %>%
  dplyr::filter(significant) %>%
  dplyr::select(gene, mc_diff = mod_difference, mc_q = dmr_qvalue,
                mc_p12 = mean_mod_group1, mc_p60 = mean_mod_group2)

hmc_sig <- hmc_dmr %>%
  dplyr::filter(significant) %>%
  dplyr::select(gene, hmc_diff = mod_difference, hmc_q = dmr_qvalue,
                hmc_p12 = mean_mod_group1, hmc_p60 = mean_mod_group2)

coordinated <- inner_join(mc_sig, hmc_sig, by = "gene")

coordinated <- coordinated %>%
  mutate(
    coordinated_pattern = (sign(mc_diff) == COORD_MC_SIGN & sign(hmc_diff) == COORD_HMC_SIGN),
    combined_effect = abs(mc_diff) + abs(hmc_diff)
  ) %>%
  arrange(desc(combined_effect))

# =============================================================================
# SECTION 9: SUMMARY STATISTICS
# =============================================================================

cat("================================================================================\n")
cat(sprintf("SECTION 9: SUMMARY STATISTICS (%s timecourse)\n", GENOTYPE))
cat("================================================================================\n\n")

n_mc_sig  <- sum(mc_dmr$significant)
n_hmc_sig <- sum(hmc_dmr$significant)
n_coord   <- sum(coordinated$coordinated_pattern)
top_coord <- coordinated[coordinated$coordinated_pattern, ]
top_genes_text <- paste(sprintf("%-10s %+8.1f%%    %+9.1f%%   %.1e    %.1e",
                  head(top_coord$gene, 7),
                  head(top_coord$mc_diff, 7) * 100,
                  head(top_coord$hmc_diff, 7) * 100,
                  head(top_coord$mc_q, 7),
                  head(top_coord$hmc_q, 7)),
              collapse = "\n")

region_sig_counts <- sort(sapply(region_dmrs, function(df) sum(df$significant)), decreasing = TRUE)
region_counts_text <- paste(sprintf("%s %d", names(region_sig_counts), region_sig_counts),
                            collapse = ", ")

n_p12 <- sum(SAMPLES$timepoint == "P12")
n_p60 <- sum(SAMPLES$timepoint == "P60")

summary_text <- paste0("
================================================================================
P12 vs P60 TIMECOURSE DIFFERENTIAL METHYLATION SUMMARY
================================================================================

Analysis Date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "
Genome: GRCm38 (mm10)
Comparison: P12 vs P60 Timecourse (", GENOTYPE_LABEL, " genotype)
Samples: ", nrow(SAMPLES), " (", n_p12, " P12, ", n_p60, " P60)
Positive mod_difference = higher methylation at P60

--------------------------------------------------------------------------------
DIFFERENTIAL METHYLATION STATISTICS (CG Context, Gene Bodies)
--------------------------------------------------------------------------------

5mC (5-methylcytosine):
  Total genes tested: ", nrow(mc_dmr), "
  Significant (q < ", Q_THRESHOLD, "): ", n_mc_sig,
  " (", sprintf("%.1f", 100 * n_mc_sig / nrow(mc_dmr)), "%)
  Hypermethylated (P60 > P12): ", MC_N_HYPER, "
  Hypomethylated (P60 < P12): ", MC_N_HYPO, "
  Mean change (significant): ", sprintf("%+.2f", mean(mc_dmr$mod_difference[mc_dmr$significant]) * 100), "%

5hmC (5-hydroxymethylcytosine):
  Total genes tested: ", nrow(hmc_dmr), "
  Significant (q < ", Q_THRESHOLD, "): ", n_hmc_sig,
  " (", sprintf("%.1f", 100 * n_hmc_sig / nrow(hmc_dmr)), "%)
  Increased (P60 > P12): ", HMC_N_HYPER, "
  Decreased (P60 < P12): ", HMC_N_HYPO, "
  Mean change (significant): ", sprintf("%+.2f", mean(hmc_dmr$mod_difference[hmc_dmr$significant]) * 100), "%

--------------------------------------------------------------------------------
COORDINATED CHANGES
--------------------------------------------------------------------------------

Genes significant in both mC and hmC: ", nrow(coordinated), "
Genes with ", COORD_ARROW_LABEL, " pattern: ", n_coord,
  " (", sprintf("%.1f", 100 * n_coord / max(nrow(coordinated), 1)), "%)

--------------------------------------------------------------------------------
TOP AFFECTED GENES (Coordinated Pattern)
--------------------------------------------------------------------------------

Gene      mC Change    hmC Change   mC q-value     hmC q-value
----      ---------    ----------   ----------     -----------
", top_genes_text, "

--------------------------------------------------------------------------------
KEY FINDINGS
--------------------------------------------------------------------------------

1. SIGNIFICANT mC DMRs BY REGION: ", region_counts_text, "
2. COORDINATED PATTERN: ", COORD_TEXT_LABEL, " at same loci
3. DOMINANT DIRECTION: mC ", MC_DIR_WORD, " (", MC_N_HYPO, " hypo vs ", MC_N_HYPER, " hyper)
4. NON-CpG: CHG/CHH DMRs not tested for this dataset

--------------------------------------------------------------------------------
OUTPUT FILES
--------------------------------------------------------------------------------

Plots: ", OUTPUT_DIR, "
Tables: ", TABLES_DIR, "

Generated by: timecourse/scripts/section_09_summary.R
================================================================================
")

writeLines(summary_text, file.path(TABLES_DIR, "summary_statistics.txt"))
cat("Saved summary_statistics.txt\n")

cat(summary_text)

cat(sprintf("Section 9 complete (%s timecourse).\n\n", GENOTYPE))
