# scripts/check_escaper_rna_methylation.R
# Quick check: does RNA-seq track with methylation changes at escaper loci?
# Also compares effect sizes to known key genes for context.

suppressPackageStartupMessages({
  library(tidyverse)
})

REPO_ROOT <- "/Users/zakiralibhai/Documents/GitHub/mariner_hi-c"

# Load escaper DMR lookup (already has RNA + methylation merged)
d <- read.table("plots/visualizations/tables/95_escaper_methylation_dmr_lookup.tsv",
                 header = TRUE, sep = "\t", stringsAsFactors = FALSE)

cat("=== RNA-seq at escaper genes ===\n")
cat(sprintf("  Genes with RNA data: %d / %d\n",
            sum(!is.na(d$RNA_log2FC_KOvWT)), nrow(d)))
cat(sprintf("  RNA up (>0): %d, RNA down (<0): %d\n",
            sum(d$RNA_log2FC_KOvWT > 0, na.rm = TRUE),
            sum(d$RNA_log2FC_KOvWT < 0, na.rm = TRUE)))
cat(sprintf("  RNA sig (padj<0.05) & up: %d\n",
            sum(d$RNA_log2FC_KOvWT > 0 & d$RNA_padj < 0.05, na.rm = TRUE)))

cat("\n=== Correlations: RNA_log2FC vs methylation delta ===\n")
for (col in c("adult_mC_diff", "adult_hmC_diff", "p12_mC_diff", "p12_hmC_diff")) {
  ok <- !is.na(d$RNA_log2FC_KOvWT) & !is.na(d[[col]])
  ct <- cor.test(d$RNA_log2FC_KOvWT[ok], d[[col]][ok], method = "spearman")
  cat(sprintf("  RNA vs %s: rho=%.3f, p=%.2e (n=%d)\n",
              col, ct$estimate, ct$p.value, sum(ok)))
}

# Load adult genome-wide DMRs for effect size context
cat("\n=== Genome-wide adult effect sizes (for comparison) ===\n")
adult_mc <- read.table(
  file.path(REPO_ROOT, "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
            "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818",
            "DMR_mc_control__mutant_20260402_191818.bed"),
  header = TRUE, sep = "\t", stringsAsFactors = FALSE)
adult_hmc <- read.table(
  file.path(REPO_ROOT, "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results",
            "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818",
            "DMR_hmc_control__mutant_20260402_191818.bed"),
  header = TRUE, sep = "\t", stringsAsFactors = FALSE)

cat("  Genome-wide adult mC mod_difference:\n")
cat(sprintf("    All genes:  median=%+.4f, IQR=[%+.4f, %+.4f]\n",
            median(adult_mc$mod_difference),
            quantile(adult_mc$mod_difference, 0.25),
            quantile(adult_mc$mod_difference, 0.75)))
cat(sprintf("    Sig genes:  median=%+.4f (n=%d)\n",
            median(adult_mc$mod_difference[adult_mc$dmr_qvalue < 0.05]),
            sum(adult_mc$dmr_qvalue < 0.05)))

cat("  Genome-wide adult hmC mod_difference:\n")
cat(sprintf("    All genes:  median=%+.4f, IQR=[%+.4f, %+.4f]\n",
            median(adult_hmc$mod_difference),
            quantile(adult_hmc$mod_difference, 0.25),
            quantile(adult_hmc$mod_difference, 0.75)))
cat(sprintf("    Sig genes:  median=%+.4f (n=%d)\n",
            median(adult_hmc$mod_difference[adult_hmc$dmr_qvalue < 0.05]),
            sum(adult_hmc$dmr_qvalue < 0.05)))

# Known key genes (adult pipeline top hits) for calibration
key_genes <- c("Syt1", "Zbtb20", "Trpm3", "Epha3", "Mcu",
               "Cntnap2", "Lpp", "Dlgap1", "Arhgap26", "Cdh8")
cat("\n=== Known key genes (adult, for calibration) ===\n")
for (g in key_genes) {
  mc_row <- adult_mc[adult_mc$Name == g, ]
  hmc_row <- adult_hmc[adult_hmc$Name == g, ]
  if (nrow(mc_row) > 0 && nrow(hmc_row) > 0) {
    cat(sprintf("  %s: mC Δ=%+.4f (q=%.1e), hmC Δ=%+.4f (q=%.1e)\n",
                g, mc_row$mod_difference[1], mc_row$dmr_qvalue[1],
                hmc_row$mod_difference[1], hmc_row$dmr_qvalue[1]))
  }
}

# Top escaper genes by hmC change
cat("\n=== Top 15 escaper genes by |adult hmC delta| ===\n")
d_sorted <- d[order(-abs(d$adult_hmC_diff)), ]
for (i in 1:min(15, nrow(d_sorted))) {
  cat(sprintf("  %-12s mC Δ=%+.4f (q=%.1e), hmC Δ=%+.4f (q=%.1e), RNA=%+.3f (padj=%.1e)\n",
              d_sorted$gene[i],
              d_sorted$adult_mC_diff[i], d_sorted$adult_mC_qval[i],
              d_sorted$adult_hmC_diff[i], d_sorted$adult_hmC_qval[i],
              d_sorted$RNA_log2FC_KOvWT[i], d_sorted$RNA_padj[i]))
}

# Escaper genes that are sig in BOTH adult hmC and RNA
cat("\n=== Escapers with significant adult hmC DMR AND significant RNA change ===\n")
both_sig <- d[d$adult_hmC_sig == TRUE & !is.na(d$RNA_padj) & d$RNA_padj < 0.05, ]
both_sig <- both_sig[order(-both_sig$adult_hmC_diff), ]
cat(sprintf("  %d genes meet both thresholds (hmC q<0.05 & RNA padj<0.05)\n", nrow(both_sig)))
for (i in 1:min(20, nrow(both_sig))) {
  cat(sprintf("  %-12s hmC Δ=%+.4f, RNA log2FC=%+.3f, gene_length=%.0f kb\n",
              both_sig$gene[i],
              both_sig$adult_hmC_diff[i],
              both_sig$RNA_log2FC_KOvWT[i],
              both_sig$gene_length_kb[i]))
}
