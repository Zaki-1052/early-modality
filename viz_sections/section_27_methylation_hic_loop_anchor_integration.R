# viz_sections/section_27_methylation_hic_loop_anchor_integration.R
# Section 27: Methylation x Hi-C Loop Anchor Integration (27a, 27b, 27d)
# Tests whether genes at early differential loop anchors differ from other
# genes in the coordinated sign pattern (COORD_MC_SIGN / COORD_HMC_SIGN) and in
# significant mC change in the dominant direction, by loop direction
# (lost = down_in_mutant, gained = up_in_mutant).
#
# Inputs:
#   - LOOP_FILES$early_characterized: 165 early differential loops
#   - tables/demethylation_ratio_all_genes.tsv (section 22): delta_ratio
#   - mc_dmr, hmc_dmr (from _shared_config.R)
#   Anchors are linked to genes two ways: GREAT-style regulatory domains
#   (TxDb mm10) and the loop file's anchor nearest-gene Entrez IDs.
#
# Sub-analyses:
#   27a: Coordinated sign pattern at loop anchors vs other genes
#   27b: Stratification by loop direction (lost vs gained)
#   27d: Logistic and linear models of anchor-gene pairs
# 27c (H2AK119ub) is not run. 27e (shared anchors) needs P12 data that do not exist.
#
# Run from the repo root:
#   Rscript viz_sections/section_27_methylation_hic_loop_anchor_integration.R

source("viz_sections/_shared_config.R")

cat("\n")
cat("================================================================================\n")
cat("SECTION 27: METHYLATION x HI-C LOOP ANCHOR INTEGRATION\n")
cat("================================================================================\n\n")

# =============================================================================
# CONFIGURATION
# =============================================================================

# Input file paths
LOOPS_FILE <- LOOP_FILES$early_characterized
RATIO_FILE <- file.path(TABLES_DIR, "demethylation_ratio_all_genes.tsv")

# Validate all inputs exist
stopifnot("Loops file not found" = file.exists(LOOPS_FILE))
stopifnot("Delta-ratio file not found" = file.exists(RATIO_FILE))

# Dominant mC direction (COORD_MC_SIGN), used for the 27b/27d outcome
MC_DOMINANT_WORD <- if (COORD_MC_SIGN > 0) "increase" else "decrease"

# GREAT-style regulatory domain parameters
GREAT_UPSTREAM <- 5000       # 5kb upstream of TSS
GREAT_DOWNSTREAM <- 1000     # 1kb downstream of TSS
GREAT_MAX_EXTENSION <- 100000  # 100kb max extension

# Colors
LOOP_DIRECTION_COLORS <- c(Lost = "#d73027", Gained = "#4575b4", Background = "grey70")

# Section output directory
SECTION_DIR <- file.path(OUTPUT_DIR, "27_methylation_loop_integration")
dir.create(SECTION_DIR, recursive = TRUE, showWarnings = FALSE)

# Helper: format p-value
fmt_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  sprintf("p = %.2e", p)
}

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

#' Build GREAT-style regulatory domains from TxDb
#' Basal: 5kb upstream, 1kb downstream (strand-aware)
#' Extended: up to 100kb, stopping at neighboring gene's basal domain
#' @return data.frame with entrez_id, chr, tss, strand, reg_start, reg_end
build_gene_regulatory_domains <- function() {
  txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
  genes_gr <- genes(txdb)

  tss_pos <- ifelse(as.character(strand(genes_gr)) == "-",
                    end(genes_gr), start(genes_gr))

  gene_info <- data.frame(
    entrez_id = names(genes_gr),
    chr = as.character(seqnames(genes_gr)),
    tss = tss_pos,
    strand = as.character(strand(genes_gr)),
    stringsAsFactors = FALSE
  )

  gene_info <- gene_info %>%
    dplyr::arrange(chr, tss) %>%
    dplyr::mutate(
      basal_start = ifelse(strand == "+", tss - GREAT_UPSTREAM, tss - GREAT_DOWNSTREAM),
      basal_end = ifelse(strand == "+", tss + GREAT_DOWNSTREAM, tss + GREAT_UPSTREAM),
      max_start = tss - GREAT_MAX_EXTENSION,
      max_end = tss + GREAT_MAX_EXTENSION
    ) %>%
    dplyr::group_by(chr) %>%
    dplyr::mutate(
      prev_basal_end = dplyr::lag(basal_end, default = -Inf),
      next_basal_start = dplyr::lead(basal_start, default = Inf),
      reg_start = pmax(max_start, prev_basal_end, 1),
      reg_end = pmin(max_end, next_basal_start)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      reg_start = ifelse(reg_end < reg_start, basal_start, reg_start),
      reg_end = ifelse(reg_end < reg_start, basal_end, reg_end),
      reg_end = pmax(reg_end, reg_start)
    ) %>%
    dplyr::select(entrez_id, chr, tss, strand, reg_start, reg_end)

  return(gene_info)
}

#' Associate genomic anchors (GRanges) with genes via GREAT-style regulatory domains
#' @param anchor_gr GRanges of anchors (with anchor_id, loop_direction metadata)
#' @param gene_domains_gr GRanges of gene regulatory domains (with entrez_id metadata)
#' @return data.frame of anchor-gene associations
associate_anchors_to_genes <- function(anchor_gr, gene_domains_gr) {
  overlaps <- findOverlaps(anchor_gr, gene_domains_gr, ignore.strand = TRUE)

  if (length(overlaps) == 0) {
    stop("No anchor-gene overlaps found. Check coordinate systems.")
  }

  anchor_gene_df <- data.frame(
    anchor_idx = queryHits(overlaps),
    entrez_id = gene_domains_gr$entrez_id[subjectHits(overlaps)],
    anchor_chr = as.character(seqnames(anchor_gr)[queryHits(overlaps)]),
    anchor_start = start(anchor_gr)[queryHits(overlaps)],
    anchor_end = end(anchor_gr)[queryHits(overlaps)],
    stringsAsFactors = FALSE
  )

  # Carry anchor metadata
  if ("anchor_id" %in% names(mcols(anchor_gr))) {
    anchor_gene_df$anchor_id <- anchor_gr$anchor_id[queryHits(overlaps)]
  }
  if ("loop_direction" %in% names(mcols(anchor_gr))) {
    anchor_gene_df$loop_direction <- anchor_gr$loop_direction[queryHits(overlaps)]
  }
  if ("loop_distance" %in% names(mcols(anchor_gr))) {
    anchor_gene_df$loop_distance <- anchor_gr$loop_distance[queryHits(overlaps)]
  }
  if ("anchor_type" %in% names(mcols(anchor_gr))) {
    anchor_gene_df$anchor_type <- anchor_gr$anchor_type[queryHits(overlaps)]
  }

  return(anchor_gene_df)
}

# =============================================================================
# DATA LOADING
# =============================================================================

cat("--- Loading data ---\n")

# 1. Differential loops
loops <- read.table(LOOPS_FILE, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
cat(sprintf("  Loops: %d total (%s)\n", nrow(loops), LOOPS_FILE))
stopifnot("Loops file has a direction other than down_in_mutant / up_in_mutant" =
            all(loops$direction %in% c("down_in_mutant", "up_in_mutant")))
cat(sprintf("    down_in_mutant (lost): %d, up_in_mutant (gained): %d\n",
            sum(loops$direction == "down_in_mutant"), sum(loops$direction == "up_in_mutant")))

# 2. Delta-ratio per gene
ratio_df <- read.table(RATIO_FILE, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
cat(sprintf("  Delta-ratio genes: %d\n", nrow(ratio_df)))

# =============================================================================
# ENTREZ -> SYMBOL MAPPING (centralized, computed once)
# =============================================================================

cat("\n--- Building Entrez -> Symbol mapping ---\n")

# All unique Entrez IDs from loop anchors
all_entrez <- unique(c(as.character(loops$anchor1_nearest_gene),
                       as.character(loops$anchor2_nearest_gene)))
all_entrez <- all_entrez[!is.na(all_entrez) & all_entrez != ""]

entrez_to_symbol <- tryCatch({
  mapping <- AnnotationDbi::select(org.Mm.eg.db,
                                   keys = all_entrez,
                                   columns = "SYMBOL",
                                   keytype = "ENTREZID")
  # Deduplicate (some Entrez map to multiple symbols)
  mapping <- mapping %>%
    dplyr::filter(!is.na(SYMBOL)) %>%
    dplyr::distinct(ENTREZID, .keep_all = TRUE)
  setNames(mapping$SYMBOL, mapping$ENTREZID)
}, error = function(e) {
  stop("Failed to map Entrez IDs to symbols: ", e$message)
})

cat(sprintf("  Mapped %d / %d Entrez IDs to symbols (%.1f%%)\n",
            length(entrez_to_symbol), length(all_entrez),
            100 * length(entrez_to_symbol) / length(all_entrez)))

# =============================================================================
# RE-COMPUTE COORDINATED CHANGES (from mc_dmr + hmc_dmr, for independence)
# =============================================================================

cat("\n--- Computing coordinated methylation changes ---\n")

# All genes with mC DMR data (the background universe)
# Deduplicate by gene symbol (keep first occurrence) to avoid many-to-many joins
mc_all <- mc_dmr %>%
  dplyr::select(gene, mc_diff = mod_difference, mc_q = dmr_qvalue,
                mc_sig = significant, mc_direction = direction) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

hmc_all <- hmc_dmr %>%
  dplyr::select(gene, hmc_diff = mod_difference, hmc_q = dmr_qvalue,
                hmc_sig = significant, hmc_direction = direction) %>%
  dplyr::distinct(gene, .keep_all = TRUE)

# Merge mC and hmC for all genes (inner join: genes tested in both)
gene_methylation <- dplyr::inner_join(mc_all, hmc_all, by = "gene")

# coordinated: signs match the dominant pattern (COORD_MC_SIGN / COORD_HMC_SIGN),
#   any significance
# coordinated_sig: coordinated and mC significant
# is_mc_dominant: mC significant, change in the COORD_MC_SIGN direction
gene_methylation <- gene_methylation %>%
  dplyr::mutate(
    coordinated = (sign(mc_diff) == COORD_MC_SIGN & sign(hmc_diff) == COORD_HMC_SIGN),
    coordinated_sig = (mc_sig & coordinated),
    is_mc_dominant = (mc_sig & sign(mc_diff) == COORD_MC_SIGN)
  )

# Add delta_ratio from ratio_df
gene_methylation <- gene_methylation %>%
  dplyr::left_join(
    ratio_df %>% dplyr::select(gene, delta_ratio, chromatin_state),
    by = "gene"
  )

cat(sprintf("  Total genes in methylation universe: %d\n", nrow(gene_methylation)))
cat(sprintf("  Coordinated (%s signs, any significance): %d (%.1f%%)\n",
            COORD_ARROW_LABEL, sum(gene_methylation$coordinated),
            100 * mean(gene_methylation$coordinated)))
cat(sprintf("  Coordinated + mC significant: %d\n", sum(gene_methylation$coordinated_sig)))
cat(sprintf("  mC significant %s (is_mc_dominant): %d\n",
            MC_DOMINANT_WORD, sum(gene_methylation$is_mc_dominant)))

# =============================================================================
# BUILD GREAT-STYLE GENE REGULATORY DOMAINS
# =============================================================================

cat("\n--- Building GREAT-style regulatory domains ---\n")

gene_domains_info <- build_gene_regulatory_domains()
cat(sprintf("  Built regulatory domains for %d genes\n", nrow(gene_domains_info)))
cat(sprintf("  Parameters: %dkb upstream, %dkb downstream, %dkb max extension\n",
            GREAT_UPSTREAM / 1000, GREAT_DOWNSTREAM / 1000, GREAT_MAX_EXTENSION / 1000))

# Convert to GRanges
gene_domains_gr <- GRanges(
  seqnames = gene_domains_info$chr,
  ranges = IRanges(start = gene_domains_info$reg_start, end = gene_domains_info$reg_end),
  entrez_id = gene_domains_info$entrez_id
)

# Map Entrez to Symbol for the domain genes
domain_entrez_ids <- unique(gene_domains_info$entrez_id)
domain_mapping <- tryCatch({
  m <- AnnotationDbi::select(org.Mm.eg.db,
                             keys = domain_entrez_ids,
                             columns = "SYMBOL",
                             keytype = "ENTREZID")
  m %>% dplyr::filter(!is.na(SYMBOL)) %>% dplyr::distinct(ENTREZID, .keep_all = TRUE)
}, error = function(e) {
  stop("Failed domain Entrez->Symbol mapping: ", e$message)
})
domain_entrez_to_symbol <- setNames(domain_mapping$SYMBOL, domain_mapping$ENTREZID)

# =============================================================================
# ASSOCIATE ANCHORS TO GENES
# =============================================================================

cat("\n--- Associating loop anchors to genes ---\n")

# Build anchor GRanges from loops (both anchors)
anchor1_gr <- GRanges(
  seqnames = loops$anchor1_chr,
  ranges = IRanges(start = loops$anchor1_start, end = loops$anchor1_end),
  anchor_id = paste0(loops$loop_id, "_A1"),
  loop_direction = loops$direction,
  loop_distance = loops$loop_distance,
  anchor_type = loops$anchor1_type,
  loop_logFC = loops$logFC
)

anchor2_gr <- GRanges(
  seqnames = loops$anchor2_chr,
  ranges = IRanges(start = loops$anchor2_start, end = loops$anchor2_end),
  anchor_id = paste0(loops$loop_id, "_A2"),
  loop_direction = loops$direction,
  loop_distance = loops$loop_distance,
  anchor_type = loops$anchor2_type,
  loop_logFC = loops$logFC
)

all_anchors_gr <- c(anchor1_gr, anchor2_gr)
cat(sprintf("  Total anchors: %d (%d loops x 2)\n", length(all_anchors_gr), nrow(loops)))

# GREAT-style association
anchor_gene_assoc <- associate_anchors_to_genes(all_anchors_gr, gene_domains_gr)

# Map entrez to symbol
anchor_gene_assoc$symbol <- domain_entrez_to_symbol[anchor_gene_assoc$entrez_id]
anchor_gene_assoc <- anchor_gene_assoc %>% dplyr::filter(!is.na(symbol))

cat(sprintf("  Anchor-gene associations (GREAT): %d\n", nrow(anchor_gene_assoc)))
cat(sprintf("  Unique genes at anchors: %d\n", length(unique(anchor_gene_assoc$symbol))))

# Nearest-gene (secondary) approach
nearest_genes_entrez <- unique(c(as.character(loops$anchor1_nearest_gene),
                                 as.character(loops$anchor2_nearest_gene)))
nearest_genes_entrez <- nearest_genes_entrez[!is.na(nearest_genes_entrez) & nearest_genes_entrez != ""]
nearest_genes_symbol <- entrez_to_symbol[nearest_genes_entrez]
nearest_genes_symbol <- unique(nearest_genes_symbol[!is.na(nearest_genes_symbol)])
cat(sprintf("  Unique genes (nearest-gene): %d\n", length(nearest_genes_symbol)))

# Deduplicated gene sets for Fisher's tests
great_anchor_genes <- unique(anchor_gene_assoc$symbol)
# Restrict to genes in methylation universe
great_anchor_genes_in_universe <- intersect(great_anchor_genes, gene_methylation$gene)
nearest_anchor_genes_in_universe <- intersect(nearest_genes_symbol, gene_methylation$gene)
cat(sprintf("  GREAT anchor genes in DMR universe: %d\n", length(great_anchor_genes_in_universe)))
cat(sprintf("  Nearest anchor genes in DMR universe: %d\n", length(nearest_anchor_genes_in_universe)))

# Save anchor-gene mapping table
anchor_gene_export <- anchor_gene_assoc %>%
  dplyr::select(anchor_id, anchor_chr, anchor_start, anchor_end,
                entrez_id, symbol, loop_direction, loop_distance, anchor_type)
write.table(anchor_gene_export,
            file.path(TABLES_DIR, "anchor_gene_associations_great.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: anchor_gene_associations_great.tsv\n")

# =============================================================================
# 27a: COORDINATED GENE ENRICHMENT AT LOOP ANCHORS
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("27a: COORDINATED GENE ENRICHMENT AT LOOP ANCHORS\n")
cat("================================================================================\n\n")

run_coordinated_enrichment <- function(anchor_genes, method_label, gene_meth) {
  # Mark which genes are at anchors
  gene_meth$at_anchor <- gene_meth$gene %in% anchor_genes

  # 2x2 Fisher's: coordinated x anchor
  a <- sum(gene_meth$at_anchor & gene_meth$coordinated)
  b <- sum(!gene_meth$at_anchor & gene_meth$coordinated)
  c <- sum(gene_meth$at_anchor & !gene_meth$coordinated)
  d <- sum(!gene_meth$at_anchor & !gene_meth$coordinated)

  fisher_mat <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE,
                       dimnames = list(c("Coordinated", "Not_coordinated"),
                                       c("Anchor", "Non-anchor")))
  fisher_res <- fisher.test(fisher_mat)

  cat(sprintf("  %s: Fisher's OR = %.2f, %s\n",
              method_label, fisher_res$estimate, fmt_p(fisher_res$p.value)))
  cat(sprintf("    Contingency: a=%d, b=%d, c=%d, d=%d\n", a, b, c, d))
  cat(sprintf("    %% coordinated at anchors: %.1f%%, background: %.1f%%\n",
              100 * a / (a + c), 100 * b / (b + d)))

  list(
    method = method_label,
    n_anchor = sum(gene_meth$at_anchor),
    n_coordinated_anchor = a,
    pct_coordinated_anchor = 100 * a / (a + c),
    pct_coordinated_background = 100 * b / (b + d),
    odds_ratio = fisher_res$estimate,
    p_value = fisher_res$p.value,
    ci_lower = fisher_res$conf.int[1],
    ci_upper = fisher_res$conf.int[2]
  )
}

# Run for both methods
res_great <- run_coordinated_enrichment(great_anchor_genes_in_universe, "GREAT-style", gene_methylation)
res_nearest <- run_coordinated_enrichment(nearest_anchor_genes_in_universe, "Nearest-gene", gene_methylation)

# Export table
enrichment_table <- dplyr::bind_rows(
  as.data.frame(res_great, stringsAsFactors = FALSE),
  as.data.frame(res_nearest, stringsAsFactors = FALSE)
)
write.table(enrichment_table,
            file.path(TABLES_DIR, "methylation_loop_anchor_coordinated_enrichment.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: methylation_loop_anchor_coordinated_enrichment.tsv\n")

# Figure 27a: Grouped bar chart
plot_data_27a <- data.frame(
  Method = rep(c("GREAT-style", "Nearest-gene"), each = 2),
  Group = rep(c("Loop anchor genes", "Background"), 2),
  Pct_coordinated = c(res_great$pct_coordinated_anchor, res_great$pct_coordinated_background,
                      res_nearest$pct_coordinated_anchor, res_nearest$pct_coordinated_background),
  stringsAsFactors = FALSE
)
plot_data_27a$Group <- factor(plot_data_27a$Group, levels = c("Loop anchor genes", "Background"))

p_27a <- ggplot(plot_data_27a, aes(x = Method, y = Pct_coordinated, fill = Group)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c("Loop anchor genes" = "#4575b4", "Background" = "grey70")) +
  labs(
    title = sprintf("Coordinated %s Sign Pattern at Early Loop Anchors", COORD_ARROW_LABEL),
    subtitle = sprintf("GREAT: OR=%.2f, %s | Nearest: OR=%.2f, %s",
                       res_great$odds_ratio, fmt_p(res_great$p_value),
                       res_nearest$odds_ratio, fmt_p(res_nearest$p_value)),
    x = "Association method", y = "% genes with coordinated signs (any significance)",
    fill = NULL
  ) +
  theme_biomodal() +
  theme(legend.position = "top")

save_multiformat_ggplot(p_27a, file.path(SECTION_DIR, "27a_coordinated_enrichment_at_loop_anchors"),
                        width = 8, height = 6)

# =============================================================================
# 27b: STRATIFICATION BY LOOP DIRECTION
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("27b: STRATIFICATION BY LOOP DIRECTION\n")
cat("================================================================================\n\n")

# Build direction-specific gene sets (GREAT-style)
lost_anchor_assoc <- anchor_gene_assoc %>%
  dplyr::filter(loop_direction == "down_in_mutant")
gained_anchor_assoc <- anchor_gene_assoc %>%
  dplyr::filter(loop_direction == "up_in_mutant")

lost_genes <- unique(lost_anchor_assoc$symbol)
gained_genes <- unique(gained_anchor_assoc$symbol)

lost_genes_in_universe <- intersect(lost_genes, gene_methylation$gene)
gained_genes_in_universe <- intersect(gained_genes, gene_methylation$gene)

cat(sprintf("  Lost-loop anchor genes in universe: %d\n", length(lost_genes_in_universe)))
cat(sprintf("  Gained-loop anchor genes in universe: %d\n", length(gained_genes_in_universe)))

# 27b test 1: Fisher's — significant mC change in the dominant direction
# (is_mc_dominant) at lost vs gained vs neither. A gene at both lost and gained
# anchors counts in both groups.
gene_methylation$at_lost <- gene_methylation$gene %in% lost_genes_in_universe
gene_methylation$at_gained <- gene_methylation$gene %in% gained_genes_in_universe
gene_methylation$at_neither <- !gene_methylation$at_lost & !gene_methylation$at_gained
cat(sprintf("  Genes at both lost and gained anchors: %d\n",
            sum(gene_methylation$at_lost & gene_methylation$at_gained)))

# Rates of is_mc_dominant
mcdom_lost <- sum(gene_methylation$at_lost & gene_methylation$is_mc_dominant)
not_mcdom_lost <- sum(gene_methylation$at_lost & !gene_methylation$is_mc_dominant)
mcdom_gained <- sum(gene_methylation$at_gained & gene_methylation$is_mc_dominant)
not_mcdom_gained <- sum(gene_methylation$at_gained & !gene_methylation$is_mc_dominant)
mcdom_bg <- sum(gene_methylation$at_neither & gene_methylation$is_mc_dominant)
not_mcdom_bg <- sum(gene_methylation$at_neither & !gene_methylation$is_mc_dominant)

pct_mcdom_lost <- 100 * mcdom_lost / (mcdom_lost + not_mcdom_lost)
pct_mcdom_gained <- 100 * mcdom_gained / (mcdom_gained + not_mcdom_gained)
pct_mcdom_bg <- 100 * mcdom_bg / (mcdom_bg + not_mcdom_bg)

# Fisher: lost vs background
fisher_lost_bg <- fisher.test(matrix(c(mcdom_lost, mcdom_bg, not_mcdom_lost, not_mcdom_bg), nrow = 2))
# Fisher: gained vs background
fisher_gained_bg <- fisher.test(matrix(c(mcdom_gained, mcdom_bg, not_mcdom_gained, not_mcdom_bg), nrow = 2))
# Fisher: lost vs gained
fisher_lost_gained <- fisher.test(matrix(c(mcdom_lost, mcdom_gained, not_mcdom_lost, not_mcdom_gained), nrow = 2))

cat(sprintf("  %% mC significant %s: Lost=%.1f%%, Gained=%.1f%%, Background=%.1f%%\n",
            MC_DOMINANT_WORD, pct_mcdom_lost, pct_mcdom_gained, pct_mcdom_bg))
cat(sprintf("  Lost vs BG: OR=%.2f, %s\n", fisher_lost_bg$estimate, fmt_p(fisher_lost_bg$p.value)))
cat(sprintf("  Gained vs BG: OR=%.2f, %s\n", fisher_gained_bg$estimate, fmt_p(fisher_gained_bg$p.value)))
cat(sprintf("  Lost vs Gained: OR=%.2f, %s\n", fisher_lost_gained$estimate, fmt_p(fisher_lost_gained$p.value)))

# 27b test 2: Wilcoxon on mc_diff by loop direction
mc_diff_lost <- gene_methylation$mc_diff[gene_methylation$at_lost]
mc_diff_gained <- gene_methylation$mc_diff[gene_methylation$at_gained]
mc_diff_bg <- gene_methylation$mc_diff[gene_methylation$at_neither]
wilcox_mc_lost_gained <- wilcox.test(mc_diff_lost, mc_diff_gained)
wilcox_mc_lost_bg <- wilcox.test(mc_diff_lost, mc_diff_bg)
wilcox_mc_gained_bg <- wilcox.test(mc_diff_gained, mc_diff_bg)

cat(sprintf("  mc_diff Wilcoxon (lost vs gained): %s\n", fmt_p(wilcox_mc_lost_gained$p.value)))
cat(sprintf("  mc_diff Wilcoxon (lost vs bg): %s\n", fmt_p(wilcox_mc_lost_bg$p.value)))
cat(sprintf("  mc_diff Wilcoxon (gained vs bg): %s\n", fmt_p(wilcox_mc_gained_bg$p.value)))

# 27b test 3: Wilcoxon on delta_ratio by loop direction
dr_lost <- gene_methylation$delta_ratio[gene_methylation$at_lost & !is.na(gene_methylation$delta_ratio)]
dr_gained <- gene_methylation$delta_ratio[gene_methylation$at_gained & !is.na(gene_methylation$delta_ratio)]
dr_bg <- gene_methylation$delta_ratio[gene_methylation$at_neither & !is.na(gene_methylation$delta_ratio)]
wilcox_dr_lost_gained <- wilcox.test(dr_lost, dr_gained)
wilcox_dr_lost_bg <- wilcox.test(dr_lost, dr_bg)
wilcox_dr_gained_bg <- wilcox.test(dr_gained, dr_bg)

cat(sprintf("  delta_ratio median: Lost=%.4f, Gained=%.4f, BG=%.4f\n",
            median(dr_lost), median(dr_gained), median(dr_bg)))
cat(sprintf("  delta_ratio Wilcoxon (lost vs gained): %s\n", fmt_p(wilcox_dr_lost_gained$p.value)))
cat(sprintf("  delta_ratio Wilcoxon (lost vs bg): %s\n", fmt_p(wilcox_dr_lost_bg$p.value)))
cat(sprintf("  delta_ratio Wilcoxon (gained vs bg): %s\n", fmt_p(wilcox_dr_gained_bg$p.value)))

# Export direction table
direction_table <- data.frame(
  comparison = c("Lost_vs_BG", "Gained_vs_BG", "Lost_vs_Gained"),
  pct_mc_dominant_group1 = c(pct_mcdom_lost, pct_mcdom_gained, pct_mcdom_lost),
  pct_mc_dominant_group2 = c(pct_mcdom_bg, pct_mcdom_bg, pct_mcdom_gained),
  fisher_or = c(fisher_lost_bg$estimate, fisher_gained_bg$estimate, fisher_lost_gained$estimate),
  fisher_p = c(fisher_lost_bg$p.value, fisher_gained_bg$p.value, fisher_lost_gained$p.value),
  wilcox_mc_diff_p = c(wilcox_mc_lost_bg$p.value, wilcox_mc_gained_bg$p.value,
                       wilcox_mc_lost_gained$p.value),
  wilcox_delta_ratio_p = c(wilcox_dr_lost_bg$p.value, wilcox_dr_gained_bg$p.value,
                           wilcox_dr_lost_gained$p.value),
  median_delta_ratio_group1 = c(median(dr_lost), median(dr_gained), median(dr_lost)),
  median_delta_ratio_group2 = c(median(dr_bg), median(dr_bg), median(dr_gained)),
  n_group1 = c(length(lost_genes_in_universe), length(gained_genes_in_universe), length(lost_genes_in_universe)),
  n_group2 = c(sum(gene_methylation$at_neither), sum(gene_methylation$at_neither), length(gained_genes_in_universe)),
  stringsAsFactors = FALSE
)
write.table(direction_table,
            file.path(TABLES_DIR, "methylation_direction_by_loop_direction.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: methylation_direction_by_loop_direction.tsv\n")

# Figure 27b1: Grouped bar (% is_mc_dominant at lost vs gained vs background)
plot_data_27b1 <- data.frame(
  Group = factor(c("Lost loops", "Gained loops", "Background"),
                 levels = c("Lost loops", "Gained loops", "Background")),
  Pct_mc_dominant = c(pct_mcdom_lost, pct_mcdom_gained, pct_mcdom_bg),
  N = c(length(lost_genes_in_universe), length(gained_genes_in_universe),
        sum(gene_methylation$at_neither)),
  stringsAsFactors = FALSE
)

p_27b1 <- ggplot(plot_data_27b1, aes(x = Group, y = Pct_mc_dominant, fill = Group)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("n=%d", N)), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = c("Lost loops" = "#d73027",
                               "Gained loops" = "#4575b4",
                               "Background" = "grey70")) +
  labs(
    title = sprintf("Significant mC %s Rate by Loop Direction", tools::toTitleCase(MC_DOMINANT_WORD)),
    subtitle = sprintf("Lost vs Gained: OR=%.2f, %s",
                       fisher_lost_gained$estimate, fmt_p(fisher_lost_gained$p.value)),
    x = NULL, y = sprintf("%% genes with significant mC %s", MC_DOMINANT_WORD)
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

save_multiformat_ggplot(p_27b1, file.path(SECTION_DIR, "27b_mc_direction_by_loop_direction"),
                        width = 7, height = 6)

# Figure 27b2: Violin + boxplot of mc_diff by loop direction
violin_data_mc <- data.frame(
  mc_diff = c(mc_diff_lost, mc_diff_gained, mc_diff_bg),
  Group = factor(
    c(rep("Lost loops", length(mc_diff_lost)),
      rep("Gained loops", length(mc_diff_gained)),
      rep("Background", length(mc_diff_bg))),
    levels = c("Lost loops", "Gained loops", "Background")
  ),
  stringsAsFactors = FALSE
)

p_27b2 <- ggplot(violin_data_mc, aes(x = Group, y = mc_diff, fill = Group)) +
  geom_violin(alpha = 0.5, scale = "width") +
  geom_boxplot(width = 0.15, outlier.size = 0.5, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  scale_fill_manual(values = c("Lost loops" = "#d73027",
                               "Gained loops" = "#4575b4",
                               "Background" = "grey70")) +
  labs(
    title = "mC Difference by Loop Direction",
    subtitle = sprintf("Lost vs Gained: %s | Lost vs BG: %s",
                       fmt_p(wilcox_mc_lost_gained$p.value), fmt_p(wilcox_mc_lost_bg$p.value)),
    x = NULL, y = "mC difference (mutant - control)"
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

save_multiformat_ggplot(p_27b2, file.path(SECTION_DIR, "27b_mc_diff_violin_by_loop_direction"),
                        width = 7, height = 6)

# Figure 27b3: Violin + boxplot of delta_ratio by loop direction
violin_data_dr <- data.frame(
  delta_ratio = c(dr_lost, dr_gained, dr_bg),
  Group = factor(
    c(rep("Lost loops", length(dr_lost)),
      rep("Gained loops", length(dr_gained)),
      rep("Background", length(dr_bg))),
    levels = c("Lost loops", "Gained loops", "Background")
  ),
  stringsAsFactors = FALSE
)

p_27b3 <- ggplot(violin_data_dr, aes(x = Group, y = delta_ratio, fill = Group)) +
  geom_violin(alpha = 0.5, scale = "width") +
  geom_boxplot(width = 0.15, outlier.size = 0.5, alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  scale_fill_manual(values = c("Lost loops" = "#d73027",
                               "Gained loops" = "#4575b4",
                               "Background" = "grey70")) +
  labs(
    title = "Delta Demethylation Ratio by Loop Direction",
    subtitle = sprintf("Lost vs Gained: %s | Median: Lost=%.4f, Gained=%.4f, BG=%.4f",
                       fmt_p(wilcox_dr_lost_gained$p.value),
                       median(dr_lost), median(dr_gained), median(dr_bg)),
    x = NULL, y = "delta_ratio (mutant - control 5hmC/(5mC+5hmC))"
  ) +
  theme_biomodal() +
  theme(legend.position = "none")

save_multiformat_ggplot(p_27b3, file.path(SECTION_DIR, "27b_delta_ratio_violin_by_loop_direction"),
                        width = 7, height = 6)

# =============================================================================
# 27d: LOGISTIC REGRESSION
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("27d: LOGISTIC REGRESSION\n")
cat("================================================================================\n\n")

# Build modeling data: anchor-gene pairs from GREAT-style mapping
# Need: is_mc_dominant, loop_direction, loop_distance, anchor_type, distance_to_tss
model_df <- anchor_gene_assoc %>%
  dplyr::filter(!is.na(symbol)) %>%
  dplyr::inner_join(gene_methylation %>% dplyr::select(gene, is_mc_dominant, mc_diff, delta_ratio),
                    by = c("symbol" = "gene")) %>%
  dplyr::mutate(
    loop_dir_binary = ifelse(loop_direction == "down_in_mutant", "Lost", "Gained"),
    log_loop_distance = log10(pmax(loop_distance, 1))
  )

# Compute distance to TSS for each anchor-gene pair
# Use gene_domains_info which has TSS positions. The join is by symbol; the
# stopifnot below stops the run if a symbol has more than one TSS row.
n_pairs_before_tss <- nrow(model_df)
model_df <- model_df %>%
  dplyr::left_join(
    gene_domains_info %>%
      dplyr::mutate(symbol = domain_entrez_to_symbol[entrez_id]) %>%
      dplyr::filter(!is.na(symbol)) %>%
      dplyr::select(symbol, tss),
    by = c("symbol")
  ) %>%
  dplyr::mutate(
    anchor_midpoint = (anchor_start + anchor_end) / 2,
    distance_to_tss = abs(anchor_midpoint - tss),
    log_dist_tss = log10(distance_to_tss + 1)
  )
stopifnot("TSS join duplicated anchor-gene pairs (a symbol has more than one TSS row)" =
            nrow(model_df) == n_pairs_before_tss)

# anchor_type: empty/NA values become "Other". The factor levels are
# CHROMATIN_STATE_ORDER plus "Other", so "Other" anchors stay in the models as
# their own level. Any value outside these levels stops the run.
cat("  anchor_type values before the factor step:\n")
print(table(model_df$anchor_type, useNA = "ifany"))
model_df$anchor_type[is.na(model_df$anchor_type) | model_df$anchor_type == ""] <- "Other"
ANCHOR_TYPE_LEVELS <- c(CHROMATIN_STATE_ORDER, "Other")
unknown_types <- setdiff(unique(model_df$anchor_type), ANCHOR_TYPE_LEVELS)
if (length(unknown_types) > 0) {
  stop("anchor_type values not in CHROMATIN_STATE_ORDER or 'Other': ",
       paste(unknown_types, collapse = ", "))
}
model_df$anchor_type <- factor(model_df$anchor_type, levels = ANCHOR_TYPE_LEVELS)
model_df$anchor_type <- droplevels(model_df$anchor_type)

# Remove rows with missing outcome
model_df <- model_df %>% dplyr::filter(!is.na(is_mc_dominant))

cat(sprintf("  Modeling data: %d anchor-gene pairs\n", nrow(model_df)))
cat(sprintf("  mC significant %s: %d (%.1f%%)\n", MC_DOMINANT_WORD,
            sum(model_df$is_mc_dominant), 100 * mean(model_df$is_mc_dominant)))

# Logistic model: is_mc_dominant ~ loop direction + distance features + anchor_type
logistic_fit <- glm(is_mc_dominant ~ loop_dir_binary + log_loop_distance + anchor_type + log_dist_tss,
                    family = binomial, data = model_df)
cat(sprintf("  Logistic model used %d of %d pairs\n", nobs(logistic_fit), nrow(model_df)))

logistic_summary <- summary(logistic_fit)
cat("\n  Logistic regression coefficients:\n")
print(round(logistic_summary$coefficients, 4))

# Extract ORs with 95% CI
or_df <- data.frame(
  term = names(coef(logistic_fit)),
  estimate = coef(logistic_fit),
  or = exp(coef(logistic_fit)),
  or_lower = exp(confint.default(logistic_fit)[, 1]),
  or_upper = exp(confint.default(logistic_fit)[, 2]),
  p_value = logistic_summary$coefficients[, 4],
  stringsAsFactors = FALSE,
  row.names = NULL
)

write.table(or_df,
            file.path(TABLES_DIR, "logistic_regression_methylation_loop.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: logistic_regression_methylation_loop.tsv\n")

# Figure 27d1: Forest plot of ORs
or_plot_df <- or_df %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::mutate(
    term_clean = gsub("loop_dir_binary", "Loop: ", term),
    term_clean = gsub("log_loop_distance", "log10(loop distance)", term_clean),
    term_clean = gsub("log_dist_tss", "log10(dist to TSS)", term_clean),
    term_clean = gsub("anchor_type", "Anchor: ", term_clean),
    sig_label = ifelse(p_value < 0.001, "***",
                       ifelse(p_value < 0.01, "**",
                              ifelse(p_value < 0.05, "*", "ns")))
  )

p_27d1 <- ggplot(or_plot_df, aes(x = or, y = reorder(term_clean, or))) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = or_lower, xmax = or_upper), width = 0.2, linewidth = 0.8) +
  geom_point(size = 3, color = "#4575b4") +
  geom_text(aes(label = sprintf("%.2f %s", or, sig_label)),
            hjust = -0.15, size = 3) +
  scale_x_log10() +
  labs(
    title = sprintf("Logistic Regression: Significant mC %s at Early Loop Anchor Genes",
                    tools::toTitleCase(MC_DOMINANT_WORD)),
    subtitle = sprintf("Model: is_mc_dominant ~ loop_direction + log(loop_dist) + anchor_type + log(dist_TSS)\nAIC = %.1f, %d anchor-gene pairs",
                       AIC(logistic_fit), nobs(logistic_fit)),
    x = "Odds Ratio (log scale)", y = NULL
  ) +
  theme_biomodal() +
  theme(axis.text.y = element_text(size = 9))

save_multiformat_ggplot(p_27d1, file.path(SECTION_DIR, "27d_logistic_regression_forest_plot"),
                        width = 10, height = 7)

# Linear model: delta_ratio ~ same predictors
model_dr <- model_df %>% dplyr::filter(!is.na(delta_ratio))

linear_fit <- lm(delta_ratio ~ loop_dir_binary + log_loop_distance + anchor_type + log_dist_tss,
                 data = model_dr)
cat(sprintf("  Linear model used %d of %d pairs\n", nobs(linear_fit), nrow(model_dr)))

linear_summary <- summary(linear_fit)
cat("\n  Linear model (delta_ratio) summary:\n")
cat(sprintf("  R-squared: %.4f, Adj R-squared: %.4f\n",
            linear_summary$r.squared, linear_summary$adj.r.squared))
f_stat <- linear_summary$fstatistic
f_p <- pf(f_stat[1], f_stat[2], f_stat[3], lower.tail = FALSE)
cat(sprintf("  F-statistic: %.2f, %s\n", f_stat[1], fmt_p(f_p)))

linear_coef_df <- data.frame(
  term = rownames(linear_summary$coefficients),
  estimate = linear_summary$coefficients[, 1],
  std_error = linear_summary$coefficients[, 2],
  t_value = linear_summary$coefficients[, 3],
  p_value = linear_summary$coefficients[, 4],
  stringsAsFactors = FALSE,
  row.names = NULL
)

write.table(linear_coef_df,
            file.path(TABLES_DIR, "linear_model_delta_ratio_loop.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("  Saved: linear_model_delta_ratio_loop.tsv\n")

# Figure 27d2: Linear model coefficient plot
lm_plot_df <- linear_coef_df %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::mutate(
    term_clean = gsub("loop_dir_binary", "Loop: ", term),
    term_clean = gsub("log_loop_distance", "log10(loop distance)", term_clean),
    term_clean = gsub("log_dist_tss", "log10(dist to TSS)", term_clean),
    term_clean = gsub("anchor_type", "Anchor: ", term_clean),
    ci_lower = estimate - 1.96 * std_error,
    ci_upper = estimate + 1.96 * std_error,
    sig_label = ifelse(p_value < 0.001, "***",
                       ifelse(p_value < 0.01, "**",
                              ifelse(p_value < 0.05, "*", "ns")))
  )

p_27d2 <- ggplot(lm_plot_df, aes(x = estimate, y = reorder(term_clean, estimate))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = ci_lower, xmax = ci_upper), width = 0.2, linewidth = 0.8) +
  geom_point(size = 3, color = "#d73027") +
  geom_text(aes(label = sprintf("%.4f %s", estimate, sig_label)),
            hjust = -0.15, size = 3) +
  labs(
    title = "Linear Model: Predictors of Delta Demethylation Ratio",
    subtitle = sprintf("R\u00b2 = %.4f, F = %.2f, %s",
                       linear_summary$r.squared, f_stat[1], fmt_p(f_p)),
    x = "Coefficient (effect on delta ratio)", y = NULL
  ) +
  theme_biomodal() +
  theme(axis.text.y = element_text(size = 9))

save_multiformat_ggplot(p_27d2, file.path(SECTION_DIR, "27d_linear_model_coefficients"),
                        width = 10, height = 7)

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n")
cat("================================================================================\n")
cat("SECTION 27 SUMMARY\n")
cat("================================================================================\n\n")

cat(sprintf("Input: %d differential loops, %d genes in methylation universe\n",
            nrow(loops), nrow(gene_methylation)))
cat(sprintf("GREAT-style anchor genes: %d (in universe: %d)\n",
            length(great_anchor_genes), length(great_anchor_genes_in_universe)))
cat(sprintf("Nearest-gene anchor genes: %d (in universe: %d)\n",
            length(nearest_genes_symbol), length(nearest_anchor_genes_in_universe)))
cat("\n")

cat("27a - Coordinated enrichment:\n")
cat(sprintf("  GREAT: OR=%.2f, %s\n", res_great$odds_ratio, fmt_p(res_great$p_value)))
cat(sprintf("  Nearest: OR=%.2f, %s\n", res_nearest$odds_ratio, fmt_p(res_nearest$p_value)))

cat("\n27b - Direction stratification:\n")
cat(sprintf("  Lost vs Gained mC significant %s rate: OR=%.2f, %s\n", MC_DOMINANT_WORD,
            fisher_lost_gained$estimate, fmt_p(fisher_lost_gained$p.value)))
cat(sprintf("  Delta-ratio: Lost median=%.4f, Gained median=%.4f\n",
            median(dr_lost), median(dr_gained)))

cat("\n27d - Logistic regression:\n")
cat(sprintf("  AIC: %.1f\n", AIC(logistic_fit)))
cat(sprintf("  Linear model R\u00b2: %.4f\n", linear_summary$r.squared))

cat("\n--- Output files ---\n")
cat("Figures (6 panels in ", SECTION_DIR, "):\n")
cat("  27a_coordinated_enrichment_at_loop_anchors/\n")
cat("  27b_mc_direction_by_loop_direction/\n")
cat("  27b_mc_diff_violin_by_loop_direction/\n")
cat("  27b_delta_ratio_violin_by_loop_direction/\n")
cat("  27d_logistic_regression_forest_plot/\n")
cat("  27d_linear_model_coefficients/\n")
cat("\nTables (in ", TABLES_DIR, "):\n")
cat("  anchor_gene_associations_great.tsv\n")
cat("  methylation_loop_anchor_coordinated_enrichment.tsv\n")
cat("  methylation_direction_by_loop_direction.tsv\n")
cat("  logistic_regression_methylation_loop.tsv\n")
cat("  linear_model_delta_ratio_loop.tsv\n")

cat("\n================================================================================\n")
cat("SECTION 27 COMPLETE\n")
cat("================================================================================\n\n")
