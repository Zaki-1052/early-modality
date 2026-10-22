# biomodal/downstream/scripts/viz_sections/section_08_enrichment.R
# Section 8: GO/KEGG Enrichment Analysis
# Standalone script - sources shared config for all dependencies and data

# Run from downstream/ directory
source("viz_sections/_shared_config.R")

# =============================================================================
# SECTION 8: GO/KEGG ENRICHMENT ANALYSIS
# =============================================================================

cat("================================================================================\n")
cat("SECTION 8: GO/KEGG ENRICHMENT ANALYSIS\n")
cat("================================================================================\n\n")

# Gene sets: DIRECTION_GENE_SETS from _shared_config.R (mc_hypo, mc_hyper,
# hmc_hyper, hmc_hypo, coord_dominant, coord_opposite).
# Universe per set: genes tested for that mark (mC sets: mc_dmr$gene, hmC sets:
# hmc_dmr$gene, coordinated sets: genes tested for both marks).

GO_Q_CUTOFF   <- 0.05
KEGG_Q_CUTOFF <- 0.1
SHOW_CATEGORY <- 15

SET_UNIVERSE <- c(mc_hypo = "mc", mc_hyper = "mc",
                  hmc_hyper = "hmc", hmc_hypo = "hmc",
                  coord_dominant = "both", coord_opposite = "both")
stopifnot(setequal(names(SET_UNIVERSE), names(DIRECTION_GENE_SETS)))

SET_TITLES <- c(
  mc_hypo        = "5mC decreased genes",
  mc_hyper       = "5mC increased genes",
  hmc_hyper      = "5hmC increased genes",
  hmc_hypo       = "5hmC decreased genes",
  coord_dominant = sprintf("Coordinated %s genes", COORD_ARROW_LABEL),
  coord_opposite = sprintf("Opposite-quadrant mC%s/hmC%s genes",
                           if (MC_INCREASES) "↓" else "↑",
                           if (HMC_INCREASES) "↓" else "↑")
)

#' Convert gene symbols to Entrez IDs; log how many converted
symbols_to_entrez <- function(symbols, label) {
  ids <- suppressWarnings(bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
                               OrgDb = org.Mm.eg.db))
  cat(sprintf("  %s: %d / %d symbols converted to Entrez IDs (%.1f%%)\n", label,
              length(unique(ids$SYMBOL)), length(unique(symbols)),
              100 * length(unique(ids$SYMBOL)) / length(unique(symbols))))
  unique(ids$ENTREZID)
}

universe_symbols <- list(
  mc   = unique(mc_dmr$gene),
  hmc  = unique(hmc_dmr$gene),
  both = intersect(mc_dmr$gene, hmc_dmr$gene)
)
cat("Universes (tested genes):\n")
universe_entrez <- lapply(names(universe_symbols), function(u) {
  symbols_to_entrez(universe_symbols[[u]], sprintf("universe %s", u))
})
names(universe_entrez) <- names(universe_symbols)

#' Save the full result table; plot a dotplot when any term passes the cutoff
save_enrichment <- function(res, set_name, analysis, analysis_title, universe_name) {
  write.table(res@result, file.path(TABLES_DIR, sprintf("enrichment_%s_%s.tsv", set_name, analysis)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  n_sig <- nrow(as.data.frame(res))
  cat(sprintf("    %s %s: %d terms tested, %d pass cutoff\n",
              set_name, analysis, nrow(res@result), n_sig))
  if (n_sig == 0) {
    cat(sprintf("    %s %s: no terms pass cutoff; table saved, no plot\n", set_name, analysis))
    return(invisible(NULL))
  }
  p <- dotplot(res, showCategory = SHOW_CATEGORY) +
    labs(title = sprintf("%s: %s", analysis_title, SET_TITLES[[set_name]]),
         subtitle = sprintf("n = %d genes | universe: %s-tested genes (n = %d)",
                            length(DIRECTION_GENE_SETS[[set_name]]), universe_name,
                            length(universe_symbols[[universe_name]]))) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5))
  save_multiformat_ggplot(p, file.path(OUTPUT_DIR, sprintf("08_enrichment_%s", set_name),
                                       sprintf("08_%s_%s", set_name, analysis)),
                          width = 10, height = 10)
}

#' GO BP/CC/MF + KEGG for one direction gene set; returns its Entrez IDs
run_set_enrichment <- function(set_name) {
  universe_name <- SET_UNIVERSE[[set_name]]
  cat(sprintf("\n--- %s (%s) ---\n", set_name, SET_TITLES[[set_name]]))
  gene_entrez <- symbols_to_entrez(DIRECTION_GENE_SETS[[set_name]], set_name)

  for (ont in c("BP", "CC", "MF")) {
    res <- enrichGO(gene = gene_entrez, universe = universe_entrez[[universe_name]],
                    OrgDb = org.Mm.eg.db, ont = ont, pAdjustMethod = "BH",
                    qvalueCutoff = GO_Q_CUTOFF, readable = TRUE)
    if (is.null(res)) stop(sprintf("enrichGO returned NULL for %s %s", set_name, ont))
    save_enrichment(res, set_name, paste0("go_", tolower(ont)),
                    sprintf("GO %s", ont), universe_name)
  }

  kegg <- enrichKEGG(gene = gene_entrez, universe = universe_entrez[[universe_name]],
                     organism = "mmu", pAdjustMethod = "BH", qvalueCutoff = KEGG_Q_CUTOFF)
  if (is.null(kegg)) stop(sprintf("enrichKEGG returned NULL for %s", set_name))
  save_enrichment(kegg, set_name, "kegg", "KEGG", universe_name)

  gene_entrez
}

cat("Running GO/KEGG enrichment per direction gene set...\n")
set_entrez <- lapply(names(DIRECTION_GENE_SETS), run_set_enrichment)
names(set_entrez) <- names(DIRECTION_GENE_SETS)

# -----------------------------------------------------------------------------
# compareCluster across all six sets (one universe: genes tested for both marks)
# -----------------------------------------------------------------------------
cat("\nRunning compareCluster across all direction gene sets...\n")

compare_dir <- file.path(OUTPUT_DIR, "08_enrichment_compare_sets")

cc_go_bp_sets <- compareCluster(set_entrez, fun = "enrichGO",
                                universe = universe_entrez$both,
                                OrgDb = org.Mm.eg.db, ont = "BP",
                                pAdjustMethod = "BH", qvalueCutoff = GO_Q_CUTOFF,
                                readable = TRUE)
cc_kegg_sets <- compareCluster(set_entrez, fun = "enrichKEGG",
                               universe = universe_entrez$both,
                               organism = "mmu", pAdjustMethod = "BH",
                               qvalueCutoff = KEGG_Q_CUTOFF)

for (cc_name in c("go_bp", "kegg")) {
  cc_res <- if (cc_name == "go_bp") cc_go_bp_sets else cc_kegg_sets
  if (is.null(cc_res)) stop(sprintf("compareCluster %s returned NULL", cc_name))
  write.table(cc_res@compareClusterResult,
              file.path(TABLES_DIR, sprintf("enrichment_compare_sets_%s.tsv", cc_name)),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("  compareCluster %s: %d significant rows across sets\n",
              cc_name, nrow(cc_res@compareClusterResult)))
  p_cc <- dotplot(cc_res, showCategory = 8) +
    labs(title = sprintf("%s: Direction Gene Sets Compared",
                         if (cc_name == "go_bp") "GO Biological Process" else "KEGG"),
         subtitle = sprintf("universe: genes tested for both marks (n = %d)",
                            length(universe_symbols$both))) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5),
          axis.text.x = element_text(angle = 30, hjust = 1))
  save_multiformat_ggplot(p_cc, file.path(compare_dir, sprintf("08_compare_sets_%s", cc_name)),
                          width = 14, height = 14)
}

# =============================================================================
# FIGURES 08e-08h: DELTA-RATIO DECILE ENRICHMENT
# =============================================================================
# Genes ranked by delta_ratio (ratio_mut - ratio_ctrl of 5hmC/(5mC+5hmC)) from Section 22.
# cut() with ascending breaks: D1 = lowest delta_ratio, D10 = highest delta_ratio.
# Compare top (D10) vs bottom (D1) decile pathways with compareCluster + standalone GO.

cat("\n")
cat("================================================================================\n")
cat("DELTA-RATIO DECILE ENRICHMENT (Figures 08e-08h)\n")
cat("================================================================================\n\n")

delta_ratio_path <- file.path(TABLES_DIR, "demethylation_ratio_all_genes.tsv")
stopifnot("demethylation_ratio_all_genes.tsv not found — run Section 22 first" =
            file.exists(delta_ratio_path))

delta_ratio_df <- read.table(delta_ratio_path, header = TRUE, sep = "\t",
                             stringsAsFactors = FALSE)
cat(sprintf("Loaded %d genes with delta_ratio values\n", nrow(delta_ratio_df)))

# Compute decile boundaries
decile_breaks <- quantile(delta_ratio_df$delta_ratio, probs = seq(0, 1, 0.1),
                          na.rm = TRUE)
delta_ratio_df$decile <- cut(delta_ratio_df$delta_ratio,
                             breaks = decile_breaks,
                             labels = paste0("D", 1:10),
                             include.lowest = TRUE)

top_decile_genes <- delta_ratio_df$gene[delta_ratio_df$decile == "D10"]
bottom_decile_genes <- delta_ratio_df$gene[delta_ratio_df$decile == "D1"]
stopifnot(min(delta_ratio_df$delta_ratio[delta_ratio_df$decile == "D10"]) >
            max(delta_ratio_df$delta_ratio[delta_ratio_df$decile == "D1"]))

cat(sprintf("Top decile (D10, highest delta_ratio): %d genes\n", length(top_decile_genes)))
cat(sprintf("  delta_ratio range: [%.3f, %.3f]\n",
            min(delta_ratio_df$delta_ratio[delta_ratio_df$decile == "D10"]),
            max(delta_ratio_df$delta_ratio[delta_ratio_df$decile == "D10"])))
cat(sprintf("Bottom decile (D1, lowest delta_ratio): %d genes\n", length(bottom_decile_genes)))
cat(sprintf("  delta_ratio range: [%.3f, %.3f]\n",
            min(delta_ratio_df$delta_ratio[delta_ratio_df$decile == "D1"]),
            max(delta_ratio_df$delta_ratio[delta_ratio_df$decile == "D1"])))

# Convert gene symbols to Entrez IDs for each decile
{
  top_ids <- bitr(top_decile_genes, fromType = "SYMBOL", toType = "ENTREZID",
                  OrgDb = org.Mm.eg.db)
  bottom_ids <- bitr(bottom_decile_genes, fromType = "SYMBOL", toType = "ENTREZID",
                     OrgDb = org.Mm.eg.db)

  cat(sprintf("  D10 converted: %d / %d genes\n", nrow(top_ids), length(top_decile_genes)))
  cat(sprintf("  D1 converted: %d / %d genes\n", nrow(bottom_ids), length(bottom_decile_genes)))

  # Universe: every gene with a delta_ratio value in demethylation_ratio_all_genes.tsv
  decile_universe <- symbols_to_entrez(delta_ratio_df$gene, "delta-ratio universe")

  # -------------------------------------------------------------------------
  # FIGURE 08e: compareCluster GO BP — Top vs Bottom Decile
  # -------------------------------------------------------------------------
  if (nrow(top_ids) > 10 && nrow(bottom_ids) > 10) {
    cat("\nCreating Figure 08e: compareCluster GO BP...\n")

    gene_clusters <- list(
      "D10 (highest delta_ratio)" = top_ids$ENTREZID,
      "D1 (lowest delta_ratio)" = bottom_ids$ENTREZID
    )

    cc_go_bp <- compareCluster(gene_clusters, fun = "enrichGO",
                               universe = decile_universe,
                               OrgDb = org.Mm.eg.db,
                               ont = "BP",
                               pAdjustMethod = "BH",
                               qvalueCutoff = 0.05,
                               readable = TRUE)

    if (!is.null(cc_go_bp) && nrow(cc_go_bp@compareClusterResult) > 0) {
      p_08e <- dotplot(cc_go_bp, showCategory = 10) +
        labs(title = "GO Biological Process: Delta-Ratio Decile Comparison",
             subtitle = "D10 (highest delta_ratio) vs D1 (lowest delta_ratio)") +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"),
              plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"))

      save_multiformat_ggplot(p_08e, file.path(OUTPUT_DIR, "08e_enrichment_delta_ratio_compare_go_bp"),
                              width = 12, height = 10)

      write.table(cc_go_bp@compareClusterResult,
                  file.path(TABLES_DIR, "enrichment_delta_ratio_compare_go_bp.tsv"),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      cat("  Saved GO BP compareCluster results\n")
    } else {
      cat("  No significant GO BP terms in compareCluster\n")
    }

    # -----------------------------------------------------------------------
    # FIGURE 08f: compareCluster KEGG — Top vs Bottom Decile
    # -----------------------------------------------------------------------
    cat("Creating Figure 08f: compareCluster KEGG...\n")

    cc_kegg <- compareCluster(gene_clusters, fun = "enrichKEGG",
                              universe = decile_universe,
                              organism = "mmu",
                              pAdjustMethod = "BH",
                              qvalueCutoff = 0.1)

    if (!is.null(cc_kegg) && nrow(cc_kegg@compareClusterResult) > 0) {
      p_08f <- dotplot(cc_kegg, showCategory = 10) +
        labs(title = "KEGG Pathway: Delta-Ratio Decile Comparison",
             subtitle = "D10 (highest delta_ratio) vs D1 (lowest delta_ratio)") +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"),
              plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"))

      save_multiformat_ggplot(p_08f, file.path(OUTPUT_DIR, "08f_enrichment_delta_ratio_compare_kegg"),
                              width = 12, height = 10)

      write.table(cc_kegg@compareClusterResult,
                  file.path(TABLES_DIR, "enrichment_delta_ratio_compare_kegg.tsv"),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      cat("  Saved KEGG compareCluster results\n")
    } else {
      cat("  No significant KEGG pathways in compareCluster\n")
    }

    # -----------------------------------------------------------------------
    # FIGURE 08g: Standalone GO BP — Top Decile (D10)
    # -----------------------------------------------------------------------
    cat("Creating Figure 08g: GO BP for top decile (D10)...\n")

    go_bp_top <- enrichGO(gene = top_ids$ENTREZID,
                          universe = decile_universe,
                          OrgDb = org.Mm.eg.db,
                          ont = "BP",
                          pAdjustMethod = "BH",
                          qvalueCutoff = 0.05,
                          readable = TRUE)

    if (!is.null(go_bp_top) && nrow(go_bp_top@result) > 0) {
      p_08g <- dotplot(go_bp_top, showCategory = 15) +
        labs(title = "GO Biological Process: Top Decile (D10)",
             subtitle = "Highest delta-ratio decile (largest increase in 5hmC/(5mC+5hmC))") +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"),
              plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"))

      save_multiformat_ggplot(p_08g, file.path(OUTPUT_DIR, "08g_enrichment_delta_ratio_top_decile_go_bp"),
                              width = 10, height = 10)

      write.table(go_bp_top@result,
                  file.path(TABLES_DIR, "enrichment_delta_ratio_top_decile_go_bp.tsv"),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      cat("  Saved D10 GO BP results\n")
    } else {
      cat("  No significant GO BP terms for D10\n")
    }

    # -----------------------------------------------------------------------
    # FIGURE 08h: Standalone GO BP — Bottom Decile (D1)
    # -----------------------------------------------------------------------
    cat("Creating Figure 08h: GO BP for bottom decile (D1)...\n")

    go_bp_bottom <- enrichGO(gene = bottom_ids$ENTREZID,
                             universe = decile_universe,
                             OrgDb = org.Mm.eg.db,
                             ont = "BP",
                             pAdjustMethod = "BH",
                             qvalueCutoff = 0.05,
                             readable = TRUE)

    if (!is.null(go_bp_bottom) && nrow(go_bp_bottom@result) > 0) {
      p_08h <- dotplot(go_bp_bottom, showCategory = 15) +
        labs(title = "GO Biological Process: Bottom Decile (D1)",
             subtitle = "Lowest delta-ratio decile (largest decrease in 5hmC/(5mC+5hmC))") +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"),
              plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"))

      save_multiformat_ggplot(p_08h, file.path(OUTPUT_DIR, "08h_enrichment_delta_ratio_bottom_decile_go_bp"),
                              width = 10, height = 10)

      write.table(go_bp_bottom@result,
                  file.path(TABLES_DIR, "enrichment_delta_ratio_bottom_decile_go_bp.tsv"),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      cat("  Saved D1 GO BP results\n")
    } else {
      cat("  No significant GO BP terms for D1\n")
    }

  } else {
    cat("  Not enough genes converted in one or both deciles for enrichment analysis\n")
  }
}

cat("Section 8 complete.\n\n")
