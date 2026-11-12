# viz_sections/section_08g_gsea_mc_hmc.R
# Section 08g: GSEA on methylation-ranked gene lists + custom epigenetic gene sets
#
# Part A: Ranks ALL genes by continuous methylation metrics (no threshold), then
#   tests whether GO BP terms and KEGG pathways cluster at the extremes.
#   Three rankings: mC mod_difference, hmC mod_difference, coordinated (hmc - mc).
#
# Part B: Ranks ALL genes by RNA-seq log2FC, then tests whether three custom
#   epigenetic gene sets (mc_hypo, hmc_hyper, coord_dominant) cluster at
#   the expression extremes.
#
# Run from project root:
#   Rscript viz_sections/section_08g_gsea_mc_hmc.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(enrichplot)
  library(patchwork)
  library(readxl)
})

cat("================================================================================\n")
cat("SECTION 08g: GSEA — METHYLATION-RANKED GENE LISTS + CUSTOM EPIGENETIC SETS\n")
cat("  Part A: mC / hmC / coordinated rankings → gseGO(BP) + gseKEGG\n")
cat("  Part B: RNA-seq ranking → custom epigenetic gene sets\n")
cat("================================================================================\n\n")

SEC08G_DIR <- file.path(OUTPUT_DIR, "08g_gsea_mc_hmc")
dir.create(SEC08G_DIR, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, name, w = 12, h = 10) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC08G_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

# =============================================================================
# PART A: METHYLATION-RANKED GSEA (PATHWAY DISCOVERY)
# =============================================================================

cat("================================================================================\n")
cat("PART A: METHYLATION-RANKED GSEA\n")
cat("================================================================================\n\n")

# --- Build ranked lists ---

build_ranked_list <- function(genes, values, label) {
  valid <- !is.na(genes) & !is.na(values) & genes != ""
  g <- genes[valid]
  v <- values[valid]

  entrez <- bitr(g, fromType = "SYMBOL", toType = "ENTREZID",
                 OrgDb = org.Mm.eg.db)

  merged <- data.frame(SYMBOL = g, value = v, stringsAsFactors = FALSE)
  merged <- merge(merged, entrez, by = "SYMBOL")

  merged <- merged[order(-abs(merged$value)), ]
  merged <- merged[!duplicated(merged$ENTREZID), ]

  ranked <- setNames(merged$value, merged$ENTREZID)
  ranked <- sort(ranked, decreasing = TRUE)

  cat(sprintf("  %s: %d genes ranked (range: %.4f to %.4f)\n",
              label, length(ranked),
              max(ranked), min(ranked)))
  ranked
}

cat("--- Building ranked gene lists ---\n\n")

rank_mc <- build_ranked_list(
  mc_dmr$gene, mc_dmr$mod_difference,
  "mC mod_difference (all genes)"
)

rank_hmc <- build_ranked_list(
  hmc_dmr$gene, hmc_dmr$mod_difference,
  "hmC mod_difference (all genes)"
)

cat("  Building coordinated ranking (hmc_diff - mc_diff)...\n")
both_marks <- dplyr::inner_join(
  mc_dmr %>% dplyr::select(gene, mc_diff = mod_difference),
  hmc_dmr %>% dplyr::select(gene, hmc_diff = mod_difference),
  by = "gene"
) %>%
  dplyr::mutate(coord_score = hmc_diff - mc_diff)
cat(sprintf("  Genes with both mC and hmC data: %d\n", nrow(both_marks)))

rank_coord <- build_ranked_list(
  both_marks$gene, both_marks$coord_score,
  "Coordinated hmc-mc (all genes)"
)

# --- GSEA wrappers ---

run_gsea_go <- function(ranked_list, label) {
  cat(sprintf("\n--- GSEA GO BP: %s ---\n", label))

  gsea_result <- gseGO(
    geneList     = ranked_list,
    OrgDb        = org.Mm.eg.db,
    ont          = "BP",
    minGSSize    = 15,
    maxGSSize    = 500,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    verbose      = FALSE,
    seed         = TRUE
  )

  n_sig <- sum(gsea_result@result$p.adjust < 0.05)
  n_pos <- sum(gsea_result@result$p.adjust < 0.05 & gsea_result@result$NES > 0)
  n_neg <- sum(gsea_result@result$p.adjust < 0.05 & gsea_result@result$NES < 0)

  cat(sprintf("  Significant terms (q < 0.05): %d (positive NES: %d, negative: %d)\n",
              n_sig, n_pos, n_neg))

  if (n_sig > 0) {
    sig_results <- gsea_result@result[gsea_result@result$p.adjust < 0.05, ]
    sig_results <- sig_results[order(-abs(sig_results$NES)), ]
    top <- head(sig_results, 25)

    cat("\n  Top terms by |NES|:\n")
    for (i in seq_len(nrow(top))) {
      r <- top[i, ]
      dir <- ifelse(r$NES > 0, "+", "-")
      cat(sprintf("    [%s] %-50s NES=%+.2f  q=%.2e  size=%d\n",
                  dir, substr(r$Description, 1, 50), r$NES, r$p.adjust, r$setSize))
    }

    neuronal_mask <- grepl("synap|neuron|axon|dendrit|nervous|brain|cerebel",
                           sig_results$Description, ignore.case = TRUE)
    n_neuronal <- sum(neuronal_mask)
    cat(sprintf("\n  Neuronal terms (q<0.05): %d / %d significant\n",
                n_neuronal, n_sig))

    if (n_neuronal > 0) {
      neur_terms <- sig_results[neuronal_mask, ]
      neur_terms <- neur_terms[order(-abs(neur_terms$NES)), ]
      cat("  Neuronal terms:\n")
      for (i in seq_len(min(15, nrow(neur_terms)))) {
        r <- neur_terms[i, ]
        dir <- ifelse(r$NES > 0, "+", "-")
        cat(sprintf("    [%s] %-50s NES=%+.2f  q=%.2e\n",
                    dir, substr(r$Description, 1, 50), r$NES, r$p.adjust))
      }
    }
  }

  list(result = gsea_result, n_sig = n_sig)
}

run_gsea_kegg <- function(ranked_list, label) {
  cat(sprintf("\n--- GSEA KEGG: %s ---\n", label))

  gsea_result <- gseKEGG(
    geneList     = ranked_list,
    organism     = "mmu",
    minGSSize    = 15,
    maxGSSize    = 500,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    verbose      = FALSE,
    seed         = TRUE
  )

  n_sig <- sum(gsea_result@result$p.adjust < 0.05)
  n_pos <- sum(gsea_result@result$p.adjust < 0.05 & gsea_result@result$NES > 0)
  n_neg <- sum(gsea_result@result$p.adjust < 0.05 & gsea_result@result$NES < 0)

  cat(sprintf("  Significant pathways (q < 0.05): %d (positive NES: %d, negative: %d)\n",
              n_sig, n_pos, n_neg))

  if (n_sig > 0) {
    sig_results <- gsea_result@result[gsea_result@result$p.adjust < 0.05, ]
    sig_results <- sig_results[order(-abs(sig_results$NES)), ]
    top <- head(sig_results, 25)

    cat("\n  Top pathways by |NES|:\n")
    for (i in seq_len(nrow(top))) {
      r <- top[i, ]
      dir <- ifelse(r$NES > 0, "+", "-")
      cat(sprintf("    [%s] %-50s NES=%+.2f  q=%.2e  size=%d\n",
                  dir, substr(r$Description, 1, 50), r$NES, r$p.adjust, r$setSize))
    }
  }

  list(result = gsea_result, n_sig = n_sig)
}

# --- Run all Part A GSEA ---

cat("\n--- Running GSEA (Part A: 3 rankings x {GO BP, KEGG}) ---\n")

gsea_mc_go    <- run_gsea_go(rank_mc, "mC mod_difference")
gsea_hmc_go   <- run_gsea_go(rank_hmc, "hmC mod_difference")
gsea_coord_go <- run_gsea_go(rank_coord, "Coordinated (hmc - mc)")

gsea_mc_kegg    <- run_gsea_kegg(rank_mc, "mC mod_difference")
gsea_hmc_kegg   <- run_gsea_kegg(rank_hmc, "hmC mod_difference")
gsea_coord_kegg <- run_gsea_kegg(rank_coord, "Coordinated (hmc - mc)")

# =============================================================================
# PART A: PLOTS
# =============================================================================

cat("\n--- Saving Part A plots ---\n")

# GO BP dotplots
go_analyses <- list(
  list(res = gsea_mc_go,    label = "mC mod_difference",    prefix = "08g_gsea_mc_go"),
  list(res = gsea_hmc_go,   label = "hmC mod_difference",   prefix = "08g_gsea_hmc_go"),
  list(res = gsea_coord_go, label = "Coordinated (hmc-mc)", prefix = "08g_gsea_coord_go")
)

for (a in go_analyses) {
  if (a$res$n_sig >= 3) {
    p <- dotplot(a$res$result, showCategory = 20, split = ".sign") +
      facet_grid(. ~ .sign) +
      labs(title = sprintf("GSEA GO BP: Genes ranked by %s", a$label),
           subtitle = sprintf("%d significant terms", a$res$n_sig)) +
      theme_biomodal(base_size = 10)
    save_plot(p, paste0(a$prefix, "_dotplot"), w = 14, h = 10)
  } else {
    cat(sprintf("  Skipping %s dotplot (< 3 significant terms)\n", a$prefix))
  }
}

# KEGG dotplots
kegg_analyses <- list(
  list(res = gsea_mc_kegg,    label = "mC mod_difference",    prefix = "08g_gsea_mc_kegg"),
  list(res = gsea_hmc_kegg,   label = "hmC mod_difference",   prefix = "08g_gsea_hmc_kegg"),
  list(res = gsea_coord_kegg, label = "Coordinated (hmc-mc)", prefix = "08g_gsea_coord_kegg")
)

for (a in kegg_analyses) {
  if (a$res$n_sig >= 3) {
    p <- dotplot(a$res$result, showCategory = 20, split = ".sign") +
      facet_grid(. ~ .sign) +
      labs(title = sprintf("GSEA KEGG: Genes ranked by %s", a$label),
           subtitle = sprintf("%d significant pathways", a$res$n_sig)) +
      theme_biomodal(base_size = 10)
    save_plot(p, paste0(a$prefix, "_dotplot"), w = 14, h = 10)
  } else {
    cat(sprintf("  Skipping %s dotplot (< 3 significant pathways)\n", a$prefix))
  }
}

# Running score plots for top neuronal GO term per ranking
for (a in go_analyses) {
  gsea_obj <- a$res$result

  sig_terms <- gsea_obj@result[gsea_obj@result$p.adjust < 0.05, ]
  neur_terms <- sig_terms[grepl("synap|neuron|axon|dendrit|nervous|brain|cerebel",
                                sig_terms$Description, ignore.case = TRUE), ]

  if (nrow(neur_terms) > 0) {
    top_neur_id   <- neur_terms$ID[which.max(abs(neur_terms$NES))]
    top_neur_desc <- neur_terms$Description[which.max(abs(neur_terms$NES))]

    p_running <- gseaplot2(gsea_obj, geneSetID = top_neur_id, title = top_neur_desc,
                           pvalue_table = TRUE)
    fname <- sprintf("%s_running_%s", a$prefix,
                     gsub("[^a-zA-Z0-9]", "_", substr(top_neur_desc, 1, 40)))
    save_plot(p_running, fname, w = 10, h = 7)
  }
}

# =============================================================================
# PART A: TABLES
# =============================================================================

cat("\n--- Saving Part A tables ---\n")

write.table(gsea_mc_go$result@result,
            file.path(TABLES_DIR, "08g_gsea_mc_go_bp.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("  Saved: 08g_gsea_mc_go_bp.tsv\n")

write.table(gsea_hmc_go$result@result,
            file.path(TABLES_DIR, "08g_gsea_hmc_go_bp.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("  Saved: 08g_gsea_hmc_go_bp.tsv\n")

write.table(gsea_coord_go$result@result,
            file.path(TABLES_DIR, "08g_gsea_coord_go_bp.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("  Saved: 08g_gsea_coord_go_bp.tsv\n")

write.table(gsea_mc_kegg$result@result,
            file.path(TABLES_DIR, "08g_gsea_mc_kegg.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("  Saved: 08g_gsea_mc_kegg.tsv\n")

write.table(gsea_hmc_kegg$result@result,
            file.path(TABLES_DIR, "08g_gsea_hmc_kegg.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("  Saved: 08g_gsea_hmc_kegg.tsv\n")

write.table(gsea_coord_kegg$result@result,
            file.path(TABLES_DIR, "08g_gsea_coord_kegg.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("  Saved: 08g_gsea_coord_kegg.tsv\n")

# =============================================================================
# PART B: RNA-seq RANKED GSEA WITH CUSTOM EPIGENETIC GENE SETS
# =============================================================================

cat("\n================================================================================\n")
cat("PART B: RNA-seq RANKED GSEA WITH CUSTOM EPIGENETIC GENE SETS\n")
cat("================================================================================\n\n")

# --- Load RNA-seq data ---

RNA_SEQ_FILE <- file.path(BASE_DIR, "data/BAP1_WT_KO_P12_Results_5ctrl5mut (1).xlsx")
stopifnot(file.exists(RNA_SEQ_FILE))

cat("Loading RNA-seq data...\n")
rna_all <- read_excel(RNA_SEQ_FILE) %>%
  dplyr::select(gene = ensembl_gene_id, log2FC = log2FoldChange, padj, baseMean) %>%
  dplyr::filter(!is.na(gene) & gene != "" & !is.na(log2FC))
cat(sprintf("  Loaded %d genes with non-NA log2FC\n", nrow(rna_all)))

# --- Build RNA-seq ranked list ---

cat("\nBuilding RNA-seq ranked list...\n")
rank_rnaseq <- build_ranked_list(
  rna_all$gene, rna_all$log2FC,
  "RNA-seq log2FC (all genes)"
)

# --- Define custom epigenetic gene sets ---

cat("\nDefining custom epigenetic gene sets...\n")

symbols_to_entrez <- function(symbols) {
  ids <- suppressWarnings(
    bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
  )
  unique(ids$ENTREZID)
}

mc_hypo_entrez   <- symbols_to_entrez(DIRECTION_GENE_SETS$mc_hypo)
hmc_hyper_entrez <- symbols_to_entrez(DIRECTION_GENE_SETS$hmc_hyper)
coord_dom_entrez <- symbols_to_entrez(DIRECTION_GENE_SETS$coord_dominant)

cat(sprintf("  mc_decreased:      %d symbols → %d Entrez IDs\n",
            length(DIRECTION_GENE_SETS$mc_hypo), length(mc_hypo_entrez)))
cat(sprintf("  hmc_increased:     %d symbols → %d Entrez IDs\n",
            length(DIRECTION_GENE_SETS$hmc_hyper), length(hmc_hyper_entrez)))
cat(sprintf("  coord_mc_dn_hmc_up: %d symbols → %d Entrez IDs\n",
            length(DIRECTION_GENE_SETS$coord_dominant), length(coord_dom_entrez)))

custom_term2gene <- data.frame(
  term = c(
    rep("mc_decreased", length(mc_hypo_entrez)),
    rep("hmc_increased", length(hmc_hyper_entrez)),
    rep("coord_mc_dn_hmc_up", length(coord_dom_entrez))
  ),
  gene = c(mc_hypo_entrez, hmc_hyper_entrez, coord_dom_entrez),
  stringsAsFactors = FALSE
)

custom_term2name <- data.frame(
  term = c("mc_decreased", "hmc_increased", "coord_mc_dn_hmc_up"),
  name = c("5mC decreased genes", "5hmC increased genes",
           "Coordinated (mC dn / hmC up)"),
  stringsAsFactors = FALSE
)

# --- Run GSEA with custom gene sets ---

cat("\n--- GSEA: Custom epigenetic gene sets vs RNA-seq ranking ---\n")

gsea_custom <- GSEA(
  geneList     = rank_rnaseq,
  TERM2GENE    = custom_term2gene,
  TERM2NAME    = custom_term2name,
  minGSSize    = 15,
  maxGSSize    = 5000,
  pvalueCutoff = 1.0,
  pAdjustMethod = "BH",
  verbose      = FALSE,
  seed         = TRUE
)

n_custom_sig <- sum(gsea_custom@result$p.adjust < 0.05)
cat(sprintf("  Custom gene sets tested: %d\n", nrow(gsea_custom@result)))
cat(sprintf("  Significant (q < 0.05): %d\n", n_custom_sig))

if (nrow(gsea_custom@result) > 0) {
  cat("\n  Results:\n")
  for (i in seq_len(nrow(gsea_custom@result))) {
    r <- gsea_custom@result[i, ]
    sig_flag <- ifelse(r$p.adjust < 0.05, " ***", ifelse(r$p.adjust < 0.1, " *", ""))
    cat(sprintf("    %-30s NES=%+.2f  p=%.2e  q=%.2e  size=%d%s\n",
                r$Description, r$NES, r$pvalue, r$p.adjust, r$setSize, sig_flag))
  }
}

# =============================================================================
# PART B: PLOTS
# =============================================================================

cat("\n--- Saving Part B plots ---\n")

# Running score plots for each custom set
if (nrow(gsea_custom@result) > 0) {
  for (i in seq_len(nrow(gsea_custom@result))) {
    term_id <- gsea_custom@result$ID[i]
    term_desc <- gsea_custom@result$Description[i]

    p_running <- gseaplot2(gsea_custom, geneSetID = term_id, title = term_desc,
                           pvalue_table = TRUE)
    fname <- sprintf("08g_gsea_custom_%s_running",
                     gsub("[^a-zA-Z0-9]", "_", term_id))
    save_plot(p_running, fname, w = 10, h = 7)
  }
}

# NES bar chart for all three custom sets
if (nrow(gsea_custom@result) > 0) {
  bar_data <- gsea_custom@result %>%
    dplyr::mutate(
      sig_label = dplyr::case_when(
        p.adjust < 0.001 ~ "***",
        p.adjust < 0.01  ~ "**",
        p.adjust < 0.05  ~ "*",
        p.adjust < 0.1   ~ ".",
        TRUE              ~ "ns"
      ),
      fill_color = ifelse(NES > 0, "Positive", "Negative")
    )

  p_bar <- ggplot(bar_data, aes(x = reorder(Description, NES), y = NES, fill = fill_color)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = sig_label,
                  y = NES + ifelse(NES > 0, 0.05, -0.05)),
              hjust = ifelse(bar_data$NES > 0, 0, 1),
              size = 5) +
    coord_flip() +
    scale_fill_manual(values = c("Positive" = "#D7191C", "Negative" = "#2C7BB6"),
                      guide = "none") +
    labs(title = "Custom epigenetic gene sets vs RNA-seq ranking",
         subtitle = "Positive NES = set genes tend to be upregulated",
         x = NULL, y = "Normalized Enrichment Score (NES)") +
    theme_biomodal(base_size = 12) +
    theme(plot.title = element_text(size = 13, face = "bold"))
  save_plot(p_bar, "08g_gsea_custom_nes_bar", w = 10, h = 5)
}

# =============================================================================
# PART B: TABLES
# =============================================================================

cat("\n--- Saving Part B table ---\n")

write.table(gsea_custom@result,
            file.path(TABLES_DIR, "08g_gsea_custom_epigenetic_sets.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("  Saved: 08g_gsea_custom_epigenetic_sets.tsv\n")

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n================================================================================\n")
cat("SECTION 08g SUMMARY\n")
cat("================================================================================\n\n")

cat("PART A — Methylation-ranked GSEA (pathway discovery):\n")
cat(sprintf("  mC ranking:     %d genes, GO BP: %d sig terms, KEGG: %d sig pathways\n",
            length(rank_mc), gsea_mc_go$n_sig, gsea_mc_kegg$n_sig))
cat(sprintf("  hmC ranking:    %d genes, GO BP: %d sig terms, KEGG: %d sig pathways\n",
            length(rank_hmc), gsea_hmc_go$n_sig, gsea_hmc_kegg$n_sig))
cat(sprintf("  Coord ranking:  %d genes, GO BP: %d sig terms, KEGG: %d sig pathways\n",
            length(rank_coord), gsea_coord_go$n_sig, gsea_coord_kegg$n_sig))

cat(sprintf("\nPART B — RNA-seq ranked, custom epigenetic gene sets:\n"))
cat(sprintf("  RNA-seq ranking: %d genes\n", length(rank_rnaseq)))
cat(sprintf("  Custom sets tested: %d, significant (q < 0.05): %d\n",
            nrow(gsea_custom@result), n_custom_sig))

cat("\nSection 08g complete.\n")
