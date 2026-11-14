# viz_sections/section_09_gsea_mc_hmc.R
# Section 09: GSEA on methylation-ranked gene lists + custom epigenetic gene sets
#
# Part A: Ranks ALL genes by two metrics — signed -log10(pvalue) and
#   test_statistic — then tests GO BP + KEGG enrichment at the extremes.
#   Three rankings per metric: mC, hmC, coordinated.
#
# Part B: Ranks ALL genes by RNA-seq log2FC, then tests three custom
#   epigenetic gene sets (mc_hypo, hmc_hyper, coord_dominant) for
#   enrichment at the expression extremes.
#
# Run from project root:
#   Rscript viz_sections/section_09_gsea_mc_hmc.R

source("viz_sections/_shared_config.R")

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(enrichplot)
  library(patchwork)
  library(readxl)
})

cat("================================================================================\n")
cat("SECTION 09: GSEA — METHYLATION-RANKED GENE LISTS + CUSTOM EPIGENETIC SETS\n")
cat("  Part A: mC / hmC / coordinated × {signed_pval, test_stat} → gseGO + gseKEGG\n")
cat("  Part B: RNA-seq ranking → custom epigenetic gene sets\n")
cat("================================================================================\n\n")

SEC09_DIR <- file.path(OUTPUT_DIR, "09_gsea_mc_hmc")
dir.create(SEC09_DIR, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, name, w = 12, h = 10) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC09_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

# =============================================================================
# SHARED: RANKED LIST BUILDER
# =============================================================================

build_ranked_list <- function(genes, values, label) {
  valid <- !is.na(genes) & !is.na(values) & is.finite(values) & genes != ""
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

  cat(sprintf("  %s: %d genes ranked (range: %.3f to %.3f)\n",
              label, length(ranked), max(ranked), min(ranked)))
  ranked
}

# =============================================================================
# PART A: METHYLATION-RANKED GSEA (PATHWAY DISCOVERY)
# =============================================================================

cat("================================================================================\n")
cat("PART A: METHYLATION-RANKED GSEA\n")
cat("================================================================================\n\n")

# --- Build ranked lists for both metrics ---

cat("--- Building ranked gene lists ---\n\n")

# Join both marks (all genes, not just significant) for coordinated rankings
both_marks <- dplyr::inner_join(
  mc_dmr %>% dplyr::select(gene, mc_diff = mod_difference,
                           mc_pval = dmr_pvalue, mc_tstat = test_statistic),
  hmc_dmr %>% dplyr::select(gene, hmc_diff = mod_difference,
                            hmc_pval = dmr_pvalue, hmc_tstat = test_statistic),
  by = "gene"
)
cat(sprintf("  Genes with both mC and hmC data: %d\n\n", nrow(both_marks)))

# Metric 1: -log10(pvalue) * sign(mod_difference)
cat("--- Metric 1: signed -log10(pvalue) ---\n")
safe_signed_pval <- function(pval, diff) {
  p_capped <- pmax(pval, .Machine$double.xmin)
  -log10(p_capped) * sign(diff)
}

rank_mc_sp <- build_ranked_list(
  mc_dmr$gene, safe_signed_pval(mc_dmr$dmr_pvalue, mc_dmr$mod_difference),
  "mC signed_pval"
)
rank_hmc_sp <- build_ranked_list(
  hmc_dmr$gene, safe_signed_pval(hmc_dmr$dmr_pvalue, hmc_dmr$mod_difference),
  "hmC signed_pval"
)
both_marks$coord_sp <- safe_signed_pval(both_marks$hmc_pval, both_marks$hmc_diff) -
                       safe_signed_pval(both_marks$mc_pval, both_marks$mc_diff)
rank_coord_sp <- build_ranked_list(
  both_marks$gene, both_marks$coord_sp,
  "Coordinated signed_pval (hmc_sp - mc_sp)"
)

# Metric 2: test_statistic
cat("\n--- Metric 2: test_statistic ---\n")
rank_mc_ts <- build_ranked_list(
  mc_dmr$gene, mc_dmr$test_statistic,
  "mC test_statistic"
)
rank_hmc_ts <- build_ranked_list(
  hmc_dmr$gene, hmc_dmr$test_statistic,
  "hmC test_statistic"
)
both_marks$coord_ts <- both_marks$hmc_tstat - both_marks$mc_tstat
rank_coord_ts <- build_ranked_list(
  both_marks$gene, both_marks$coord_ts,
  "Coordinated test_stat (hmc_ts - mc_ts)"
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

# --- Run all Part A GSEA (6 rankings x 2 databases = 12 runs) ---

cat("\n--- Running GSEA: signed_pval metric (3 rankings x {GO BP, KEGG}) ---\n")

gsea_mc_sp_go      <- run_gsea_go(rank_mc_sp, "mC signed_pval")
gsea_hmc_sp_go     <- run_gsea_go(rank_hmc_sp, "hmC signed_pval")
gsea_coord_sp_go   <- run_gsea_go(rank_coord_sp, "Coordinated signed_pval")

gsea_mc_sp_kegg    <- run_gsea_kegg(rank_mc_sp, "mC signed_pval")
gsea_hmc_sp_kegg   <- run_gsea_kegg(rank_hmc_sp, "hmC signed_pval")
gsea_coord_sp_kegg <- run_gsea_kegg(rank_coord_sp, "Coordinated signed_pval")

cat("\n--- Running GSEA: test_statistic metric (3 rankings x {GO BP, KEGG}) ---\n")

gsea_mc_ts_go      <- run_gsea_go(rank_mc_ts, "mC test_statistic")
gsea_hmc_ts_go     <- run_gsea_go(rank_hmc_ts, "hmC test_statistic")
gsea_coord_ts_go   <- run_gsea_go(rank_coord_ts, "Coordinated test_statistic")

gsea_mc_ts_kegg    <- run_gsea_kegg(rank_mc_ts, "mC test_statistic")
gsea_hmc_ts_kegg   <- run_gsea_kegg(rank_hmc_ts, "hmC test_statistic")
gsea_coord_ts_kegg <- run_gsea_kegg(rank_coord_ts, "Coordinated test_statistic")

# =============================================================================
# PART A: PLOTS
# =============================================================================

cat("\n--- Saving Part A plots ---\n")

all_a_analyses <- list(
  list(res = gsea_mc_sp_go,      label = "mC signed_pval",       db = "GO BP",  prefix = "09_gsea_mc_sp_go"),
  list(res = gsea_hmc_sp_go,     label = "hmC signed_pval",      db = "GO BP",  prefix = "09_gsea_hmc_sp_go"),
  list(res = gsea_coord_sp_go,   label = "Coord signed_pval",    db = "GO BP",  prefix = "09_gsea_coord_sp_go"),
  list(res = gsea_mc_sp_kegg,    label = "mC signed_pval",       db = "KEGG",   prefix = "09_gsea_mc_sp_kegg"),
  list(res = gsea_hmc_sp_kegg,   label = "hmC signed_pval",      db = "KEGG",   prefix = "09_gsea_hmc_sp_kegg"),
  list(res = gsea_coord_sp_kegg, label = "Coord signed_pval",    db = "KEGG",   prefix = "09_gsea_coord_sp_kegg"),
  list(res = gsea_mc_ts_go,      label = "mC test_statistic",    db = "GO BP",  prefix = "09_gsea_mc_ts_go"),
  list(res = gsea_hmc_ts_go,     label = "hmC test_statistic",   db = "GO BP",  prefix = "09_gsea_hmc_ts_go"),
  list(res = gsea_coord_ts_go,   label = "Coord test_statistic", db = "GO BP",  prefix = "09_gsea_coord_ts_go"),
  list(res = gsea_mc_ts_kegg,    label = "mC test_statistic",    db = "KEGG",   prefix = "09_gsea_mc_ts_kegg"),
  list(res = gsea_hmc_ts_kegg,   label = "hmC test_statistic",   db = "KEGG",   prefix = "09_gsea_hmc_ts_kegg"),
  list(res = gsea_coord_ts_kegg, label = "Coord test_statistic", db = "KEGG",   prefix = "09_gsea_coord_ts_kegg")
)

# Dotplots for any analysis with >= 3 significant terms
for (a in all_a_analyses) {
  if (a$res$n_sig >= 3) {
    p <- dotplot(a$res$result, showCategory = 20, split = ".sign") +
      facet_grid(. ~ .sign) +
      labs(title = sprintf("GSEA %s: Genes ranked by %s", a$db, a$label),
           subtitle = sprintf("%d significant terms", a$res$n_sig)) +
      theme_biomodal(base_size = 10)
    save_plot(p, paste0(a$prefix, "_dotplot"), w = 14, h = 10)
  } else {
    cat(sprintf("  Skipping %s dotplot (%d significant)\n", a$prefix, a$res$n_sig))
  }
}

# Running score plots for top neuronal GO BP term per ranking
go_analyses <- list(
  list(res = gsea_mc_sp_go,    prefix = "09_gsea_mc_sp_go"),
  list(res = gsea_hmc_sp_go,   prefix = "09_gsea_hmc_sp_go"),
  list(res = gsea_coord_sp_go, prefix = "09_gsea_coord_sp_go"),
  list(res = gsea_mc_ts_go,    prefix = "09_gsea_mc_ts_go"),
  list(res = gsea_hmc_ts_go,   prefix = "09_gsea_hmc_ts_go"),
  list(res = gsea_coord_ts_go, prefix = "09_gsea_coord_ts_go")
)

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

a_tables <- list(
  list(obj = gsea_mc_sp_go,      file = "09_gsea_mc_sp_go_bp.tsv"),
  list(obj = gsea_hmc_sp_go,     file = "09_gsea_hmc_sp_go_bp.tsv"),
  list(obj = gsea_coord_sp_go,   file = "09_gsea_coord_sp_go_bp.tsv"),
  list(obj = gsea_mc_sp_kegg,    file = "09_gsea_mc_sp_kegg.tsv"),
  list(obj = gsea_hmc_sp_kegg,   file = "09_gsea_hmc_sp_kegg.tsv"),
  list(obj = gsea_coord_sp_kegg, file = "09_gsea_coord_sp_kegg.tsv"),
  list(obj = gsea_mc_ts_go,      file = "09_gsea_mc_ts_go_bp.tsv"),
  list(obj = gsea_hmc_ts_go,     file = "09_gsea_hmc_ts_go_bp.tsv"),
  list(obj = gsea_coord_ts_go,   file = "09_gsea_coord_ts_go_bp.tsv"),
  list(obj = gsea_mc_ts_kegg,    file = "09_gsea_mc_ts_kegg.tsv"),
  list(obj = gsea_hmc_ts_kegg,   file = "09_gsea_hmc_ts_kegg.tsv"),
  list(obj = gsea_coord_ts_kegg, file = "09_gsea_coord_ts_kegg.tsv")
)

for (tbl in a_tables) {
  write.table(tbl$obj$result@result,
              file.path(TABLES_DIR, tbl$file),
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat(sprintf("  Saved: %s\n", tbl$file))
}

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

cat(sprintf("  mc_decreased:       %d symbols → %d Entrez IDs\n",
            length(DIRECTION_GENE_SETS$mc_hypo), length(mc_hypo_entrez)))
cat(sprintf("  hmc_increased:      %d symbols → %d Entrez IDs\n",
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
  geneList      = rank_rnaseq,
  TERM2GENE     = custom_term2gene,
  TERM2NAME     = custom_term2name,
  minGSSize     = 15,
  maxGSSize     = 5000,
  pvalueCutoff  = 1.0,
  pAdjustMethod = "BH",
  verbose       = FALSE,
  seed          = TRUE,
  eps           = 0,
  nPermSimple   = 10000
)

n_custom_sig <- sum(gsea_custom@result$p.adjust < 0.05, na.rm = TRUE)
cat(sprintf("  Custom gene sets tested: %d\n", nrow(gsea_custom@result)))
cat(sprintf("  Significant (q < 0.05): %d\n", n_custom_sig))

if (nrow(gsea_custom@result) > 0) {
  cat("\n  Results:\n")
  for (i in seq_len(nrow(gsea_custom@result))) {
    r <- gsea_custom@result[i, ]
    if (is.na(r$p.adjust)) {
      cat(sprintf("    %-30s NES=NA  (p-value estimation failed — set too large)\n",
                  r$Description))
    } else {
      sig_flag <- ifelse(r$p.adjust < 0.05, " ***", ifelse(r$p.adjust < 0.1, " *", ""))
      cat(sprintf("    %-30s NES=%+.2f  p=%.2e  q=%.2e  size=%d%s\n",
                  r$Description, r$NES, r$pvalue, r$p.adjust, r$setSize, sig_flag))
    }
  }
}

# =============================================================================
# PART B: PLOTS
# =============================================================================

cat("\n--- Saving Part B plots ---\n")

# Running score plots for each custom set with valid results
valid_custom <- gsea_custom@result[!is.na(gsea_custom@result$NES), ]

if (nrow(valid_custom) > 0) {
  for (i in seq_len(nrow(valid_custom))) {
    term_id <- valid_custom$ID[i]
    term_desc <- valid_custom$Description[i]

    p_running <- gseaplot2(gsea_custom, geneSetID = term_id, title = term_desc,
                           pvalue_table = TRUE)
    fname <- sprintf("09_gsea_custom_%s_running",
                     gsub("[^a-zA-Z0-9]", "_", term_id))
    save_plot(p_running, fname, w = 10, h = 7)
  }
}

# NES bar chart for all custom sets with valid results
if (nrow(valid_custom) > 0) {
  bar_data <- valid_custom %>%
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
  save_plot(p_bar, "09_gsea_custom_nes_bar", w = 10, h = 5)
}

# =============================================================================
# PART B: TABLES
# =============================================================================

cat("\n--- Saving Part B table ---\n")

write.table(gsea_custom@result,
            file.path(TABLES_DIR, "09_gsea_custom_epigenetic_sets.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("  Saved: 09_gsea_custom_epigenetic_sets.tsv\n")

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n================================================================================\n")
cat("SECTION 09 SUMMARY\n")
cat("================================================================================\n\n")

cat("PART A — Methylation-ranked GSEA (pathway discovery):\n\n")
cat("  Metric: signed -log10(pvalue)\n")
cat(sprintf("    mC:     %d genes, GO BP: %d sig, KEGG: %d sig\n",
            length(rank_mc_sp), gsea_mc_sp_go$n_sig, gsea_mc_sp_kegg$n_sig))
cat(sprintf("    hmC:    %d genes, GO BP: %d sig, KEGG: %d sig\n",
            length(rank_hmc_sp), gsea_hmc_sp_go$n_sig, gsea_hmc_sp_kegg$n_sig))
cat(sprintf("    Coord:  %d genes, GO BP: %d sig, KEGG: %d sig\n",
            length(rank_coord_sp), gsea_coord_sp_go$n_sig, gsea_coord_sp_kegg$n_sig))

cat("\n  Metric: test_statistic\n")
cat(sprintf("    mC:     %d genes, GO BP: %d sig, KEGG: %d sig\n",
            length(rank_mc_ts), gsea_mc_ts_go$n_sig, gsea_mc_ts_kegg$n_sig))
cat(sprintf("    hmC:    %d genes, GO BP: %d sig, KEGG: %d sig\n",
            length(rank_hmc_ts), gsea_hmc_ts_go$n_sig, gsea_hmc_ts_kegg$n_sig))
cat(sprintf("    Coord:  %d genes, GO BP: %d sig, KEGG: %d sig\n",
            length(rank_coord_ts), gsea_coord_ts_go$n_sig, gsea_coord_ts_kegg$n_sig))

cat(sprintf("\nPART B — RNA-seq ranked, custom epigenetic gene sets:\n"))
cat(sprintf("  RNA-seq ranking: %d genes\n", length(rank_rnaseq)))
cat(sprintf("  Custom sets tested: %d, valid results: %d, significant (q < 0.05): %d\n",
            nrow(gsea_custom@result), nrow(valid_custom), n_custom_sig))

cat("\nSection 09 complete.\n")
