# timecourse/scripts/section_96_cpg_island_cross_genotype.R
# Section 96: CpG Island Cross-Genotype Comparison
#
# Reads section 40 output tables from ctrl and mut, joins by island
# coordinates, classifies shared vs unique significance, and compares
# effect sizes between genotypes.
#
# Run from the repo root:
#   Rscript timecourse/scripts/section_96_cpg_island_cross_genotype.R cross

GENOTYPE <- commandArgs(trailingOnly = TRUE)[1]
source("timecourse/scripts/_timecourse_config.R")

stopifnot(GENOTYPE == "cross")

# =============================================================================
# SECTION 96 CONFIGURATION
# =============================================================================

cat("================================================================================\n")
cat("SECTION 96: CpG ISLAND CROSS-GENOTYPE COMPARISON\n")
cat("================================================================================\n\n")

SEC96_DIR <- file.path(OUTPUT_DIR, "96_cpg_island_cross_genotype")
dir.create(SEC96_DIR, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, name, w = 10, h = 7) {
  save_multiformat_ggplot(p,
    base_path = file.path(SEC96_DIR, name),
    width = w, height = h, dpi = 300,
    verbose = TRUE, use_subfolders = TRUE
  )
}

# =============================================================================
# LOAD SECTION 40 TABLES FROM BOTH GENOTYPES
# =============================================================================

cat("--- Loading section 40 tables ---\n\n")

ctrl_path <- file.path(TIMECOURSE_DIR, "plots/ctrl/visualizations/tables/40_cpg_island_dmr_annotated.tsv")
mut_path  <- file.path(TIMECOURSE_DIR, "plots/mut/visualizations/tables/40_cpg_island_dmr_annotated.tsv")

if (!file.exists(ctrl_path)) stop("Run section 40 for ctrl first. Not found: ", ctrl_path)
if (!file.exists(mut_path))  stop("Run section 40 for mut first. Not found: ", mut_path)

ctrl <- read.table(ctrl_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
mut  <- read.table(mut_path,  header = TRUE, sep = "\t", stringsAsFactors = FALSE)

cat(sprintf("  Control: %d islands\n", nrow(ctrl)))
cat(sprintf("  Mutant:  %d islands\n", nrow(mut)))

# =============================================================================
# JOIN BY COORDINATES
# =============================================================================

cat("\n--- Joining by island coordinates ---\n\n")

cross <- dplyr::full_join(
  ctrl %>% dplyr::rename_with(~ paste0("ctrl_", .x),
    .cols = -c(chr, start, end, nearest_gene, dist_to_tss, is_promoter)),
  mut %>% dplyr::rename_with(~ paste0("mut_", .x),
    .cols = -c(chr, start, end, nearest_gene, dist_to_tss, is_promoter)),
  by = c("chr", "start", "end"),
  suffix = c(".ctrl", ".mut")
)

# Resolve nearest_gene: prefer non-NA from either genotype
cross$nearest_gene <- dplyr::coalesce(cross$nearest_gene.ctrl, cross$nearest_gene.mut)
cross$dist_to_tss  <- dplyr::coalesce(cross$dist_to_tss.ctrl,  cross$dist_to_tss.mut)
cross$is_promoter  <- dplyr::coalesce(cross$is_promoter.ctrl,  cross$is_promoter.mut)
cross <- cross %>%
  dplyr::select(-nearest_gene.ctrl, -nearest_gene.mut,
                -dist_to_tss.ctrl, -dist_to_tss.mut,
                -is_promoter.ctrl, -is_promoter.mut)

n_both <- sum(!is.na(cross$ctrl_mc_diff) & !is.na(cross$mut_mc_diff))
n_ctrl_only <- sum(!is.na(cross$ctrl_mc_diff) & is.na(cross$mut_mc_diff))
n_mut_only  <- sum(is.na(cross$ctrl_mc_diff) & !is.na(cross$mut_mc_diff))

cat(sprintf("  %d total islands\n", nrow(cross)))
cat(sprintf("  %d in both genotypes, %d ctrl-only, %d mut-only\n",
            n_both, n_ctrl_only, n_mut_only))

# =============================================================================
# CLASSIFY
# =============================================================================

cat("\n--- Classifying shared / unique ---\n\n")

classify_cross <- function(ctrl_sig, mut_sig) {
  dplyr::case_when(
    is.na(ctrl_sig) | is.na(mut_sig) ~ "Missing",
    ctrl_sig & mut_sig   ~ "Shared",
    ctrl_sig & !mut_sig  ~ "Control-unique",
    !ctrl_sig & mut_sig  ~ "Mutant-unique",
    TRUE                 ~ "Neither"
  )
}

cross$mc_class  <- classify_cross(cross$ctrl_mc_sig, cross$mut_mc_sig)
cross$hmc_class <- classify_cross(cross$ctrl_hmc_sig, cross$mut_hmc_sig)
cross$coord_class <- classify_cross(cross$ctrl_coordinated_pattern, cross$mut_coordinated_pattern)

class_summary <- function(col, label) {
  tbl <- table(col)
  cat(sprintf("  %s:\n", label))
  for (nm in names(tbl)) {
    cat(sprintf("    %-16s %d\n", nm, tbl[[nm]]))
  }
}

class_summary(cross$mc_class, "5mC significant")
class_summary(cross$hmc_class, "5hmC significant")
class_summary(cross$coord_class, "Coordinated pattern")

# =============================================================================
# PANEL 96a: VENN DIAGRAMS
# =============================================================================

cat("\n--- Panel 96a: Venn diagrams ---\n")

in_both <- cross %>% dplyr::filter(!is.na(ctrl_mc_diff) & !is.na(mut_mc_diff))

mc_ctrl_set  <- in_both$start[in_both$ctrl_mc_sig %in% TRUE]
mc_mut_set   <- in_both$start[in_both$mut_mc_sig %in% TRUE]
hmc_ctrl_set <- in_both$start[in_both$ctrl_hmc_sig %in% TRUE]
hmc_mut_set  <- in_both$start[in_both$mut_hmc_sig %in% TRUE]
coord_ctrl_set <- in_both$start[in_both$ctrl_coordinated_pattern %in% TRUE]
coord_mut_set  <- in_both$start[in_both$mut_coordinated_pattern %in% TRUE]

make_venn <- function(ctrl_set, mut_set, title) {
  sets <- list(Control = ctrl_set, Mutant = mut_set)
  ggVennDiagram::ggVennDiagram(sets, label = "count", label_alpha = 0) +
    scale_fill_gradient(low = "#F7FBFF", high = "#2171B5", guide = "none") +
    labs(title = title) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11))
}

p_venn_mc  <- make_venn(mc_ctrl_set, mc_mut_set, "5mC significant")
p_venn_hmc <- make_venn(hmc_ctrl_set, hmc_mut_set, "5hmC significant")
p_venn_coord <- make_venn(coord_ctrl_set, coord_mut_set, "Coordinated pattern")

p96a <- p_venn_mc | p_venn_hmc | p_venn_coord
p96a <- p96a + plot_annotation(
  title = "CpG Island Overlap: Control vs Mutant Timecourse",
  subtitle = sprintf("%d islands tested in both genotypes | q < 0.05", n_both),
  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
                plot.subtitle = element_text(hjust = 0.5))
)
save_plot(p96a, "96a_venn_overlap", w = 14, h = 5)

# =============================================================================
# PANEL 96b: EFFECT SIZE SCATTER
# =============================================================================

cat("\n--- Panel 96b: effect size scatter ---\n")

scatter_data <- in_both %>%
  dplyr::filter(ctrl_mc_sig | mut_mc_sig | ctrl_hmc_sig | mut_hmc_sig)

if (nrow(scatter_data) >= 20) {
  mc_rho <- cor.test(in_both$ctrl_mc_diff, in_both$mut_mc_diff, method = "spearman",
                     use = "complete.obs")
  hmc_rho <- cor.test(in_both$ctrl_hmc_diff, in_both$mut_hmc_diff, method = "spearman",
                      use = "complete.obs")

  p_sc_mc <- ggplot(in_both, aes(x = ctrl_mc_diff * 100, y = mut_mc_diff * 100)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey40") +
    geom_point(aes(color = mc_class), alpha = 0.4, size = 1.2) +
    scale_color_manual(values = COLORS$cross_class, name = NULL) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5, size = 3.5,
             label = sprintf("\u03c1 = %.3f\nn = %d", mc_rho$estimate, nrow(in_both))) +
    labs(title = "5mC change per island",
         x = "Control change (%)", y = "Mutant change (%)") +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "bottom")

  p_sc_hmc <- ggplot(in_both, aes(x = ctrl_hmc_diff * 100, y = mut_hmc_diff * 100)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey40") +
    geom_point(aes(color = hmc_class), alpha = 0.4, size = 1.2) +
    scale_color_manual(values = COLORS$cross_class, name = NULL) +
    annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.5, size = 3.5,
             label = sprintf("\u03c1 = %.3f\nn = %d", hmc_rho$estimate, nrow(in_both))) +
    labs(title = "5hmC change per island",
         x = "Control change (%)", y = "Mutant change (%)") +
    theme_biomodal(base_size = 10) +
    theme(legend.position = "bottom")

  p96b <- p_sc_mc + p_sc_hmc +
    plot_annotation(
      title = "CpG Island Effect Sizes: Control vs Mutant",
      subtitle = "P12 to P60 change per island. Diagonal = equal change in both genotypes.",
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
                    plot.subtitle = element_text(hjust = 0.5))
    )
  save_plot(p96b, "96b_effect_scatter", w = 14, h = 6)

  cat(sprintf("  mC: rho = %.3f | hmC: rho = %.3f\n", mc_rho$estimate, hmc_rho$estimate))
} else {
  cat("  Too few islands for scatter plot\n")
}

# =============================================================================
# PANEL 96c: SUMMARY BAR
# =============================================================================

cat("\n--- Panel 96c: summary bar ---\n")

bar_data <- data.frame(
  category = rep(c("5mC sig", "5hmC sig", "Coordinated"), each = 4),
  class = rep(c("Shared", "Control-unique", "Mutant-unique", "Neither"), 3),
  stringsAsFactors = FALSE
)

count_class <- function(col, cls) sum(col == cls, na.rm = TRUE)
bar_data$count <- c(
  count_class(cross$mc_class, "Shared"), count_class(cross$mc_class, "Control-unique"),
  count_class(cross$mc_class, "Mutant-unique"), count_class(cross$mc_class, "Neither"),
  count_class(cross$hmc_class, "Shared"), count_class(cross$hmc_class, "Control-unique"),
  count_class(cross$hmc_class, "Mutant-unique"), count_class(cross$hmc_class, "Neither"),
  count_class(cross$coord_class, "Shared"), count_class(cross$coord_class, "Control-unique"),
  count_class(cross$coord_class, "Mutant-unique"), count_class(cross$coord_class, "Neither")
)

bar_data$class <- factor(bar_data$class,
  levels = c("Shared", "Control-unique", "Mutant-unique", "Neither"))
bar_data <- bar_data %>% dplyr::filter(class != "Neither")

p96c <- ggplot(bar_data, aes(x = category, y = count, fill = class)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = formatC(count, big.mark = ",")),
            position = position_dodge(0.8), vjust = -0.3, size = 3.2) +
  scale_fill_manual(values = c("Shared" = "#7F7F7F",
                               "Control-unique" = "#2166AC",
                               "Mutant-unique" = "#B2182B"),
                    name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "CpG Island Cross-Genotype Classification",
    subtitle = sprintf("%d islands in both genotypes | q < 0.05", n_both),
    x = NULL, y = "Islands"
  ) +
  theme_biomodal() +
  theme(legend.position = "bottom")

save_plot(p96c, "96c_summary_bar", w = 10, h = 6)

# =============================================================================
# OUTPUT TABLE
# =============================================================================

cat("\n--- Writing output table ---\n")

write.table(cross,
            file.path(TABLES_DIR, "96_cpg_island_cross_genotype.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("  96_cpg_island_cross_genotype.tsv: %d rows\n", nrow(cross)))

# =============================================================================
# SUMMARY
# =============================================================================

cat("\n================================================================================\n")
cat("SECTION 96 COMPLETE\n")
cat("================================================================================\n\n")
cat(sprintf("  Islands in both genotypes: %d\n", n_both))
for (cat_name in c("mc_class", "hmc_class", "coord_class")) {
  tbl <- table(cross[[cat_name]])
  shared <- tbl[["Shared"]]
  cat(sprintf("  %s — Shared: %d, Ctrl-unique: %d, Mut-unique: %d\n",
              cat_name,
              tbl[["Shared"]],
              if ("Control-unique" %in% names(tbl)) tbl[["Control-unique"]] else 0,
              if ("Mutant-unique" %in% names(tbl)) tbl[["Mutant-unique"]] else 0))
}
cat(sprintf("\n  Output: %s\n", SEC96_DIR))
cat("================================================================================\n")
