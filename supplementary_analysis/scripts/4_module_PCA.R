# ==============================================================================
# Script: 4_module_PCA.R
# Description: PCA on WGCNA module proteins, variance explained and group separation (Fig S2D)
# Input: data/matrix/*_joint.txt, data/traits/Traits_*.txt, WGCNA geneInfo.txt files
# Output: supplementary_analysis/output/4_module_PCA/fig4_module_PCA.pdf, fig4_PCA_variance_table.txt
# ==============================================================================

rm(list = ls())

library(ggplot2)
library(patchwork)

# ==============================================================================
# PATHS
# ==============================================================================

base_dir <- "~/Documents/projects/ISF/ISF_fede"
wgcna_base <- file.path(base_dir, "code", "WGCNA", "code", "project", "ISF", "dataset")
out_dir <- file.path(base_dir, "code", "supplementary_analysis", "output", "4_module_PCA")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

datasets <- c("IF", "SERUM")

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================

load_dataset <- function(dataset) {

  # Expression matrix (proteins in rows, samples in columns)
  mat_file <- file.path(base_dir, "data", "matrix",
                        paste0(dataset, "_joint.txt"))
  mat <- read.table(mat_file, header = TRUE, sep = "\t",
                    row.names = 1, check.names = FALSE, quote = "\"")

  # Transpose: samples in rows, proteins in columns
  mat_t <- as.data.frame(t(mat))

  # Traits
  traits_file <- file.path(base_dir, "data", "traits",
                           paste0("Traits_", dataset, ".txt"))
  traits <- read.table(traits_file, header = TRUE, sep = "\t",
                       check.names = FALSE)

  id_col <- colnames(traits)[1]  # "IF Plate ID " or "Serum Plate ID"
  traits[[id_col]] <- trimws(traits[[id_col]])
  rownames(traits) <- traits[[id_col]]

  # Module assignments
  gene_info_file <- file.path(wgcna_base, dataset, "Results", "txtFile", "geneInfo.txt")
  gene_info <- read.table(gene_info_file, header = TRUE, sep = "\t",
                          row.names = 1, check.names = FALSE, quote = "\"")

  # Align samples between matrix and traits
  common_samples <- intersect(rownames(mat_t), rownames(traits))
  mat_t <- mat_t[common_samples, ]
  traits <- traits[common_samples, ]

  list(expr = mat_t, traits = traits, gene_info = gene_info)
}

data_list <- lapply(setNames(datasets, datasets), load_dataset)

# ==============================================================================
# 2. PCA PER MODULE
# ==============================================================================

run_module_pca <- function(expr, gene_info, traits, dataset) {

  modules <- unique(gene_info$moduleColor)
  modules <- modules[modules != "grey"]

  results <- list()

  for (mod in modules) {

    proteins <- rownames(gene_info)[gene_info$moduleColor == mod]
    proteins_in_matrix <- intersect(proteins, colnames(expr))

    if (length(proteins_in_matrix) < 3) next

    # Subset and run PCA
    mat_sub <- expr[, proteins_in_matrix]

    # Ensure numeric
    mat_sub <- as.data.frame(lapply(mat_sub, as.numeric))
    rownames(mat_sub) <- rownames(expr)

    # Impute NAs with column median (minimal impact on PCA)
    for (j in seq_len(ncol(mat_sub))) {
      nas <- is.na(mat_sub[[j]])
      if (any(nas)) mat_sub[[j]][nas] <- median(mat_sub[[j]], na.rm = TRUE)
    }

    # Remove zero-variance columns
    var_ok <- apply(mat_sub, 2, var, na.rm = TRUE) > 0
    mat_sub <- mat_sub[, var_ok, drop = FALSE]

    if (ncol(mat_sub) < 3) next

    pca <- prcomp(mat_sub, scale. = TRUE, center = TRUE)

    # Variance explained
    var_explained <- summary(pca)$importance[2, ] * 100  # proportion -> %

    # PC scores
    scores <- as.data.frame(pca$x[, 1:min(3, ncol(pca$x))])
    scores$SampleID <- rownames(scores)
    scores$T2D <- factor(traits$T2D, levels = c(0, 1),
                         labels = c("Control", "T2D"))

    # Wilcoxon test: PC1 vs T2D
    wt <- wilcox.test(PC1 ~ T2D, data = scores)

    results[[mod]] <- list(
      dataset    = dataset,
      module     = mod,
      n_proteins = ncol(mat_sub),
      var_PC1    = var_explained[1],
      var_PC2    = var_explained[2],
      wilcox_p   = wt$p.value,
      scores     = scores,
      pca        = pca
    )
  }

  results
}

all_results <- list()
for (ds in datasets) {
  d <- data_list[[ds]]
  res <- run_module_pca(d$expr, d$gene_info, d$traits, ds)
  all_results <- c(all_results, res)
}

# ==============================================================================
# 3. SUMMARY TABLE
# ==============================================================================

summary_list <- lapply(all_results, function(r) {
  data.frame(
    Fluid      = r$dataset,
    Module     = r$module,
    N_proteins = r$n_proteins,
    Var_PC1    = round(r$var_PC1, 1),
    Var_PC2    = round(r$var_PC2, 1),
    Wilcox_p   = signif(r$wilcox_p, 3),
    stringsAsFactors = FALSE
  )
})
summary_df <- do.call(rbind, summary_list)
rownames(summary_df) <- NULL
summary_df$Var_PC1 <- as.numeric(as.character(summary_df$Var_PC1))
summary_df$Var_PC2 <- as.numeric(as.character(summary_df$Var_PC2))
summary_df$Wilcox_p <- as.numeric(as.character(summary_df$Wilcox_p))
summary_df <- summary_df[order(as.character(summary_df$Fluid),
                               -summary_df$Var_PC1), ]

cat("\n=== PCA VARIANCE SUMMARY ===\n")
print(summary_df, row.names = FALSE)

write.table(summary_df,
            file.path(out_dir, "fig4_PCA_variance_table.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ==============================================================================
# 4. FIGURES
# ==============================================================================

# Module color palette (consistent with WGCNA)
mod_colors <- c(
  turquoise = "#1B9E77", blue = "#377EB8", brown = "#A65628",
  yellow = "#FFD92F", green = "#4DAF4A"
)

# --- Panel A: PC1 vs PC2 for key modules (IF turquoise + SERUM brown) ---

make_pca_scatter <- function(result, subtitle_text) {
  scores <- result$scores
  var1 <- round(result$var_PC1, 1)
  var2 <- round(result$var_PC2, 1)
  wp <- signif(result$wilcox_p, 2)

  ggplot(scores, aes(x = PC1, y = PC2, color = T2D)) +
    geom_point(size = 2.5, alpha = 0.8) +
    stat_ellipse(level = 0.68, linetype = "dashed", linewidth = 0.5) +
    scale_color_manual(values = c("Control" = "#1E88E5", "T2D" = "#E53935")) +
    labs(
      title = paste0(result$dataset, " — ", result$module, " module"),
      subtitle = paste0(result$n_proteins, " proteins | Wilcoxon p = ", wp),
      x = paste0("PC1 (", var1, "%)"),
      y = paste0("PC2 (", var2, "%)")
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = element_blank()
    )
}

# Find key modules
find_result <- function(dataset, module) {
  idx <- which(sapply(all_results, function(r) r$dataset == dataset & r$module == module))
  if (length(idx) == 0) return(NULL)
  all_results[[idx[1]]]
}

p_if_turq <- make_pca_scatter(find_result("IF", "turquoise"), "")
p_se_brown <- make_pca_scatter(find_result("SERUM", "brown"), "")

panel_A <- p_if_turq + p_se_brown +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = list(c("A", "")))

# --- Panel B: Barplot % variance PC1 across all modules ---

summary_df$label <- paste0(summary_df$Fluid, "\n", summary_df$Module)
ord <- order(summary_df$Fluid, -as.numeric(summary_df$Var_PC1))
summary_df$label <- factor(summary_df$label, levels = summary_df$label[ord])

panel_B <- ggplot(summary_df, aes(x = reorder(label, -Var_PC1), y = Var_PC1,
                                   fill = Module)) +
  geom_col(width = 0.7, color = "grey30", linewidth = 0.3) +
  geom_text(aes(label = paste0(Var_PC1, "%")), vjust = -0.4, size = 2.8) +
  scale_fill_manual(values = mod_colors) +
  facet_wrap(~ Fluid, scales = "free_x") +
  labs(
    title = "Variance explained by PC1 per module",
    subtitle = "Higher = more coordinated protein expression within module",
    x = NULL, y = "% Variance (PC1)"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    legend.position = "none",
    strip.background = element_rect(fill = "grey90")
  )

# --- Panel C: Boxplot PC1 scores T2D vs Control for key modules ---

key_modules <- list(
  list(ds = "IF", mod = "turquoise"),
  list(ds = "IF", mod = "brown"),
  list(ds = "SERUM", mod = "brown"),
  list(ds = "SERUM", mod = "turquoise")
)

scores_combined <- do.call(rbind, lapply(key_modules, function(km) {
  r <- find_result(km$ds, km$mod)
  if (is.null(r)) return(NULL)
  s <- r$scores
  s$Fluid <- km$ds
  s$Module <- km$mod
  s$Panel_label <- paste0(km$ds, " ", km$mod)
  s$Wilcox_p <- r$wilcox_p
  s
}))

scores_combined$sig_label <- ifelse(scores_combined$Wilcox_p < 0.001, "***",
                             ifelse(scores_combined$Wilcox_p < 0.01, "**",
                             ifelse(scores_combined$Wilcox_p < 0.05, "*", "ns")))

panel_C <- ggplot(scores_combined, aes(x = T2D, y = PC1, fill = T2D)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.5) +
  facet_wrap(~ Panel_label, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Control" = "#1E88E5", "T2D" = "#E53935")) +
  labs(
    title = "PC1 scores by T2D status",
    subtitle = "PC1 captures the dominant expression pattern within each module",
    x = NULL, y = "PC1 score"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "none",
    strip.background = element_rect(fill = "grey90")
  )

# --- Combine ---

fig8 <- panel_A / panel_B / panel_C +
  plot_layout(heights = c(3, 2, 2)) +
  plot_annotation(
    title = "Module coherence assessed by PCA",
    theme = theme(plot.title = element_text(face = "bold", size = 13))
  )

ggsave(file.path(out_dir, "fig4_module_PCA.pdf"),
       fig8, width = 10, height = 12)

cat("\nFigure saved to:", file.path(out_dir, "fig4_module_PCA.pdf"), "\n")

# ==============================================================================
# 5. SESSION INFO
# ==============================================================================

sink(file.path(base_dir, "code", "supplementary_analysis", "output", "session_info", "session_info_4_PCA.txt"))
cat("ISF project — Module PCA analysis\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
print(sessionInfo())
sink()
