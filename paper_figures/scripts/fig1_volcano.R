# ==============================================================================
# Script: fig1_volcano.R
# Description: Generates Figure 1: volcano plots of T2D-control differences
# Input: data/matrix/*_joint.txt, data/list/*_list_*.txt
# Output: paper_figures/output/fig1_volcano.pdf
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(ggrepel)
library(patchwork)

# ==========================================
# PATHS
# ==========================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "paper_figures", "output")

path_matrix <- file.path(base_dir, "data", "matrix")
path_list   <- file.path(base_dir, "data", "list")

# ==========================================
# COLOURS
# ==========================================
col_up   <- "#E53935"   # up in T2D
col_down <- "#1E88E5"   # down in T2D
col_ns   <- "grey70"    # not significant

# ==========================================
# FUNCTION: compute full DEG table
# Returns all proteins with logFC, raw p, FDR
# ==========================================
compute_deg_all <- function(fluid) {
  fluid_tag <- ifelse(fluid == "SERUM", "serum", "IF")

  case_files <- list.files(path_list,
                           pattern = paste0(".*_", fluid_tag, "_list_case\\.txt$"),
                           full.names = TRUE)
  ctrl_files <- list.files(path_list,
                           pattern = paste0(".*_", fluid_tag, "_list_ctrl\\.txt$"),
                           full.names = TRUE)

  case_ids <- unique(trimws(unlist(lapply(case_files, readLines))))
  ctrl_ids <- unique(trimws(unlist(lapply(ctrl_files, readLines))))

  mat <- read.delim(file.path(path_matrix, paste0(fluid, "_joint.txt")),
                    check.names = FALSE, row.names = 1)
  colnames(mat) <- gsub('"', '', trimws(colnames(mat)))
  rownames(mat) <- gsub('"', '', trimws(rownames(mat)))

  case_ids <- case_ids[case_ids %in% colnames(mat)]
  ctrl_ids <- ctrl_ids[ctrl_ids %in% colnames(mat)]

  dataCase <- mat[, case_ids, drop = FALSE]
  dataCtrl <- mat[, ctrl_ids, drop = FALSE]

  N <- ncol(dataCase)
  M <- ncol(dataCtrl)

  logFC <- rowMeans(dataCase, na.rm = TRUE) - rowMeans(dataCtrl, na.rm = TRUE)

  pval <- sapply(rownames(mat), function(g) {
    xc <- as.numeric(dataCase[g, ]); xc <- xc[!is.na(xc)]
    xk <- as.numeric(dataCtrl[g, ]); xk <- xk[!is.na(xk)]
    if (length(xc) < 3 || length(xk) < 3) return(NA_real_)
    t.test(xc, xk, paired = FALSE)$p.value
  })

  fdr <- p.adjust(pval, method = "fdr")

  data.frame(
    protein      = names(logFC),
    logFC        = logFC,
    neg_log10_fdr = -log10(fdr),
    fdr          = fdr,
    sig          = !is.na(fdr) & fdr <= 0.05,
    direction    = ifelse(logFC > 0, "up_in_T2D", "down_in_T2D"),
    stringsAsFactors = FALSE
  )
}

# ==========================================
# FUNCTION: make one volcano panel
# ==========================================
make_volcano <- function(vdf, fluid_label) {
  vdf$color_group <- ifelse(!vdf$sig, "NS",
                     ifelse(vdf$logFC > 0, "Up in T2D", "Down in T2D"))
  vdf$color_group <- factor(vdf$color_group,
                            levels = c("Up in T2D", "Down in T2D", "NS"))

  # Count per group for subtitle
  n_up   <- sum(vdf$sig & vdf$logFC > 0, na.rm = TRUE)
  n_down <- sum(vdf$sig & vdf$logFC < 0, na.rm = TRUE)

  x_lim <- max(abs(vdf$logFC), na.rm = TRUE) * 1.1
  y_lim <- max(vdf$neg_log10_fdr, na.rm = TRUE) * 1.05

  ggplot(vdf, aes(x = logFC, y = neg_log10_fdr, color = color_group)) +
    geom_point(aes(size = sig), alpha = 0.7) +
    scale_size_manual(values = c("TRUE" = 2.2, "FALSE" = 1.2), guide = "none") +
    scale_color_manual(
      values = c("Up in T2D" = col_up, "Down in T2D" = col_down, "NS" = col_ns),
      name   = NULL
    ) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "black", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "solid",
               color = "grey30", linewidth = 0.3) +
    geom_text_repel(
      data        = subset(vdf, sig),
      aes(label   = protein),
      size        = 2.8,
      fontface    = "bold",
      max.overlaps = 30,
      box.padding  = 0.3,
      segment.size = 0.25,
      show.legend  = FALSE
    ) +
    scale_x_continuous(limits = c(-x_lim, x_lim)) +
    scale_y_continuous(limits = c(0, y_lim)) +
    labs(
      title    = fluid_label,
      subtitle = paste0(n_up, " up  |  ", n_down, " down  (FDR \u2264 0.05)"),
      x        = expression(log[2]~"fold change (T2D / Control)"),
      y        = expression(-log[10]~"FDR")
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title      = element_text(face = "bold", size = 12),
      plot.subtitle   = element_text(size = 9, color = "grey40"),
      legend.position = "bottom",
      panel.grid.minor = element_blank()
    )
}

# ==========================================
# COMPUTE AND PLOT
# ==========================================
message("Computing DEGs for IF...")
vdf_IF   <- compute_deg_all("IF")

message("Computing DEGs for SERUM...")
vdf_SE   <- compute_deg_all("SERUM")

p_IF   <- make_volcano(vdf_IF,   "Interstitial Fluid (IF)")
p_SE   <- make_volcano(vdf_SE,   "Serum")

combined <- p_IF + p_SE +
  plot_annotation(
    title    = "Figure 1 — Differential protein expression in T2D vs Control",
    subtitle = "Welch t-test, Benjamini-Hochberg FDR correction",
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "grey40")
    )
  )

ggsave(file.path(dirOut, "fig1_volcano.pdf"),
       combined, width = 11, height = 5.5)
message("Saved: fig1_volcano.pdf")
