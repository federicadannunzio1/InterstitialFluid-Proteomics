# ==============================================================================
# Script: fig3_module_trait_heatmap.R
# Description: Generates Figure 3: module-trait correlation heatmap (NOTE: this is the paper Figure 2C,D - module eigengene correlations)
# Input: WGCNA/code/project/ISF/dataset/{IF,SERUM}/Results/txtFile/moduleTraitCor.txt, moduleTraitPvalue.txt
# Output: paper_figures/output/fig3_module_trait_heatmap.pdf
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(pheatmap)
library(RColorBrewer)
library(grid)

# ==========================================
# PATHS
# ==========================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "paper_figures", "output")

res_IF <- file.path(base_dir, "code/WGCNA/code/project/ISF/dataset/IF/Results/txtFile")
res_SE <- file.path(base_dir, "code/WGCNA/code/project/ISF/dataset/SERUM/Results/txtFile")

# ==========================================
# LOAD
# ==========================================
cor_IF  <- read.delim(file.path(res_IF, "moduleTraitCor.txt"),
                      check.names = FALSE, row.names = 1)
pval_IF <- read.delim(file.path(res_IF, "moduleTraitPvalue.txt"),
                      check.names = FALSE, row.names = 1)

cor_SE  <- read.delim(file.path(res_SE, "moduleTraitCor.txt"),
                      check.names = FALSE, row.names = 1)
pval_SE <- read.delim(file.path(res_SE, "moduleTraitPvalue.txt"),
                      check.names = FALSE, row.names = 1)

# ==========================================
# CLEAN ROW NAMES
# Remove "ME" prefix, exclude grey
# ==========================================
clean_rows <- function(mat) {
  rownames(mat) <- gsub("^ME", "", rownames(mat))
  mat[rownames(mat) != "grey", , drop = FALSE]
}

cor_IF  <- clean_rows(cor_IF)
pval_IF <- clean_rows(pval_IF)
cor_SE  <- clean_rows(cor_SE)
pval_SE <- clean_rows(pval_SE)

# ==========================================
# SELECT TRAITS TO DISPLAY
# Focus on T2D + metabolic/lipid traits
# ==========================================
traits_focus <- c(
  "T2D",
  "BMI",
  "P-Glucose (mmol/l)",
  "HbA1c (mmol/mol)",
  "Insulin (pmol/l)",
  "sLDL chol (mmol/L)",
  "IFLDL chol (mmol/L)",
  "IF:S LDL Chol",
  "sTotal TG (mmol/L)",
  "IF:S Total TG",
  "sApoB (g/L)",
  "IFApoB (g/L)",
  "EC50 LDL aggregation",
  "sOX-LDL (U/L)",
  "CystatinC"
)

filter_traits <- function(mat, traits) {
  keep <- intersect(traits, colnames(mat))
  mat[, keep, drop = FALSE]
}

cor_IF_f  <- filter_traits(cor_IF,  traits_focus)
pval_IF_f <- filter_traits(pval_IF, traits_focus)
cor_SE_f  <- filter_traits(cor_SE,  traits_focus)
pval_SE_f <- filter_traits(pval_SE, traits_focus)

# ==========================================
# SIGNIFICANCE LABEL MATRIX
# * p <= 0.05, ** p <= 0.01, *** p <= 0.001
# ==========================================
sig_label <- function(pmat) {
  lab <- matrix("", nrow = nrow(pmat), ncol = ncol(pmat),
                dimnames = dimnames(pmat))
  lab[pmat <= 0.001] <- "***"
  lab[pmat > 0.001 & pmat <= 0.01]  <- "**"
  lab[pmat > 0.01  & pmat <= 0.05]  <- "*"
  lab
}

lab_IF <- sig_label(pval_IF_f)
lab_SE <- sig_label(pval_SE_f)

# ==========================================
# COLOUR SCALE
# ==========================================
breaks <- seq(-1, 1, length.out = 101)
colors <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)

# ==========================================
# MODULE ROW ANNOTATION (module color)
# ==========================================
module_cols_ann <- c(
  turquoise = "#009E73",
  blue      = "#0072B2",
  brown     = "#8B4513",
  yellow    = "#E6C229",
  green     = "#56B4E9"
)

make_row_ann <- function(mat) {
  df <- data.frame(Module = rownames(mat), row.names = rownames(mat))
  df
}

ann_IF <- data.frame(Module = rownames(cor_IF_f), row.names = rownames(cor_IF_f))
ann_SE <- data.frame(Module = rownames(cor_SE_f), row.names = rownames(cor_SE_f))

ann_colors <- list(
  Module = module_cols_ann[intersect(names(module_cols_ann),
                                     union(rownames(cor_IF_f), rownames(cor_SE_f)))]
)

# ==========================================
# SAVE HEATMAPS
# ==========================================
pdf(file.path(dirOut, "fig3_module_trait_heatmap.pdf"), width = 13, height = 6)

pheatmap(
  t(as.matrix(cor_IF_f)),
  color            = colors,
  breaks           = breaks,
  display_numbers  = t(lab_IF),
  number_color     = "black",
  fontsize_number  = 9,
  cluster_rows     = FALSE,
  cluster_cols     = FALSE,
  annotation_col   = ann_IF,
  annotation_colors = ann_colors,
  main             = "Figure 3A — IF: Module-trait correlations (Pearson r)",
  fontsize         = 10,
  fontsize_row     = 9,
  fontsize_col     = 9,
  angle_col        = 45,
  border_color     = "white"
)

pheatmap(
  t(as.matrix(cor_SE_f)),
  color            = colors,
  breaks           = breaks,
  display_numbers  = t(lab_SE),
  number_color     = "black",
  fontsize_number  = 9,
  cluster_rows     = FALSE,
  cluster_cols     = FALSE,
  annotation_col   = ann_SE,
  annotation_colors = ann_colors,
  main             = "Figure 3B — SERUM: Module-trait correlations (Pearson r)",
  fontsize         = 10,
  fontsize_row     = 9,
  fontsize_col     = 9,
  angle_col        = 45,
  border_color     = "white"
)

dev.off()
message("Saved: fig3_module_trait_heatmap.pdf")
