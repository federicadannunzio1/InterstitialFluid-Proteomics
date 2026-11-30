# ==============================================================================
# Script: fig2_architecture.R
# Description: Generates Figure 2: network architecture and module overview
# Input: WGCNA/code/project/ISF/dataset/{IF,SERUM}/Results/txtFile/geneInfo.txt
# Output: paper_figures/output/fig2_architecture.pdf
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(dplyr)
library(patchwork)

# ==========================================
# PATHS
# ==========================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "paper_figures", "output")

gi_IF <- read.table(
  file.path(base_dir, "code/WGCNA/code/project/ISF/dataset/IF/Results/txtFile/geneInfo.txt"),
  sep = "\t", header = TRUE, quote = "", check.names = FALSE, row.names = 1)
rownames(gi_IF) <- gsub('"', '', rownames(gi_IF))
gi_IF$fluid <- "IF"

gi_SE <- read.table(
  file.path(base_dir, "code/WGCNA/code/project/ISF/dataset/SERUM/Results/txtFile/geneInfo.txt"),
  sep = "\t", header = TRUE, quote = "", check.names = FALSE, row.names = 1)
rownames(gi_SE) <- gsub('"', '', rownames(gi_SE))
gi_SE$fluid <- "SERUM"

# ==========================================
# MODULE COLOUR PALETTE
# Use actual module names as colours
# ==========================================
module_levels <- c("turquoise", "blue", "brown", "yellow", "green", "grey")
module_cols   <- c(
  turquoise = "#009E73",
  blue      = "#0072B2",
  brown     = "#8B4513",
  yellow    = "#F0E442",
  green     = "#56B4E9",
  grey      = "#AAAAAA"
)

# ==========================================
# PANEL A: kME violin plot per fluid × module
# kME = own-module MM for each protein
# ==========================================

# Extract own-module MM for each protein
get_own_mm <- function(gi) {
  sapply(rownames(gi), function(p) {
    mod <- gi[p, "moduleColor"]
    mm_col <- paste0("MM.", mod)
    if (mm_col %in% colnames(gi)) as.numeric(gi[p, mm_col]) else NA_real_
  })
}

gi_IF$kME  <- get_own_mm(gi_IF)
gi_SE$kME  <- get_own_mm(gi_SE)

# Combine, exclude grey
df_kme <- rbind(
  gi_IF[gi_IF$moduleColor != "grey", c("moduleColor", "kME", "fluid")],
  gi_SE[gi_SE$moduleColor != "grey", c("moduleColor", "kME", "fluid")]
)
df_kme$moduleColor <- factor(df_kme$moduleColor, levels = module_levels)
df_kme$fluid       <- factor(df_kme$fluid, levels = c("IF", "SERUM"))

p_kme <- ggplot(df_kme, aes(x = moduleColor, y = kME, fill = fluid)) +
  geom_violin(position = position_dodge(0.8), alpha = 0.7, scale = "width",
              trim = FALSE) +
  geom_boxplot(position = position_dodge(0.8), width = 0.12,
               outlier.size = 0.8, alpha = 0.9, color = "black") +
  geom_hline(yintercept = 0.8, linetype = "dashed", color = "#E53935",
             linewidth = 0.5) +
  geom_hline(yintercept = 0.7, linetype = "dotted", color = "#F0A500",
             linewidth = 0.5) +
  scale_fill_manual(values = c("IF" = "#66C2A5", "SERUM" = "#FC8D62"), name = NULL) +
  scale_x_discrete(labels = function(x) paste0(x, "\n(", x, ")")) +
  labs(
    title    = "A — Module membership (kME) by fluid",
    subtitle = "Dashed line = MM 0.80 (IF threshold) | Dotted = MM 0.70 (SERUM threshold)",
    x        = "Module",
    y        = "Own-module kME"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title       = element_text(face = "bold", size = 10),
    plot.subtitle    = element_text(size = 8, color = "grey40"),
    legend.position  = "bottom",
    panel.grid.minor = element_blank()
  )

# ==========================================
# PANEL B: Module size stacked bar (# proteins per module per fluid)
# ==========================================
size_IF <- as.data.frame(table(gi_IF$moduleColor), stringsAsFactors = FALSE)
size_SE <- as.data.frame(table(gi_SE$moduleColor), stringsAsFactors = FALSE)
colnames(size_IF) <- colnames(size_SE) <- c("module", "n")
size_IF$fluid <- "IF"
size_SE$fluid <- "SERUM"

df_size <- rbind(size_IF, size_SE)
df_size$module <- factor(df_size$module, levels = module_levels)
df_size$fluid  <- factor(df_size$fluid, levels = c("IF", "SERUM"))

p_size <- ggplot(df_size, aes(x = fluid, y = n, fill = module)) +
  geom_bar(stat = "identity", position = "stack", color = "white", linewidth = 0.3) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5),
            size = 3, color = "white", fontface = "bold") +
  scale_fill_manual(values = module_cols, name = "Module",
                    breaks = module_levels) +
  labs(
    title = "B — Proteins per module",
    x     = NULL,
    y     = "Number of proteins"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title      = element_text(face = "bold", size = 10),
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

# ==========================================
# PANEL C: kME median comparison table as dot plot
# ==========================================
df_median <- df_kme %>%
  group_by(fluid, moduleColor) %>%
  summarise(
    median_kME = median(kME, na.rm = TRUE),
    n          = n(),
    .groups    = "drop"
  )

p_median <- ggplot(df_median,
                   aes(x = fluid, y = median_kME, color = moduleColor, group = moduleColor)) +
  geom_line(linewidth = 0.8, alpha = 0.6) +
  geom_point(aes(size = n), alpha = 0.9) +
  geom_text(aes(label = round(median_kME, 2)),
            vjust = -1, size = 2.8, show.legend = FALSE) +
  scale_color_manual(values = module_cols, name = "Module") +
  scale_size_continuous(name = "N proteins", range = c(3, 8)) +
  geom_hline(yintercept = c(0.7, 0.8), linetype = "dashed",
             color = "grey60", linewidth = 0.4) +
  scale_y_continuous(limits = c(0.3, 1.0)) +
  labs(
    title = "C — Median kME per module: IF vs SERUM",
    x     = NULL,
    y     = "Median kME"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title      = element_text(face = "bold", size = 10),
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

# ==========================================
# COMBINE AND SAVE
# ==========================================
combined <- (p_kme | p_size | p_median) +
  plot_annotation(
    title    = "Figure 2 — Co-expression network architecture: IF vs Serum",
    subtitle = "Grey module excluded from kME panels",
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "grey40")
    )
  )

ggsave(file.path(dirOut, "fig2_architecture.pdf"),
       combined, width = 15, height = 5.5)
message("Saved: fig2_architecture.pdf")
