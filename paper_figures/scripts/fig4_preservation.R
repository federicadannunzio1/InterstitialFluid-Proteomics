# ==============================================================================
# Script: fig4_preservation.R
# Description: Generates Figure 4: cross-fluid module preservation
# Input: WGCNA/module_preservation/res/module_preservation_plots/preservation_IF_ref.txt
# Output: paper_figures/output/fig4_preservation.pdf
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(patchwork)

# ==========================================
# PATHS
# ==========================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "paper_figures", "output")

pres_file <- file.path(base_dir,
  "code/WGCNA/module_preservation/res/module_preservation_plots/preservation_IF_ref.txt")

# ==========================================
# LOAD
# ==========================================
df <- read.delim(pres_file, check.names = FALSE)
# columns: module, module_size, Zsummary, medianRank, reference, test, preservation

# ==========================================
# MODULE COLOURS
# ==========================================
module_cols <- c(
  turquoise = "#009E73",
  blue      = "#0072B2",
  brown     = "#8B4513",
  yellow    = "#E6C229",
  green     = "#56B4E9",
  grey      = "#AAAAAA"
)

df$module <- factor(df$module,
                    levels = c("turquoise", "blue", "brown", "yellow", "green"))
df$fill   <- module_cols[as.character(df$module)]

df$preservation_label <- factor(df$preservation,
                                levels = c("not preserved",
                                           "moderately preserved",
                                           "strongly preserved"))

# ==========================================
# PANEL A: Zsummary bar chart
# ==========================================
p_bar <- ggplot(df, aes(x = reorder(module, Zsummary), y = Zsummary,
                         fill = module)) +
  geom_col(width = 0.6, color = "white", linewidth = 0.3) +
  geom_text(aes(label = round(Zsummary, 2)),
            hjust = -0.15, size = 3.5, fontface = "bold") +
  geom_hline(yintercept = 2,  linetype = "dashed",
             color = "#F0A500", linewidth = 0.8) +
  geom_hline(yintercept = 10, linetype = "dashed",
             color = "#E53935", linewidth = 0.8) +
  annotate("text", x = 0.6, y = 2.3,  label = "Z = 2 (not preserved)",
           hjust = 0, size = 3, color = "#F0A500") +
  annotate("text", x = 0.6, y = 10.3, label = "Z = 10 (strongly preserved)",
           hjust = 0, size = 3, color = "#E53935") +
  scale_fill_manual(values = module_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  coord_flip() +
  labs(
    title    = "A — Module preservation: IF (reference) → SERUM (test)",
    subtitle = "Z-summary statistic from 200 permutations",
    x        = NULL,
    y        = "Z-summary"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 11),
    plot.subtitle   = element_text(size = 9, color = "grey40"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank()
  )

# ==========================================
# PANEL B: Zsummary vs module size (classic WGCNA plot style)
# ==========================================
p_scatter <- ggplot(df, aes(x = module_size, y = Zsummary, color = module)) +
  geom_hline(yintercept = c(2, 10), linetype = "dashed",
             color = c("#F0A500", "#E53935"), linewidth = 0.8) +
  geom_point(size = 5, alpha = 0.9) +
  geom_text(aes(label = module), vjust = -1, size = 3.2,
            fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = module_cols, guide = "none") +
  scale_y_continuous(limits = c(0, max(df$Zsummary) * 1.2)) +
  annotate("text", x = max(df$module_size) * 0.95, y = 2.5,
           label = "Not preserved (Z < 2)",
           hjust = 1, size = 3, color = "#F0A500") +
  annotate("text", x = max(df$module_size) * 0.95, y = 10.5,
           label = "Strongly preserved (Z > 10)",
           hjust = 1, size = 3, color = "#E53935") +
  labs(
    title    = "B — Preservation vs module size",
    x        = "Module size (# proteins)",
    y        = "Z-summary"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )

# ==========================================
# COMBINE AND SAVE
# ==========================================
combined <- p_bar + p_scatter +
  plot_annotation(
    title    = "Figure 4 — IF turquoise module is NOT preserved in serum",
    subtitle = paste0("IF turquoise: Z-summary = ",
                      round(df$Zsummary[df$module == "turquoise"], 2),
                      " → not preserved (threshold Z \u2265 2)"),
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10, color = "grey30")
    )
  )

ggsave(file.path(dirOut, "fig4_preservation.pdf"),
       combined, width = 12, height = 5.5)
message("Saved: fig4_preservation.pdf")
