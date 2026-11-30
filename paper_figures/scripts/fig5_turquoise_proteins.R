# ==============================================================================
# Script: fig5_turquoise_proteins.R
# Description: Generates Figure 5: IF turquoise module protein details
# Input: WGCNA geneInfo.txt, data/matrix/IF_joint.txt, data/traits/Traits_IF.txt, DEGs
# Output: paper_figures/output/fig5a_MM_GS_scatter.pdf, fig5_turquoise_heatmap.pdf
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(patchwork)
library(dplyr)

# ==========================================
# PATHS
# ==========================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "paper_figures", "output")

# ==========================================
# LOAD WGCNA RESULTS
# ==========================================
gi <- read.table(
  file.path(base_dir, "code/WGCNA/code/project/ISF/dataset/IF/Results/txtFile/geneInfo.txt"),
  sep = "\t", header = TRUE, quote = "", check.names = FALSE, row.names = 1)
rownames(gi) <- gsub('"', '', rownames(gi))

# Turquoise module only
turq <- gi[gi$moduleColor == "turquoise", ]

# Driver proteins: MM.turquoise > 0.8 AND p.GS.T2D < 0.05
drivers <- rownames(turq)[turq$MM.turquoise > 0.8 & turq$p.GS.T2D < 0.05]
cat("Driver proteins:", paste(drivers, collapse = ", "), "\n")

# DEGs in turquoise
deg_IF   <- read.delim(
  file.path(base_dir, "code/DEGs/res/IF/DEG_res/DEG.txt"),
  row.names = 1)
degs_turq <- rownames(deg_IF)[rownames(deg_IF) %in% rownames(turq)]
cat("DEGs in turquoise:", paste(degs_turq, collapse = ", "), "\n")

# ==========================================
# PANEL A: MM.turquoise vs GS.T2D scatter
# Label: drivers (large text) + DEGs (smaller)
# ==========================================
turq$protein    <- rownames(turq)
turq$is_driver  <- rownames(turq) %in% drivers
turq$is_DEG     <- rownames(turq) %in% rownames(deg_IF)
turq$point_type <- ifelse(turq$is_driver, "Driver",
                   ifelse(turq$is_DEG, "DEG", "Other"))
turq$point_type <- factor(turq$point_type, levels = c("Driver", "DEG", "Other"))

p_scatter <- ggplot(turq, aes(x = MM.turquoise, y = GS.T2D,
                               color = point_type, size = point_type)) +
  geom_point(alpha = 0.85) +
  geom_vline(xintercept = 0.8, linetype = "dashed", color = "grey50",
             linewidth = 0.5) +
  geom_hline(yintercept = 0,   linetype = "solid",  color = "grey70",
             linewidth = 0.3) +
  geom_text_repel(
    data = subset(turq, is_driver),
    aes(label = protein),
    size = 3.5, fontface = "bold",
    box.padding = 0.4, segment.size = 0.3,
    show.legend = FALSE
  ) +
  geom_text_repel(
    data = subset(turq, is_DEG & !is_driver),
    aes(label = protein),
    size = 2.8, color = "#E53935",
    box.padding = 0.3, segment.size = 0.25,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c("Driver" = "#2C3E50", "DEG" = "#E53935", "Other" = "grey60"),
    name   = NULL
  ) +
  scale_size_manual(
    values = c("Driver" = 3.5, "DEG" = 2.5, "Other" = 1.8),
    guide  = "none"
  ) +
  annotate("text", x = 0.82, y = min(turq$GS.T2D, na.rm = TRUE) * 0.95,
           label = "MM > 0.80\n(hub threshold)", size = 2.8,
           hjust = 0, color = "grey40") +
  labs(
    title    = "A — MM vs GS for IF turquoise module proteins",
    subtitle = "Driver proteins: MM > 0.80 AND p.GS.T2D < 0.05 | Negative GS = lower in T2D",
    x        = "Module Membership (MM.turquoise)",
    y        = "Gene Significance for T2D (GS.T2D)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 11),
    plot.subtitle   = element_text(size = 8, color = "grey40"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

# ==========================================
# PANEL B: Heatmap of turquoise module
# Proteins × samples, annotated by T2D status
# ==========================================
mat_IF <- read.delim(
  file.path(base_dir, "data/matrix/IF_joint.txt"),
  check.names = FALSE, row.names = 1)

tr_IF <- read.delim(
  file.path(base_dir, "data/traits/Traits_IF.txt"),
  check.names = FALSE, row.names = 1,
  na.strings = c("NA", " ", "", "n/a", "N/A"))

# Subset to turquoise proteins × all IF samples
turq_prots <- rownames(turq)
mat_turq   <- mat_IF[intersect(turq_prots, rownames(mat_IF)), ]
samps      <- intersect(colnames(mat_turq), rownames(tr_IF))
mat_turq   <- mat_turq[, samps, drop = FALSE]

# Scale proteins (z-score across samples)
mat_z <- t(scale(t(mat_turq)))

# Sample annotation: T2D status
t2d_status <- tr_IF[samps, "T2D"]
ann_col <- data.frame(
  Group = ifelse(is.na(t2d_status), "Unknown",
                 ifelse(t2d_status == 1, "T2D", "Control")),
  row.names = samps
)

# Protein annotation: driver / DEG status
ann_row <- data.frame(
  Status = ifelse(rownames(mat_z) %in% drivers, "Driver",
           ifelse(rownames(mat_z) %in% rownames(deg_IF), "DEG", "Other")),
  row.names = rownames(mat_z)
)

ann_colors <- list(
  Group  = c("T2D" = "#E53935", "Control" = "#1E88E5", "Unknown" = "grey80"),
  Status = c("Driver" = "#2C3E50", "DEG" = "#E53935",  "Other"   = "grey80")
)

# Order samples: T2D first, then Control
samp_order <- c(
  samps[ann_col$Group == "T2D"],
  samps[ann_col$Group == "Control"],
  samps[ann_col$Group == "Unknown"]
)
mat_z_ord <- mat_z[, samp_order, drop = FALSE]
ann_col   <- ann_col[samp_order, , drop = FALSE]

pdf(file.path(dirOut, "fig5_turquoise_heatmap.pdf"), width = 13, height = 10)
pheatmap(
  mat_z_ord,
  color            = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  breaks           = seq(-3, 3, length.out = 101),
  cluster_rows     = TRUE,
  cluster_cols     = FALSE,
  annotation_col   = ann_col,
  annotation_row   = ann_row,
  annotation_colors = ann_colors,
  show_colnames    = FALSE,
  fontsize_row     = 8,
  main             = "Figure 5B — IF turquoise module: protein expression (z-score)",
  border_color     = NA
)
dev.off()

# ==========================================
# SAVE PANEL A (scatter)
# ==========================================
ggsave(file.path(dirOut, "fig5a_MM_GS_scatter.pdf"),
       p_scatter, width = 7, height = 6)
message("Saved: fig5a_MM_GS_scatter.pdf")
message("Saved: fig5_turquoise_heatmap.pdf")
