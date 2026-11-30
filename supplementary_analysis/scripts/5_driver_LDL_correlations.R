# ==============================================================================
# Script: 5_driver_LDL_correlations.R
# Description: Cross-fluid driver protein–LDL trait correlations (Fig S5)
#
# Computes Pearson correlations between IF turquoise driver proteins
# (APOM, NOTCH1, TGFBI) and 17 LDL-related clinical traits, stratified
# by T2D/Control and fluid (IF, serum).
#
# Outputs:
#   fig5a — Full correlation heatmap (all 17 traits, both fluids)
#   fig5b — Focused heatmap (3 key LDL traits only)
#   fig5c — Scatterplots for key trait–driver pairs
#   fig5d — Grouped bar plot of r values for IF:S LDL Chol
#   Table — Full correlation results (TSV)
#
# Input:  data/matrix/*_joint.txt, data/traits/Traits_*.txt
# Output: supplementary_analysis/output/5_driver_LDL_correlations/
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(RColorBrewer)

# ==============================================================================
# PATHS
# ==============================================================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dir_out  <- file.path(base_dir, "code", "supplementary_analysis", "output",
                      "5_driver_LDL_correlations")
dir.create(dir_out, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# LOAD DATA
# ==============================================================================
mat_IF <- read.delim(file.path(base_dir, "data/matrix/IF_joint.txt"),
                     check.names = FALSE, row.names = 1)
tr_IF  <- read.delim(file.path(base_dir, "data/traits/Traits_IF.txt"),
                     check.names = FALSE, row.names = 1,
                     na.strings = c("NA", " ", "", "n/a", "N/A"))

mat_SE <- read.delim(file.path(base_dir, "data/matrix/SERUM_joint.txt"),
                     check.names = FALSE, row.names = 1)
tr_SE  <- read.delim(file.path(base_dir, "data/traits/Traits_SERUM.txt"),
                     check.names = FALSE, row.names = 1,
                     na.strings = c("NA", " ", "", "n/a", "N/A"))

# ==============================================================================
# DRIVER PROTEINS & TRAITS
# ==============================================================================
drivers <- c("APOM", "NOTCH1", "TGFBI")

# All LDL-related traits (auto-detected from column names)
ldl_traits <- grep("LDL|ApoB|Chol|TG|chol|aggreg|OX",
                   colnames(tr_IF), value = TRUE, ignore.case = TRUE)
ldl_traits <- ldl_traits[ldl_traits != "T2D"]

# Subset for the focused heatmap
key_traits <- c("sLDL chol (mmol/L)", "IFLDL chol (mmol/L)", "IF:S LDL Chol")

# Display labels
trait_short <- c(
  "EC50 LDL aggregation" = "EC50 LDL aggr.",
  "LDL-PBS"              = "LDL-PBS",
  "sOX-LDL (U/L)"       = "sOX-LDL",
  "sOX LDL/LDL-C"       = "sOX-LDL/LDL-C",
  "sLDL chol (mmol/L)"   = "sLDL chol",
  "IFLDL chol (mmol/L)"  = "IFLDL chol",
  "IF:S Total Chol"      = "IF:S Total Chol",
  "IF:S LDL Chol"        = "IF:S LDL Chol",
  "IF:S non-HDL-Chol"    = "IF:S non-HDL-Chol",
  "sTotal TG (mmol/L)"   = "sTotal TG",
  "sLDL TG (mmol/L)"     = "sLDL TG",
  "IFLDL TG (mmol/L)"    = "IFLDL TG",
  "IF:S Total TG"        = "IF:S Total TG",
  "IF:S LDL TG"          = "IF:S LDL TG",
  "sApoB (g/L)"          = "sApoB",
  "IFApoB (g/L)"         = "IFApoB",
  "IF:S ApoB"            = "IF:S ApoB"
)

key_trait_labels <- c(
  "sLDL chol (mmol/L)"  = "Serum LDL chol",
  "IFLDL chol (mmol/L)" = "IF LDL chol",
  "IF:S LDL Chol"       = "IF:S LDL Chol (ratio)"
)

group_cols <- c("Control" = "#1E88E5", "T2D" = "#E53935")

# ==============================================================================
# CORRELATION FUNCTION
# ==============================================================================
compute_cor <- function(mat, tr, proteins, traits) {
  t2d_vec        <- tr$T2D
  names(t2d_vec) <- rownames(tr)
  all_samp       <- intersect(colnames(mat), rownames(tr))
  t2d_samp       <- all_samp[!is.na(t2d_vec[all_samp]) & t2d_vec[all_samp] == 1]
  ctrl_samp      <- all_samp[!is.na(t2d_vec[all_samp]) & t2d_vec[all_samp] == 0]

  results <- list()
  for (prot in proteins) {
    if (!prot %in% rownames(mat)) next
    for (tr_name in traits) {
      if (!tr_name %in% colnames(tr)) next
      for (grp_name in c("T2D", "Control")) {
        samp <- if (grp_name == "T2D") t2d_samp else ctrl_samp
        x    <- as.numeric(mat[prot, samp])
        y    <- as.numeric(tr[samp, tr_name])
        ok   <- !is.na(x) & !is.na(y)
        n_ok <- sum(ok)
        if (n_ok >= 5) {
          ct <- cor.test(x[ok], y[ok], method = "pearson")
          results[[length(results) + 1]] <- data.frame(
            protein = prot, trait = tr_name, group = grp_name,
            n = n_ok, r = ct$estimate, p = ct$p.value
          )
        } else {
          results[[length(results) + 1]] <- data.frame(
            protein = prot, trait = tr_name, group = grp_name,
            n = n_ok, r = NA_real_, p = NA_real_
          )
        }
      }
    }
  }
  do.call(rbind, results)
}

# ==============================================================================
# COMPUTE CORRELATIONS
# ==============================================================================
cor_IF <- compute_cor(mat_IF, tr_IF, drivers, ldl_traits)
cor_IF$fluid <- "IF"

cor_SE <- compute_cor(mat_SE, tr_SE, drivers, ldl_traits)
cor_SE$fluid <- "SERUM"

cor_all <- rbind(cor_IF, cor_SE)
cor_all$sig <- ifelse(is.na(cor_all$p), "",
              ifelse(cor_all$p < 0.001, "***",
              ifelse(cor_all$p < 0.01,  "**",
              ifelse(cor_all$p < 0.05,  "*", ""))))

# ==============================================================================
# SAVE CORRELATION TABLE
# ==============================================================================
cor_export <- data.frame(
  Fluid        = cor_all$fluid,
  Protein      = cor_all$protein,
  Trait        = cor_all$trait,
  Group        = cor_all$group,
  N            = cor_all$n,
  r            = round(cor_all$r, 3),
  p            = signif(cor_all$p, 3),
  Significance = cor_all$sig
)
cor_export <- cor_export[order(cor_export$Fluid, cor_export$Protein,
                               cor_export$Trait, cor_export$Group), ]

write.table(cor_export, file.path(dir_out, "table_S5_driver_LDL_correlations.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("Saved: table_S5_driver_LDL_correlations.tsv\n")

# ==============================================================================
# FIG 5A — FULL CORRELATION HEATMAP (all 17 traits)
# ==============================================================================
cor_all$label <- ifelse(is.na(cor_all$r), "",
                        paste0(sprintf("%.2f", cor_all$r),
                               ifelse(cor_all$sig != "", paste0("\n", cor_all$sig), "")))
cor_all$trait_short <- ifelse(cor_all$trait %in% names(trait_short),
                              trait_short[cor_all$trait], cor_all$trait)
cor_all$col_label <- paste0(cor_all$protein, "\n", cor_all$group)

trait_order <- c("sLDL chol", "IFLDL chol", "IF:S LDL Chol", "IF:S Total Chol",
                 "IF:S non-HDL-Chol", "sApoB", "IFApoB", "IF:S ApoB",
                 "sLDL TG", "IFLDL TG", "IF:S LDL TG", "sTotal TG", "IF:S Total TG",
                 "EC50 LDL aggr.", "LDL-PBS", "sOX-LDL", "sOX-LDL/LDL-C")
cor_all$trait_short <- factor(cor_all$trait_short, levels = rev(trait_order))

col_order <- c("APOM\nControl", "APOM\nT2D",
               "NOTCH1\nControl", "NOTCH1\nT2D",
               "TGFBI\nControl", "TGFBI\nT2D")
cor_all$col_label <- factor(cor_all$col_label, levels = col_order)

make_heatmap <- function(df, fluid_name) {
  df_f <- df[df$fluid == fluid_name, ]
  ggplot(df_f, aes(x = col_label, y = trait_short, fill = r)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = label), size = 2.5, lineheight = 0.8) +
    scale_fill_gradientn(
      colours = rev(brewer.pal(11, "RdBu")),
      limits = c(-1, 1), na.value = "grey90",
      name = "Pearson r"
    ) +
    labs(title = fluid_name, x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title        = element_text(face = "bold", size = 11, hjust = 0.5),
      axis.text.x       = element_text(size = 8, lineheight = 0.85),
      axis.text.y       = element_text(size = 8),
      panel.grid        = element_blank(),
      legend.position   = "right",
      legend.key.height = unit(1.5, "cm")
    )
}

p_heat_IF <- make_heatmap(cor_all, "IF")
p_heat_SE <- make_heatmap(cor_all, "SERUM")

p_heatmap_full <- p_heat_IF / p_heat_SE +
  plot_annotation(
    title = "Driver proteins vs LDL-related traits",
    subtitle = "Pearson r, stratified by T2D/Control | * p<0.05  ** p<0.01  *** p<0.001",
    theme = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "grey40")
    )
  )

ggsave(file.path(dir_out, "fig5a_driver_LDL_heatmap_full.pdf"),
       p_heatmap_full, width = 11, height = 14)
cat("Saved: fig5a_driver_LDL_heatmap_full.pdf\n")

# ==============================================================================
# FIG 5B — FOCUSED HEATMAP (3 key LDL traits only)
# ==============================================================================
cor_key <- cor_all[cor_all$trait %in% key_traits, ]
cor_key$trait_label <- key_trait_labels[cor_key$trait]
cor_key$trait_label <- factor(cor_key$trait_label,
                              levels = rev(c("Serum LDL chol",
                                             "IF LDL chol",
                                             "IF:S LDL Chol (ratio)")))
cor_key$fluid <- factor(cor_key$fluid, levels = c("IF", "SERUM"))

p_heatmap_key <- ggplot(cor_key, aes(x = col_label, y = trait_label, fill = r)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sig), size = 5, fontface = "bold", color = "black") +
  facet_wrap(~ fluid, ncol = 2) +
  scale_fill_gradientn(
    colours = rev(brewer.pal(11, "RdBu")),
    limits = c(-0.7, 0.7), na.value = "grey90",
    name = "Pearson r"
  ) +
  labs(
    title = "Driver proteins vs key LDL traits",
    subtitle = "* p<0.05  ** p<0.01  *** p<0.001",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title        = element_text(face = "bold", size = 13),
    plot.subtitle     = element_text(size = 9, color = "grey40"),
    strip.text        = element_text(face = "bold", size = 12),
    axis.text.x       = element_text(size = 9, lineheight = 0.85),
    axis.text.y       = element_text(size = 10),
    panel.grid        = element_blank(),
    legend.position   = "right",
    legend.key.height = unit(2, "cm"),
    legend.key.width  = unit(0.5, "cm"),
    panel.spacing     = unit(1.5, "cm")
  )

ggsave(file.path(dir_out, "fig5b_driver_LDL_heatmap_key.pdf"),
       p_heatmap_key, width = 12, height = 4.5)
cat("Saved: fig5b_driver_LDL_heatmap_key.pdf\n")

# ==============================================================================
# FIG 5C — SCATTERPLOTS (key trait–driver pairs)
# ==============================================================================
build_scatter_data <- function(mat, tr, fluid_name) {
  t2d_vec        <- tr$T2D
  names(t2d_vec) <- rownames(tr)
  all_samp       <- intersect(colnames(mat), rownames(tr))

  rows <- list()
  for (prot in drivers) {
    if (!prot %in% rownames(mat)) next
    for (tr_name in key_traits) {
      if (!tr_name %in% colnames(tr)) next
      x <- as.numeric(mat[prot, all_samp])
      y <- as.numeric(tr[all_samp, tr_name])
      g <- ifelse(t2d_vec[all_samp] == 1, "T2D", "Control")
      rows[[length(rows) + 1]] <- data.frame(
        protein = prot, trait = tr_name, fluid = fluid_name,
        expr = x, trait_val = y, group = g
      )
    }
  }
  do.call(rbind, rows)
}

scat_IF  <- build_scatter_data(mat_IF, tr_IF, "IF")
scat_SE  <- build_scatter_data(mat_SE, tr_SE, "SERUM")
scat_all <- rbind(scat_IF, scat_SE)
scat_all <- scat_all[!is.na(scat_all$expr) & !is.na(scat_all$trait_val) &
                     !is.na(scat_all$group), ]
scat_all$group <- factor(scat_all$group, levels = c("Control", "T2D"))

scat_labels <- scat_all %>%
  group_by(protein, trait, fluid, group) %>%
  summarise(
    r     = ifelse(n() >= 5, round(cor(expr, trait_val, use = "complete.obs"), 2), NA_real_),
    p     = ifelse(n() >= 5, signif(cor.test(expr, trait_val)$p.value, 2), NA_real_),
    x_pos = min(expr, na.rm = TRUE),
    y_max = max(trait_val, na.rm = TRUE),
    y_rng = diff(range(trait_val, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    label    = ifelse(!is.na(r), paste0("r=", r, " p=", p), ""),
    fontface = ifelse(!is.na(p) & p < 0.05, "bold", "plain")
  )

scat_labels <- scat_labels %>%
  group_by(protein, trait, fluid) %>%
  mutate(y_pos = y_max - (row_number() - 1) * y_rng * 0.12) %>%
  ungroup()

scat_all$trait_short    <- ifelse(scat_all$trait %in% names(trait_short),
                                  trait_short[scat_all$trait], scat_all$trait)
scat_labels$trait_short <- ifelse(scat_labels$trait %in% names(trait_short),
                                  trait_short[scat_labels$trait], scat_labels$trait)
scat_all$facet    <- paste0(scat_all$fluid, " — ", scat_all$trait_short)
scat_labels$facet <- paste0(scat_labels$fluid, " — ", scat_labels$trait_short)

for (prot in drivers) {
  df_p  <- scat_all[scat_all$protein == prot, ]
  lbl_p <- scat_labels[scat_labels$protein == prot, ]

  p <- ggplot(df_p, aes(x = expr, y = trait_val, color = group)) +
    geom_point(alpha = 0.7, size = 2) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.7, alpha = 0.12) +
    geom_text(data = lbl_p,
              aes(x = x_pos, y = y_pos, label = label, fontface = fontface),
              size = 2.8, hjust = 0, show.legend = FALSE) +
    facet_wrap(~ facet, scales = "free", ncol = 3) +
    scale_color_manual(values = group_cols, name = NULL) +
    labs(
      title = paste0(prot, " expression vs key LDL traits"),
      x     = paste0(prot, " expression (NPX)"),
      y     = "Clinical trait value"
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title       = element_text(face = "bold", size = 11),
      strip.text       = element_text(face = "bold", size = 8),
      legend.position  = "bottom",
      panel.grid.minor = element_blank()
    )

  ggsave(file.path(dir_out, paste0("fig5c_scatter_", prot, ".pdf")),
         p, width = 12, height = 5)
  cat("Saved: fig5c_scatter_", prot, ".pdf\n")
}

# ==============================================================================
# FIG 5D — BAR PLOT (IF:S LDL Chol r values)
# ==============================================================================
cor_ifsldl <- cor_all[cor_all$trait == "IF:S LDL Chol", ]

if (nrow(cor_ifsldl) > 0) {
  cor_ifsldl$driver_fluid <- paste0(cor_ifsldl$protein, "\n(", cor_ifsldl$fluid, ")")
  driver_fluid_order <- c("APOM\n(IF)", "APOM\n(SERUM)",
                          "NOTCH1\n(IF)", "NOTCH1\n(SERUM)",
                          "TGFBI\n(IF)", "TGFBI\n(SERUM)")
  cor_ifsldl$driver_fluid <- factor(cor_ifsldl$driver_fluid, levels = driver_fluid_order)
  cor_ifsldl$group        <- factor(cor_ifsldl$group, levels = c("Control", "T2D"))
  cor_ifsldl$bar_label    <- paste0("r=", sprintf("%.2f", cor_ifsldl$r),
                                    ifelse(cor_ifsldl$sig != "", cor_ifsldl$sig, ""))

  p_bar <- ggplot(cor_ifsldl, aes(x = driver_fluid, y = r, fill = group)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
    geom_text(aes(label = bar_label, vjust = ifelse(r >= 0, -0.5, 1.5)),
              position = position_dodge(width = 0.7),
              size = 3, fontface = "bold") +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    scale_fill_manual(values = group_cols, name = NULL) +
    scale_y_continuous(limits = c(-0.8, 0.8)) +
    labs(
      title = "Driver correlation with IF:S LDL Chol",
      subtitle = "Pearson r | * p<0.05  ** p<0.01  *** p<0.001",
      x = NULL, y = "Pearson r"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title         = element_text(face = "bold", size = 12),
      plot.subtitle      = element_text(size = 9, color = "grey40"),
      legend.position    = "bottom",
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank()
    )

  ggsave(file.path(dir_out, "fig5d_IFS_LDL_barplot.pdf"),
         p_bar, width = 9, height = 5)
  cat("Saved: fig5d_IFS_LDL_barplot.pdf\n")
}

# ==============================================================================
# SESSION INFO
# ==============================================================================
local({
  si_dir <- file.path(base_dir, "code", "supplementary_analysis", "output", "session_info")
  dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
  sink(file.path(si_dir, "session_info_5_driver_LDL.txt"))
  cat("Script : 5_driver_LDL_correlations.R\n")
  cat("Run    :", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  print(sessionInfo())
  sink()
})

cat("\nDone. Output in:", dir_out, "\n")
