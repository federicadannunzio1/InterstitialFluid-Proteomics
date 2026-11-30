# ==============================================================================
# Script: 6a_driver_LDL_full_correlation.R
# Description: Full cross-fluid driver-LDL correlation heatmap and scatterplots (Fig S5)
# Input: data/matrix/*_joint.txt, data/traits/Traits_*.txt
# Output: supplementary_analysis/output/6_driver_LDL_full_correlation/fig6a_driver_LDL_heatmap.pdf, scatter plots
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(RColorBrewer)

# ==========================================
# PATHS
# ==========================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "supplementary_analysis", "output", "6_driver_LDL_full_correlation")
dir.create(dirOut, recursive = TRUE, showWarnings = FALSE)

# ==========================================
# LOAD DATA — IF
# ==========================================
mat_IF <- read.delim(file.path(base_dir,"data/matrix/IF_joint.txt"),
                     check.names = FALSE, row.names = 1)
tr_IF  <- read.delim(file.path(base_dir,"data/traits/Traits_IF.txt"),
                     check.names = FALSE, row.names = 1,
                     na.strings = c("NA", " ", "", "n/a", "N/A"))

# ==========================================
# LOAD DATA — SERUM
# ==========================================
mat_SE <- read.delim(file.path(base_dir,"data/matrix/SERUM_joint.txt"),
                     check.names = FALSE, row.names = 1)
tr_SE  <- read.delim(file.path(base_dir,"data/traits/Traits_SERUM.txt"),
                     check.names = FALSE, row.names = 1,
                     na.strings = c("NA", " ", "", "n/a", "N/A"))

# ==========================================
# DRIVERS & TRAITS
# ==========================================
drivers <- c("APOM", "NOTCH1", "TGFBI")

ldl_traits <- grep("LDL|ApoB|Chol|TG|chol|aggreg|OX",
                   colnames(tr_IF), value = TRUE, ignore.case = TRUE)
ldl_traits <- ldl_traits[ldl_traits != "T2D"]
cat("LDL-related traits (", length(ldl_traits), "):\n")
cat(paste(" ", ldl_traits, collapse = "\n"), "\n\n")

# ==========================================
# COMPUTE ALL CORRELATIONS
# ==========================================
compute_cor <- function(mat, tr, drivers, ldl_traits) {
  t2d_vec <- tr$T2D
  names(t2d_vec) <- rownames(tr)
  all_samp <- intersect(colnames(mat), rownames(tr))

  t2d_samp  <- all_samp[!is.na(t2d_vec[all_samp]) & t2d_vec[all_samp] == 1]
  ctrl_samp <- all_samp[!is.na(t2d_vec[all_samp]) & t2d_vec[all_samp] == 0]

  results <- list()

  for (prot in drivers) {
    if (!prot %in% rownames(mat)) {
      cat("  WARNING:", prot, "not in matrix — skipping\n")
      next
    }
    for (tr_name in ldl_traits) {
      if (!tr_name %in% colnames(tr)) next

      for (grp_name in c("T2D", "Control")) {
        samp <- if (grp_name == "T2D") t2d_samp else ctrl_samp

        x <- as.numeric(mat[prot, samp])
        y <- as.numeric(tr[samp, tr_name])
        ok <- !is.na(x) & !is.na(y)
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

cat("Computing IF correlations...\n")
cor_IF <- compute_cor(mat_IF, tr_IF, drivers, ldl_traits)
cor_IF$fluid <- "IF"

cat("Computing SERUM correlations...\n")
cor_SE <- compute_cor(mat_SE, tr_SE, drivers, ldl_traits)
cor_SE$fluid <- "SERUM"

cor_all <- rbind(cor_IF, cor_SE)
cor_all$sig <- ifelse(is.na(cor_all$p), "",
               ifelse(cor_all$p < 0.001, "***",
               ifelse(cor_all$p < 0.01, "**",
               ifelse(cor_all$p < 0.05, "*", ""))))

# ==========================================
# SAVE TABLE
# ==========================================
cor_all$r_round <- round(cor_all$r, 3)
cor_all$p_round <- signif(cor_all$p, 3)

cor_export <- cor_all[, c("fluid", "protein", "trait", "group", "n", "r_round", "p_round", "sig")]
colnames(cor_export) <- c("Fluid", "Protein", "Trait", "Group", "N", "r", "p", "Significance")
cor_export <- cor_export[order(cor_export$Fluid, cor_export$Protein,
                               cor_export$Trait, cor_export$Group), ]

write.table(cor_export, file.path(dirOut, "fig6_driver_LDL_correlations.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nSaved correlation table: fig6_driver_LDL_correlations.txt\n")
cat("Total rows:", nrow(cor_export), "\n")
cat("Significant (p<0.05):", sum(cor_export$Significance != "", na.rm = TRUE), "\n\n")

# ==========================================
# FIGURE A: CORRELATION HEATMAP
# Two panels (IF | SERUM), rows = traits, columns = driver × group
# ==========================================
cor_all$label <- ifelse(is.na(cor_all$r), "",
                        paste0(sprintf("%.2f", cor_all$r),
                               ifelse(cor_all$sig != "", paste0("\n", cor_all$sig), "")))

# Shorten trait names for display
trait_short <- c(
  "EC50 LDL aggregation"   = "EC50 LDL aggr.",
  "LDL-PBS"                = "LDL-PBS",
  "sOX-LDL (U/L)"         = "sOX-LDL",
  "sOX LDL/LDL-C"         = "sOX-LDL/LDL-C",
  "sLDL chol (mmol/L)"     = "sLDL chol",
  "IFLDL chol (mmol/L)"    = "IFLDL chol",
  "IF:S Total Chol"        = "IF:S Total Chol",
  "IF:S LDL Chol"          = "IF:S LDL Chol",
  "IF:S non-HDL-Chol"      = "IF:S non-HDL-Chol",
  "sTotal TG (mmol/L)"     = "sTotal TG",
  "sLDL TG (mmol/L)"       = "sLDL TG",
  "IFLDL TG (mmol/L)"      = "IFLDL TG",
  "IF:S Total TG"          = "IF:S Total TG",
  "IF:S LDL TG"            = "IF:S LDL TG",
  "sApoB (g/L)"            = "sApoB",
  "IFApoB (g/L)"           = "IFApoB",
  "IF:S ApoB"              = "IF:S ApoB"
)

cor_all$trait_short <- ifelse(cor_all$trait %in% names(trait_short),
                              trait_short[cor_all$trait], cor_all$trait)
cor_all$col_label <- paste0(cor_all$protein, "\n", cor_all$group)

# Order traits logically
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
    labs(
      title = paste0("Protein expression in ", fluid_name),
      x = NULL, y = NULL
    ) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title       = element_text(face = "bold", size = 11, hjust = 0.5),
      axis.text.x      = element_text(size = 8, lineheight = 0.85),
      axis.text.y      = element_text(size = 8),
      panel.grid       = element_blank(),
      legend.position  = "right",
      legend.key.height = unit(1.5, "cm")
    )
}

p_heat_IF <- make_heatmap(cor_all, "IF")
p_heat_SE <- make_heatmap(cor_all, "SERUM")

p_heatmap <- p_heat_IF / p_heat_SE +
  plot_annotation(
    title    = "Driver proteins vs LDL-related traits — Pearson correlation by group",
    subtitle = "IF turquoise module drivers: APOM (MM=0.84, GS=-0.55), NOTCH1 (MM=0.84, GS=-0.39), TGFBI (MM=0.82, GS=-0.36)\n* p<0.05  ** p<0.01  *** p<0.001",
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "grey40")
    )
  )

ggsave(file.path(dirOut, "fig6a_driver_LDL_heatmap.pdf"),
       p_heatmap, width = 11, height = 14)
cat("Saved: fig6a_driver_LDL_heatmap.pdf\n")

# ==========================================
# FIGURE B: SCATTER PLOTS FOR KEY PAIRS
# Focus on IF:S LDL Chol + IFLDL chol for all 3 drivers
# ==========================================
key_traits <- c("IF:S LDL Chol", "IFLDL chol (mmol/L)", "sLDL chol (mmol/L)")

build_scatter_data <- function(mat, tr, fluid_name) {
  t2d_vec <- tr$T2D
  names(t2d_vec) <- rownames(tr)
  all_samp <- intersect(colnames(mat), rownames(tr))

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

scat_IF <- build_scatter_data(mat_IF, tr_IF, "IF")
scat_SE <- build_scatter_data(mat_SE, tr_SE, "SERUM")
scat_all <- rbind(scat_IF, scat_SE)
scat_all <- scat_all[!is.na(scat_all$expr) & !is.na(scat_all$trait_val) & !is.na(scat_all$group), ]
scat_all$group <- factor(scat_all$group, levels = c("Control", "T2D"))

# Compute r/p labels per panel
scat_labels <- scat_all %>%
  group_by(protein, trait, fluid, group) %>%
  summarise(
    r = ifelse(n() >= 5, round(cor(expr, trait_val, use = "complete.obs"), 2), NA_real_),
    p = ifelse(n() >= 5, signif(cor.test(expr, trait_val)$p.value, 2), NA_real_),
    x_pos = min(expr, na.rm = TRUE),
    y_max = max(trait_val, na.rm = TRUE),
    y_rng = diff(range(trait_val, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    label = ifelse(!is.na(r), paste0("r=", r, " p=", p), ""),
    fontface = ifelse(!is.na(p) & p < 0.05, "bold", "plain")
  )

# Stagger y positions for the two group labels
scat_labels <- scat_labels %>%
  group_by(protein, trait, fluid) %>%
  mutate(
    y_pos = y_max - (row_number() - 1) * y_rng * 0.12
  ) %>%
  ungroup()

# Shortened trait for facet label
scat_all$trait_short <- ifelse(scat_all$trait %in% names(trait_short),
                               trait_short[scat_all$trait], scat_all$trait)
scat_labels$trait_short <- ifelse(scat_labels$trait %in% names(trait_short),
                                  trait_short[scat_labels$trait], scat_labels$trait)

scat_all$facet <- paste0(scat_all$fluid, " — ", scat_all$trait_short)
scat_labels$facet <- paste0(scat_labels$fluid, " — ", scat_labels$trait_short)

group_cols <- c("Control" = "#1E88E5", "T2D" = "#E53935")

for (prot in drivers) {
  df_p <- scat_all[scat_all$protein == prot, ]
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
      title = paste0(prot, " expression vs key LDL traits (IF and SERUM)"),
      x = paste0(prot, " expression (NPX)"),
      y = "Clinical trait value"
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title       = element_text(face = "bold", size = 11),
      strip.text       = element_text(face = "bold", size = 8),
      legend.position  = "bottom",
      panel.grid.minor = element_blank()
    )

  ggsave(file.path(dirOut, paste0("fig6b_scatter_", prot, ".pdf")),
         p, width = 12, height = 5)
  cat("Saved: fig6b_scatter_", prot, ".pdf\n")
}

# ==========================================
# FIGURE C: GROUPED BAR PLOT OF R VALUES
# Comparing T2D vs Control for each driver × fluid
# for IF:S LDL Chol only
# ==========================================
cor_ifsldl <- cor_all[cor_all$trait == "IF:S LDL Chol", ]

if (nrow(cor_ifsldl) > 0) {
  cor_ifsldl$driver_fluid <- paste0(cor_ifsldl$protein, "\n(", cor_ifsldl$fluid, ")")
  driver_fluid_order <- c("APOM\n(IF)", "APOM\n(SERUM)",
                          "NOTCH1\n(IF)", "NOTCH1\n(SERUM)",
                          "TGFBI\n(IF)", "TGFBI\n(SERUM)")
  cor_ifsldl$driver_fluid <- factor(cor_ifsldl$driver_fluid, levels = driver_fluid_order)
  cor_ifsldl$group <- factor(cor_ifsldl$group, levels = c("Control", "T2D"))
  cor_ifsldl$bar_label <- paste0("r=", sprintf("%.2f", cor_ifsldl$r),
                                  ifelse(cor_ifsldl$sig != "", cor_ifsldl$sig, ""))

  p_bar <- ggplot(cor_ifsldl, aes(x = driver_fluid, y = r, fill = group)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
    geom_text(aes(label = bar_label,
                  vjust = ifelse(r >= 0, -0.5, 1.5)),
              position = position_dodge(width = 0.7),
              size = 3, fontface = "bold") +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    scale_fill_manual(values = group_cols, name = NULL) +
    scale_y_continuous(limits = c(-0.8, 0.8)) +
    labs(
      title    = "Driver protein correlation with IF:S LDL Chol — T2D vs Control",
      subtitle = "Pearson r | * p<0.05, ** p<0.01, *** p<0.001",
      x = NULL, y = "Pearson r"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title       = element_text(face = "bold", size = 12),
      plot.subtitle    = element_text(size = 9, color = "grey40"),
      legend.position  = "bottom",
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank()
    )

  ggsave(file.path(dirOut, "fig6c_IFS_LDL_barplot.pdf"),
         p_bar, width = 9, height = 5)
  cat("Saved: fig6c_IFS_LDL_barplot.pdf\n")
}

# ==========================================
# PRINT SUMMARY OF SIGNIFICANT RESULTS
# ==========================================
cat("\n========================================\n")
cat("SIGNIFICANT CORRELATIONS (p < 0.05)\n")
cat("========================================\n")
sig_results <- cor_export[cor_export$Significance != "" & !is.na(cor_export$Significance), ]
if (nrow(sig_results) > 0) {
  for (i in seq_len(nrow(sig_results))) {
    row <- sig_results[i, ]
    cat(sprintf("  %-6s | %-7s | %-6s | %-22s | r=%6.3f  p=%-9s %s\n",
                row$Fluid, row$Protein, row$Group, row$Trait,
                row$r, row$p, row$Significance))
  }
} else {
  cat("  None found.\n")
}

cat("\n========================================\n")
cat("Done. All output in:", dirOut, "\n")

# ── Session info ──────────────────────────────────────────────────────────
local({
  out <- file.path(base_dir,"code", "supplementary_analysis", "output", "session_info", "session_info_6_driver_LDL_full.txt")
  sink(out)
  cat("Script : 10_driver_LDL_full_correlation.R\n")
  cat("Run    :", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  print(sessionInfo())
  sink()
})
