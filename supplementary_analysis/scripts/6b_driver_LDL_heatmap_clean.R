# ==============================================================================
# Script: 6b_driver_LDL_heatmap_clean.R
# Description: Clean version of driver-LDL correlation heatmap (Fig S5)
# Input: data/matrix/*_joint.txt, data/traits/Traits_*.txt
# Output: supplementary_analysis/output/6_driver_LDL_full_correlation/fig6d_driver_LDL_heatmap_clean.pdf
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(dplyr)
library(RColorBrewer)

# ==========================================
# PATHS
# ==========================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "supplementary_analysis", "output", "6_driver_LDL_full_correlation")
dir.create(dirOut, recursive = TRUE, showWarnings = FALSE)

# ==========================================
# LOAD DATA
# ==========================================
mat_IF <- read.delim(file.path(base_dir,"data/matrix/IF_joint.txt"),
                     check.names = FALSE, row.names = 1)
tr_IF  <- read.delim(file.path(base_dir,"data/traits/Traits_IF.txt"),
                     check.names = FALSE, row.names = 1,
                     na.strings = c("NA", " ", "", "n/a", "N/A"))

mat_SE <- read.delim(file.path(base_dir,"data/matrix/SERUM_joint.txt"),
                     check.names = FALSE, row.names = 1)
tr_SE  <- read.delim(file.path(base_dir,"data/traits/Traits_SERUM.txt"),
                     check.names = FALSE, row.names = 1,
                     na.strings = c("NA", " ", "", "n/a", "N/A"))

# ==========================================
# DRIVERS & SELECTED TRAITS
# ==========================================
drivers <- c("APOM", "NOTCH1", "TGFBI")

selected_traits <- c("sLDL chol (mmol/L)",
                      "IFLDL chol (mmol/L)",
                      "IF:S LDL Chol")

trait_labels <- c("sLDL chol (mmol/L)"  = "Serum LDL chol",
                  "IFLDL chol (mmol/L)" = "IF LDL chol",
                  "IF:S LDL Chol"       = "IF:S LDL Chol (ratio)")

# ==========================================
# COMPUTE CORRELATIONS
# ==========================================
compute_cor <- function(mat, tr, drivers, traits) {
  t2d_vec <- tr$T2D
  names(t2d_vec) <- rownames(tr)
  all_samp <- intersect(colnames(mat), rownames(tr))
  t2d_samp  <- all_samp[!is.na(t2d_vec[all_samp]) & t2d_vec[all_samp] == 1]
  ctrl_samp <- all_samp[!is.na(t2d_vec[all_samp]) & t2d_vec[all_samp] == 0]

  results <- list()
  for (prot in drivers) {
    if (!prot %in% rownames(mat)) next
    for (tr_name in traits) {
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

cor_IF <- compute_cor(mat_IF, tr_IF, drivers, selected_traits)
cor_IF$fluid <- "IF"
cor_SE <- compute_cor(mat_SE, tr_SE, drivers, selected_traits)
cor_SE$fluid <- "SERUM"
cor_all <- rbind(cor_IF, cor_SE)

# Significance stars
cor_all$sig <- ifelse(is.na(cor_all$p), "",
               ifelse(cor_all$p < 0.001, "***",
               ifelse(cor_all$p < 0.01, "**",
               ifelse(cor_all$p < 0.05, "*", ""))))

# ==========================================
# PREPARE HEATMAP DATA
# ==========================================
cor_all$trait_label <- trait_labels[cor_all$trait]
cor_all$trait_label <- factor(cor_all$trait_label,
                              levels = rev(c("Serum LDL chol",
                                             "IF LDL chol",
                                             "IF:S LDL Chol (ratio)")))

cor_all$col_label <- paste0(cor_all$protein, "\n", cor_all$group)
col_order <- c("APOM\nControl", "APOM\nT2D",
               "NOTCH1\nControl", "NOTCH1\nT2D",
               "TGFBI\nControl", "TGFBI\nT2D")
cor_all$col_label <- factor(cor_all$col_label, levels = col_order)

cor_all$fluid <- factor(cor_all$fluid, levels = c("IF", "SERUM"))

# ==========================================
# HEATMAP — color = r, text = stars only
# ==========================================
p <- ggplot(cor_all, aes(x = col_label, y = trait_label, fill = r)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sig), size = 5, fontface = "bold", color = "black") +
  facet_wrap(~ fluid, ncol = 2) +
  scale_fill_gradientn(
    colours = rev(brewer.pal(11, "RdBu")),
    limits = c(-0.7, 0.7),
    na.value = "grey90",
    name = "Pearson r"
  ) +
  labs(
    title = "Driver proteins vs LDL traits — Pearson correlation",
    subtitle = "IF turquoise drivers | * p<0.05  ** p<0.01  *** p<0.001",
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

ggsave(file.path(dirOut, "fig6d_driver_LDL_heatmap_clean.pdf"),
       p, width = 12, height = 4.5)
cat("Saved: fig6d_driver_LDL_heatmap_clean.pdf\n")

# Print results
cat("\n=== SUMMARY ===\n")
for (i in seq_len(nrow(cor_all))) {
  row <- cor_all[i, ]
  cat(sprintf("%-6s | %-7s | %-7s | %-22s | r=%6.3f  p=%-10s %s\n",
              row$fluid, row$protein, row$group, row$trait,
              row$r, signif(row$p, 3), row$sig))
}
