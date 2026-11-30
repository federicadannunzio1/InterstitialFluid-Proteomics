# ==============================================================================
# Script: 7_drug_sensitivity_analysis.R
# Description: Drug sensitivity analysis: effect of statins, metformin and DPP-4i on key proteins
# Input: data/matrix/IF_joint.txt, WGCNA geneInfo.txt, DEGs, data/samples_info_and_all_traits/*.xlsx
# Output: supplementary_analysis/output/7_drug_sensitivity/fig7a_drug_sensitivity_diff_proteins.pdf, fig7b_drug_sensitivity_turquoise.pdf
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(readxl)
library(ggplot2)

# ==============================================================================
# PATHS
# ==============================================================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "supplementary_analysis", "output",
                    "7_drug_sensitivity")
dir.create(dirOut, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# LOAD DATA
# ==============================================================================
mat_IF <- read.delim(file.path(base_dir,"data/matrix/IF_joint.txt"),
                     check.names = FALSE, row.names = 1)

geneInfo_IF <- read.delim(file.path(base_dir,
  "code/WGCNA/code/project/ISF/dataset/IF/Results/txtFile/geneInfo.txt"),
  check.names = FALSE, row.names = 1)
geneInfo_IF$Gene <- gsub('"', '', rownames(geneInfo_IF))

deg_IF <- read.delim(file.path(base_dir,"code/DEGs/res/IF/DEG_res/DEG.txt"),
                     check.names = FALSE)

hard_file <- file.path(base_dir,"data/samples_info_and_all_traits",
                       "InterstitialFluid_olink dataset_ Härdfeldt.xlsx")
hard <- read_excel(hard_file, sheet = "Expanded_Dataset ")

if_col <- grep("^IF Plate ID", colnames(hard), value = TRUE)[1]
hard$if_id <- trimws(hard[[if_col]])
if_samples <- colnames(mat_IF)
hard <- hard[hard$if_id %in% if_samples, ]

# ==============================================================================
# PROTEINS
# ==============================================================================
deg_genes  <- deg_IF$protein
deg_genes  <- deg_genes[deg_genes %in% rownames(mat_IF)]
turq_prots <- geneInfo_IF$Gene[geneInfo_IF$moduleColor == "turquoise"]
turq_prots <- turq_prots[turq_prots %in% rownames(mat_IF)]
drivers    <- c("APOM", "NOTCH1", "TGFBI")

t2d_rows <- hard[hard$T2D == 1, ]

drugs <- c("Any_Statin", "Metformin", "DPP4")
drug_labels <- c("Any_Statin" = "Statins",
                  "Metformin"  = "Metformin",
                  "DPP4"       = "DPP-4 inhibitors")

# ==============================================================================
# COMPUTE: mean diff (on - off) + 95% CI for each protein x drug
# ==============================================================================
results <- data.frame()

for (drug in drugs) {
  samp_on  <- t2d_rows$if_id[t2d_rows[[drug]] == 1]
  samp_off <- t2d_rows$if_id[t2d_rows[[drug]] == 0]
  n_on  <- length(samp_on)
  n_off <- length(samp_off)

  for (prot in deg_genes) {
    vals_on  <- as.numeric(mat_IF[prot, samp_on])
    vals_off <- as.numeric(mat_IF[prot, samp_off])

    mean_diff <- mean(vals_on, na.rm = TRUE) - mean(vals_off, na.rm = TRUE)
    se_diff   <- sqrt(var(vals_on, na.rm = TRUE) / n_on +
                      var(vals_off, na.rm = TRUE) / n_off)
    ci_lo <- mean_diff - 1.96 * se_diff
    ci_hi <- mean_diff + 1.96 * se_diff

    wt <- wilcox.test(vals_on, vals_off)

    results <- rbind(results, data.frame(
      Drug      = drug_labels[drug],
      Protein   = prot,
      is_driver = prot %in% drivers,
      N_on      = n_on,
      N_off     = n_off,
      Diff      = round(mean_diff, 4),
      CI_lo     = round(ci_lo, 4),
      CI_hi     = round(ci_hi, 4),
      P         = signif(wt$p.value, 3),
      stringsAsFactors = FALSE
    ))
  }
}

# BH correction within each drug
results$FDR <- NA
for (d in unique(results$Drug)) {
  idx <- results$Drug == d
  results$FDR[idx] <- signif(p.adjust(results$P[idx], method = "BH"), 3)
}

# Save table
write.table(results, file.path(dirOut, "drug_sensitivity_DEGs.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ==============================================================================
# FOREST PLOT
# ==============================================================================

# Order proteins: drivers first, then rest alphabetically
prot_order <- c(sort(drivers),
                sort(setdiff(deg_genes, drivers)))
results$Protein <- factor(results$Protein, levels = rev(prot_order))

# Drug as factor for faceting
results$Drug <- factor(results$Drug,
                       levels = c("Statins", "Metformin", "DPP-4 inhibitors"))

# Significance label
results$sig <- ifelse(results$FDR < 0.05, "FDR < 0.05", "n.s.")

p <- ggplot(results, aes(x = Diff, y = Protein)) +
  # Zero reference line
  geom_vline(xintercept = 0, linetype = "solid", color = "grey70", linewidth = 0.5) +
  # CI bars
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi),
                 height = 0.3, linewidth = 0.5, color = "grey40") +
  # Points: color by significance, shape by driver
  geom_point(aes(fill = sig, shape = is_driver), size = 3, stroke = 0.5) +
  scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24),
                     labels = c("Other protein", "Driver"),
                     name = NULL) +
  scale_fill_manual(values = c("n.s." = "grey60", "FDR < 0.05" = "#E41A1C"),
                    name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3)),
         shape = guide_legend(override.aes = list(fill = "grey60", size = 3))) +
  facet_wrap(~ Drug, nrow = 1) +
  labs(x = expression(log[2]~"FC (on-drug vs off-drug)"),
       y = NULL,
       title = "Drug sensitivity: IF differentially abundant proteins in T2D (17 proteins)",
) +
  theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", size = 13),
    axis.text.y = element_text(size = 9,
      face = ifelse(rev(prot_order) %in% drivers, "bold", "plain")),
    legend.position = "bottom",
    panel.grid.major.y = element_line(color = "grey92"),
    panel.grid.minor = element_blank()
  )

pdf(file.path(dirOut, "fig7a_drug_sensitivity_diff_proteins.pdf"), width = 13, height = 7)
print(p)
dev.off()

# ==============================================================================
# FOREST PLOT 2: IF turquoise module (49 proteins)
# ==============================================================================
results_turq <- data.frame()

for (drug in drugs) {
  samp_on  <- t2d_rows$if_id[t2d_rows[[drug]] == 1]
  samp_off <- t2d_rows$if_id[t2d_rows[[drug]] == 0]
  n_on  <- length(samp_on)
  n_off <- length(samp_off)

  for (prot in turq_prots) {
    vals_on  <- as.numeric(mat_IF[prot, samp_on])
    vals_off <- as.numeric(mat_IF[prot, samp_off])

    mean_diff <- mean(vals_on, na.rm = TRUE) - mean(vals_off, na.rm = TRUE)
    se_diff   <- sqrt(var(vals_on, na.rm = TRUE) / n_on +
                      var(vals_off, na.rm = TRUE) / n_off)
    ci_lo <- mean_diff - 1.96 * se_diff
    ci_hi <- mean_diff + 1.96 * se_diff

    wt <- wilcox.test(vals_on, vals_off)

    results_turq <- rbind(results_turq, data.frame(
      Drug      = drug_labels[drug],
      Protein   = prot,
      is_driver = prot %in% drivers,
      N_on      = n_on,
      N_off     = n_off,
      Diff      = round(mean_diff, 4),
      CI_lo     = round(ci_lo, 4),
      CI_hi     = round(ci_hi, 4),
      P         = signif(wt$p.value, 3),
      stringsAsFactors = FALSE
    ))
  }
}

results_turq$FDR <- NA
for (d in unique(results_turq$Drug)) {
  idx <- results_turq$Drug == d
  results_turq$FDR[idx] <- signif(p.adjust(results_turq$P[idx], method = "BH"), 3)
}

write.table(results_turq, file.path(dirOut, "drug_sensitivity_turquoise.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Order: drivers first, then alphabetically
prot_order_turq <- c(sort(drivers),
                     sort(setdiff(turq_prots, drivers)))
results_turq$Protein <- factor(results_turq$Protein, levels = rev(prot_order_turq))
results_turq$Drug <- factor(results_turq$Drug,
                            levels = c("Statins", "Metformin", "DPP-4 inhibitors"))
results_turq$sig <- ifelse(results_turq$FDR < 0.05, "FDR < 0.05", "n.s.")

p2 <- ggplot(results_turq, aes(x = Diff, y = Protein)) +
  geom_vline(xintercept = 0, linetype = "solid", color = "grey70", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi),
                 height = 0.3, linewidth = 0.5, color = "grey40") +
  geom_point(aes(fill = sig, shape = is_driver), size = 2.5, stroke = 0.5) +
  scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24),
                     labels = c("Module protein", "Driver"),
                     name = NULL) +
  scale_fill_manual(values = c("n.s." = "grey60", "FDR < 0.05" = "#E41A1C"),
                    name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3)),
         shape = guide_legend(override.aes = list(fill = "grey60", size = 3))) +
  facet_wrap(~ Drug, nrow = 1) +
  labs(x = expression(log[2]~"FC (on-drug vs off-drug)"),
       y = NULL,
       title = "Drug sensitivity: IF turquoise module proteins in T2D (49 proteins)",
) +
  theme_bw(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", size = 13),
    axis.text.y = element_text(size = 7,
      face = ifelse(rev(prot_order_turq) %in% drivers, "bold", "plain")),
    legend.position = "bottom",
    panel.grid.major.y = element_line(color = "grey92"),
    panel.grid.minor = element_blank()
  )

pdf(file.path(dirOut, "fig7b_drug_sensitivity_turquoise.pdf"), width = 13, height = 12)
print(p2)
dev.off()

cat("Output saved to:", dirOut, "\n")
cat("Done.\n")

# SESSION INFO
si_dir <- file.path(base_dir,"code/supplementary_analysis/output/session_info")
dir.create(si_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()),
           file.path(si_dir, "session_info_7_drug_sensitivity.txt"))
