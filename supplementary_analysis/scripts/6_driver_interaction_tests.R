# ==============================================================================
# Script: 6_driver_interaction_tests.R
# Description: Group x protein interaction tests and Steiger Z-test for fluid comparison (Fig S6, Table S7)
# Input: data/matrix/*_joint.txt, data/traits/Traits_*.txt, data/samples_info_and_all_traits/*.xlsx
# Output: supplementary_analysis/output/6_driver_interaction_tests/fig6_interaction_tests.pdf, result tables
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(lme4)
library(ggplot2)
library(patchwork)

# ==============================================================================
# PATHS
# ==============================================================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "supplementary_analysis", "output",
                    "6_driver_interaction_tests")
dir.create(dirOut, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# LOAD DATA
# ==============================================================================
mat_IF <- read.delim(file.path(base_dir,"data/matrix/IF_joint.txt"),
                     check.names = FALSE, row.names = 1)
mat_SE <- read.delim(file.path(base_dir,"data/matrix/SERUM_joint.txt"),
                     check.names = FALSE, row.names = 1)
tr_IF  <- read.delim(file.path(base_dir,"data/traits/Traits_IF.txt"),
                     check.names = FALSE, row.names = 1,
                     na.strings = c("NA", " ", "", "n/a", "N/A"))
tr_SE  <- read.delim(file.path(base_dir,"data/traits/Traits_SERUM.txt"),
                     check.names = FALSE, row.names = 1,
                     na.strings = c("NA", " ", "", "n/a", "N/A"))

drivers <- c("APOM", "NOTCH1", "TGFBI")
traits  <- c("IFLDL chol (mmol/L)", "IF:S LDL Chol")
trait_labels <- c("IFLDL chol (mmol/L)" = "IF LDL cholesterol",
                  "IF:S LDL Chol"       = "IF:S LDL-C ratio")

# ==============================================================================
# BUILD SAMPLE MAPPING (IF ↔ Serum are paired by participant)
# ==============================================================================
# Both trait files have T2D column; row names are plate IDs
# The pairing is by row order in the original dataset — same participant
# has IF sample and Serum sample. We match by position in the Härdfeldt file.

library(readxl)
hard_file <- file.path(base_dir,"data/samples_info_and_all_traits",
                       "InterstitialFluid_olink dataset_ Härdfeldt.xlsx")
hard <- read_excel(hard_file, sheet = "Expanded_Dataset ")

pair_map <- data.frame(
  if_id    = hard[["IF Plate ID"]],
  se_id    = hard[["Serum Plate ID"]],
  stringsAsFactors = FALSE
)
pair_map <- pair_map[!is.na(pair_map$if_id) & !is.na(pair_map$se_id), ]

# Keep only samples present in both matrices AND trait files
pair_map <- pair_map[pair_map$if_id %in% colnames(mat_IF) &
                     pair_map$se_id %in% colnames(mat_SE) &
                     pair_map$if_id %in% rownames(tr_IF) &
                     pair_map$se_id %in% rownames(tr_SE), ]

pair_map$subject <- paste0("subj_", seq_len(nrow(pair_map)))
pair_map$T2D     <- tr_IF[pair_map$if_id, "T2D"]
pair_map$group   <- ifelse(pair_map$T2D == 1, "T2D", "Control")

cat("Paired samples:", nrow(pair_map), "\n")
cat("  T2D:", sum(pair_map$T2D == 1, na.rm = TRUE),
    " Control:", sum(pair_map$T2D == 0, na.rm = TRUE), "\n\n")

# ==============================================================================
# ANALYSIS 1: Group × Protein interaction
#   Model: trait ~ protein_IF * group
#   Tests whether the protein–trait association differs between T2D and controls
# ==============================================================================
cat("=== ANALYSIS 1: Group × Protein interaction ===\n\n")

interaction_results <- list()

for (prot in drivers) {
  for (tr_name in traits) {

    samp  <- pair_map$if_id[!is.na(pair_map$T2D)]
    group <- pair_map$group[!is.na(pair_map$T2D)]
    x     <- as.numeric(mat_IF[prot, samp])
    y     <- as.numeric(tr_IF[samp, tr_name])
    ok    <- !is.na(x) & !is.na(y) & !is.na(group)

    df <- data.frame(trait = y[ok], protein = x[ok], group = group[ok])
    df$group <- factor(df$group, levels = c("Control", "T2D"))

    # Full model with interaction
    fit_full <- lm(trait ~ protein * group, data = df)
    # Reduced model (no interaction)
    fit_red  <- lm(trait ~ protein + group, data = df)

    # F-test for interaction term
    aov <- anova(fit_red, fit_full)
    int_p <- aov[2, "Pr(>F)"]

    # Extract interaction coefficient
    coefs <- summary(fit_full)$coefficients
    int_row <- grep("protein:group", rownames(coefs))

    int_est <- coefs[int_row, "Estimate"]
    int_se  <- coefs[int_row, "Std. Error"]
    int_t   <- coefs[int_row, "t value"]

    # Group-specific slopes
    df_t2d  <- df[df$group == "T2D", ]
    df_ctrl <- df[df$group == "Control", ]
    slope_t2d  <- coef(lm(trait ~ protein, data = df_t2d))["protein"]
    slope_ctrl <- coef(lm(trait ~ protein, data = df_ctrl))["protein"]

    interaction_results[[length(interaction_results) + 1]] <- data.frame(
      Driver        = prot,
      Trait         = trait_labels[tr_name],
      N             = sum(ok),
      Slope_Control = round(slope_ctrl, 4),
      Slope_T2D     = round(slope_t2d, 4),
      Interaction_beta = round(int_est, 4),
      Interaction_SE   = round(int_se, 4),
      Interaction_P    = signif(int_p, 3),
      stringsAsFactors = FALSE
    )

    cat(sprintf("  %s × %s: slope_ctrl=%.3f, slope_T2D=%.3f, interaction P=%.4f\n",
                prot, trait_labels[tr_name], slope_ctrl, slope_t2d, int_p))
  }
}

res_group <- do.call(rbind, interaction_results)
rownames(res_group) <- NULL

cat("\n--- Group × Protein interaction summary ---\n")
print(res_group, row.names = FALSE)

write.table(res_group,
            file.path(dirOut, "group_x_protein_interaction.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ==============================================================================
# ANALYSIS 2: Fluid × Protein comparison (Steiger test for dependent cors)
#   Stratified by group (T2D / Control) to avoid confounding by between-group
#   mean differences when pooling. Same subjects measured in IF and serum.
#   For each driver, trait and group, compare:
#     r(IF_protein, trait)  vs  r(serum_protein, trait)
#   using Steiger's Z-test for two dependent correlations sharing one variable.
#   This accounts for the correlation between IF protein and serum protein.
# ==============================================================================
cat("\n=== ANALYSIS 2: Fluid comparison (Steiger Z-test, stratified) ===\n\n")

steiger_z_test <- function(r_jk, r_jh, r_kh, n) {
  # Steiger (1980): test H0: rho_jk = rho_jh
  # j = trait, k = IF protein, h = serum protein
  # r_kh = correlation between IF and serum measurements of the same protein
  r_mean <- (r_jk + r_jh) / 2
  f <- (1 - r_kh) / (2 * (1 - r_mean^2))
  h <- (1 - f * r_mean^2) / (1 - r_mean^2)
  z_num <- (atanh(r_jk) - atanh(r_jh)) * sqrt(n - 3)
  z_den <- sqrt(2 * (1 - r_kh) * h)
  z <- z_num / z_den
  p <- 2 * pnorm(-abs(z))
  list(z = z, p = p)
}

fluid_results <- list()

for (grp in c("T2D", "Control")) {
  grp_idx <- which(pair_map$group == grp)

  for (prot in drivers) {
    for (tr_name in traits) {

      samp_if <- pair_map$if_id[grp_idx]
      samp_se <- pair_map$se_id[grp_idx]

      trait_vec <- as.numeric(tr_IF[samp_if, tr_name])
      prot_if   <- as.numeric(mat_IF[prot, samp_if])
      prot_se   <- if (prot %in% rownames(mat_SE)) {
        as.numeric(mat_SE[prot, samp_se])
      } else {
        rep(NA, length(samp_se))
      }

      ok <- !is.na(trait_vec) & !is.na(prot_if) & !is.na(prot_se)
      n <- sum(ok)

      if (n < 10) {
        cat(sprintf("  %s × %s × %s: too few complete cases (%d), skipping\n",
                    grp, prot, trait_labels[tr_name], n))
        next
      }

      r_if_trait  <- cor(prot_if[ok], trait_vec[ok])
      r_se_trait  <- cor(prot_se[ok], trait_vec[ok])
      r_if_se     <- cor(prot_if[ok], prot_se[ok])

      st <- steiger_z_test(r_if_trait, r_se_trait, r_if_se, n)

      fluid_results[[length(fluid_results) + 1]] <- data.frame(
        Group         = grp,
        Driver        = prot,
        Trait         = trait_labels[tr_name],
        N             = n,
        r_IF          = round(r_if_trait, 4),
        r_Serum       = round(r_se_trait, 4),
        r_diff        = round(r_if_trait - r_se_trait, 4),
        r_crossfluid  = round(r_if_se, 4),
        Steiger_Z     = round(st$z, 3),
        Steiger_P     = signif(st$p, 3),
        stringsAsFactors = FALSE
      )

      cat(sprintf("  %s | %s × %s: r_IF=%.3f, r_serum=%.3f, diff=%.3f, Steiger P=%.4f\n",
                  grp, prot, trait_labels[tr_name], r_if_trait, r_se_trait,
                  r_if_trait - r_se_trait, st$p))
    }
  }
}

res_fluid <- do.call(rbind, fluid_results)
rownames(res_fluid) <- NULL

cat("\n--- Fluid comparison (Steiger Z, stratified) summary ---\n")
print(res_fluid, row.names = FALSE)

write.table(res_fluid,
            file.path(dirOut, "fluid_comparison_steiger.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ==============================================================================
# FIGURE
# ==============================================================================
cat("\nGenerating figure...\n")

group_colors <- c("Control" = "#2171B5", "T2D" = "#CB181D")
fluid_colors <- c("IF" = "#E6550D", "Serum" = "#74C476")

# --- Panel A: Group × Protein scatterplots ---
make_group_plot <- function(prot, tr_name) {
  samp  <- pair_map$if_id[!is.na(pair_map$T2D)]
  group <- pair_map$group[!is.na(pair_map$T2D)]
  x     <- as.numeric(mat_IF[prot, samp])
  y     <- as.numeric(tr_IF[samp, tr_name])
  ok    <- !is.na(x) & !is.na(y) & !is.na(group)
  df <- data.frame(protein = x[ok], trait = y[ok], group = group[ok])
  df$group <- factor(df$group, levels = c("Control", "T2D"))

  idx <- which(res_group$Driver == prot & res_group$Trait == trait_labels[tr_name])
  pval <- res_group$Interaction_P[idx]
  plab <- ifelse(pval < 0.001, sprintf("P[int] == %.1e", pval),
                 sprintf("P[int] == %.3f", pval))

  ggplot(df, aes(x = protein, y = trait, color = group)) +
    geom_point(size = 1.8, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.9, alpha = 0.15) +
    scale_color_manual(values = group_colors, name = "Group") +
    annotate("text", x = Inf, y = Inf, label = plab, parse = TRUE,
             hjust = 1.1, vjust = 1.5, size = 3, color = "grey30") +
    labs(x = paste(prot, "(NPX, IF)"), y = trait_labels[tr_name]) +
    theme_bw(base_size = 9) +
    theme(legend.position = "bottom",
          legend.title = element_text(size = 8),
          legend.text  = element_text(size = 7),
          plot.margin  = margin(5, 8, 5, 5))
}

# --- Panel B: Fluid comparison scatterplots (stratified by group) ---
make_fluid_plot <- function(prot, tr_name, grp) {
  grp_idx <- which(pair_map$group == grp)
  samp_if <- pair_map$if_id[grp_idx]
  samp_se <- pair_map$se_id[grp_idx]
  trait_vec <- as.numeric(tr_IF[samp_if, tr_name])
  prot_if   <- as.numeric(mat_IF[prot, samp_if])
  prot_se   <- if (prot %in% rownames(mat_SE)) as.numeric(mat_SE[prot, samp_se]) else rep(NA, length(samp_se))

  df <- rbind(
    data.frame(protein = prot_if, trait = trait_vec, fluid = "IF"),
    data.frame(protein = prot_se, trait = trait_vec, fluid = "Serum")
  )
  df <- df[complete.cases(df), ]
  df$fluid <- factor(df$fluid, levels = c("Serum", "IF"))

  idx <- which(res_fluid$Group == grp & res_fluid$Driver == prot &
               res_fluid$Trait == trait_labels[tr_name])
  pval <- if (length(idx) == 1) res_fluid$Steiger_P[idx] else NA
  plab <- if (!is.na(pval)) {
    ifelse(pval < 0.001, sprintf("P[Steiger] == %.1e", pval),
           sprintf("P[Steiger] == %.3f", pval))
  } else { "P[Steiger] == NA" }

  ggplot(df, aes(x = protein, y = trait, color = fluid)) +
    geom_point(size = 1.8, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, linewidth = 0.9, alpha = 0.15) +
    scale_color_manual(values = fluid_colors, name = "Fluid") +
    annotate("text", x = Inf, y = Inf, label = plab, parse = TRUE,
             hjust = 1.1, vjust = 1.5, size = 3, color = "grey30") +
    labs(x = paste(prot, "(NPX)"), y = trait_labels[tr_name],
         title = grp) +
    theme_bw(base_size = 9) +
    theme(legend.position = "bottom",
          legend.title = element_text(size = 8),
          legend.text  = element_text(size = 7),
          plot.title   = element_text(size = 9, face = "bold", hjust = 0.5),
          plot.margin  = margin(5, 8, 5, 5))
}

plots_group <- list()
plots_fluid <- list()
for (prot in drivers) {
  for (tr_name in traits) {
    plots_group[[length(plots_group) + 1]] <- make_group_plot(prot, tr_name)
    for (grp in c("T2D", "Control")) {
      plots_fluid[[length(plots_fluid) + 1]] <- make_fluid_plot(prot, tr_name, grp)
    }
  }
}

fig_group <- wrap_plots(plots_group, ncol = 2) +
  plot_annotation(
    title    = "A. Group \u00d7 protein interaction (linear model)",
    subtitle = "IF protein vs IF LDL trait, stratified by T2D/Control. P = F-test for interaction term.",
    theme    = theme(plot.title = element_text(face = "bold", size = 12),
                     plot.subtitle = element_text(size = 9, color = "grey40")))

fig_fluid <- wrap_plots(plots_fluid, ncol = 4) +
  plot_annotation(
    title    = "B. Fluid \u00d7 protein comparison (Steiger Z-test, stratified by group)",
    subtitle = "Same protein measured in IF vs serum. Steiger test for dependent correlations, run within each group.",
    theme    = theme(plot.title = element_text(face = "bold", size = 12),
                     plot.subtitle = element_text(size = 9, color = "grey40")))

fig_combined <- fig_group / fig_fluid + plot_layout(heights = c(1, 1.3))

ggsave(file.path(dirOut, "fig6_interaction_tests.pdf"),
       fig_combined, width = 12, height = 16)
cat("Saved: fig6_interaction_tests.pdf\n")

# ==============================================================================
# SESSION INFO
# ==============================================================================
sink(file.path(base_dir,"code", "supplementary_analysis", "output",
               "session_info", "session_info_6_interaction.txt"))
cat("ISF project — Driver protein interaction tests\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
print(sessionInfo())
sink()

cat("\nDone. Output in:", dirOut, "\n")
