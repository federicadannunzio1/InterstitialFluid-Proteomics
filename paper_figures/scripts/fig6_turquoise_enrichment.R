# ==============================================================================
# Script: fig6_turquoise_enrichment.R
# Description: Generates Figure 6: GO biological process enrichment for IF turquoise
# Input: WGCNA/code/project/ISF/dataset/IF/Results/functional_enrichment/*.xlsx
# Output: paper_figures/output/fig6_turquoise_enrichment.pdf, fig6_GOBP_only.pdf
# ==============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

library(ggplot2)
library(readxl)
library(dplyr)
library(patchwork)

# ==========================================
# PATHS
# ==========================================
base_dir <- "~/Documents/projects/ISF/ISF_fede"
dirOut <- file.path(base_dir, "code", "paper_figures", "output")

enr_dir <- file.path(base_dir,
  "code/WGCNA/code/project/ISF/dataset/IF/Results/functional_enrichment")

# ==========================================
# LOAD ENRICHMENT RESULTS
# ==========================================
databases <- list(
  "GO BP"   = "turquoise_GO_Biological_Process_2025_enrichment.xlsx",
  "GO MF"   = "turquoise_GO_Molecular_Function_2025_enrichment.xlsx",
  "KEGG"    = "turquoise_KEGG_2026_enrichment.xlsx",
  "DisGeNET" = "turquoise_DisGeNET_enrichment.xlsx"
)

enr_list <- lapply(names(databases), function(db) {
  f <- file.path(enr_dir, databases[[db]])
  if (!file.exists(f)) {
    warning("File not found: ", f)
    return(NULL)
  }
  df <- read_excel(f)
  # enrichR output columns: Term, Overlap, P.value, Adjusted.P.value,
  #                          Old.P.value, Old.Adjusted.P.value, Odds.Ratio,
  #                          Combined.Score, Genes
  df$database <- db
  df
})
names(enr_list) <- names(databases)

# ==========================================
# FUNCTION: process one database for dotplot
# ==========================================
process_db <- function(df, n_top = 15) {
  if (is.null(df) || nrow(df) == 0) return(NULL)

  # Standardise column names (enrichR can vary)
  cols <- colnames(df)
  adj_col <- cols[grep("Adjusted.P.value|adj.*p|padj", cols, ignore.case = TRUE)][1]
  cs_col  <- cols[grep("Combined.Score|combined", cols, ignore.case = TRUE)][1]
  gene_col <- cols[grep("^Genes$|genes", cols, ignore.case = TRUE)][1]

  df <- df %>%
    rename(
      adj_p  = all_of(adj_col),
      cs     = all_of(cs_col),
      genes  = all_of(gene_col)
    ) %>%
    filter(!is.na(adj_p) & adj_p <= 0.05) %>%
    arrange(adj_p) %>%
    head(n_top) %>%
    mutate(
      neg_log10_p = -log10(adj_p),
      n_genes     = sapply(genes, function(g) length(strsplit(g, ";")[[1]])),
      # Shorten long term names
      Term_short  = ifelse(nchar(Term) > 55, paste0(substr(Term, 1, 52), "..."), Term)
    )
  df
}

# ==========================================
# BUILD COMBINED DOTPLOT PER DATABASE
# ==========================================
plot_db <- function(df, db_name, color_val) {
  if (is.null(df) || nrow(df) == 0) {
    message("No significant terms for: ", db_name)
    return(NULL)
  }

  df$Term_short <- factor(df$Term_short, levels = rev(df$Term_short))

  ggplot(df, aes(x = neg_log10_p, y = Term_short,
                 size = n_genes, color = cs)) +
    geom_point(alpha = 0.85) +
    scale_color_gradient(low = "#f7fcfd", high = color_val,
                         name = "Combined\nScore") +
    scale_size_continuous(name = "# genes", range = c(2, 7)) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed",
               color = "grey60", linewidth = 0.4) +
    labs(
      title = db_name,
      x     = expression(-log[10]~"(adj. p-value)"),
      y     = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title      = element_text(face = "bold", size = 10),
      axis.text.y     = element_text(size = 8),
      legend.position = "right",
      panel.grid.minor = element_blank()
    )
}

# ==========================================
# PROCESS AND PLOT
# ==========================================
df_gobp  <- process_db(enr_list[["GO BP"]],    n_top = 15)
df_gomf  <- process_db(enr_list[["GO MF"]],    n_top = 10)
df_kegg  <- process_db(enr_list[["KEGG"]],     n_top = 10)
df_dis   <- process_db(enr_list[["DisGeNET"]], n_top = 10)

p_gobp <- plot_db(df_gobp, "GO Biological Process", "#1565C0")
p_gomf <- plot_db(df_gomf, "GO Molecular Function", "#00838F")
p_kegg <- plot_db(df_kegg, "KEGG Pathways",         "#2E7D32")
p_dis  <- plot_db(df_dis,  "DisGeNET",              "#6A1B9A")

# ==========================================
# LAYOUT: GO BP (large) top, others below
# ==========================================
plots_bottom <- list(p_gomf, p_kegg, p_dis)
plots_bottom <- Filter(Negate(is.null), plots_bottom)

if (!is.null(p_gobp) && length(plots_bottom) > 0) {
  bottom_row <- wrap_plots(plots_bottom, nrow = 1)
  combined   <- p_gobp / bottom_row +
    plot_layout(heights = c(1.5, 1)) +
    plot_annotation(
      title    = "Figure 6 — Functional enrichment of IF turquoise module",
      subtitle = "enrichR | adj. p \u2264 0.05 (BH) | top terms shown",
      theme    = theme(
        plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 9, color = "grey40")
      )
    )
} else if (!is.null(p_gobp)) {
  combined <- p_gobp +
    plot_annotation(title = "Figure 6 — Functional enrichment of IF turquoise module")
} else {
  stop("No significant enrichment results found.")
}

ggsave(file.path(dirOut, "fig6_turquoise_enrichment.pdf"),
       combined, width = 15, height = 14)
message("Saved: fig6_turquoise_enrichment.pdf")

# ==========================================
# OPTIONAL: save GO BP alone (for paper panel)
# ==========================================
if (!is.null(p_gobp)) {
  ggsave(file.path(dirOut, "fig6_GOBP_only.pdf"),
         p_gobp, width = 9, height = 7)
  message("Saved: fig6_GOBP_only.pdf")
}
