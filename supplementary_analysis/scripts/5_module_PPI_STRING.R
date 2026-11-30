# ==============================================================================
# Script: 5_module_PPI_STRING.R
# Description: STRING PPI enrichment for all modules with panel-corrected background (Fig S4)
# Input: WGCNA geneInfo.txt files, data/matrix/*_joint.txt (for background proteins)
# Output: supplementary_analysis/output/5_PPI_STRING/fig5_PPI_summary.pdf, fig5_PPI_enrichment_table.txt
# ==============================================================================

rm(list = ls())

library(httr)
library(jsonlite)
library(ggplot2)
library(patchwork)

# ==============================================================================
# PATHS
# ==============================================================================

base_dir <- "~/Documents/projects/ISF/ISF_fede"
wgcna_base <- file.path(base_dir, "code", "WGCNA", "code", "project", "ISF", "dataset")
out_dir <- file.path(base_dir, "code", "supplementary_analysis", "output", "5_PPI_STRING")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

datasets <- c("IF", "SERUM")

STRING_API <- "https://string-db.org/api"
STRING_VERSION <- "12.0"
SPECIES <- 9606  # Homo sapiens

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================

load_module_data <- function(dataset) {

  # Module assignments
  gene_info_file <- file.path(wgcna_base, dataset, "Results", "txtFile", "geneInfo.txt")
  gene_info <- read.table(gene_info_file, header = TRUE, sep = "\t",
                          row.names = 1, check.names = FALSE, quote = "\"")

  # Background: all proteins in the panel
  mat_file <- file.path(base_dir, "data", "matrix",
                        paste0(dataset, "_joint.txt"))
  background <- rownames(read.table(mat_file, header = TRUE, sep = "\t",
                                     row.names = 1, check.names = FALSE,
                                     quote = "\""))

  list(gene_info = gene_info, background = background)
}

data_list <- lapply(setNames(datasets, datasets), load_module_data)

# ==============================================================================
# 2. STRING API HELPER FUNCTIONS
# ==============================================================================

# Map protein names to STRING identifiers
get_string_ids <- function(proteins, species = SPECIES) {
  url <- paste0(STRING_API, "/json/get_string_ids")

  # STRING accepts max ~2000 per request; our lists are small
  resp <- POST(url, body = list(
    identifiers = paste(proteins, collapse = "\r"),
    species     = species,
    limit       = 1,
    caller_identity = "ISF_project_PPI_analysis"
  ), encode = "form")

  if (status_code(resp) != 200) {
    warning("STRING API error for get_string_ids: ", status_code(resp))
    return(NULL)
  }

  result <- fromJSON(content(resp, "text", encoding = "UTF-8"))
  result
}

# PPI enrichment test with background
get_ppi_enrichment <- function(proteins, background_proteins, species = SPECIES) {
  url <- paste0(STRING_API, "/json/ppi_enrichment")

  body_params <- list(
    identifiers = paste(proteins, collapse = "\r"),
    species     = species,
    caller_identity = "ISF_project_PPI_analysis"
  )

  # Add background if available
  if (!is.null(background_proteins) && length(background_proteins) > 0) {
    body_params$background_string_identifiers <- paste(background_proteins, collapse = "\r")
  }

  resp <- POST(url, body = body_params, encode = "form")

  if (status_code(resp) != 200) {
    warning("STRING API error for ppi_enrichment: ", status_code(resp))
    return(NULL)
  }

  fromJSON(content(resp, "text", encoding = "UTF-8"))
}

# Get interaction network
get_network <- function(proteins, species = SPECIES) {
  url <- paste0(STRING_API, "/json/network")

  resp <- POST(url, body = list(
    identifiers = paste(proteins, collapse = "\r"),
    species     = species,
    caller_identity = "ISF_project_PPI_analysis"
  ), encode = "form")

  if (status_code(resp) != 200) {
    warning("STRING API error for network: ", status_code(resp))
    return(NULL)
  }

  fromJSON(content(resp, "text", encoding = "UTF-8"))
}

# ==============================================================================
# 3. RESOLVE STRING IDs FOR ALL PANEL PROTEINS (BACKGROUND)
# ==============================================================================

cat("Resolving STRING identifiers for background proteins...\n")

resolve_to_string_ids <- function(proteins) {
  ids <- get_string_ids(proteins)
  if (is.null(ids)) return(character(0))
  ids$stringId
}

background_ids <- list()
for (ds in datasets) {
  cat("  ", ds, "panel:", length(data_list[[ds]]$background), "proteins\n")
  background_ids[[ds]] <- resolve_to_string_ids(data_list[[ds]]$background)
  cat("    Resolved:", length(background_ids[[ds]]), "STRING IDs\n")
  Sys.sleep(1)  # rate limiting
}

# ==============================================================================
# 4. RUN PPI ENRICHMENT PER MODULE
# ==============================================================================

cat("\nRunning PPI enrichment per module...\n")

results <- list()

for (ds in datasets) {
  gi <- data_list[[ds]]$gene_info
  modules <- unique(gi$moduleColor)
  modules <- modules[modules != "grey"]

  for (mod in modules) {

    proteins <- rownames(gi)[gi$moduleColor == mod]
    label <- paste0(ds, "_", mod)
    cat("  ", label, "(", length(proteins), "proteins )...")

    # PPI enrichment with panel background
    enrich <- get_ppi_enrichment(
      proteins            = proteins,
      background_proteins = background_ids[[ds]]
    )

    Sys.sleep(1)  # rate limiting

    if (is.null(enrich) || length(enrich) == 0) {
      cat(" API error, skipping\n")
      next
    }

    results[[label]] <- data.frame(
      Fluid                = ds,
      Module               = mod,
      N_proteins           = length(proteins),
      N_edges_observed     = enrich$number_of_edges,
      N_edges_expected     = enrich$expected_number_of_edges,
      Enrichment_ratio     = round(enrich$number_of_edges /
                                     max(enrich$expected_number_of_edges, 0.01), 2),
      PPI_enrichment_pval  = signif(enrich$p_value, 3),
      Average_node_degree  = round(enrich$average_node_degree, 2),
      N_nodes              = enrich$number_of_nodes,
      stringsAsFactors     = FALSE
    )

    cat(" edges:", enrich$number_of_edges,
        "vs expected:", round(enrich$expected_number_of_edges, 1),
        "| p =", signif(enrich$p_value, 3), "\n")
  }
}

# ==============================================================================
# 5. SUMMARY TABLE
# ==============================================================================

summary_df <- do.call(rbind, results)
rownames(summary_df) <- NULL
summary_df <- summary_df[order(summary_df$Fluid, summary_df$PPI_enrichment_pval), ]

cat("\n=== PPI ENRICHMENT SUMMARY (with panel background) ===\n")
print(summary_df, row.names = FALSE)

write.table(summary_df,
            file.path(out_dir, "fig5_PPI_enrichment_table.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ==============================================================================
# 6. FIGURE
# ==============================================================================

mod_colors <- c(
  turquoise = "#1B9E77", blue = "#377EB8", brown = "#A65628",
  yellow = "#FFD92F", green = "#4DAF4A"
)

summary_df$Label <- paste0(summary_df$Fluid, "\n", summary_df$Module)
summary_df$Sig <- ifelse(summary_df$PPI_enrichment_pval < 0.001, "***",
                  ifelse(summary_df$PPI_enrichment_pval < 0.01, "**",
                  ifelse(summary_df$PPI_enrichment_pval < 0.05, "*", "ns")))

# Panel A: Enrichment ratio (observed / expected edges)
p_ratio <- ggplot(summary_df, aes(x = reorder(Label, -Enrichment_ratio),
                                   y = Enrichment_ratio, fill = Module)) +
  geom_col(width = 0.7, color = "grey30", linewidth = 0.3) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_text(aes(label = Sig), vjust = -0.3, size = 4) +
  scale_fill_manual(values = mod_colors) +
  facet_wrap(~ Fluid, scales = "free_x") +
  labs(
    title = "PPI enrichment ratio (observed / expected edges)",
    subtitle = "Background = all proteins in the Olink panel for each fluid",
    x = NULL,
    y = "Enrichment ratio"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    strip.background = element_rect(fill = "grey90")
  )

# Panel B: Edges observed vs expected
edges_long <- rbind(
  data.frame(Label = summary_df$Label, Fluid = summary_df$Fluid,
             Module = summary_df$Module,
             Type = "Observed", Edges = summary_df$N_edges_observed),
  data.frame(Label = summary_df$Label, Fluid = summary_df$Fluid,
             Module = summary_df$Module,
             Type = "Expected", Edges = summary_df$N_edges_expected)
)

p_edges <- ggplot(edges_long, aes(x = reorder(Label, -Edges), y = Edges,
                                   fill = Type)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6,
           color = "grey30", linewidth = 0.3) +
  scale_fill_manual(values = c("Observed" = "#E53935", "Expected" = "#BDBDBD")) +
  facet_wrap(~ Fluid, scales = "free_x") +
  labs(
    title = "Protein-protein interactions: observed vs expected",
    x = NULL, y = "Number of edges"
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.background = element_rect(fill = "grey90")
  )

fig9 <- p_ratio / p_edges +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title = "STRING PPI enrichment with panel-corrected background",
    theme = theme(plot.title = element_text(face = "bold", size = 13))
  )

ggsave(file.path(out_dir, "fig5_PPI_summary.pdf"),
       fig9, width = 10, height = 9)

cat("\nFigure saved to:", file.path(out_dir, "fig5_PPI_summary.pdf"), "\n")

# ==============================================================================
# 7. SESSION INFO
# ==============================================================================

sink(file.path(base_dir, "code", "supplementary_analysis", "output", "session_info", "session_info_5_PPI.txt"))
cat("ISF project — STRING PPI enrichment with panel background\n")
cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("STRING API version:", STRING_VERSION, "\n")
cat("Species:", SPECIES, "(Homo sapiens)\n\n")
print(sessionInfo())
sink()
