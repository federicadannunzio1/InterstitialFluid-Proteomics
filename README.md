# ISF Proteomics Analysis

Analysis code for paired interstitial fluid (IF) and serum proteomics in type 2 diabetes (T2D).

## Overview

This repository contains the R scripts used to analyse paired serum and IF Olink targeted proteomics data (Inflammation and Cardiometabolic panels) from 34 participants with T2D and 34 controls. The analysis identifies a coordinated vascular-matrix protein network in IF that is not preserved in serum and relates to local LDL cholesterol and lipoprotein-retention traits.

## Repository structure

```
.
├── preprocessing/          # Sample list extraction from clinical data
│   └── 1_get_sample_lists.R
│
├── DEGs/                   # Differential abundance analysis
│   ├── 1_compute_degs.R                              # Welch t-tests, BH correction
│   ├── 2_compare_degs_IF_vs_SERUM.R                  # Cross-fluid DEG comparison
│   ├── 3_degs_in_wgcna_modules.R                     # Map DEGs to WGCNA modules
│   ├── 4_DEG_trait_correlations.R                     # DEG-clinical trait correlations
│   └── 5_perform_functional_enrichment_on_unique_degs.R  # enrichR on fluid-specific DEGs
│
├── WGCNA/                  # Weighted gene co-expression network analysis
│   ├── code/
│   │   ├── src/            # WGCNA framework (config, network construction, visualisation)
│   │   ├── find_driver_proteins.R      # Driver protein prioritisation (MM + GS criteria)
│   │   └── run_exportNetwork.R         # Network export
│   └── module_preservation/
│       └── scripts/        # Cross-fluid module preservation analysis
│
├── paper_figures/          # Main manuscript figure scripts
│   └── scripts/
│       ├── fig1_volcano.R              # Figure 1: T2D-control volcano plots
│       ├── fig2_architecture.R         # Figure 2: network architecture
│       ├── fig3_module_trait_heatmap.R  # Figure 2C,D: module-trait correlations
│       ├── fig4_preservation.R         # Figure 2E: cross-fluid preservation
│       ├── fig5_turquoise_proteins.R   # Figure 2F: IF turquoise module details
│       └── fig6_turquoise_enrichment.R # GO-BP enrichment for IF turquoise
│
└── supplementary_analysis/ # Supplementary figure and table scripts
    └── scripts/
        ├── 1_deg_overview.R                    # DEG Venn diagram and lollipop
        ├── 2_network_architecture_comparison.R # Fig S2A,B: kME, DEG-module overlap
        ├── 3_cross_fluid_trait_correlations.R  # Fig S1: extended trait heatmaps
        ├── 4_module_PCA.R                      # Fig S2D: module PCA
        ├── 5_module_PPI_STRING.R               # Fig S4: STRING PPI enrichment
        ├── 6a_driver_LDL_full_correlation.R    # Fig S5: driver-LDL correlations
        ├── 6b_driver_LDL_heatmap_clean.R       # Fig S5: clean heatmap version
        ├── 7_driver_interaction_tests.R        # Fig S6, Table S7: interaction + Steiger
        └── 8_drug_sensitivity_analysis.R       # Drug sensitivity (statins, metformin, DPP-4i)
```

## Data requirements

Scripts expect the following data directory structure at `~/Documents/projects/ISF/ISF_fede/data/`:

- `matrix/` — Expression matrices (`IF_joint.txt`, `SERUM_joint.txt`): proteins x samples, NPX values
- `traits/` — Clinical trait matrices (`Traits_IF.txt`, `Traits_SERUM.txt`)
- `list/` — Sample ID lists
- `samples_info_and_all_traits/` — Full clinical dataset including medication data

Data files are not included in this repository.

## Key dependencies

- R >= 4.3
- WGCNA, ggplot2, patchwork, pheatmap, ggrepel, readxl, enrichR, httr, jsonlite

## Analysis workflow

1. **Preprocessing**: Extract and align sample IDs across fluids
2. **Differential abundance**: Identify proteins differing between T2D and controls in each fluid
3. **WGCNA**: Construct co-expression networks separately in IF and serum
4. **Module preservation**: Evaluate whether IF modules are reproduced in serum
5. **Driver prioritisation**: Select proteins with high module membership and T2D association
6. **Driver-LDL correlations**: Relate drivers to IF LDL cholesterol and retention traits
7. **Formal tests**: Group x protein interaction and Steiger fluid-comparison tests
8. **Drug sensitivity**: Verify that findings are not driven by medication use
