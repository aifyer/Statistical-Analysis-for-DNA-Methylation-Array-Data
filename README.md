# Statistical Analysis for DNA Methylation Array Data

This repository contains statistical analysis scripts for a DNA methylation array project. The workflow focuses on identifying differential methylation positions and regions, performing downstream statistical analysis, conducting pathway enrichment analysis, and generating final visualizations.

## Project Overview

The analysis includes:

- DNA methylation array preprocessing and quality control
- Differential methylation position analysis
- Differential methylation region analysis
- DNA methylation age and related statistical analysis
- GSEA and ORA gene enrichment analysis
- Summary plots and final visualization outputs

## Analysis Components

### Differential Methylation Analysis

The methylation array workflow processes raw methylation array data, applies normalization, annotates methylation probes, and identifies differential methylation positions and regions between comparison groups.

### Statistical Analysis

The statistical analysis evaluates DNA methylation age-related measures, group-level differences, regression models, residual analysis, adjusted least-square means, and slope comparisons.

### Gene Enrichment Analysis

The enrichment workflow prepares ranked gene tables for GSEA and performs ORA-based pathway enrichment analysis across biological process, pathway, regulatory, and disease-related annotation sources.

### Visualization

The visualization scripts generate publication-oriented plots, including genomic annotation summaries, enrichment bar plots, regression plots, boxplots, and statistical comparison figures.


## Dependencies

The scripts use commonly adopted R and Bioconductor packages for methylation array analysis, statistical modeling, enrichment analysis, and visualization, including `minfi`, `sva`, `dplyr`, `ggplot2`, `clusterProfiler`, `ChIPseeker`, `emmeans`, and related annotation packages.
