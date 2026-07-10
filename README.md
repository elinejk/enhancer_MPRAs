# Enhancer MPRA comparison
Github repository containing scripts used to compare enhancer MPRAs performed in neural or neuronal cells.

## Data preparation
**EK241028_rsid_build_conversion.R**: uses the rsID to get coordinates in hg19

**EK241029_changeallelesbasedonstrand.R**: determines for each variant the alleles for the plus-strand

## Analyses
**EK260609_stats_metadata.R**: determines global overlap of tested and significant variants, creates metadata plots, and makes an upset plot for significant variants.

**EK260702_pairwise_pipeline.R**: the main script that is used to compare studies in a pairwise manner. It determines the replication rate, the positive rate, the jaccard index, and the effect size concordance and correlation. It both compares studies when significant variants are aggregated across conditions and cell types, and when each cell type and condition is considered its own separate "study".

**EK260703_pairwise_plots.R**: was used to generate the replication/jaccard index heatmaps and the plots related to the positive rate.

**EK260706_logFC_plots.R**: was used to generate the plots related to the variant effects: correlation/concordance heatmaps and dotplots.

