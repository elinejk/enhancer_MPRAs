# Enhancer MPRA comparison
Github repository containing scripts used to compare enhancer MPRAs performed in neural or neuronal cells.

## Data preparation
**EK241028_rsid_build_conversion.R**: uses the rsID to get coordinates in hg19

**EK241029_changeallelesbasedonstrand.R**: determines for each variant the alleles for the plus-strand

## Analyses
**EK260609_stats_metadata.R**: determines global overlap of tested and significant variants, creates metadata plots, and makes an upset plot for significant variants.

**EK260429_pairwise_pipeline.R**: the main script that is used to compare studies in a pairwise manner. It determines the replication rate, the positive rate, the jaccard index, and the effect size concordance and correlation.

**EK260527_replication_celltype_split.R**: was used to determine the replication rate and positive rate for each cell type used by Guo et al.

