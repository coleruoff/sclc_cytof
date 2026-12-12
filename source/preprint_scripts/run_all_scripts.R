renv::restore()


if (!dir.exists("figures/")) {
  dir.create("figures/")
}

if (!dir.exists("data/")) {
  dir.create("data/")
  dir.create("data/cytof_objects")
}
################################################################################
# Process and QC
################################################################################
source("source/preprint_scripts/process_samples.R")
source("source/preprint_scripts/cytof_samples_qc.R")

################################################################################
# Identify cancer-enriched populations
################################################################################
source("source/preprint_scripts/all_samples_clustering.R")
source("source/preprint_scripts/differential_abundance_lm.R")
source("source/preprint_scripts/all_samples_clustering_opacity.R")

source("source/preprint_scripts/all_samples_cluster_expression_heatmap.R")
source("source/preprint_scripts/all_samples_cluster_expression_boxplots.R")

################################################################################
# CTC detection
################################################################################
source("source/preprint_scripts/ce_subclustering.R")
source("source/preprint_scripts/ce_subcluster_expression_heatmap.R")
source("source/preprint_scripts/ce_subcluster_expression_boxplots.R")

################################################################################
# CTC analysis
################################################################################
source("source/preprint_scripts/ctcs_subtype_detection_heatmap.R")
source("source/preprint_scripts/subtype_expression_heatmap.R")
source("source/preprint_scripts/subtype_expression_boxplots.R")

source("source/preprint_scripts/non_ctc_subtype_detection_heatmap.R")
source("source/preprint_scripts/non_ctc_subtype_expression_heatmap.R")
source("source/preprint_scripts/non_ctc_subtype_expression_boxplots.R")

source("source/preprint_scripts/normal_subtype_detection_heatmap.R")
source("source/preprint_scripts/normal_subtype_expression_heatmap.R")
source("source/preprint_scripts/normal_subtype_expression_boxplots.R")

source("source/preprint_scripts/all_cells_subtype_treatment_status_three_comparison.R")

################################################################################
# pRb of cell groups
################################################################################
source("source/preprint_scripts/ctcs_vs_normal_cells_expression.R")

################################################################################
# Treatment status analysis
################################################################################
source("source/preprint_scripts/treatment_status_expr_boxplots.R")
# source("source/preprint_scripts/treatment_status_expr_heatmap.R")
# source("source/preprint_scripts/treatment_status_subtype_barplots.R")

################################################################################
# Tarla analysis
################################################################################
source("source/preprint_scripts/pre_post_tarla_expr_boxplots.R")
source("source/preprint_scripts/pre_post_tarla_expr_heatmap.R")
source("source/preprint_scripts/pre_post_tarla_subtype_barplots.R")

################################################################################
# Longitudinal analysis
################################################################################
source("source/preprint_scripts/longitudinal_subtype_barplots.R")
source("source/preprint_scripts/longitudinal_expression_heatmap.R")

source("source/preprint_scripts/ctc_subtype_treatment_proportion_barplot.R")

 ################################################################################
# Alluvial Plots
################################################################################
source("source/preprint_scripts/subtype_treatment_alluvial.R")
source("source/preprint_scripts/downsample_alluvial.R")

################################################################################
# Downsampling analysis
################################################################################
source("source/preprint_scripts/bootstrap_subtype_sampling.R")
source("source/preprint_scripts/downsampled_subtype_treatment_status_three_comparison.R")
source("source/preprint_scripts/downsampled_samples_subtype_barplots.R")

################################################################################
# Xenograft samples plots
################################################################################
source("source/preprint_scripts/xenograft_samples_barplots.R")
source("source/preprint_scripts/xenograft_samples_violin_plots.R")
source("source/preprint_scripts/xenograft_samples_heatmap.R")

# source("source/preprint_scripts/pleural_effusion_heatmap.R")

################################################################################
# Calculate percent CTCs
################################################################################
source("source/preprint_scripts/calc_percent_ctcs.R")



