# renv::restore()
# 
# 
# if (!dir.exists("figures/")) {
#   dir.create("figures/")
# }
# 
# if (!dir.exists("data/")) {
#   dir.create("data/")
#   dir.create("data/cytof_objects")
# }
################################################################################
# Process and QC
################################################################################
source("source/revision_scripts/process_immune_runs.R")

################################################################################
# Identify cancer-enriched populations
################################################################################
source("source/revision_scripts/immune_runs_clustering.R")
source("source/revision_scripts/immune_runs_differential_abundance_lm.R")
# source("source/revision_scripts/all_samples_clustering_opacity_revision.R")

source("source/revision_scripts/immune_runs_cluster1_expression_heatmap.R")
source("source/revision_scripts/all_samples_cluster_expression_boxplots_revision.R")

################################################################################
# CTC detection
################################################################################
source("source/revision_scripts/immune_runs_ce_subclustering.R")
source("source/revision_scripts/immune_runs_cluster2_expression_heatmap.R")
source("source/revision_scripts/ce_subcluster_expression_boxplots_revision.R")

################################################################################
# CTC analysis
################################################################################
source("source/revision_scripts/immune_runs_ctcs_subtype_detection_heatmap.R")
source("source/revision_scripts/immune_runs_subtype_expression_heatmap.R")
# source("source/revision_scripts/subtype_expression_boxplots_revision.R")
# 
# source("source/revision_scripts/non_ctc_subtype_detection_heatmap.R")
# source("source/revision_scripts/non_ctc_subtype_expression_heatmap.R")
# source("source/revision_scripts/non_ctc_subtype_expression_boxplots.R")
# 
# source("source/revision_scripts/normal_subtype_detection_heatmap.R")
# source("source/revision_scripts/normal_subtype_expression_heatmap.R")
# source("source/revision_scripts/normal_subtype_expression_boxplots.R")
# 
# source("source/revision_scripts/all_cells_subtype_treatment_status_three_comparison.R")
# 
# ################################################################################
# # pRb of cell groups
# ################################################################################
# source("source/revision_scripts/ctcs_vs_normal_cells_expression.R")
# 
# ################################################################################
# # Treatment status analysis
# ################################################################################
# source("source/revision_scripts/treatment_status_expr_boxplots.R")
# source("source/revision_scripts/treatment_status_expr_heatmap.R")
# source("source/revision_scripts/treatment_status_subtype_barplots.R")
# 
# ################################################################################
# # Tarla analysis
# ################################################################################
# source("source/revision_scripts/pre_post_tarla_expr_boxplots.R")
# source("source/revision_scripts/pre_post_tarla_expr_heatmap.R")
# source("source/revision_scripts/pre_post_tarla_subtype_barplots.R")
# 
# ################################################################################
# # Longitudinal analysis
# ################################################################################
# source("source/revision_scripts/longitudinal_subtype_barplots.R")
# source("source/revision_scripts/longitudinal_expression_heatmap.R")
# 
# source("source/revision_scripts/ctc_subtype_treatment_proportion_barplot.R")
# 
# ################################################################################
# # Alluvial Plots
# ################################################################################
# source("source/revision_scripts/subtype_treatment_alluvial.R")
# source("source/revision_scripts/downsample_alluvial.R")
# 
# ################################################################################
# # Downsampling analysis
# ################################################################################
# source("source/revision_scripts/bootstrap_subtype_sampling.R")
# source("source/revision_scripts/downsampled_subtype_treatment_status_three_comparison.R")
# source("source/revision_scripts/downsampled_samples_subtype_barplots.R")
# 
# ################################################################################
# # Xenograft samples plots
# ################################################################################
# source("source/revision_scripts/xenograft_samples_barplots.R")
# source("source/revision_scripts/xenograft_samples_violin_plots.R")
# source("source/revision_scripts/xenograft_samples_heatmap.R")
# 
# # source("source/revision_scripts/pleural_effusion_heatmap.R")
# 
# ################################################################################
# # Calculate percent CTCs
# ################################################################################
# source("source/revision_scripts/calc_percent_ctcs.R")
# 
# 
# 
