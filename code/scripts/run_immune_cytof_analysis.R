renv::restore()
setwd("~/Documents/projects/sclc_cytof/")

# Create figures and processed data directories for Immune CyTOF analysis
dir.create("figures/immune_analysis", recursive = T, showWarnings = F)
dir.create("data/processed_data/immune_analysis", recursive = T, showWarnings = F)
dir.create("data/processed_data/immune_analysis/cytof_objects", recursive = T, showWarnings = F)

source("code/scripts/cytof_functions.R")
################################################################################
# Process and QC
################################################################################
source("code/analysis/immune_cytof_analysis/01_immune_process_samples.R")
source("code/analysis/immune_cytof_analysis/02_immune_samples_qc.R")

################################################################################
# Identify cancer-enriched populations -- Initial Clustering
################################################################################
source("code/analysis/immune_cytof_analysis/03_immune_initial_clustering.R")
source("code/analysis/immune_cytof_analysis/04_immune_differential_abundance_lm.R")
source("code/analysis/immune_cytof_analysis/05_immune_initial_clustering_opacity.R")

source("code/analysis/immune_cytof_analysis/06_immune_cluster1_expression_heatmap.R")
source("code/analysis/immune_cytof_analysis/07_immune_cluster1_expression_boxplots.R")

################################################################################
# CTC analysis
################################################################################
source("code/analysis/immune_cytof_analysis/immune_runs_ctcs_subtype_detection_heatmap.R")
source("code/analysis/immune_cytof_analysis/immune_runs_subtype_expression_heatmap.R")
source("code/analysis/immune_cytof_analysis/subtype_expression_boxplots_revision.R")

################################################################################
# Calculate percent CTCs
################################################################################
source("code/analysis/immune_cytof_analysis/calc_percent_ctcs.R")


################################################################################
# CTC detection
################################################################################
# source("code/analysis/immune_cytof_analysis/immune_ce_subclustering.R")
# source("code/analysis/immune_cytof_analysis/immune_runs_cluster2_expression_heatmap.R")
# source("code/analysis/immune_cytof_analysis/ce_subcluster_expression_boxplots_revision.R")
# 







################################################################################
################################################################################
################################################################################
################################################################################
# source("code/analysis/immune_cytof_analysis/non_ctc_subtype_detection_heatmap.R")
# source("code/analysis/immune_cytof_analysis/non_ctc_subtype_expression_heatmap.R")
# source("code/analysis/immune_cytof_analysis/non_ctc_subtype_expression_boxplots.R")
# 
# source("code/analysis/immune_cytof_analysis/normal_subtype_detection_heatmap.R")
# source("code/analysis/immune_cytof_analysis/normal_subtype_expression_heatmap.R")
# source("code/analysis/immune_cytof_analysis/normal_subtype_expression_boxplots.R")
# 
# source("code/analysis/immune_cytof_analysis/all_cells_subtype_treatment_status_three_comparison.R")
# 
# ################################################################################
# # pRb of cell groups
# ################################################################################
# source("code/analysis/immune_cytof_analysis/ctcs_vs_normal_cells_expression.R")
# 
# ################################################################################
# # Treatment status analysis
# ################################################################################
# source("code/analysis/immune_cytof_analysis/treatment_status_expr_boxplots.R")
# source("code/analysis/immune_cytof_analysis/treatment_status_expr_heatmap.R")
# source("code/analysis/immune_cytof_analysis/treatment_status_subtype_barplots.R")
# 
# ################################################################################
# # Tarla analysis
# ################################################################################
# source("code/analysis/immune_cytof_analysis/pre_post_tarla_expr_boxplots.R")
# source("code/analysis/immune_cytof_analysis/pre_post_tarla_expr_heatmap.R")
# source("code/analysis/immune_cytof_analysis/pre_post_tarla_subtype_barplots.R")
# 
# ################################################################################
# # Longitudinal analysis
# ################################################################################
# source("code/analysis/immune_cytof_analysis/longitudinal_subtype_barplots.R")
# source("code/analysis/immune_cytof_analysis/longitudinal_expression_heatmap.R")
# 
# source("code/analysis/immune_cytof_analysis/ctc_subtype_treatment_proportion_barplot.R")
# 
# ################################################################################
# # Alluvial Plots
# ################################################################################
# source("code/analysis/immune_cytof_analysis/subtype_treatment_alluvial.R")
# source("code/analysis/immune_cytof_analysis/downsample_alluvial.R")
# 
# ################################################################################
# # Downsampling analysis
# ################################################################################
# source("code/analysis/immune_cytof_analysis/bootstrap_subtype_sampling.R")
# source("code/analysis/immune_cytof_analysis/downsampled_subtype_treatment_status_three_comparison.R")
# source("code/analysis/immune_cytof_analysis/downsampled_samples_subtype_barplots.R")
# 
# ################################################################################
# # Xenograft samples plots
# ################################################################################
# source("code/analysis/immune_cytof_analysis/xenograft_samples_barplots.R")
# source("code/analysis/immune_cytof_analysis/xenograft_samples_violin_plots.R")
# source("code/analysis/immune_cytof_analysis/xenograft_samples_heatmap.R")
# 
# # source("code/analysis/immune_cytof_analysis/pleural_effusion_heatmap.R")
# 
# ################################################################################
# # Calculate percent CTCs
# ################################################################################
# source("code/analysis/immune_cytof_analysis/calc_percent_ctcs.R")
# 
# 
# 
