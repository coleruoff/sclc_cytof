renv::restore()
setwd("~/Documents/projects/sclc_cytof/")

# Create figures and processed data directories for SCLC CyTOF analysis
# dir.create("figures/sclc_analysis", recursive = T, showWarnings = F)
# dir.create("data/processed_data/sclc_analysis", recursive = T, showWarnings = F)
# dir.create("data/processed_data/sclc_analysis/cytof_objects", recursive = T, showWarnings = F)

source("code/scripts/cytof_functions.R")
################################################################################
# Process and QC
################################################################################
source("code/analysis/sclc_cytof_analysis/01_sclc_process_samples.R")
source("code/analysis/sclc_cytof_analysis/02_sclc_samples_qc.R")

################################################################################
# Identify cancer-enriched populations -- Initial Clustering
################################################################################
source("code/analysis/sclc_cytof_analysis/03_sclc_initial_clustering.R")
source("code/analysis/sclc_cytof_analysis/04_sclc_differential_abundance_lm.R")
source("code/analysis/sclc_cytof_analysis/05_sclc_initial_clustering_opacity.R")

source("code/analysis/sclc_cytof_analysis/06_sclc_cluster1_expression_heatmap.R")
source("code/analysis/sclc_cytof_analysis/07_sclc_cluster1_expression_boxplots.R")

################################################################################
# Identify CTC populations -- Secondary Clustering
################################################################################
source("code/analysis/sclc_cytof_analysis/08_sclc_cancer_enriched_clustering.R")

source("code/analysis/sclc_cytof_analysis/09_sclc_cluster2_expression_heatmap.R")
source("code/analysis/sclc_cytof_analysis/10_sclc_cluster2_expression_boxplots.R")

################################################################################
# CTC analysis
################################################################################
source("code/analysis/sclc_cytof_analysis/11_sclc_ctc_subtype_detection_heatmap.R")

source("code/analysis/sclc_cytof_analysis/12_subtype_expression_heatmap.R")
source("code/analysis/sclc_cytof_analysis/13_subtype_expression_boxplots.R")

source("code/analysis/sclc_cytof_analysis/non_ctc_subtype_detection_heatmap.R")
source("code/analysis/sclc_cytof_analysis/non_ctc_subtype_expression_heatmap.R")
source("code/analysis/sclc_cytof_analysis/non_ctc_subtype_expression_boxplots.R")

source("code/analysis/sclc_cytof_analysis/normal_subtype_detection_heatmap.R")
source("code/analysis/sclc_cytof_analysis/normal_subtype_expression_heatmap.R")
source("code/analysis/sclc_cytof_analysis/normal_subtype_expression_boxplots.R")

source("code/analysis/sclc_cytof_analysis/all_cells_subtype_treatment_status_three_comparison.R")

################################################################################
# pRb of cell groups
################################################################################
source("code/analysis/sclc_cytof_analysis/ctcs_vs_normal_cells_expression.R")

################################################################################
# Treatment status analysis
################################################################################
source("code/analysis/sclc_cytof_analysis/treatment_status_expr_boxplots.R")
source("code/analysis/sclc_cytof_analysis/treatment_status_expr_heatmap.R")
source("code/analysis/sclc_cytof_analysis/treatment_status_subtype_barplots.R")

################################################################################
# Tarla analysis
################################################################################
source("code/analysis/sclc_cytof_analysis/pre_post_tarla_expr_boxplots.R")
source("code/analysis/sclc_cytof_analysis/pre_post_tarla_expr_heatmap.R")
source("code/analysis/sclc_cytof_analysis/pre_post_tarla_subtype_barplots.R")

################################################################################
# Longitudinal analysis
################################################################################
source("code/analysis/sclc_cytof_analysis/longitudinal_subtype_barplots.R")
source("code/analysis/sclc_cytof_analysis/longitudinal_expression_heatmap.R")

source("code/analysis/sclc_cytof_analysis/ctc_subtype_treatment_proportion_barplot.R")

################################################################################
# Alluvial Plots
################################################################################
source("code/analysis/sclc_cytof_analysis/subtype_treatment_alluvial.R")
source("code/analysis/sclc_cytof_analysis/downsample_alluvial.R")

################################################################################
# Downsampling analysis
################################################################################
source("code/analysis/sclc_cytof_analysis/bootstrap_subtype_sampling.R")
source("code/analysis/sclc_cytof_analysis/downsampled_subtype_treatment_status_three_comparison.R")
source("code/analysis/sclc_cytof_analysis/downsampled_samples_subtype_barplots.R")

################################################################################
# Xenograft samples plots
################################################################################
source("code/analysis/sclc_cytof_analysis/xenograft_samples_barplots.R")
source("code/analysis/sclc_cytof_analysis/xenograft_samples_violin_plots.R")
source("code/analysis/sclc_cytof_analysis/xenograft_samples_heatmap.R")

# source("code/analysis/sclc_cytof_analysis/pleural_effusion_heatmap.R")

################################################################################
# Calculate percent CTCs
################################################################################
source("code/analysis/sclc_cytof_analysis/calc_percent_ctcs.R")



