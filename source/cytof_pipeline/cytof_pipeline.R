source("source/sclc_cytof_functions.R")
source("source/cytof_pipeline/create_cytof_sce_object.R")
source("source/cytof_pipeline/run_cytof_qc.R")
source("source/cytof_pipeline/initial_cluster_samples.R")
source("source/cytof_pipeline/cluster_differential_abundance.R")
source("source/cytof_pipeline/cluster1_heatmap.R")
source("source/cytof_pipeline/cluster1_violin_plots.R")
source("source/cytof_pipeline/ce_subclustering.R")
source("source/cytof_pipeline/cluster2_heatmap.R")
source("source/cytof_pipeline/cluster2_violin_plots.R")
source("source/cytof_pipeline/ctc_subtype_detection.R")
source("source/cytof_pipeline/ctc_subtype_heatmap.R")
source("source/cytof_pipeline/ctc_subtype_violin_plots.R")

run_cytof_pipeline_part1 <- function(OUTPUT_DIR = NULL,
                                EXPERIMENT_NAME = NULL,
                                FCS_DATA_PATH = NULL,
                                CYTOF_PANEL_PATH = NULL,
                                METADATA_FILE = NULL,
                                DOWNSAMPLE_QC = F,
                                CLUSTER_MARKERS = NULL,
                                HEATMAP_MARKERS = NULL){
  
  ################################################################################
  # Check for valid inputs
  ################################################################################
  
  if(is.null(FCS_DATA_PATH)){
    stop("Path to .fcs files required (FCS_DATA_PATH)")
  }
  
  if(is.null(CYTOF_PANEL_PATH)){
    stop("Path to cytof panel .csv file required (CYTOF_PANEL_PATH)")
  }
  
  if(is.null(METADATA_FILE)){
    stop("Path to cytof metadata .csv file required (METADATA_FILE)")
  }
  
  if(is.null(OUTPUT_DIR)){
    stop("Output directory required (OUTPUT_DIR)")
  }
  
  if(is.null(EXPERIMENT_NAME)){
    stop("Experiment name required (EXPERIMENT_NAME)")
  }
  
  if(is.null(CLUSTER_MARKERS)){
    message("No clustering markers provided. Using:")
    CLUSTER_MARKERS <- c()
  }
  
  if(is.null(HEATMAP_MARKERS)){
    message("No heatmap markers provided. Using:")
    HEATMAP_MARKERS <- c()
  }
  
  if(!DOWNSAMPLE_QC){
    message("No downsampling")
  }
  
  # Clean up markers
  CLUSTER_MARKERS <- cleanup_marker_names(CLUSTER_MARKERS)
  HEATMAP_MARKERS <- cleanup_marker_names(HEATMAP_MARKERS)
  
  # cat(HEATMAP_MARKERS,"\n")
  ################################################################################
  # Process and QC
  ################################################################################
  
  # debugonce(create_cytof_sce_object)
  create_cytof_sce_object(experiment_name = EXPERIMENT_NAME,
                          fcs_data_path = FCS_DATA_PATH,
                          cytof_panel_path = CYTOF_PANEL_PATH,
                          metadata_file = METADATA_FILE,
                          output_dir = OUTPUT_DIR)
  
  # debugonce(run_cytof_qc)
  run_cytof_qc(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_object_no_qc.rds")),
               experiment_name = EXPERIMENT_NAME,
               cytof_panel_path = CYTOF_PANEL_PATH,
               output_dir = OUTPUT_DIR,
               downsample = DOWNSAMPLE_QC)
  
  ################################################################################
  # Identify cancer-enriched populations
  ################################################################################
  
  
  # debugonce(initial_cluster_samples)
  initial_cluster_samples(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_object.rds")),
                          experiment_name = EXPERIMENT_NAME,
                          output_dir = OUTPUT_DIR,
                          markers_to_use = CLUSTER_MARKERS)
  
  

  
  
}

run_cytof_pipeline_part2 <- function(OUTPUT_DIR = NULL,
         EXPERIMENT_NAME = NULL,
         FCS_DATA_PATH = NULL,
         CYTOF_PANEL_PATH = NULL,
         METADATA_FILE = NULL,
         DOWNSAMPLE_QC = F,
         CLUSTER_MARKERS = NULL,
         HEATMAP_MARKERS = NULL,
         CLUSTER1_K = NULL){
  
  # Clean up markers
  CLUSTER_MARKERS <- cleanup_marker_names(CLUSTER_MARKERS)
  HEATMAP_MARKERS <- cleanup_marker_names(HEATMAP_MARKERS)
  
  cluster1_with_k(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_object_with_umap.rds")),
                  experiment_name = EXPERIMENT_NAME,
                  output_dir = OUTPUT_DIR,
                  markers_to_use = CLUSTER_MARKERS,
                  user_k_value = CLUSTER1_K)
  
  cluster_diff_abundance(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_object_with_cluster.rds")),
                         experiment_name = EXPERIMENT_NAME,
                         output_dir = OUTPUT_DIR)
  
  # debugonce(cluster1_heatmap)
  cluster1_heatmap(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_object_with_cluster.rds")),
                   experiment_name = EXPERIMENT_NAME,
                   output_dir = OUTPUT_DIR,
                   markers_to_use = HEATMAP_MARKERS)
  
  cluster1_violin_plots(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_object_with_cluster.rds")),
                        experiment_name = EXPERIMENT_NAME,
                        output_dir = OUTPUT_DIR,
                        markers_to_use = HEATMAP_MARKERS)
  
  ################################################################################
  # CTC detection
  ################################################################################

  ce_subclustering(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_object_with_cluster.rds")),
                   experiment_name = EXPERIMENT_NAME,
                   output_dir = OUTPUT_DIR,
                   markers_to_use = CLUSTER_MARKERS)
  
}

run_cytof_pipeline_part3 <- function(OUTPUT_DIR = NULL,
         EXPERIMENT_NAME = NULL,
         FCS_DATA_PATH = NULL,
         CYTOF_PANEL_PATH = NULL,
         METADATA_FILE = NULL,
         DOWNSAMPLE_QC = F,
         CLUSTER_MARKERS = NULL,
         HEATMAP_MARKERS = NULL,
         CLUSTER2_K = NULL){
  
  # Clean up markers
  CLUSTER_MARKERS <- cleanup_marker_names(CLUSTER_MARKERS)
  HEATMAP_MARKERS <- cleanup_marker_names(HEATMAP_MARKERS)
  
  cluster2_with_k(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_cancer_enriched_with_umap.rds")),
                  experiment_name = EXPERIMENT_NAME,
                  output_dir = OUTPUT_DIR,
                  markers_to_use = CLUSTER_MARKERS,
                  user_k_value = CLUSTER2_K)
  
  cluster2_heatmap(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_cancer_enriched_with_clusters.rds")),
                   experiment_name = EXPERIMENT_NAME,
                   output_dir = OUTPUT_DIR,
                   markers_to_use = HEATMAP_MARKERS)
  
  
  
  
}


run_cytof_pipeline_part4 <- function(OUTPUT_DIR = NULL,
                                     EXPERIMENT_NAME = NULL,
                                     FCS_DATA_PATH = NULL,
                                     CYTOF_PANEL_PATH = NULL,
                                     METADATA_FILE = NULL,
                                     DOWNSAMPLE_QC = F,
                                     CLUSTER_MARKERS = NULL,
                                     HEATMAP_MARKERS = NULL,
                                     CTC_CLUSTERS = NULL){
  
  # Clean up markers
  CLUSTER_MARKERS <- cleanup_marker_names(CLUSTER_MARKERS)
  HEATMAP_MARKERS <- cleanup_marker_names(HEATMAP_MARKERS)
  
  cluster2_violin_plots(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_cancer_enriched_with_clusters.rds")),
                        experiment_name = EXPERIMENT_NAME,
                        output_dir = OUTPUT_DIR,
                        markers_to_use = HEATMAP_MARKERS,
                        ctc_clusters = CTC_CLUSTERS)
  
  ################################################################################
  # CTC analysis
  ################################################################################
  ctc_subtype_detection(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_cancer_enriched_with_clusters.rds")),
                        experiment_name = EXPERIMENT_NAME,
                        output_dir = OUTPUT_DIR,
                        ctc_clusters = CTC_CLUSTERS)
  
  ctc_subtype_heatmap(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_ctcs_with_subtype.rds")),
                      experiment_name = EXPERIMENT_NAME,
                      output_dir = OUTPUT_DIR,
                      markers_to_use = HEATMAP_MARKERS)
  
  ctc_subtype_violin_plots(sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_ctcs_with_subtype.rds")),
                           experiment_name = EXPERIMENT_NAME,
                           output_dir = OUTPUT_DIR,
                           markers_to_use = HEATMAP_MARKERS)
}





# source("source/preprint_scripts/non_ctc_subtype_detection_heatmap.R")
# source("source/preprint_scripts/non_ctc_subtype_expression_heatmap.R")
# source("source/preprint_scripts/non_ctc_subtype_expression_boxplots.R")
# 
# source("source/preprint_scripts/normal_subtype_detection_heatmap.R")
# source("source/preprint_scripts/normal_subtype_expression_heatmap.R")
# source("source/preprint_scripts/normal_subtype_expression_boxplots.R")
# 
# source("source/preprint_scripts/all_cells_subtype_treatment_status_three_comparison.R")
# 
# ################################################################################
# # pRb of cell groups
# ################################################################################
# source("source/preprint_scripts/ctcs_vs_normal_cells_expression.R")
# 
# ################################################################################
# # Treatment status analysis
# ################################################################################
# source("source/preprint_scripts/treatment_status_expr_boxplots.R")
# source("source/preprint_scripts/treatment_status_expr_heatmap.R")
# source("source/preprint_scripts/treatment_status_subtype_barplots.R")
# 
# ################################################################################
# # Tarla analysis
# ################################################################################
# source("source/preprint_scripts/pre_post_tarla_expr_boxplots.R")
# source("source/preprint_scripts/pre_post_tarla_expr_heatmap.R")
# source("source/preprint_scripts/pre_post_tarla_subtype_barplots.R")
# 
# ################################################################################
# # Longitudinal analysis
# ################################################################################
# source("source/preprint_scripts/longitudinal_subtype_barplots.R")
# source("source/preprint_scripts/longitudinal_expression_heatmap.R")
# 
# source("source/preprint_scripts/ctc_subtype_treatment_proportion_barplot.R")
# 
# ################################################################################
# # Alluvial Plots
# ################################################################################
# source("source/preprint_scripts/subtype_treatment_alluvial.R")
# source("source/preprint_scripts/downsample_alluvial.R")
# 
# ################################################################################
# # Downsampling analysis
# ################################################################################
# source("source/preprint_scripts/bootstrap_subtype_sampling.R")
# source("source/preprint_scripts/downsampled_subtype_treatment_status_three_comparison.R")
# source("source/preprint_scripts/downsampled_samples_subtype_barplots.R")
# 
# ################################################################################
# # Xenograft samples plots
# ################################################################################
# source("source/preprint_scripts/xenograft_samples_barplots.R")
# source("source/preprint_scripts/xenograft_samples_violin_plots.R")
# source("source/preprint_scripts/xenograft_samples_heatmap.R")
# 
# # source("source/preprint_scripts/pleural_effusion_heatmap.R")
# 
# ################################################################################
# # Calculate percent CTCs
# ################################################################################
# source("source/preprint_scripts/calc_percent_ctcs.R")
# 
# 
# 
