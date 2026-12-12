################################################################################
# Set variables before running pipeline
################################################################################

OUTPUT_DIR <- "data/cytof_objects/preprint_runs"
EXPERIMENT_NAME <- "preprint_runs"
FCS_DATA_PATH <- "data/cytof_raw_data/preprint_runs"
CYTOF_PANEL_PATH <- "data/cytof_panel_tables/sclc_primary_panel.csv"
METADATA_FILE <- "data/cytof_metadata.csv"
DOWNSAMPLE_QC <- T


################################################################################
marker_info <- read.csv("data/cytof_panel_tables/sclc_primary_panel.csv")
marker_info <- data.frame(marker_info, stringsAsFactors = FALSE)

state_markers <- marker_info %>%
  dplyr::filter(marker_class == "state") %>%
  pull(antigen)

CLUSTER1_MARKERS <- state_markers

HEATMAP1_MARKERS <- state_markers


CLUSTER2_MARKERS <- state_markers

HEATMAP2_MARKERS <- state_markers

################################################################################
################################################################################
# PIPELINE
################################################################################
################################################################################

################################################################################
# Load pipeline functions
################################################################################
source("source/cytof_pipeline/cytof_pipeline.R")

################################################################################
# Clean up markers
################################################################################
CLUSTER1_MARKERS <- cleanup_marker_names(CLUSTER1_MARKERS)
HEATMAP1_MARKERS <- cleanup_marker_names(HEATMAP1_MARKERS)

CLUSTER2_MARKERS <- cleanup_marker_names(CLUSTER2_MARKERS)
HEATMAP2_MARKERS <- cleanup_marker_names(HEATMAP2_MARKERS)

################################################################################
# PART 1
################################################################################
# debugonce(run_cytof_pipeline_part1)
run_cytof_pipeline_part1(OUTPUT_DIR,
                         EXPERIMENT_NAME,
                         FCS_DATA_PATH,
                         CYTOF_PANEL_PATH,
                         METADATA_FILE,
                         DOWNSAMPLE_QC,
                         CLUSTER1_MARKERS,
                         HEATMAP1_MARKERS)

################################################################################
# Select CLUSTER1_K for initial clustering based on delta plot
################################################################################

CLUSTER1_K <- 8
# (e.g. 'CLUSTER1_K 12')

################################################################################
# PART 2
################################################################################
run_cytof_pipeline_part2(OUTPUT_DIR = OUTPUT_DIR,
                         EXPERIMENT_NAME = EXPERIMENT_NAME,
                         FCS_DATA_PATH = FCS_DATA_PATH,
                         CYTOF_PANEL_PATH = CYTOF_PANEL_PATH,
                         METADATA_FILE = METADATA_FILE,
                         HEATMAP1_MARKERS = HEATMAP1_MARKERS,
                         CLUSTER2_MARKERS = CLUSTER2_MARKERS,
                         CLUSTER1_K = CLUSTER1_K)

################################################################################
# Select CLUSTER2_K for secondary clustering based on 2nd delta plot
################################################################################

CLUSTER2_K <- 8
# (e.g. 'CLUSTER2_K 8')

################################################################################
# PART 3
################################################################################

run_cytof_pipeline_part3(OUTPUT_DIR,
                         EXPERIMENT_NAME,
                         FCS_DATA_PATH,
                         CYTOF_PANEL_PATH,
                         METADATA_FILE,
                         DOWNSAMPLE_QC,
                         CLUSTER2_MARKERS,
                         HEATMAP2_MARKERS,
                         CLUSTER2_K)

################################################################################
# Select CTC_CLUSTERS based on expression profile heatmap
# Heatmap saved here: 'figures/{experiment_name}_cancer_enriched_cluster_expression_heatmap.pdf'
################################################################################

CTC_CLUSTERS <- c(1,4,6,7,8)
# (e.g. 'CTC_CLUSTERS <- c(1,2,3)')

################################################################################
# PART 4
################################################################################
run_cytof_pipeline_part4(OUTPUT_DIR,
                         EXPERIMENT_NAME,
                         FCS_DATA_PATH,
                         CYTOF_PANEL_PATH,
                         METADATA_FILE,
                         DOWNSAMPLE_QC,
                         CLUSTER2_MARKERS,
                         HEATMAP2_MARKERS,
                         CTC_CLUSTERS)

################################################################################
# END
################################################################################
