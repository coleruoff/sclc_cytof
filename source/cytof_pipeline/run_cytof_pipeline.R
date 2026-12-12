################################################################################
# Set variables before running pipeline
################################################################################

OUTPUT_DIR <- "data/cytof_objects/immune_runs"
EXPERIMENT_NAME <- "immune_runs"
FCS_DATA_PATH <- "data/cytof_raw_data/immune_panel_runs"
CYTOF_PANEL_PATH <- "data/cytof_panel_tables/sclc_immune_panel.csv"
METADATA_FILE <- "data/cytof_metadata.csv"
DOWNSAMPLE_QC <- T
BATCH_CORRECT <- T

CLUSTER1_MARKERS <- c("ASCL1", "NeuroD1", "POU2F3", "E-Cad", "EpCAM","MUC-1","Vimentin","p-YAP1",
                     "KI67", "SSTR2","HLA-DR","TIGIT","IDO1", "DLL3","PDL1",
                     "CD8a",  "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16","TWIST1")


# CLUSTER1_MARKERS <- c("NEUROD1", "PDL1", "TWIST1","DLL3", "VIMENTIN", "CD44", "ECAD", "MUC1", "PRB", "CD24", "POU2F3","ASCL1")

HEATMAP1_MARKERS <- c("ASCL1", "NeuroD1", "POU2F3", "E-Cad", "EpCAM","MUC-1","Vimentin","p-YAP1",
                     "KI67", "SSTR2","HLA-DR","TIGIT","IDO1", "DLL3","PDL1",
                     "CD8a",  "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16","TWIST1")


CLUSTER2_MARKERS <- c("ASCL1", "NeuroD1", "POU2F3", "E-Cad", "EpCAM","MUC-1","Vimentin","p-YAP1",
                      "KI67", "SSTR2","HLA-DR","TIGIT","IDO1", "DLL3","PDL1",
                      "CD44", "CD38", "CD24","TWIST1")

HEATMAP2_MARKERS <- c("ASCL1", "NeuroD1", "POU2F3", "E-Cad", "EpCAM","MUC-1","Vimentin","p-YAP1",
                      "KI67", "SSTR2","HLA-DR","TIGIT","IDO1", "DLL3","PDL1",
                      "CD44", "CD38", "CD24","TWIST1","CD11B","CD16")

# CLUSTER2_MARKERS <- c("NeuroD1", "POU2F3", "E-Cad", "EpCAM","MUC-1","Vimentin","p-YAP1",
#                       "KI67", "SSTR2","HLA-DR","TIGIT","IDO1", "DLL3","PDL1",
#                       "CD44", "CD38", "CD24", "CD11b", "CD16")

HEATMAP2_MARKERS <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "E-Cad", "EpCAM","MUC-1","Vimentin","Twist1","PDL1","p-YAP1","CD44", "CD24")


# CLUSTER1_MARKERS <- c("PDL1","CD8a","CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16")
#                       
# HEATMAP1_MARKERS <- c("PDL1","CD8a","CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16")
# 
# CLUSTER1_MARKERS <- c("PDL1","CD8a","CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16")
# 
# HEATMAP1_MARKERS <- c("PDL1","CD8a","CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16")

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

CLUSTER1_K <- 12
# (e.g. 'CLUSTER1_K <- 12')
# debugonce(cluster1_with_k)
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

CLUSTER2_K <- 10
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

# CTC_CLUSTERS <- c(4,8,12)
# CTC_CLUSTERS <- c(1,4)

CTC_CLUSTERS <- c(1,2,3,4,5,6,7,8,9,10)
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
