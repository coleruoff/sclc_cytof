################################################################################
# Set variables before running pipeline
################################################################################

OUTPUT_DIR <- "data/cytof_objects/immune_runs"
EXPERIMENT_NAME <- "immune_runs"
FCS_DATA_PATH <- "data/cytof_raw_data/immune_panel_runs"
CYTOF_PANEL_PATH <- "data/cytof_panel_tables/sclc_immune_panel.csv"
METADATA_FILE <- "data/cytof_metadata.csv"
DOWNSAMPLE_QC <- F

CLUSTER_MARKERS <- c("ASCL1", "NeuroD1", "POU2F3", "E-Cad", "EpCAM","MUC-1","Vimentin","p-YAP1",
                     "KI67", "SSTR2","HLA-DR","TIGIT","IDO1", 
                     "CD8a",  "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16")

HEATMAP_MARKERS <- c("ASCL1", "NeuroD1", "POU2F3", "E-Cad", "EpCAM","MUC-1","Vimentin","p-YAP1",
                     "KI67","p-Rb", "p53", "SSTR2","HLA-DR","TIGIT","IDO1", 
                     "CD8a",  "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11b", "CD33", "CD16")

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
# PART 1
################################################################################
run_cytof_pipeline_part1(OUTPUT_DIR,
                   EXPERIMENT_NAME,
                   FCS_DATA_PATH,
                   CYTOF_PANEL_PATH,
                   METADATA_FILE,
                   DOWNSAMPLE_QC,
                   CLUSTER_MARKERS,
                   HEATMAP_MARKERS)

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
                         CLUSTER_MARKERS = CLUSTER_MARKERS,
                         HEATMAP_MARKERS = HEATMAP_MARKERS,
                         CLUSTER1_K = CLUSTER1_K)

################################################################################
# Select CLUSTER2_K for secondary clustering based on 2nd delta plot
################################################################################

CLUSTER2_K <- 5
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
                         CLUSTER_MARKERS,
                         HEATMAP_MARKERS,
                         CLUSTER2_K)

################################################################################
# Select CTC_CLUSTERS based on expression profile heatmap
# Heatmap saved here: 'figures/{experiment_name}_cancer_enriched_cluster_expression_heatmap.pdf'
################################################################################

CTC_CLUSTERS <- c(2,4,5)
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
                         CLUSTER_MARKERS,
                         HEATMAP_MARKERS,
                         CTC_CLUSTERS)

################################################################################
# END
################################################################################
