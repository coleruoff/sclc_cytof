source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only_wo_ido1"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only_wo_ido1"

dir.create(dataDirectory, recursive = T, showWarnings = F)
dir.create(plotDirectory, recursive = T, showWarnings = F)

dir.create(glue("{dataDirectory}/output_fcs_files"), recursive = T, showWarnings = F)

################################################################################
# Read in CyTOF data with cluster assignments
################################################################################

sce <- readRDS(glue("{dataDirectory}/cytof_objects/immune_sclc_samples_wo_ido1_with_clusters.rds"))

fcs <- CATALYST::sce2fcs(sce, split_by = "cluster1")

write.flowSet(fcs, outdir = glue("{dataDirectory}/output_fcs_files/immune_sclc_samples_wo_ido1_cluster1_fcs_files"))

################################################################################