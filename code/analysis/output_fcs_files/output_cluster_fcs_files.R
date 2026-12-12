source("source/sclc_cytof_functions.R")

################################################################################

sce <- readRDS("data/processed_data/sclc_analysis/cytof_objects/sclc_all_samples_object.rds")

fcs <- CATALYST::sce2fcs(sce, split_by = "patient_id")

write.flowSet(fcs, outdir = "data/output_fcs_files/cluster1_input_patient_fcs_files")

################################################################################

cluster1_sce <- readRDS("data/processed_data/sclc_analysis/cytof_objects/sclc_all_samples_with_clusters.rds")

fcs <- CATALYST::sce2fcs(cluster1_sce, split_by = "cluster1")

write.flowSet(fcs, outdir = "data/output_fcs_files/cluster1_fcs_files")

################################################################################

cancer_enriched <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")

fcs <- CATALYST::sce2fcs(cancer_enriched, split_by = "cluster2")

write.flowSet(fcs, outdir = "data/output_fcs_files/cluster2_fcs_files")