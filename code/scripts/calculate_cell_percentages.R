ctcs <- readRDS("data/processed_data/sclc_analysis/cytof_objects/ctcs_with_subtype.rds")


sce <- readRDS("data/processed_data/sclc_analysis/cytof_objects/sclc_all_samples_object.rds")

cancer_enriched <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")


ncol(ctcs)/ncol(sce)

ncol(ctcs)/sum(colData(sce)$condition=="cancer")

ncol(ctcs)/ncol(cancer_enriched)
sce$condition %>% table()



sce <- readRDS("data/processed_data/sclc_analysis/cytof_objects/sclc_all_samples_with_clusters.rds")

cancer_enriched_clusters <- readRDS("data/processed_data/sclc_analysis/sclc_cancer_enriched_clusters.rds")

################################################################################
# Subset to cancer cells in cancer_enriched cluster
################################################################################
cancer_enriched <- sce[,colData(sce)$cluster1 %in% cancer_enriched_clusters]

ncol(ctcs)/ncol(cancer_enriched)

#################

cancer_enriched <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")

#Subset to clusters with known CTC marker profiles
ctcs <- cancer_enriched[,cancer_enriched$cluster2 %in% c(2,4,5,6,7,8)] # preprint clusters


sce <- readRDS("data/processed_data/sclc_analysis/cytof_objects/sclc_all_samples_with_clusters.rds")

cancer_enriched_clusters <- readRDS("data/processed_data/sclc_analysis/sclc_cancer_enriched_clusters.rds")

################################################################################
# Subset to cancer cells in cancer_enriched cluster
################################################################################
cancer_enriched <- sce[,colData(sce)$cluster1 %in% cancer_enriched_clusters]
cancer_enriched <- cancer_enriched[,colData(cancer_enriched)$condition == "cancer"]

ncol(ctcs)/ncol(cancer_enriched)





################################################################################
################################################################################

# Immune analysis

sce <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_all_samples_with_clusters.rds")


num_ctcs <- sum(colData(sce)$cluster1 %in% c(7))

total_cells_from_sclc_samples <- sum(colData(sce)$condition=="cancer")

total_cells <- ncol(sce)



num_ctcs/total_cells_from_sclc_samples

num_ctcs/total_cells
