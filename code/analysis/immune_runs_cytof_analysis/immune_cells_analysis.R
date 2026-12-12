source("source/sclc_cytof_functions.R")

set.seed(42)

cleanup_marker_names <- function(names){
  
  og_names <- names
  
  names <- unname(sapply(names, function(x) {
    ifelse(grepl("_",x),strsplit(x,"_")[[1]][2],x)
  }))
  
  names <- gsub("-","",names)
  
  names[is.na(names)] <- og_names[is.na(names)] 
  
  names <- toupper(names)
  
  # Replace "TWIST" with "TWIST1"
  names[grepl("TWIST",names)] <- "TWIST1"
  
  return(names)
}

create_metadata <- function(files,experiment_id){
  
  filenames <- as.character(files)
  
  # sample information
  data_id <- gsub("_norm_CD45-CD56\\+", "", gsub("\\.fcs$", "", filenames))
  
  data_id <- sapply(data_id, FUN = function(x) strsplit(x,"/")[[1]][length(strsplit(x,"/")[[1]])])
  
  data_id <- sapply(data_id, FUN = function(x) strsplit(x,"_")[[1]][1])
  
  data_id <- paste0(data_id,"_",experiment_id)
  
  experiment_metadata <- data.frame(cbind(filenames,data_id))
  rownames(experiment_metadata) <- NULL
  
  return(experiment_metadata)
}

fcs_data_path <- "data/cytof_raw_data/immune_panel_cd45/"
cytof_panel_path <- "data/cytof_panel_tables/sclc_immune_panel.csv"
metadata_file <- "data/cytof_metadata.csv"

################################################################################
# Read in experiment IDs
################################################################################

all_experiments <- list.files(fcs_data_path)
all_experiments <- all_experiments[grepl("experiment_",all_experiments)]

################################################################################
# Meta-data: marker information
################################################################################

marker_info <- read.csv(cytof_panel_path)
marker_info <- data.frame(marker_info, stringsAsFactors = FALSE)

marker_info$antigen <- cleanup_marker_names(marker_info$antigen)

marker_info$fcs_colname <- marker_info$antigen

# markers_to_use <- marker_info$antigen

################################################################################
# Read in all CyTOF files
################################################################################

all_metadata <- list()
all_files <- c()
all_flowsets <- list()

all_markers_list <- list()
curr_experiment <- all_experiments[1]
for(curr_experiment in all_experiments){
  cat(curr_experiment,"\n")
  curr_experiment_id <- strsplit(curr_experiment, "_")[[1]][2]
  
  # Get fcs file names of current experiment
  curr_files <- list.files(glue("{fcs_data_path}/{curr_experiment}"), pattern = "\\.fcs$", full.names = T)
  
  curr_flowSet <- read.flowSet(curr_files, transformation = FALSE, truncate_max_range = FALSE)
  
  curr_flowSet <- fsApply(curr_flowSet, function(ff) {
    
    ff@parameters@data$desc <- cleanup_marker_names(ff@parameters@data$desc)
    colnames(ff) <- ff@parameters@data$desc
    
    return(ff)
  })
  
  protein_names <- unname(curr_flowSet@frames[[curr_flowSet@phenoData@data$name[1]]]@parameters@data$desc)
  
  # Save current markers
  # all_markers_list[[curr_experiment]] <- colnames(curr_flowSet)
  all_markers_list[[curr_experiment]] <- protein_names
  
  # cat(sort(protein_names),"\n")
  
  # Append current flowset
  all_flowsets <- append(all_flowsets,curr_flowSet)
  
  # Append current file names
  all_files <- append(all_files, curr_files)
  
  # Create and append current metadata
  all_metadata <- append(all_metadata, list(create_metadata(curr_files,curr_experiment_id)))
}

shared_markers <- Reduce(intersect, all_markers_list)

marker_info <- marker_info %>% 
  filter(antigen %in% shared_markers)

# Subset flowSet to include only selected markers
# Apply subsetting to each flowFrame, use same markers for each experiment

all_subset_flowsets <- lapply(all_flowsets, function(curr_flowSet){
  curr_flowSet_subset <- fsApply(curr_flowSet, function(ff) {
    ff[, shared_markers]
  })
  
  return(curr_flowSet_subset)
})

final_flowset <- Reduce(rbind2, all_subset_flowsets)

# add clinical metadata
all_metadata <- do.call(rbind, all_metadata)
clinical_metadata <- read.csv(metadata_file)


# Select the clinical metadata rows and cols you want to keep
# clinical_metadata <- clinical_metadata[,2:13]

if(length(intersect(all_metadata$data_id, clinical_metadata$data_id))==0){
  stop("No overlap between .fcs files and metadata provided. Make sure all samples are in metadata.")
}

# Merge file info with metadata by data_id
all_metadata <- merge(clinical_metadata, all_metadata, by = "data_id")

# Trim filenames in metadata
# all_metadata$filenames <- sapply(all_metadata$filenames, FUN = function(x) strsplit(x, "/")[[1]][[4]])

all_metadata$filenames <- sapply(all_metadata$filenames, FUN = function(x) strsplit(x, "experiment_[0-9]+/")[[1]][[2]])

################################################################################
# Check for missing data
################################################################################

# Entries metadata CSV that don't have files
clinical_metadata$data_id[!clinical_metadata$data_id %in% all_metadata$data_id]

# Files that aren't in metadata csv
names(final_flowset@frames)[!names(final_flowset@frames) %in% all_metadata$filenames]

################################################################################
# Only retain files/samples that appear in both flowset and metadata
################################################################################
# pe_samples_to_keep <- c("SC443-1P")

# Filter out non-blood samples
# all_metadata <- all_metadata[all_metadata$sample_type == "blood" | all_metadata$collection_id %in% pe_samples_to_keep,]
all_metadata <- all_metadata[all_metadata$sample_type == "blood",]

files_to_keep <- intersect(all_metadata$filenames,names(final_flowset@frames))

final_flowset <- final_flowset[files_to_keep]

metadata_to_use <- all_metadata %>% 
  dplyr::filter(filenames %in% files_to_keep)

################################################################################
# Generate SingleCellExperiment object
################################################################################
#Get colnames for metadata factors
factor_colnames <- colnames(metadata_to_use)[-which(colnames(metadata_to_use) == "filenames")]
factor_colnames <- factor_colnames[-which(colnames(metadata_to_use) == "data_id")]

# construct SingleCellExperiment
sce <- prepData(final_flowset, panel = marker_info, md=metadata_to_use, features = marker_info$fcs_colname,
                md_cols = list(file = "filenames", id = "data_id", factors = factor_colnames),
                transform = T, FACS = T)

if(length(which(sce$tarla == "NA ")) > 0){
  sce$tarla[which(sce$tarla == "NA ")] <- NA
}

# dir.create(output_dir, showWarnings = F)

# saveRDS(sce, glue("{output_dir}/{experiment_name}_object_no_qc.rds"))

# message(glue("Object saved to: {output_dir}/{experiment_name}_object_no_qc.rds"))







markers_to_use <- marker_info[marker_info$marker_class!="none","antigen"]

# markers_to_use <- c(markers_to_use,"IR191")

cells_to_use <- sample(1:ncol(sce),400000)

downsampled_sce <- sce[,cells_to_use]

downsampled_sce <- CATALYST::cluster(downsampled_sce, features = markers_to_use,
                         xdim = 10, ydim = 10, maxK = 20, seed = 42)

downsampled_sce <- runDR(downsampled_sce, "UMAP", cells = 5e3, features = markers_to_use)

################################################################################
# Identify optimal number of clusters and assign cells
################################################################################
delta_plot <- downsampled_sce@metadata$delta_area
print(delta_plot)



plotDR(downsampled_sce,color_by = "meta11")

user_k_value <- 11

colData(downsampled_sce)$cluster1 <- cluster_ids(downsampled_sce, glue("meta{user_k_value}"))

plotDR(downsampled_sce,color_by = "cluster1")

plotDR(downsampled_sce,color_by = c("CD8A","CD4","CD16","HLADR","PDL1","CD11B","CD33"))

plotDR(downsampled_sce,color_by = c("HLADR","PDL1","CD11B","CD33"))

plotDR(downsampled_sce,color_by = markers_to_use)

markers_to_use
plotDR(downsampled_sce,color_by = "CD14")

heatmap <- create_expression_heatmap(downsampled_sce,group = "cluster1",markers = markers_to_use)
Heatmap(heatmap)

create_marker_boxplots(downsampled_sce,group = "cluster1",markers = markers_to_use)


################
# ------------------------------------------------------------
# 3. Median expression per cluster — the basis for annotation

# ------------------------------------------------------------

immune_sce <- downsampled_sce

all_markers <- rownames(immune_sce)
all_markers <- intersect(markers_to_use,rownames(immune_sce))

cluster_medians <- as.data.frame(t(as.matrix(assay(immune_sce, "exprs")))) %>%
  mutate(cluster = immune_sce$cluster1) %>%
  group_by(cluster) %>%
  summarise(across(all_of(all_markers), median), .groups = "drop")

# ------------------------------------------------------------
# 4. Score each cluster against canonical immune phenotypes
# ------------------------------------------------------------
# Each phenotype is a list of markers that should be +, -, or low
# Positivity is determined per-marker using the 60th percentile across
# clusters as the threshold (relative ranking is more robust than
# absolute cutoffs for CyTOF).
#
# You can edit / extend this list to match your biology of interest.

phenotypes <- list(
  
  # ---- T cells -------------------------------------------------
  "CD4 T helper" = list(
    pos = c("CD3", "CD4"),
    neg = c("CD8A", "CD16", "CD14", "CD33", "CD11B", "HLADR")
  ),
  
  "CD4 T helper (HLA-DR+)" = list(
    pos = c("CD3", "CD4", "HLADR"),
    neg = c("CD16", "CD14", "CD33", "CD11B")
  ),
  
  "CD8 T effector" = list(
    pos = c("CD3", "CD8A"),
    neg = c("CD4", "CD16", "CD14", "CD33", "CD11B", "HLADR")
  ),
  
  "CD8 T effector (HLA-DR+)" = list(
    pos = c("CD3", "CD8A", "HLADR"),
    neg = c("CD16", "CD14", "CD33", "CD11B")
  ),
  
  "DN T (gd-like)" = list(
    pos = c("CD3"),
    neg = c("CD4", "CD8A", "CD16", "CD14", "CD33", "CD11B", "HLADR")
  ),
  
  "T (CD4/CD8 unresolved)" = list(
    pos = c("CD3"),
    neg = c("CD16", "CD14", "CD33", "CD11B", "HLADR")
  ),
  
  # ---- NK cells ------------------------------------------------
  "NK (CD16+ CD11b+)" = list(
    pos = c("CD16", "CD11B"),
    neg = c("CD3", "CD4", "CD8A", "CD14", "HLADR")
  ),
  
  "NK (CD16-)" = list(
    pos = c(),
    neg = c("CD3", "CD4", "CD8A", "CD14", "CD11B", "HLADR")
  ),
  
  "NK CD16-dim" = list(
    pos = c("CD11b"),
    neg = c("CD3", "CD4", "CD14", "CD33")
  ),
  
  # ---- Myeloid -------------------------------------------------
  "M-MDSC (CD33+ CD11b-)" = list(
    pos = c("CD33"),
    neg = c("CD3", "CD8a", "CD16", "CD11b")
  ),
  
  "M-MDSC (CD14+ CD33+ CD11b+ HLA-DR+)" = list(
    pos = c("CD14", "CD33", "CD11B", "HLADR"),
    neg = c("CD3")
  ),
  
  # ---- B cells -------------------------------------------------
  "B cell" = list(
    pos = c("HLADR"),
    neg = c("CD3", "CD4", "CD8A", "CD16", "CD14", "CD33", "CD11B")
  ),
  
  "B cell (CD4-)" = list(
    pos = c("HLADR"),
    neg = c("CD3", "CD8A", "CD16", "CD14", "CD33", "CD11B")
  ),
  
  # ---- Dendritic cells ----------------------------------------
  "DC-like" = list(
    pos = c("CD33", "HLADR"),
    neg = c("CD3", "CD8A", "CD16", "CD11B")
  )
)

# Determine "positive" thresholds: use 60th percentile across clusters per marker
thresholds <- apply(cluster_medians[, all_markers], 2, function(x) quantile(x, 0.60))

score_cluster <- function(cluster_row, phenotype, thresholds) {
  pos_score <- if (length(phenotype$pos) > 0) {
    mean(sapply(phenotype$pos, function(m) {
      if (!m %in% names(cluster_row)) return(0)
      as.numeric(cluster_row[[m]] >= thresholds[m])
    }))
  } else 1
  
  neg_score <- if (length(phenotype$neg) > 0) {
    mean(sapply(phenotype$neg, function(m) {
      if (!m %in% names(cluster_row)) return(0)
      as.numeric(cluster_row[[m]] <  thresholds[m])
    }))
  } else 1
  
  # Combined: both positive and negative criteria must be met
  (pos_score + neg_score) / 2
}

score_mat <- sapply(names(phenotypes), function(pname) {
  apply(cluster_medians, 1, function(r) {
    score_cluster(as.list(r), phenotypes[[pname]], thresholds)
  })
})
rownames(score_mat) <- cluster_medians$cluster

# Best-matching phenotype per cluster
best_match <- apply(score_mat, 1, function(s) {
  names(which.max(s))
})
best_score <- apply(score_mat, 1, max)

annotation_df <- data.frame(
  cluster = cluster_medians$cluster,
  n_cells = as.numeric(table(immune_sce$cluster)[cluster_medians$cluster]),
  best_match = best_match,
  match_score = round(best_score, 2),
  second_best = sapply(seq_len(nrow(score_mat)), function(i) {
    s <- sort(score_mat[i, ], decreasing = TRUE)
    paste0(names(s)[2], " (", round(s[2], 2), ")")
  })
)
annotation_df <- annotation_df %>% arrange(desc(n_cells))

cat("\nCluster annotations:\n")
print(annotation_df)

cluster_cell_type_mapping <- annotation_df %>% 
  select(cluster,best_match) %>% 
  rename("cluster1"="cluster","cell_type"="best_match")


colData(immune_sce)$cell_type <- sapply(immune_sce$cluster1, function(x) cluster_cell_type_mapping$cell_type[cluster_cell_type_mapping$cluster1==x])


plotDR(immune_sce, color_by = "cell_type")





plot_df <- colData(immune_sce) %>% 
  as.data.frame() %>% 
  count(patient_id,collection_id,sample_num,cell_type) %>% 
  group_by(collection_id) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq = n/total) 
  mutate(sample_num = as.numeric(sample_num))



ggplot(plot_df)+
  geom_col(aes(x=sample_num,y=freq,fill=cell_type))+
  facet_wrap(~patient_id,scales="free_x")

long_patients <- colData(immune_sce) %>% 
  as.data.frame() %>% 
  count(patient_id,sample_num) %>% 
  count(patient_id) %>% 
  filter(n>1) %>% 
  pull(patient_id) %>% 
  as.character()




plot_df <- colData(immune_sce) %>% 
  as.data.frame() %>% 
  filter(patient_id %in% long_patients) %>% 
  count(patient_id,collection_id,sample_num,cell_type) %>% 
  group_by(collection_id) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq = n/total) 


ggboxplot(plot_df,x="sample_num",y="freq",fill="cell_type")+
  facet_wrap(~cell_type, scales="free")








long_patients <- colData(immune_sce) %>% 
  as.data.frame() %>% 
  count(patient_id,tarla) %>% 
  count(patient_id) %>% 
  filter(n>1) %>% 
  pull(patient_id) %>% 
  as.character()


colnames(colData(immune_sce))


summary(as.data.frame(colData(immune_sce)))

plot_df <- colData(immune_sce) %>% 
  as.data.frame() %>% 
  # filter(patient_id %in% long_patients) %>% 
  count(age,collection_id, cell_type) %>% 
  # filter(tarla %in% c("pre","post")) %>% 
  group_by(age,collection_id) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq = n/total) 


ggboxplot(plot_df,x="age",y="freq",add='jitter')+
  facet_wrap(~cell_type, scales="free")+
  stat_compare_means()


ggplot(plot_df,x="treatment_status",y="freq",fill="cell_type")+
  facet_wrap(~cell_type, scales="free")



























