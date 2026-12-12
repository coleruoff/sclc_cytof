# Loading packages
library(cyCombine)
library(tidyverse)

# Set a seed for reproducibility
set.seed(42)

# Set a combined size for UMAPs
umap_size = 50000

panel1 <- read_csv("data/cytof_panel_tables/sclc_primary_panel.csv")
panel2 <- read_csv("data/cytof_panel_tables/sclc_immune_panel.csv")
colnames(panel1) <- colnames(panel2) <- c("Channel","Marker","Type")

panel1$Marker[panel1$Marker=="Twist"] <- "Twist-1"

# Extracting the markers
markers1 <- panel1 %>%
  filter(Type != "none") %>%
  pull(Marker) %>%
  str_remove_all("[ _-]") %>% 
  toupper()

markers2 <- panel2 %>%
  filter(Type != "none") %>%
  pull(Marker) %>%
  str_remove_all("[ _-]") %>% 
  toupper()

# Defining overlap
overlap_markers <- intersect(markers1, markers2)
overlap_markers


overlap_markers <- cleanup_marker_names(overlap_markers)

###############################################################################
# Read in experiment IDs
################################################################################
fcs_data_path <- "data/cytof_raw_data/preprint_runs/"
metadata_file <- "data/cytof_metadata.csv"

all_experiments <- list.files(fcs_data_path)
all_experiments <- all_experiments[grepl("experiment_",all_experiments)]

################################################################################
# Meta-data: marker information
################################################################################

# marker_info <- read.csv(cytof_panel_path)
# marker_info <- data.frame(marker_info, stringsAsFactors = FALSE)
# 
# marker_info$antigen <- cleanup_marker_names(marker_info$antigen)
# 
# marker_info$fcs_colname <- marker_info$antigen

# markers_to_use <- marker_info$antigen

################################################################################
# Read in all CyTOF files
################################################################################

all_metadata <- list()
all_files <- c()
all_flowsets <- list()

all_markers_list <- list()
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

# marker_info <- marker_info %>% 
#   filter(antigen %in% shared_markers)

# Subset flowSet to include only selected markers
# Apply subsetting to each flowFrame, use same markers for each experiment

all_subset_flowsets <- lapply(all_flowsets, function(curr_flowSet){
  curr_flowSet_subset <- fsApply(curr_flowSet, function(ff) {
    ff[, shared_markers]
  })
  
  return(curr_flowSet_subset)
})

final_flowset <- Reduce(rbind2, all_subset_flowsets)

# Merge all flowsets together
# final_flowset <- Reduce(rbind2, all_flowsets)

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


colnames(all_metadata)




# Preparing the expression data
markers1 <- markers1[markers1 %in% colnames(final_flowset)]

dfci1 <- prepare_data(flowset = final_flowset,
                      metadata = all_metadata,
                      filename_col = "filenames",
                      batch_ids = "experiment_id",
                      condition = "condition",
                      markers = markers1,
                      derand = TRUE,
                      down_sample = FALSE)


################################################################################
################################################################################
################################################################################
################################################################################

###############################################################################
# Read in experiment IDs
################################################################################
fcs_data_path <- "data/cytof_raw_data/immune_panel_runs/"
metadata_file <- "data/cytof_metadata.csv"

all_experiments <- list.files(fcs_data_path)
all_experiments <- all_experiments[grepl("experiment_",all_experiments)]

################################################################################
# Meta-data: marker information
################################################################################

# marker_info <- read.csv(cytof_panel_path)
# marker_info <- data.frame(marker_info, stringsAsFactors = FALSE)
# 
# marker_info$antigen <- cleanup_marker_names(marker_info$antigen)
# 
# marker_info$fcs_colname <- marker_info$antigen

# markers_to_use <- marker_info$antigen

################################################################################
# Read in all CyTOF files
################################################################################

all_metadata <- list()
all_files <- c()
all_flowsets <- list()

all_markers_list <- list()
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

# marker_info <- marker_info %>% 
#   filter(antigen %in% shared_markers)

# Subset flowSet to include only selected markers
# Apply subsetting to each flowFrame, use same markers for each experiment

all_subset_flowsets <- lapply(all_flowsets, function(curr_flowSet){
  curr_flowSet_subset <- fsApply(curr_flowSet, function(ff) {
    ff[, shared_markers]
  })
  
  return(curr_flowSet_subset)
})

final_flowset <- Reduce(rbind2, all_subset_flowsets)

# Merge all flowsets together
# final_flowset <- Reduce(rbind2, all_flowsets)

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


colnames(all_metadata)




# Preparing the expression data
markers2 <- markers2[markers2 %in% colnames(final_flowset)]

dfci2 <- prepare_data(flowset = final_flowset,
                      metadata = all_metadata,
                      filename_col = "filenames",
                      batch_ids = "experiment_id",
                      condition = "condition",
                      markers = markers2,
                      derand = TRUE,
                      down_sample = FALSE)

################################################################################
################################################################################
################################################################################
################################################################################
################################################################################

data_dir <- "temp"

detect_batch_effect(dfci1,
                    batch_col = 'batch',
                    out_dir = paste0(data_dir, '/batch_effect_check'), 
                    seed = 434,
                    name = 'DFCI panel 1 data')


detect_batch_effect(dfci2,
                    batch_col = 'batch',
                    out_dir = paste0(data_dir, '/batch_effect_check'), 
                    seed = 434,
                    name = 'DFCI panel 2 data')

################################################################################
dfci1_bc <- dfci1 %>%
  batch_correct(covar = "condition",
                xdim = 8,
                ydim = 8,
                norm_method = 'scale',
                markers = markers1)

# dfci1_bc <- dfci1

dfci1_bc_som <- dfci1_bc$label

set.seed(42)
dfci1_sliced <- dfci1 %>%
  dplyr::slice_sample(n = umap_size)

dfci1_bc_sliced <- dfci1_sliced %>%
  select(id) %>%
  dplyr::left_join(dfci1_bc, by = "id")


# UMAP plot uncorrected
umap1 <- dfci1_sliced %>%
  plot_dimred(name = "uncorrected (panel 1)", type = "umap", markers = markers1)

# UMAP plot corrected
umap2 <- dfci1_bc_sliced %>%
  plot_dimred(name = "corrected (panel 1)", type = "umap", markers = markers1)

# Show plots
cowplot::plot_grid(umap1, umap2)

# Plot density before/after
plot_density(uncorrected = dfci1,
             corrected = dfci1_bc,
             markers = markers1,
             format = 1, ncol = 6)

# Generate labels for EMD evaluation
labels <- dfci1_bc %>%
  create_som(seed = 42,
             xdim = 8,
             ydim = 8,
             markers = markers1)

# Add labels to datasets
dfci1_bc <- dfci1_bc %>%
  dplyr::mutate(som = labels)
celltype_col <- "som"

dfci1 <- dfci1_bc %>%
  dplyr::select(id, all_of(celltype_col)) %>%
  dplyr::left_join(dfci1, by = "id")


# Evaluate Earth Movers Distance
emd_val1 <- dfci1 %>%
  evaluate_emd(dfci1_bc, markers = markers1, cell_col = celltype_col)

# Show plots
cowplot::plot_grid(emd_val1$violin, emd_val1$scatterplot)
################################################################################
# Run batch correction for panel 2
dfci2_bc <- dfci2 %>%
  batch_correct(covar = "condition",
                xdim = 8,
                ydim = 8,
                norm_method = 'scale',
                markers = markers2)

dfci2_bc_som <- dfci2_bc$label

# Downsampling and making pre- and post-correction UMAPs for panel 2 data
set.seed(42)
dfci2_sliced <- dfci2 %>%
  dplyr::slice_sample(n = umap_size)

dfci2_bc_sliced <- dfci2_sliced %>%
  select(id) %>%
  dplyr::left_join(dfci2_bc, by = "id")


# UMAP plot uncorrected
umap1 <- dfci2_sliced %>%
  plot_dimred(name = "uncorrected (panel 2)", type = "umap", markers = markers2)

# UMAP plot corrected
umap2 <- dfci2_bc_sliced %>%
  plot_dimred(name = "corrected (panel 2)", type = "umap", markers = markers2)


# Show plots
cowplot::plot_grid(umap1, umap2)

# Plot density before/after
plot_density(uncorrected = dfci2,
             corrected = dfci2_bc,
             markers = markers2,
             format = 1, ncol = 5)

##############
# Generate a combined tibble for the two datasets


overlap_markers <- overlap_markers[overlap_markers %in% intersect(colnames(dfci1_bc),colnames(dfci2_bc))]

df <- rbind(dfci1_bc[,c(overlap_markers, 'sample', 'condition')], 
            dfci2_bc[,c(overlap_markers, 'sample', 'condition')]) %>%
  mutate('batch' = c(rep(1, nrow(dfci1_bc)), rep(2, nrow(dfci2_bc))),
         'id' = 1:(nrow(dfci1_bc)+nrow(dfci2_bc)))

# Make sample names unique (some of the same samples are stained with panel 1 and panel 2)
df$sample <- paste0(df$batch, '-', df$sample)


# Batch correct based on overlapping markers
co_corrected <- batch_correct(df,
                              covar = "condition",
                              xdim = 8,
                              ydim = 8,
                              norm_method = 'scale',
                              markers = overlap_markers)

co_corrected_som <- co_corrected$label

set.seed(42)
df_sliced <- df %>%
  dplyr::slice_sample(n = umap_size)

co_corrected_sliced <- df_sliced %>%
  select(id) %>%
  dplyr::left_join(co_corrected, by = "id")


# UMAP plot uncorrected
umap1 <- df_sliced %>%
  plot_dimred(name = "uncorrected (combined)", type = "umap", markers = overlap_markers)

# UMAP plot corrected
umap2 <- co_corrected_sliced %>%
  plot_dimred(name = "corrected (combined)", type = "umap", markers = overlap_markers)


# Show plots
cowplot::plot_grid(umap1, umap2)

# Plot density before/after
plot_density(uncorrected = df,
             corrected = co_corrected,
             markers = overlap_markers,
             format = 2, ncol = 5)



dim(co_corrected)



dfci1_bc

dfci2_bc

co_corrected
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(S4Vectors)
  library(CATALYST)
  library(dplyr)
})

# ============================================================
# 1. Identify panel-specific (non-overlap) markers
# ============================================================
markers1_only <- setdiff(markers1, overlap_markers)
markers2_only <- setdiff(markers2, overlap_markers)

# ============================================================
# 2. Tag each panel's batch-corrected data with source panel
# ============================================================
dfci1_bc <- dfci1_bc %>% mutate(panel = "panel1")
dfci2_bc <- dfci2_bc %>% mutate(panel = "panel2")

# Make sample names unique (same as done before co_correction)
dfci1_bc <- dfci1_bc %>% mutate(sample = paste0("1-", sample))
dfci2_bc <- dfci2_bc %>% mutate(sample = paste0("2-", sample))

# ============================================================
# 3. Build a full-marker matrix, filling NAs for panel-specific
#    markers in cells from the other panel
# ============================================================
all_markers <- union(markers1, markers2)

# Helper: add missing marker columns as NA
pad_markers <- function(df, needed_markers) {
  missing <- setdiff(needed_markers, colnames(df))
  for (m in missing) df[[m]] <- NA_real_
  df
}

# Align co_corrected IDs back to panel sources
# co_corrected rows 1:nrow(dfci1_bc) are panel1, remainder are panel2
n1 <- nrow(dfci1_bc)
n2 <- nrow(dfci2_bc)

co_corrected <- co_corrected %>%
  mutate(
    panel = c(rep("panel1", n1), rep("panel2", n2)),
    orig_id = c(dfci1_bc$id, dfci2_bc$id)
  )

# Pull panel-specific markers from the within-panel corrected data
# (these were corrected in the first pass but not included in co_correction)
panel1_specific <- dfci1_bc %>%
  select(id, all_of(markers1_only)) %>%
  rename(orig_id = id)

panel2_specific <- dfci2_bc %>%
  select(id, all_of(markers2_only)) %>%
  rename(orig_id = id)

# Join panel-specific markers back onto co_corrected
combined <- co_corrected %>%
  left_join(panel1_specific, by = "orig_id") %>%
  left_join(panel2_specific, by = "orig_id")

# ============================================================
# 4. Build expression matrix: all_markers x cells
# ============================================================
meta_cols <- c("id", "label", "batch", "sample", "condition",
               "panel", "orig_id")
# Keep only cols that actually exist
meta_cols <- intersect(meta_cols, colnames(combined))

marker_cols_final <- intersect(all_markers, colnames(combined))

E <- t(as.matrix(combined[, marker_cols_final]))
mode(E) <- "numeric"
colnames(E) <- paste0("cell_", seq_len(ncol(E)))
rownames(E) <- marker_cols_final

# ============================================================
# 5. colData
# ============================================================
cd <- DataFrame(combined[, meta_cols])
rownames(cd) <- colnames(E)
cd$sample_id <- factor(cd$sample)
cd$batch     <- factor(cd$batch)
cd$panel     <- factor(cd$panel)

# ============================================================
# 6. rowData: combined panel annotation
# ============================================================
# Build a unified panel table flagging which panel each marker came from
panel_combined <- bind_rows(
  panel1 %>% mutate(source_panel = "panel1"),
  panel2 %>% mutate(source_panel = "panel2")
) %>%
  mutate(Marker = Marker %>% str_remove_all("[ _-]") %>% toupper()) %>%
  filter(Marker %in% marker_cols_final) %>%
  distinct(Marker, .keep_all = TRUE)

# Align rowData order to expression matrix rows
rd <- panel_combined[match(marker_cols_final, panel_combined$Marker), ]
rownames(rd) <- marker_cols_final

# ============================================================
# 7. Build the SCE
# ============================================================
sce <- SingleCellExperiment(
  assays  = list(exprs = E),
  colData = cd,
  rowData = rd
)

# ============================================================
# 8. experiment_info for CATALYST
# ============================================================
ei <- as.data.frame(cd) %>%
  distinct(sample_id, .keep_all = TRUE) %>%
  mutate(n_cells = as.integer(table(cd$sample_id)[as.character(sample_id)]))
rownames(ei) <- NULL
metadata(sce)$experiment_info <- ei
metadata(sce)$cofactor        <- 5

# ============================================================
# 9. Sanity checks
# ============================================================
sce
cat("Total cells:", ncol(sce), "\n")
cat("Total markers:", nrow(sce), "\n")
cat("  overlap markers:", length(overlap_markers), "\n")
cat("  panel1-only markers:", length(markers1_only), "\n")
cat("  panel2-only markers:", length(markers2_only), "\n")
cat("NA rates per panel-specific marker:\n")
print(colMeans(is.na(t(assay(sce, "exprs")[marker_cols_final, ]))) %>%
        .[. > 0] %>% round(3))

table(sce$panel, sce$batch)
range(assay(sce, "exprs"), na.rm = TRUE)

# ============================================================
# 10. UMAP on overlap markers only (comparable across panels)
# ============================================================
sce <- runDR(sce, dr = "UMAP", features = overlap_markers, cells = 5000)
plotDR(sce, "UMAP", color_by = "batch")
plotDR(sce, "UMAP", color_by = "panel")
plotDR(sce, "UMAP", color_by = "condition")

# ============================================================
# Check where NAs are coming from
# ============================================================
expr <- assay(sce, "exprs")

na_summary <- data.frame(
  marker     = rownames(expr),
  n_na       = rowSums(is.na(expr)),
  pct_na     = rowMeans(is.na(expr)) * 100
) %>% arrange(desc(pct_na))

print(na_summary)

# Are NAs confined to panel-specific markers or also in overlap markers?
cat("\nNAs in overlap markers:\n")
print(na_summary %>% filter(marker %in% overlap_markers))

# ============================================================
# Option A (recommended): cluster on overlap_markers only
# after confirming they have no NAs
# ============================================================
# Subset SCE to overlap markers for clustering purposes only
sce_overlap <- sce[overlap_markers, ]

# Verify no NAs remain
stopifnot(sum(is.na(assay(sce_overlap, "exprs"))) == 0)

set.seed(42)
sce_overlap <- cluster(sce_overlap,
                       features = overlap_markers,
                       xdim     = 10,
                       ydim     = 10,
                       maxK     = 20,
                       seed     = 42)


sce_overlap@metadata$delta_area

CATALYST::plotDR(sce_overlap, color_by = "meta14")


colData(sce_overlap)$cluster1 <- cluster_ids(sce_overlap, "meta14")


CATALYST::plotDR(sce_overlap, color_by = "cluster1")


library(diffcyt)
library(dplyr)
library(ggplot2)
library(scales)
library(ComplexHeatmap)
library(circlize)

# ============================================================
# 1. Build per-sample abundance table
# ============================================================
cell_meta <- colData(sce_overlap) %>%
  as.data.frame() %>%
  mutate(cluster = cluster_ids(sce_overlap, k = "meta14"))

# Verify your condition labels
cat("Condition levels:\n")
print(table(cell_meta$condition))

# Count and frequency per sample x cluster
abundance <- cell_meta %>%
  count(sample_id, condition, cluster, name = "n_cells") %>%
  group_by(sample_id) %>%
  mutate(
    total_cells = sum(n_cells),
    freq        = n_cells / total_cells
  ) %>%
  ungroup()

# Quick sanity check: samples per condition
abundance %>%
  distinct(sample_id, condition) %>%
  count(condition)

# ============================================================
# 2. Differential abundance with edgeR
#    (more stable than GLMM at typical CyTOF sample sizes)
# ============================================================
# Pivot to wide matrix: clusters (rows) x samples (cols)
count_mat <- abundance %>%
  select(cluster, sample_id, n_cells) %>%
  pivot_wider(names_from = sample_id, values_from = n_cells, values_fill = 0) %>%
  tibble::column_to_rownames("cluster") %>%
  as.matrix()

# Sample-level metadata aligned to count_mat columns
sample_info <- abundance %>%
  distinct(sample_id, condition) %>%
  arrange(match(sample_id, colnames(count_mat))) %>%
  mutate(condition = factor(condition, levels = c("normal", "cancer")))  # set reference

# Confirm alignment
stopifnot(all(sample_info$sample_id == colnames(count_mat)))

# edgeR DA test
library(edgeR)

dge <- DGEList(counts = count_mat, group = sample_info$condition)
dge <- calcNormFactors(dge)

design <- model.matrix(~ condition, data = sample_info)
cat("\nDesign matrix (check cancer is the tested coefficient):\n")
print(colnames(design))

dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design)
qlf <- glmQLFTest(fit, coef = "conditioncancer")  # adjust if label differs

da_results <- topTags(qlf, n = Inf)$table %>%
  tibble::rownames_to_column("cluster") %>%
  rename(logFC = logFC, FDR = FDR) %>%
  mutate(
    direction = case_when(
      FDR < 0.05 & logFC > 0 ~ "Enriched in cancer",
      FDR < 0.05 & logFC < 0 ~ "Depleted in cancer",
      TRUE                    ~ "NS"
    )
  ) %>%
  arrange(FDR)

cat("\n=== DA Results ===\n")
print(da_results)

sig_clusters <- da_results %>% filter(FDR < 0.05)
cat("\n=== Significant clusters (FDR < 0.05) ===\n")
print(sig_clusters)

# ============================================================
# 3. Volcano plot
# ============================================================
ggplot(da_results, aes(x = logFC, y = -log10(PValue), color = direction)) +
  geom_point(size = 3.5, alpha = 0.85) +
  ggrepel::geom_text_repel(
    data      = filter(da_results, FDR < 0.05),
    aes(label = cluster),
    size      = 3.5,
    show.legend = FALSE
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, color = "grey80") +
  scale_color_manual(values = c(
    "Enriched in cancer" = "#E41A1C",
    "Depleted in cancer" = "#377EB8",
    "NS"                 = "grey70"
  )) +
  labs(
    title = "Differential Abundance: Cancer vs Control",
    x     = "log2 Fold Change (cancer / control)",
    y     = "-log10(p-value)",
    color = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom")

# ============================================================
# 4. Boxplot: per-sample frequency of significant clusters
# ============================================================
if (nrow(sig_clusters) > 0) {
  
  abundance %>%
    filter(cluster %in% sig_clusters$cluster) %>%
    left_join(select(da_results, cluster, logFC, FDR), by = "cluster") %>%
    mutate(cluster_label = paste0(
      cluster,
      "\nlogFC=", round(logFC, 2),
      ", FDR=",   signif(FDR, 2)
    )) %>%
    ggplot(aes(x = condition, y = freq, fill = condition)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.5) +
    geom_jitter(width = 0.15, size = 2.5, alpha = 0.9) +
    facet_wrap(~ cluster_label, scales = "free_y", ncol = 4) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
    scale_fill_manual(values = c("cancer" = "#E41A1C", "control" = "#377EB8")) +
    labs(
      title = "Frequency of DA clusters by condition",
      x     = NULL,
      y     = "% of total cells per sample"
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position  = "none",
      strip.background = element_rect(fill = "grey92"),
      strip.text       = element_text(size = 9)
    )
}

# ============================================================
# 5. Marker expression heatmap for significant clusters
# ============================================================
if (nrow(sig_clusters) > 0) {
  
  expr_long <- cell_meta %>%
    filter(cluster %in% sig_clusters$cluster) %>%
    select(cluster, all_of(overlap_markers))
  
  expr_mat <- expr_long %>%
    group_by(cluster) %>%
    summarise(across(all_of(overlap_markers), ~ median(.x, na.rm = TRUE))) %>%
    tibble::column_to_rownames("cluster") %>%
    as.matrix()
  
  # Row annotation: enrichment direction + logFC bar
  anno_df <- sig_clusters %>%
    tibble::column_to_rownames("cluster") %>%
    .[rownames(expr_mat), , drop = FALSE]
  
  row_ha <- rowAnnotation(
    Direction = anno_df$direction,
    logFC     = anno_barplot(
      anno_df$logFC,
      gp = gpar(fill = ifelse(anno_df$logFC > 0, "#E41A1C", "#377EB8"))
    ),
    col = list(Direction = c(
      "Enriched in cancer" = "#E41A1C",
      "Depleted in cancer" = "#377EB8"
    ))
  )
  
  col_fun <- colorRamp2(
    quantile(expr_mat, c(0.01, 0.5, 0.99), na.rm = TRUE),
    c("#2166AC", "white", "#B2182B")
  )
  
  draw(
    Heatmap(
      expr_mat,
      name              = "Median\narcsinh",
      col               = col_fun,
      right_annotation  = row_ha,
      cluster_rows      = TRUE,
      cluster_columns   = TRUE,
      column_names_rot  = 45,
      row_title         = "Significant DA clusters",
      column_title      = "Markers (overlap panel)",
      row_names_gp      = gpar(fontsize = 10),
      column_names_gp   = gpar(fontsize = 10)
    )
  )
}

# ============================================================
# 6. UMAP colored by DA direction
# ============================================================
da_color_map <- setNames(da_results$direction, da_results$cluster)

colData(sce_overlap)$DA_direction <- factor(
  da_color_map[as.character(cluster_ids(sce_overlap, "meta14"))],
  levels = c("Enriched in cancer", "Depleted in cancer", "NS")
)

CATALYST::plotDR(sce_overlap, "UMAP", color_by = "DA_direction") +
  scale_color_manual(values = c(
    "Enriched in cancer" = "#E41A1C",
    "Depleted in cancer" = "#377EB8",
    "NS"                 = "grey80"
  ))


# ============================================================
# 1. Subset to cancer-enriched clusters
# ============================================================
enriched_clusters <- da_results %>%
  filter(direction == "Enriched in cancer") %>%
  pull(cluster)

cat("Cancer-enriched clusters:", paste(enriched_clusters, collapse = ", "), "\n")

# Subset cells belonging to enriched clusters
enriched_cells <- cluster_ids(sce_overlap, "meta14") %in% enriched_clusters

cat("Total cells in enriched clusters:", sum(enriched_cells), "\n")

# Subset the FULL sce (not sce_overlap) to retain all markers from both panels
sce_enriched <- sce[, enriched_cells]

cat("Dimensions of enriched SCE:", dim(sce_enriched), "\n")
cat("Markers available:", nrow(sce_enriched), "\n")

# ============================================================
# 2. Recluster on overlap markers (NA-free)
# ============================================================
# Still use overlap markers for clustering (panel-specific markers have NAs)
# but we'll use ALL markers for expression visualization afterward

sce_enriched_overlap <- sce_enriched[overlap_markers, ]

# Verify no NAs in clustering markers
stopifnot(sum(is.na(assay(sce_enriched_overlap, "exprs"))) == 0)

# Choose a smaller grid since this is a subset of cells
set.seed(42)
sce_enriched_overlap <- cluster(sce_enriched_overlap,
                                features = overlap_markers,
                                xdim     = 8,
                                ydim     = 8,
                                maxK     = 15,
                                seed     = 42)

# Inspect delta area to choose k
sce_enriched_overlap@metadata$delta_area

# ============================================================
# 3. Choose resolution and transfer labels back to full SCE
# ============================================================
chosen_k_enriched <- 10   # adjust after inspecting delta_area above

colData(sce_enriched)$subcluster <- cluster_ids(sce_enriched_overlap,
                                                k = paste0("meta", chosen_k_enriched))

cat("\nSubcluster distribution:\n")
print(table(sce_enriched$subcluster))

# ============================================================
# 4. UMAP on enriched subset
# ============================================================
set.seed(42)
sce_enriched_overlap <- runDR(sce_enriched_overlap,
                              dr       = "UMAP",
                              features = overlap_markers,
                              cells    = min(5000, ncol(sce_enriched_overlap)))

# Transfer UMAP coordinates to full enriched SCE
reducedDim(sce_enriched, "UMAP") <- reducedDim(sce_enriched_overlap, "UMAP")

colData(sce_enriched_overlap)$subcluster <- colData(sce_enriched)$subcluster

CATALYST::plotDR(sce_enriched_overlap, "UMAP", color_by = "subcluster") +
  ggtitle("Subclusters within cancer-enriched clusters")

CATALYST::plotDR(sce_enriched_overlap, "UMAP", color_by = "condition") +
  ggtitle("Condition within cancer-enriched clusters")

# ============================================================
# 5. Build median expression matrix using ALL markers
# ============================================================
cell_meta_enriched <- colData(sce_enriched) %>%
  as.data.frame() %>%
  mutate(subcluster = factor(subcluster))

# Full expression matrix from the complete-marker SCE
expr_all <- assay(sce_enriched, "exprs")   # all markers x cells

# Compute per-subcluster median for every marker
expr_median <- sapply(levels(cell_meta_enriched$subcluster), function(cl) {
  idx <- cell_meta_enriched$subcluster == cl
  apply(expr_all[, idx, drop = FALSE], 1, median, na.rm = TRUE)
})
colnames(expr_median) <- levels(cell_meta_enriched$subcluster)

# Separate into overlap / panel1-only / panel2-only blocks
overlap_idx  <- rownames(expr_median) %in% overlap_markers
panel1_idx   <- rownames(expr_median) %in% markers1_only
panel2_idx   <- rownames(expr_median) %in% markers2_only

cat("\nMarkers per block:\n")
cat("  Overlap :", sum(overlap_idx), "\n")
cat("  Panel 1 only:", sum(panel1_idx), "\n")
cat("  Panel 2 only:", sum(panel2_idx), "\n")



# ============================================================
# 5b. Z-score the median expression matrix (per marker)
# ============================================================
# Z-score across subclusters within each marker (row-wise)
# This removes the effect of different absolute value ranges
# between surface and intracellular markers

zscore_median <- t(scale(t(expr_median)))   # scale() operates on columns, so transpose twice

# Check for markers with zero variance (e.g. all NAs or constant expression)
# These will produce NaN after scaling — inspect and optionally remove
zero_var_markers <- rownames(zscore_median)[apply(zscore_median, 1, function(x) all(is.nan(x)))]
if (length(zero_var_markers) > 0) {
  cat("Markers with zero variance (will be removed from heatmap):\n")
  print(zero_var_markers)
  zscore_median <- zscore_median[!rownames(zscore_median) %in% zero_var_markers, ]
  
  # Update panel annotation to match
  marker_panel_anno <- marker_panel_anno[rownames(zscore_median), , drop = FALSE]
}

# Z-score color scale: centered at 0, symmetric
z_limit <- max(abs(zscore_median), na.rm = TRUE)
col_fun_z <- colorRamp2(
  c(-z_limit, 0, z_limit),
  c("#2166AC", "white", "#B2182B")
)
# ============================================================
# 6. NA coverage check per panel-specific block
# ============================================================
# Panel-specific markers will be NA for cells from the other panel;
# flag any subcluster where coverage is too low to trust the median
coverage <- sapply(levels(cell_meta_enriched$subcluster), function(cl) {
  idx <- cell_meta_enriched$subcluster == cl
  panel1_cover <- mean(!is.na(t(expr_all[markers1_only, idx, drop = FALSE])))
  panel2_cover <- mean(!is.na(t(expr_all[markers2_only, idx, drop = FALSE])))
  c(panel1 = panel1_cover, panel2 = panel2_cover)
})

cat("\nPanel coverage per subcluster (1 = all cells measured):\n")
print(round(coverage, 2))

# ============================================================
# 7. Heatmap: all markers, split by panel block
# ============================================================
col_fun <- colorRamp2(
  quantile(expr_median, c(0.01, 0.5, 0.99), na.rm = TRUE),
  c("#2166AC", "white", "#B2182B")
)

# Row annotation: which panel each marker belongs to
marker_panel_anno <- data.frame(
  Panel = case_when(
    rownames(expr_median) %in% overlap_markers ~ "Overlap",
    rownames(expr_median) %in% markers1_only   ~ "Panel 1 only",
    rownames(expr_median) %in% markers2_only   ~ "Panel 2 only"
  ),
  row.names = rownames(expr_median)
)

row_ha <- rowAnnotation(
  Panel = marker_panel_anno$Panel,
  col   = list(Panel = c(
    "Overlap"      = "#4DAF4A",
    "Panel 1 only" = "#984EA3",
    "Panel 2 only" = "#FF7F00"
  )),
  annotation_legend_param = list(Panel = list(title = "Marker panel"))
)

# Column annotation: cell count per subcluster
col_ha <- HeatmapAnnotation(
  `N cells` = anno_barplot(
    as.integer(table(cell_meta_enriched$subcluster)),
    gp = gpar(fill = "grey60")
  )
)

draw(
  Heatmap(
    expr_median,
    name              = "Median\narcsinh",
    col               = col_fun,
    left_annotation   = row_ha,
    top_annotation    = col_ha,
    cluster_rows      = TRUE,
    cluster_columns   = TRUE,
    row_split         = marker_panel_anno$Panel,   # split rows by panel
    column_title      = "Subclusters (cancer-enriched cells)",
    row_title_rot     = 0,
    column_names_rot  = 0,
    row_names_gp      = gpar(fontsize = 9),
    column_names_gp   = gpar(fontsize = 11),
    na_col            = "grey90",   # NAs shown in light grey
    border            = TRUE
  ),
  merge_legends = TRUE
)

# ============================================================
# 7b. Heatmap with Z-scores
# ============================================================
row_ha <- rowAnnotation(
  Panel = marker_panel_anno$Panel,
  col   = list(Panel = c(
    "Overlap"      = "#4DAF4A",
    "Panel 1 only" = "#984EA3",
    "Panel 2 only" = "#FF7F00"
  )),
  annotation_legend_param = list(Panel = list(title = "Marker panel"))
)

col_ha <- HeatmapAnnotation(
  `N cells` = anno_barplot(
    as.integer(table(cell_meta_enriched$subcluster)),
    gp = gpar(fill = "grey60")
  )
)

draw(
  Heatmap(
    zscore_median,
    name              = "Z-score",
    col               = col_fun_z,
    left_annotation   = row_ha,
    top_annotation    = col_ha,
    cluster_rows      = TRUE,
    cluster_columns   = F,
    row_split         = marker_panel_anno$Panel,
    column_title      = "Subclusters (cancer-enriched cells)",
    row_title_rot     = 0,
    column_names_rot  = 0,
    row_names_gp      = gpar(fontsize = 9),
    column_names_gp   = gpar(fontsize = 11),
    na_col            = "grey90",
    border            = TRUE
  ),
  merge_legends = TRUE
)

# ============================================================
# 8. Dotplot alternative: size = % expressed, color = median
# ============================================================
# Useful for panel-specific markers where NAs are structural

pct_expressed <- sapply(levels(cell_meta_enriched$subcluster), function(cl) {
  idx <- cell_meta_enriched$subcluster == cl
  rowMeans(!is.na(expr_all[, idx, drop = FALSE]))
})
colnames(pct_expressed) <- levels(cell_meta_enriched$subcluster)

# Melt both matrices for ggplot
dotplot_df <- expand.grid(
  marker     = rownames(expr_median),
  subcluster = colnames(expr_median),
  stringsAsFactors = FALSE
) %>%
  mutate(
    median_expr = as.vector(expr_median),
    pct_obs     = as.vector(pct_expressed),
    panel_block = case_when(
      marker %in% overlap_markers ~ "Overlap",
      marker %in% markers1_only   ~ "Panel 1 only",
      marker %in% markers2_only   ~ "Panel 2 only"
    )
  ) %>%
  filter(pct_obs > 0.1)   # drop marker/cluster combos with <10% cells measured

ggplot(dotplot_df, aes(x = subcluster, y = marker,
                       size = pct_obs, color = median_expr)) +
  geom_point() +
  facet_grid(panel_block ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(
    name   = "% cells\nmeasured",
    range  = c(0.5, 6),
    labels = scales::percent_format(accuracy = 1)
  ) +
  scale_color_gradient2(
    name     = "Median\narcsinh",
    low      = "#2166AC",
    mid      = "white",
    high     = "#B2182B",
    midpoint = median(dotplot_df$median_expr, na.rm = TRUE)
  ) +
  labs(
    title = "Marker expression in cancer-enriched subclusters",
    x     = "Subcluster",
    y     = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey92"),
    strip.text.y     = element_text(angle = 0, size = 9),
    axis.text.y      = element_text(size = 8),
    panel.grid.major = element_line(color = "grey95")
  )
# ============================================================
# 8b. Dotplot with Z-score color
# ============================================================
dotplot_df <- expand.grid(
  marker     = rownames(zscore_median),
  subcluster = colnames(zscore_median),
  stringsAsFactors = FALSE
) %>%
  mutate(
    zscore  = as.vector(zscore_median),
    pct_obs = as.vector(pct_expressed[rownames(zscore_median), ]),
    panel_block = case_when(
      marker %in% overlap_markers ~ "Overlap",
      marker %in% markers1_only   ~ "Panel 1 only",
      marker %in% markers2_only   ~ "Panel 2 only"
    )
  ) %>%
  filter(pct_obs > 0.1)

z_limit_dot <- max(abs(dotplot_df$zscore), na.rm = TRUE)

ggplot(dotplot_df, aes(x = subcluster, y = marker,
                       size = pct_obs, color = zscore)) +
  geom_point() +
  facet_grid(panel_block ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(
    name   = "% cells\nmeasured",
    range  = c(0.5, 6),
    labels = scales::percent_format(accuracy = 1)
  ) +
  scale_color_gradient2(
    name     = "Z-score",
    low      = "#2166AC",
    mid      = "white",
    high     = "#B2182B",
    midpoint = 0,
    limits   = c(-z_limit_dot, z_limit_dot)
  ) +
  labs(
    title = "Marker expression (Z-score) in cancer-enriched subclusters",
    x     = "Subcluster",
    y     = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey92"),
    strip.text.y     = element_text(angle = 0, size = 9),
    axis.text.y      = element_text(size = 8),
    panel.grid.major = element_line(color = "grey95")
  )

############################

# ============================================================
# 1. Define your subclusters of interest and subset
# ============================================================
# Fill in the subcluster numbers you want to keep based on your
# marker expression inspection above
ctc_subclusters <- c(3,5)   # <-- replace with your chosen subclusters

cat("Subsetting to subclusters:", paste(ctc_subclusters, collapse = ", "), "\n")

# Subset to chosen subclusters AND cancer cells only
ctc_cells <- colData(sce_enriched) %>%
  as.data.frame() %>%
  mutate(cell_id = colnames(sce_enriched)) %>%
  filter(
    subcluster %in% ctc_subclusters,
    condition  == "cancer"
  ) %>%
  pull(cell_id)

cat("Cancer cells in selected subclusters:", length(ctc_cells), "\n")

sce_ctc <- sce_enriched[, ctc_cells]

# ============================================================
# 2. Verify TF markers are present
# ============================================================
tf_markers <- c("ASCL1", "NEUROD1", "POU2F3")

# Check name variants — CyTOF marker names sometimes differ
cat("\nMarkers in SCE matching TFs:\n")
print(rownames(sce_ctc)[rownames(sce_ctc) %in% tf_markers])

# If any are missing, check for partial matches
for (tf in tf_markers) {
  hits <- rownames(sce_ctc)[grepl(tf, rownames(sce_ctc), ignore.case = TRUE)]
  if (length(hits) > 0) cat(tf, "->", hits, "\n")
}

# Adjust names here if needed, e.g.:
# tf_markers <- c("ASCL1", "NEUROD1", "POU2F3")

# ============================================================
# 3. Extract TF expression and assign CTC subtype
# ============================================================
tf_expr <- t(assay(sce_ctc, "exprs")[tf_markers, ]) %>%
  as.data.frame() %>%
  mutate(cell_id = colnames(sce_ctc))

# Define "low" threshold per TF: median expression as cutoff
tf_thresholds <- sapply(tf_markers, function(tf) {
  median(tf_expr[[tf]], na.rm = TRUE)
})
cat("\nPer-TF median thresholds for 'low' classification:\n")
print(round(tf_thresholds, 3))

# Assign subtype based on highest-expressing TF
# If all TFs are below their median -> "Mes"
tf_expr <- tf_expr %>%
  rowwise() %>%
  mutate(
    # Check if all TFs are below threshold
    all_low  = all(c(ASCL1, NEUROD1, POU2F3) < tf_thresholds, na.rm = TRUE),
    # Find which TF is highest
    max_tf   = tf_markers[which.max(c(ASCL1, NEUROD1, POU2F3))],
    CTC_subtype = case_when(
      all_low  ~ "Mes",
      max_tf == "ASCL1"   ~ "SCLC-A",
      max_tf == "NEUROD1" ~ "SCLC-N",
      max_tf == "POU2F3"  ~ "SCLC-P",
      TRUE ~ "Mes"
    )
  ) %>%
  ungroup()

cat("\nCTC subtype distribution:\n")
print(table(tf_expr$CTC_subtype))

# Add subtype to SCE colData
colData(sce_ctc)$CTC_subtype <- tf_expr$CTC_subtype

# ============================================================
# 4. Heatmap: TF expression with k-means split k=4
# ============================================================
# Build TF expression matrix: cells x 3 TFs
tf_mat <- t(assay(sce_ctc, "exprs")[tf_markers, ])

# Z-score per TF across cells for visualization
tf_mat_z <- scale(tf_mat)

# k-means clustering on TF expression
set.seed(42)
km <- kmeans(tf_mat_z, centers = 4, nstart = 50, iter.max = 100)
colData(sce_ctc)$kmeans_cluster <- factor(km$cluster)

# Cell annotations for heatmap
cell_anno_df <- data.frame(
  CTC_subtype    = colData(sce_ctc)$CTC_subtype,
  kmeans_cluster = colData(sce_ctc)$kmeans_cluster,
  row.names      = colnames(sce_ctc)
)

subtype_colors <- c(
  "SCLC-A" = "#E41A1C",
  "SCLC-N" = "#377EB8",
  "SCLC-P" = "#4DAF4A",
  "Mes"    = "#984EA3"
)

col_ha_tf <- HeatmapAnnotation(
  df  = cell_anno_df,
  col = list(
    CTC_subtype    = subtype_colors,
    kmeans_cluster = setNames(
      RColorBrewer::brewer.pal(4, "Set2"),
      as.character(1:4)
    )
  )
)

z_lim_tf <- max(abs(tf_mat_z), na.rm = TRUE)
col_fun_tf <- colorRamp2(
  c(-z_lim_tf, 0, z_lim_tf),
  c("#2166AC", "white", "#B2182B")
)

# Plot TF heatmap with k-means column split
draw(
  Heatmap(
    t(tf_mat_z),
    name               = "Z-score",
    col                = col_fun_tf,
    top_annotation     = col_ha_tf,
    cluster_rows       = FALSE,
    cluster_columns    = FALSE,        # <-- turn this off; column_km handles it
    column_km          = 4,
    column_km_repeats  = 100,
    show_column_names  = FALSE,
    row_names_gp       = gpar(fontsize = 12, fontface = "bold"),
    column_title       = "Cancer CTCs — TF expression (k-means k=4)",
    border             = TRUE
  ),
  merge_legends = TRUE
)

# ============================================================
# 5. Full marker Z-score heatmap per CTC subtype
# ============================================================
# Compute median expression per CTC subtype across ALL markers
all_markers_present <- rownames(sce_ctc)

expr_by_subtype <- sapply(names(subtype_colors), function(st) {
  idx <- colData(sce_ctc)$CTC_subtype == st
  if (sum(idx) == 0) return(rep(NA_real_, length(all_markers_present)))
  apply(assay(sce_ctc, "exprs")[, idx, drop = FALSE], 1, median, na.rm = TRUE)
})
rownames(expr_by_subtype) <- all_markers_present
colnames(expr_by_subtype) <- names(subtype_colors)

# Remove zero-variance markers before z-scoring
zero_var <- apply(expr_by_subtype, 1, function(x) var(x, na.rm = TRUE) == 0 | all(is.na(x)))
cat("\nRemoving", sum(zero_var), "zero-variance markers from subtype heatmap\n")
expr_by_subtype <- expr_by_subtype[!zero_var, ]

# Z-score per marker across subtypes
zscore_subtype <- t(scale(t(expr_by_subtype)))

# Panel block annotation
marker_panel_block <- case_when(
  rownames(zscore_subtype) %in% overlap_markers ~ "Overlap",
  rownames(zscore_subtype) %in% markers1_only   ~ "Panel 1 only",
  rownames(zscore_subtype) %in% markers2_only   ~ "Panel 2 only"
)

# Highlight TF markers
is_tf <- rownames(zscore_subtype) %in% tf_markers

row_ha_subtype <- rowAnnotation(
  Panel = marker_panel_block,
  TF    = ifelse(is_tf, "TF", "other"),
  col   = list(
    Panel = c(
      "Overlap"      = "#4DAF4A",
      "Panel 1 only" = "#984EA3",
      "Panel 2 only" = "#FF7F00"
    ),
    TF = c("TF" = "#E41A1C", "other" = "grey90")
  )
)

# Column annotation: subtype cell counts
subtype_counts <- table(colData(sce_ctc)$CTC_subtype)[names(subtype_colors)]

col_ha_subtype <- HeatmapAnnotation(
  `N cells` = anno_barplot(
    as.integer(subtype_counts),
    gp = gpar(fill = subtype_colors)
  ),
  Subtype = names(subtype_colors),
  col     = list(Subtype = subtype_colors)
)

z_lim_sub <- max(abs(zscore_subtype), na.rm = TRUE)
col_fun_sub <- colorRamp2(
  c(-z_lim_sub, 0, z_lim_sub),
  c("#2166AC", "white", "#B2182B")
)

draw(
  Heatmap(
    zscore_subtype,
    name              = "Z-score",
    col               = col_fun_sub,
    left_annotation   = row_ha_subtype,
    top_annotation    = col_ha_subtype,
    cluster_rows      = TRUE,
    cluster_columns   = FALSE,        # keep subtype order fixed
    row_split         = marker_panel_block,
    column_order      = names(subtype_colors),
    row_title_rot     = 0,
    column_names_rot  = 0,
    column_names_gp   = gpar(fontsize = 13, fontface = "bold"),
    row_names_gp      = gpar(fontsize = 8),
    na_col            = "grey90",
    border            = TRUE,
    column_title      = "CTC subtype marker expression profile (Z-score)"
  ),
  merge_legends = TRUE
)

# ============================================================
# 6. Save
# ============================================================
saveRDS(sce_ctc, "sce_ctc_subtyped.rds")

write.csv(
  colData(sce_ctc) %>%
    as.data.frame() %>%
    count(CTC_subtype, condition, sample_id) %>%
    group_by(sample_id) %>%
    mutate(freq = n / sum(n)),
  "ctc_subtype_frequencies.csv",
  row.names = FALSE
)

write.csv(
  as.data.frame(zscore_subtype),
  "ctc_subtype_zscore_expression.csv"
)