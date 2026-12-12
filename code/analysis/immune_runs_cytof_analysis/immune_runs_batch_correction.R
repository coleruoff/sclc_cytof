source("source/sclc_cytof_functions.R")


output_dir <- "data/cytof_objects/immune_runs"
experiment_name <- "immune_runs"
fcs_data_path <- "data/cytof_raw_data/immune_panel_runs"
cytof_panel_path <- "data/cytof_panel_tables/sclc_immune_panel.csv"
metadata_file <- "data/cytof_metadata.csv"
downsample_qc <- T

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
# all_metadata <- all_metadata[all_metadata$sample_type == "blood",]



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




################################################################################
################################################################################
################################################################################
################################################################################
# sce <- readRDS("data/cytof_objects/immune_runs/immune_runs_object.rds")

sce <- sce[,sce$experiment_id != "565671"]

sce <- sce[,sce$experiment_id != "564087"]

sce <- sce[,sce$experiment_id != "564436"]

sce <- sce[,sce$sample_type == "blood"]


sce$experiment_id %>% unique()
multi_run_samples <- colData(sce) %>% 
  as.data.frame() %>% 
  count(experiment_id,collection_id) %>% 
  count(collection_id) %>% 
  filter(n>1) %>% 
  pull(collection_id) %>% 
  as.character()


colData(sce) %>% 
  as.data.frame() %>% 
  count(experiment_id,collection_id) %>% 
  filter(collection_id %in% multi_run_samples) %>% 
  pull(experiment_id) %>% 
  unique()
library(igraph)

# Assume sce$sample_id and sce$batch exist.
# Identify samples that appear in >1 batch:
sample_batch <- unique(data.frame(sample = sce$collection_id, batch = sce$experiment_id))
shared <- sample_batch |>
  dplyr::group_by(sample) |>
  dplyr::filter(dplyr::n() > 1) |>
  dplyr::ungroup()

# Build edges: for each replicated sample, connect every pair of batches it's in.
edges <- shared |>
  dplyr::group_by(sample) |>
  dplyr::summarise(pairs = list(t(combn(unique(batch), 2)))) |>
  tidyr::unnest_longer(pairs) |>
  tidyr::unnest_wider(pairs, names_sep = "_")

colnames(edges)

g <- graph_from_data_frame(edges[, c("pairs_1", "pairs_2")], directed = FALSE,
                           vertices = unique(sample_batch$batch))
components(g)$no   # should be 1 — all batches in one connected component
plot(g)            # visualize the replication structure

markers_to_use <- CLUSTER1_MARKERS
markers_to_use <- markers_to_use[markers_to_use %in% rownames(sce)]

sce <- runDR(sce, dr= "PCA",features = markers_to_use)


plotDR(sce,dr = "PCA",color_by = "experiment_id",facet_by = "experiment_id")

sce$experiment_id %>% unique()
sce@colData %>% 
  as.data.frame() %>% 
  count(collection_id,experiment_id) %>% 
  count(collection_id)

# ============================================================
# CyTOF Batch Effect Detection & Correction — SCE input
# ============================================================
# Input: a SingleCellExperiment (CATALYST style) with
#   - assay "exprs" (arcsinh-transformed) and/or "counts" (raw)
#   - colData column identifying batch
#   - rowData$marker_class (optional, "type"/"state"/"none")
# ============================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(CATALYST)        # optional, for plots
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(matrixStats)
})



# ============================================================
# 1. CONFIG
# ============================================================
# sce <- readRDS("sce.rds")          # your object
batch_col   <- "experiment_id"                # colData column with batch labels
cofactor    <- 5                      # used only if exprs must be (re)built
p_thresh    <- 0.01
min_shift   <- 0.25                   # effect-size cutoff, arcsinh units
out_dir     <- "cytof_batch_out"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(batch_col %in% colnames(colData(sce)))
batch <- factor(colData(sce)[[batch_col]])
stopifnot(nlevels(batch) > 1)

# ============================================================
# 2. RESOLVE ASSAYS
# ============================================================
# Ensure an arcsinh "exprs" assay exists; build from counts if needed.
if (!"exprs" %in% assayNames(sce)) {
  if ("counts" %in% assayNames(sce)) {
    assay(sce, "exprs") <- asinh(assay(sce, "counts") / cofactor)
    message("Built 'exprs' from 'counts' (arcsinh, cofactor=", cofactor, ").")
  } else stop("No 'exprs' or 'counts' assay found.")
}

# ============================================================
# 3. SELECT MARKERS
# ============================================================
# Prefer CATALYST's marker_class; otherwise drop obvious technical channels.
rd <- rowData(sce)
if (!is.null(rd$marker_class)) {
  markers <- rownames(sce)[rd$marker_class %in% c("type", "state")]
} else {
  drop_pat <- "Time|Event_length|Center|Offset|Width|Residual|bead|DNA|viab|live|dead|Pt19"
  markers  <- rownames(sce)[!grepl(drop_pat, rownames(sce), ignore.case = TRUE)]
}
message("Using ", length(markers), " markers.")

# ============================================================
# 4. SUBSAMPLE (balanced per batch) FOR DETECTION
# ============================================================
set.seed(1)
n_per <- 50000
idx_by_batch <- split(seq_len(ncol(sce)), batch)
sub_idx <- unlist(lapply(idx_by_batch, function(ix)
  if (length(ix) > n_per) sample(ix, n_per) else ix))

E_sub <- t(assay(sce, "exprs")[markers, sub_idx, drop = FALSE])  # cells x markers
b_sub <- batch[sub_idx]

# ============================================================
# 5. BATCH EFFECT DETECTION
# ============================================================
# Flag a marker if batches differ significantly (BH-adj Kruskal-Wallis)
# AND the per-batch median shift exceeds min_shift (effect size).
detect <- function(mk) {
  v  <- E_sub[, mk]
  kw <- tryCatch(kruskal.test(v ~ b_sub)$p.value, error = function(e) NA)
  med   <- tapply(v, b_sub, median, na.rm = TRUE)
  shift <- diff(range(med))
  gq <- quantile(v, seq(.1, .9, .1), na.rm = TRUE)
  qdiv <- mean(vapply(split(v, b_sub), function(x)
    mean(abs(quantile(x, seq(.1,.9,.1), na.rm = TRUE) - gq)), numeric(1)), na.rm = TRUE)
  data.frame(marker = mk, kw_p = kw, median_shift = shift, quantile_div = qdiv)
}

be <- bind_rows(lapply(markers, detect))
be$kw_padj <- p.adjust(be$kw_p, method = "BH")
be$flagged <- be$kw_padj < p_thresh & be$median_shift > min_shift
be <- be %>% arrange(desc(flagged), desc(median_shift))

# write.csv(be, file.path(out_dir, "batch_effect_report.csv"), row.names = FALSE)
flagged <- be$marker[be$flagged]
message("Flagged ", length(flagged), " markers: ",
        paste(flagged, collapse = ", "))

# ---- Pre-correction density QC ----
if (length(flagged)) {
  pdf_df <- as.data.frame(E_sub[, flagged, drop = FALSE]) %>%
    mutate(.batch = b_sub) %>%
    pivot_longer(-.batch, names_to = "marker", values_to = "val")
  ggsave(file.path(out_dir, "precorrection_densities.png"),
         ggplot(pdf_df, aes(val, color = .batch)) + geom_density() +
           facet_wrap(~marker, scales = "free") + theme_bw() +
           labs(title = "Pre-correction (flagged markers)"),
         width = 12, height = 8, dpi = 120)
}

# ============================================================
# 6. CORRECTION — global quantile normalization on exprs
# ============================================================
# Maps each batch's distribution to the pooled global distribution,
# per flagged marker. Stored as a new assay; raw 'counts' untouched.
probs <- seq(0, 1, length.out = 101)

build_model <- function(mk) {
  global_q <- quantile(E_sub[, mk], probs, na.rm = TRUE)
  lapply(setNames(levels(batch), levels(batch)), function(b) {
    list(from = quantile(E_sub[b_sub == b, mk], probs, na.rm = TRUE),
         to   = global_q)
  })
}
models <- setNames(lapply(flagged, build_model), flagged)

apply_qnorm <- function(x, m)
  approx(m$from, m$to, xout = x, rule = 2, ties = "ordered")$y

E_corr <- assay(sce, "exprs")          # markers x cells
for (mk in flagged) {
  for (b in levels(batch)) {
    cells <- which(batch == b)
    E_corr[mk, cells] <- apply_qnorm(E_corr[mk, cells], models[[mk]][[b]])
  }
}
assay(sce, "exprs_corrected") <- E_corr

# Also provide corrected raw-scale counts if downstream tools expect them
if ("counts" %in% assayNames(sce)) {
  assay(sce, "counts_corrected") <- sinh(E_corr) * cofactor
}

# ============================================================
# 7. POST-CORRECTION QC
# ============================================================
if (length(flagged)) {
  Ec_sub <- t(assay(sce, "exprs_corrected")[flagged, sub_idx, drop = FALSE])
  post_df <- as.data.frame(Ec_sub) %>%
    mutate(.batch = b_sub) %>%
    pivot_longer(-.batch, names_to = "marker", values_to = "val")
  ggsave(file.path(out_dir, "postcorrection_densities.png"),
         ggplot(post_df, aes(val, color = .batch)) + geom_density() +
           facet_wrap(~marker, scales = "free") + theme_bw() +
           labs(title = "Post-correction (flagged markers)"),
         width = 12, height = 8, dpi = 120)
}



assay(sce, "exprs") <- assay(sce, "exprs_corrected")

sce$cell_id <- paste0("cell_",1:ncol(sce))

sce <- runDR(sce, dr= "PCA",features = markers_to_use)

plotDR(sce,dr = "PCA",color_by = "experiment_id",facet_by = "experiment_id")



saveRDS(sce, file.path(out_dir, "sce_corrected.rds"))
message("Done. Corrected assay 'exprs_corrected' added; outputs in ", out_dir)



