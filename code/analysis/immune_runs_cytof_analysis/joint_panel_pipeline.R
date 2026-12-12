# =============================================================================
# CyTOF Two-Panel Integration and CTC Subtyping Pipeline
# =============================================================================
# Steps:
#   1.  Load packages and configuration
#   2.  Load and batch-correct each panel independently
#   3.  Co-correct across panels on overlapping markers
#   4.  Build integrated SingleCellExperiment object
#   5.  Cluster on overlap markers
#   6.  Differential abundance: cancer vs normal
#   7.  Subset and recluster cancer-enriched cells (cancer only)
#   8.  CTC subtyping: k-means on TF expression defines subtypes
#   9.  Save final outputs
# =============================================================================


# =============================================================================
# STEP 1: Packages and configuration
# =============================================================================

suppressPackageStartupMessages({
  library(cyCombine)
  library(tidyverse)
  library(glue)
  library(flowCore)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(S4Vectors)
  library(CATALYST)
  library(edgeR)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
  library(cowplot)
  library(ggrepel)
})

set.seed(42)

# ----- Paths ------------------------------------------------------------------
panel1_path   <- "data/cytof_panel_tables/sclc_primary_panel.csv"
panel2_path   <- "data/cytof_panel_tables/sclc_immune_panel.csv"
fcs_path1     <- "data/cytof_raw_data/preprint_runs/"
fcs_path2     <- "data/cytof_raw_data/immune_panel_runs/"
metadata_file <- "data/cytof_metadata.csv"

out_rds <- "results/rds"
out_fig <- "results/figures"

dir.create(out_rds, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)

# ----- Tunable parameters -----------------------------------------------------
umap_n_cells      <- 50000
som_xdim          <- 10
som_ydim          <- 10
maxK              <- 20
chosen_k          <- 10

enriched_som_xdim <- 8
enriched_som_ydim <- 8
enriched_maxK     <- 15
chosen_k_enriched <- 6     # adjust after inspecting delta-area plot

ctc_subclusters   <- c(4,5)  # update after inspecting subcluster heatmap

tf_markers        <- c("ASCL1", "NEUROD1", "POU2F3")

markers_to_exclude <- c("CD56", "CD45", "CLVCASPASE3")

da_fdr_threshold   <- 0.05
da_logfc_threshold <- 1.0

markers_always_show  <- c("EPCAM")
min_subcluster_cells <- 50

subtype_colors <- c(
  "SCLC-A" = "#E41A1C",
  "SCLC-N" = "#377EB8",
  "SCLC-P" = "#4DAF4A",
  "Mes"    = "#984EA3"
)

# ----- Helper: save ggplot or ComplexHeatmap as PDF ---------------------------
save_pdf <- function(p, filename, width = 10, height = 8) {
  pdf(file.path(out_fig, filename), width = width, height = height)
  if (inherits(p, "gg") || inherits(p, "ggplot")) print(p) else draw(p)
  dev.off()
  message("Saved: ", file.path(out_fig, filename))
}

# ----- Helper: validate FCS files before loading ------------------------------
# Returns only files that are non-empty and non-corrupted.
# Skips files where $TOT == 0 (aborted acquisition) or header is unreadable.
validate_fcs_files <- function(files) {
  Filter(function(f) {
    tryCatch({
      hdr <- read.FCSheader(f)
      tot <- suppressWarnings(as.integer(hdr[[1]]["$TOT"]))
      if (is.na(tot) || tot == 0) {
        message("  [SKIP] Empty FCS (TOT=0): ", basename(f))
        return(FALSE)
      }
      TRUE
    }, error = function(e) {
      message("  [SKIP] Corrupted FCS: ", basename(f), " - ", conditionMessage(e))
      FALSE
    })
  }, files)
}

# ----- Helper: load FCS experiments into a cyCombine tibble -------------------
load_and_prepare <- function(fcs_data_path, metadata_file, markers_use) {
  
  all_experiments  <- list.files(fcs_data_path)
  all_experiments  <- all_experiments[grepl("experiment_", all_experiments)]
  
  all_metadata     <- list()
  all_flowsets     <- list()
  all_markers_list <- list()
  
  
  experiments_to_remove <- c("experiment_531050","experiment_565671","experiment_564087","experiment_564436")
  cat(all_experiments,"\n")
  all_experiments <- all_experiments[-which(all_experiments %in% experiments_to_remove)]
  cat(all_experiments,"\n")
  
  for (curr_experiment in all_experiments) {
    message("  Reading: ", curr_experiment)
    curr_experiment_id <- strsplit(curr_experiment, "_")[[1]][2]
    
    curr_files <- list.files(
      glue("{fcs_data_path}/{curr_experiment}"),
      pattern = "\\.fcs$", full.names = TRUE
    )
    
    # --- Validate: skip empty or corrupted FCS files -------------------------
    curr_files <- validate_fcs_files(curr_files)
    
    if (length(curr_files) == 0) {
      message("  [SKIP] No valid FCS files in ", curr_experiment)
      next
    }
    # -------------------------------------------------------------------------
    
    curr_flowSet <- read.flowSet(curr_files,
                                 transformation     = FALSE,
                                 truncate_max_range = FALSE)
    curr_flowSet <- fsApply(curr_flowSet, function(ff) {
      ff@parameters@data$desc <- cleanup_marker_names(ff@parameters@data$desc)
      colnames(ff) <- ff@parameters@data$desc
      ff
    })
    
    protein_names <- unname(
      curr_flowSet@frames[[curr_flowSet@phenoData@data$name[1]]]@parameters@data$desc
    )
    
    all_markers_list[[curr_experiment]] <- protein_names
    all_flowsets <- append(all_flowsets, curr_flowSet)
    all_metadata <- append(all_metadata,
                           list(create_metadata(curr_files, curr_experiment_id)))
  }
  
  if (length(all_flowsets) == 0)
    stop("No valid FCS files found under: ", fcs_data_path)
  
  # Retain only markers shared across all experiments in this panel
  shared_markers      <- Reduce(intersect, all_markers_list)
  all_subset_flowsets <- lapply(all_flowsets, function(fs) {
    fsApply(fs, function(ff) ff[, shared_markers])
  })
  final_flowset <- Reduce(rbind2, all_subset_flowsets)
  
  # Merge with clinical metadata
  all_metadata  <- do.call(rbind, all_metadata)
  clinical_meta <- read.csv(metadata_file)
  
  if (length(intersect(all_metadata$data_id, clinical_meta$data_id)) == 0)
    stop("No overlap between FCS files and metadata.")
  
  all_metadata <- merge(clinical_meta, all_metadata, by = "data_id")
  all_metadata$filenames <- sapply(
    all_metadata$filenames,
    function(x) strsplit(x, "experiment_[0-9]+/")[[1]][[2]]
  )
  
  # Blood samples only
  all_metadata  <- all_metadata[all_metadata$sample_type == "blood", ]
  files_to_keep <- intersect(all_metadata$filenames, names(final_flowset@frames))
  final_flowset <- final_flowset[files_to_keep]
  all_metadata  <- all_metadata %>% filter(filenames %in% files_to_keep)
  
  markers_use <- markers_use[markers_use %in% colnames(final_flowset)]
  markers_use <- markers_use[!markers_use %in% markers_to_exclude]
  
  df <- prepare_data(
    flowset      = final_flowset,
    metadata     = all_metadata,
    filename_col = "filenames",
    batch_ids    = "experiment_id",
    condition    = "condition",
    markers      = markers_use,
    derand       = TRUE,
    down_sample  = FALSE
  )
  
  list(data = df, markers = markers_use)
}


# =============================================================================
# STEP 2: Load panels and within-panel batch correction
# =============================================================================
message("\n=== STEP 2: Loading and batch-correcting panels ===")

panel1 <- read_csv(panel1_path, show_col_types = FALSE)
panel2 <- read_csv(panel2_path, show_col_types = FALSE)
colnames(panel1) <- colnames(panel2) <- c("Channel", "Marker", "Type")
panel1$Marker[panel1$Marker == "Twist"] <- "Twist-1"

make_markers <- function(panel) {
  panel %>%
    filter(Type != "none") %>%
    pull(Marker) %>%
    str_remove_all("[ _-]") %>%
    toupper()
}

markers1 <- make_markers(panel1)
markers2 <- make_markers(panel2)

overlap_markers <- intersect(markers1, markers2) %>% cleanup_marker_names()

# Apply exclusions globally before any processing
markers1        <- setdiff(markers1, markers_to_exclude)
markers2        <- setdiff(markers2, markers_to_exclude)
overlap_markers <- setdiff(overlap_markers, markers_to_exclude)
markers1_only   <- setdiff(markers1, overlap_markers)
markers2_only   <- setdiff(markers2, overlap_markers)

message("Excluded markers: ", paste(markers_to_exclude, collapse = ", "))
message("Overlap markers (", length(overlap_markers), "): ",
        paste(overlap_markers, collapse = ", "))

message("Loading panel 1...")
p1       <- load_and_prepare(fcs_path1, metadata_file, markers1)
dfci1    <- p1$data
markers1 <- p1$markers

message("Loading panel 2...")
p2       <- load_and_prepare(fcs_path2, metadata_file, markers2)
dfci2    <- p2$data
markers2 <- p2$markers

message("Batch-correcting panel 1...")
dfci1_bc <- dfci1 %>%
  batch_correct(covar = "condition", xdim = 8, ydim = 8,
                norm_method = "scale", markers = markers1)

message("Batch-correcting panel 2...")
dfci2_bc <- dfci2 %>%
  batch_correct(covar = "condition", xdim = 8, ydim = 8,
                norm_method = "scale", markers = markers2)


dfci1_bc <- dfci1

dfci2_bc <- dfci2

# Recompute panel-specific vectors using markers actually present in the data.
# load_and_prepare() silently drops markers absent from FCS files, so
# markers1_only/markers2_only must be reconciled against the corrected tibbles
# to avoid all_of() errors in the panel-specific join below.
markers1_only <- setdiff(markers1, overlap_markers)
markers2_only <- setdiff(markers2, overlap_markers)
markers1_only <- markers1_only[markers1_only %in% colnames(dfci1_bc)]
markers2_only <- markers2_only[markers2_only %in% colnames(dfci2_bc)]

message("Panel 1 only markers (", length(markers1_only), "): ",
        paste(markers1_only, collapse = ", "))
message("Panel 2 only markers (", length(markers2_only), "): ",
        paste(markers2_only, collapse = ", "))

# QC: density and UMAP plots
pdf(file.path(out_fig, "01_batch_correction_panel1_density.pdf"), width = 14, height = 8)
plot_density(uncorrected = dfci1, corrected = dfci1_bc,
             markers = markers1, format = 1, ncol = 6)
dev.off()

pdf(file.path(out_fig, "01_batch_correction_panel2_density.pdf"), width = 14, height = 8)
plot_density(uncorrected = dfci2, corrected = dfci2_bc,
             markers = markers2, format = 1, ncol = 5)
dev.off()

set.seed(42)
umap_pre1  <- dfci1 %>% slice_sample(n = min(umap_n_cells, nrow(dfci1)))
umap_post1 <- umap_pre1 %>% select(id) %>% left_join(dfci1_bc, by = "id")
umap_pre2  <- dfci2 %>% slice_sample(n = min(umap_n_cells, nrow(dfci2)))
umap_post2 <- umap_pre2 %>% select(id) %>% left_join(dfci2_bc, by = "id")

pdf(file.path(out_fig, "01_umap_panel1_correction.pdf"), width = 12, height = 5)
cowplot::plot_grid(
  plot_dimred(umap_pre1,  name = "Panel 1 - uncorrected", type = "umap", markers = markers1),
  plot_dimred(umap_post1, name = "Panel 1 - corrected",   type = "umap", markers = markers1)
)
dev.off()

pdf(file.path(out_fig, "01_umap_panel2_correction.pdf"), width = 12, height = 5)
cowplot::plot_grid(
  plot_dimred(umap_pre2,  name = "Panel 2 - uncorrected", type = "umap", markers = markers2),
  plot_dimred(umap_post2, name = "Panel 2 - corrected",   type = "umap", markers = markers2)
)
dev.off()

saveRDS(
  list(dfci1_bc = dfci1_bc, dfci2_bc = dfci2_bc,
       markers1 = markers1, markers2 = markers2,
       overlap_markers = overlap_markers,
       markers1_only   = markers1_only,
       markers2_only   = markers2_only),
  file.path(out_rds, "01_within_panel_corrected.rds")
)


# =============================================================================
# STEP 3: Cross-panel co-correction on overlapping markers
# =============================================================================
message("\n=== STEP 3: Cross-panel co-correction ===")

dfci1_bc <- dfci1_bc %>% mutate(panel = "panel1", sample = paste0("1-", sample))
dfci2_bc <- dfci2_bc %>% mutate(panel = "panel2", sample = paste0("2-", sample))

overlap_markers <- overlap_markers[
  overlap_markers %in% intersect(colnames(dfci1_bc), colnames(dfci2_bc))
]

n1 <- nrow(dfci1_bc)
n2 <- nrow(dfci2_bc)

df_combined <- bind_rows(
  dfci1_bc[, c(overlap_markers, "sample", "condition")],
  dfci2_bc[, c(overlap_markers, "sample", "condition")]
) %>%
  mutate(batch = c(rep(1, n1), rep(2, n2)),
         id    = seq_len(n1 + n2))

co_corrected <- df_combined %>%
  batch_correct(covar = "condition", xdim = 8, ydim = 8,
                norm_method = "scale", markers = overlap_markers)

pdf(file.path(out_fig, "02_batch_correction_combined_density.pdf"), width = 14, height = 8)
plot_density(uncorrected = df_combined, corrected = co_corrected,
             markers = overlap_markers, format = 2, ncol = 5)
dev.off()

set.seed(42)
umap_pre_co  <- df_combined %>% slice_sample(n = min(umap_n_cells, nrow(df_combined)))
umap_post_co <- umap_pre_co %>% select(id) %>% left_join(co_corrected, by = "id")

pdf(file.path(out_fig, "02_umap_combined_correction.pdf"), width = 12, height = 5)
cowplot::plot_grid(
  plot_dimred(umap_pre_co,  name = "Combined - uncorrected",
              type = "umap", markers = overlap_markers),
  plot_dimred(umap_post_co, name = "Combined - corrected",
              type = "umap", markers = overlap_markers)
)
dev.off()

saveRDS(co_corrected, file.path(out_rds, "02_co_corrected.rds"))


# =============================================================================
# STEP 4: Build integrated SingleCellExperiment
# =============================================================================
message("\n=== STEP 4: Building integrated SCE ===")

co_corrected <- co_corrected %>%
  mutate(panel   = c(rep("panel1", n1), rep("panel2", n2)),
         orig_id = c(dfci1_bc$id, dfci2_bc$id))

panel1_specific <- dfci1_bc %>%
  select(id, all_of(markers1_only)) %>%
  rename(orig_id = id)

panel2_specific <- dfci2_bc %>%
  select(id, all_of(markers2_only)) %>%
  rename(orig_id = id)

combined <- co_corrected %>%
  left_join(panel1_specific, by = "orig_id") %>%
  left_join(panel2_specific, by = "orig_id")

all_markers       <- union(markers1, markers2)
marker_cols_final <- intersect(all_markers, colnames(combined))
meta_cols         <- intersect(
  c("id", "label", "batch", "sample", "condition", "panel", "orig_id"),
  colnames(combined)
)

E <- t(as.matrix(combined[, marker_cols_final]))
mode(E) <- "numeric"
colnames(E) <- paste0("cell_", seq_len(ncol(E)))
rownames(E) <- marker_cols_final

cd <- DataFrame(combined[, meta_cols])
rownames(cd) <- colnames(E)
cd$sample_id <- factor(cd$sample)
cd$batch     <- factor(cd$batch)
cd$panel     <- factor(cd$panel)

panel_combined <- bind_rows(
  panel1 %>% mutate(source_panel = "panel1"),
  panel2 %>% mutate(source_panel = "panel2")
) %>%
  mutate(Marker = Marker %>% str_remove_all("[ _-]") %>% toupper()) %>%
  filter(Marker %in% marker_cols_final) %>%
  distinct(Marker, .keep_all = TRUE)

rd <- panel_combined[match(marker_cols_final, panel_combined$Marker), ]
rownames(rd) <- marker_cols_final

sce <- SingleCellExperiment(assays = list(exprs = E), colData = cd, rowData = rd)

ei <- as.data.frame(cd) %>%
  distinct(sample_id, .keep_all = TRUE) %>%
  mutate(n_cells = as.integer(table(cd$sample_id)[as.character(sample_id)]))
rownames(ei) <- NULL
metadata(sce)$experiment_info <- ei
metadata(sce)$cofactor        <- 5

na_summary <- data.frame(
  marker = rownames(sce),
  pct_na = rowMeans(is.na(assay(sce, "exprs"))) * 100
) %>% arrange(desc(pct_na))
message("NA summary (top 10):"); print(head(na_summary, 10))
stopifnot("NAs found in overlap markers" =
            sum(na_summary$pct_na[na_summary$marker %in% overlap_markers]) == 0)

set.seed(42)
sce <- runDR(sce, dr = "UMAP", features = overlap_markers, cells = 5000)

pdf(file.path(out_fig, "03_sce_umap_qc.pdf"), width = 14, height = 5)
cowplot::plot_grid(
  plotDR(sce, "UMAP", color_by = "batch"),
  plotDR(sce, "UMAP", color_by = "panel"),
  plotDR(sce, "UMAP", color_by = "condition"),
  nrow = 1
)
dev.off()

saveRDS(sce, file.path(out_rds, "03_sce_integrated.rds"))
message("SCE: ", ncol(sce), " cells | ", nrow(sce), " markers")


# =============================================================================
# STEP 5: Clustering on overlap markers
# =============================================================================
message("\n=== STEP 5: Clustering ===")

sce_overlap <- sce[overlap_markers, ]
stopifnot(sum(is.na(assay(sce_overlap, "exprs"))) == 0)

set.seed(42)
sce_overlap <- cluster(sce_overlap,
                       features = overlap_markers,
                       xdim     = som_xdim,
                       ydim     = som_ydim,
                       maxK     = maxK,
                       seed     = 42)

pdf(file.path(out_fig, "04_delta_area.pdf"), width = 7, height = 5)
print(sce_overlap@metadata$delta_area)
dev.off()

colData(sce_overlap)$cluster_id <- cluster_ids(sce_overlap, paste0("meta", chosen_k))
colData(sce)$cluster_id         <- colData(sce_overlap)$cluster_id
metadata(sce)$cluster_codes     <- metadata(sce_overlap)$cluster_codes
metadata(sce)$SOM_codes         <- metadata(sce_overlap)$SOM_codes

pdf(file.path(out_fig, "04_umap_clusters.pdf"), width = 10, height = 8)
cowplot::plot_grid(
  plotDR(sce_overlap, "UMAP", color_by = "cluster_id") +
    ggtitle(glue("Clusters (meta{chosen_k})")),
  plotDR(sce_overlap, "UMAP", color_by = "condition") +
    ggtitle("Condition")
)
dev.off()

saveRDS(sce_overlap, file.path(out_rds, "04_sce_overlap_clustered.rds"))


# =============================================================================
# STEP 6: Differential abundance - cancer vs normal
# =============================================================================
message("\n=== STEP 6: Differential abundance ===")

cell_meta <- colData(sce_overlap) %>%
  as.data.frame() %>%
  mutate(cluster = colData(sce_overlap)$cluster_id)

abundance <- cell_meta %>%
  count(sample_id, condition, cluster, name = "n_cells") %>%
  group_by(sample_id) %>%
  mutate(freq = n_cells / sum(n_cells)) %>%
  ungroup()

count_mat <- abundance %>%
  select(cluster, sample_id, n_cells) %>%
  pivot_wider(names_from = sample_id, values_from = n_cells, values_fill = 0) %>%
  tibble::column_to_rownames("cluster") %>%
  as.matrix()

sample_info <- abundance %>%
  distinct(sample_id, condition) %>%
  arrange(match(sample_id, colnames(count_mat))) %>%
  mutate(condition = factor(condition, levels = c("normal", "cancer")))

stopifnot(all(sample_info$sample_id == colnames(count_mat)))

dge    <- DGEList(counts = count_mat, group = sample_info$condition)
dge    <- calcNormFactors(dge)
design <- model.matrix(~ condition, data = sample_info)
dge    <- estimateDisp(dge, design)
fit    <- glmQLFit(dge, design)
qlf    <- glmQLFTest(fit, coef = "conditioncancer")

da_results <- topTags(qlf, n = Inf)$table %>%
  tibble::rownames_to_column("cluster") %>%
  mutate(direction = case_when(
    FDR < da_fdr_threshold & logFC >  da_logfc_threshold ~ "Enriched in cancer",
    FDR < da_fdr_threshold & logFC < -da_logfc_threshold ~ "Depleted in cancer",
    TRUE                                                  ~ "NS"
  )) %>%
  arrange(FDR)

sig_clusters <- da_results %>% filter(FDR < da_fdr_threshold)
message(glue("Significant clusters (FDR < {da_fdr_threshold}, |logFC| > {da_logfc_threshold}): ",
             nrow(da_results %>% filter(direction != "NS"))))
print(da_results %>% filter(direction != "NS"))

da_color_map <- setNames(da_results$direction, da_results$cluster)
colData(sce_overlap)$DA_direction <- factor(
  da_color_map[as.character(colData(sce_overlap)$cluster_id)],
  levels = c("Enriched in cancer", "Depleted in cancer", "NS")
)

pdf(file.path(out_fig, "05_umap_DA_direction.pdf"), width = 8, height = 7)
print(
  plotDR(sce_overlap, "UMAP", color_by = "DA_direction") +
    scale_color_manual(values = c("Enriched in cancer" = "#E41A1C",
                                  "Depleted in cancer" = "#377EB8",
                                  "NS"                 = "grey80")) +
    ggtitle("Differential abundance: cancer vs normal")
)
dev.off()

p_volcano <- ggplot(da_results,
                    aes(x = logFC, y = -log10(PValue), color = direction)) +
  geom_point(size = 3.5, alpha = 0.85) +
  geom_text_repel(data = filter(da_results, FDR < da_fdr_threshold),
                  aes(label = cluster), size = 3.5, show.legend = FALSE) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, color = "grey80") +
  scale_color_manual(values = c("Enriched in cancer" = "#E41A1C",
                                "Depleted in cancer" = "#377EB8",
                                "NS"                 = "grey70")) +
  labs(title = "Differential Abundance: Cancer vs Normal",
       x = "log2 Fold Change", y = "-log10(p-value)", color = NULL) +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom")

save_pdf(p_volcano, "05_volcano_DA.pdf", width = 8, height = 7)

if (nrow(sig_clusters) > 0) {
  p_box <- abundance %>%
    filter(cluster %in% sig_clusters$cluster) %>%
    left_join(select(da_results, cluster, logFC, FDR), by = "cluster") %>%
    mutate(cluster_label = paste0(cluster,
                                  "\nlogFC=", round(logFC, 2),
                                  ", FDR=",   signif(FDR, 2))) %>%
    ggplot(aes(x = condition, y = freq, fill = condition)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.5) +
    geom_jitter(width = 0.15, size = 2.5, alpha = 0.9) +
    facet_wrap(~ cluster_label, scales = "free_y", ncol = 4) +
    scale_y_continuous(labels = function(x) paste0(round(x * 100, 1), "%")) +
    scale_fill_manual(values = c("cancer" = "#E41A1C", "normal" = "#377EB8")) +
    labs(title = "Frequency of DA clusters by condition",
         x = NULL, y = "% of total cells per sample") +
    theme_bw(base_size = 12) +
    theme(legend.position  = "none",
          strip.background = element_rect(fill = "grey92"),
          strip.text       = element_text(size = 9))
  
  save_pdf(p_box, "05_boxplot_sig_clusters.pdf",
           width = min(4 * ceiling(nrow(sig_clusters) / 2), 20), height = 5)
}

write.csv(da_results,   file.path(out_rds, "da_results_all.csv"),  row.names = FALSE)
write.csv(sig_clusters, file.path(out_rds, "da_results_sig.csv"),  row.names = FALSE)
saveRDS(sce_overlap, file.path(out_rds, "05_sce_overlap_DA.rds"))


# =============================================================================
# STEP 7: Subset cancer-enriched cells (cancer only) and recluster
# =============================================================================
message("\n=== STEP 7: Subset and recluster cancer-enriched cells ===")

enriched_clusters <- da_results %>%
  filter(direction == "Enriched in cancer") %>%
  pull(cluster)

# Subset to cancer-enriched clusters AND cancer condition simultaneously
# so all downstream steps reflect only cancer-patient CTCs
enriched_cell_mask <- colData(sce_overlap)$cluster_id %in% enriched_clusters &
  colData(sce_overlap)$condition == "cancer"

sce_enriched <- sce[, enriched_cell_mask]
message("Cancer cells in cancer-enriched clusters: ", ncol(sce_enriched))
message("Condition check (should be cancer only):")
print(table(sce_enriched$condition))

# Recluster on overlap markers (NA-free)
sce_enr_overlap <- sce_enriched[overlap_markers, ]
stopifnot(sum(is.na(assay(sce_enr_overlap, "exprs"))) == 0)

set.seed(42)
sce_enr_overlap <- cluster(sce_enr_overlap,
                           features = overlap_markers,
                           xdim     = enriched_som_xdim,
                           ydim     = enriched_som_ydim,
                           maxK     = enriched_maxK,
                           seed     = 42)

pdf(file.path(out_fig, "06_delta_area_enriched.pdf"), width = 7, height = 5)
print(sce_enr_overlap@metadata$delta_area)
dev.off()

colData(sce_enriched)$subcluster    <- cluster_ids(sce_enr_overlap,
                                                   paste0("meta", chosen_k_enriched))
colData(sce_enr_overlap)$subcluster <- colData(sce_enriched)$subcluster

set.seed(42)
sce_enr_overlap <- runDR(sce_enr_overlap, dr = "UMAP",
                         features = overlap_markers,
                         cells    = min(5000, ncol(sce_enr_overlap)))
reducedDim(sce_enriched, "UMAP") <- reducedDim(sce_enr_overlap, "UMAP")

pdf(file.path(out_fig, "06_umap_enriched_subclusters.pdf"), width = 12, height = 5)
cowplot::plot_grid(
  plotDR(sce_enr_overlap, "UMAP", color_by = "subcluster") +
    ggtitle("Subclusters - cancer-enriched cells"),
  plotDR(sce_enr_overlap, "UMAP", color_by = "condition") +
    ggtitle("Condition")
)
dev.off()

# Z-score heatmap across subclusters (all markers) to guide CTC subcluster selection
cell_meta_enr <- colData(sce_enriched) %>%
  as.data.frame() %>%
  mutate(subcluster = factor(subcluster))

expr_all <- assay(sce_enriched, "exprs")

expr_median_enr <- sapply(levels(cell_meta_enr$subcluster), function(cl) {
  idx <- cell_meta_enr$subcluster == cl
  apply(expr_all[, idx, drop = FALSE], 1, median, na.rm = TRUE)
})
colnames(expr_median_enr) <- levels(cell_meta_enr$subcluster)

# Z-score per marker across subclusters.
# For panel-specific markers (e.g. EPCAM from Panel 1), some subclusters will
# have NA medians because they contain only Panel 2 cells. scale() with
# na.rm is not a base option, so we z-score row-wise manually, which allows
# NAs to be preserved rather than propagating to NaN across the whole row.
zscore_row <- function(mat) {
  t(apply(mat, 1, function(x) {
    mu <- mean(x, na.rm = TRUE)
    sd <- sd(x,   na.rm = TRUE)
    if (is.na(sd) || sd == 0) return(rep(NA_real_, length(x)))
    (x - mu) / sd
  }))
}

zscore_enr <- zscore_row(expr_median_enr)
colnames(zscore_enr) <- colnames(expr_median_enr)

# Remove markers that are all-NA after z-scoring (truly no data anywhere),
# but always retain markers_always_show regardless
zero_var <- rownames(zscore_enr)[
  apply(zscore_enr, 1, function(x) all(is.na(x))) &
    !rownames(zscore_enr) %in% markers_always_show
]
if (length(zero_var) > 0) {
  message("Removing all-NA markers from enriched heatmap: ",
          paste(zero_var, collapse = ", "))
  zscore_enr <- zscore_enr[!rownames(zscore_enr) %in% zero_var, ]
}
missing_always <- setdiff(markers_always_show, rownames(zscore_enr))
if (length(missing_always) > 0)
  message("Note: markers_always_show not found in SCE: ",
          paste(missing_always, collapse = ", "))

# Report EPCAM coverage so user can assess reliability
for (m in intersect(markers_always_show, rownames(zscore_enr))) {
  n_valid <- sum(!is.na(zscore_enr[m, ]))
  n_total <- ncol(zscore_enr)
  message(m, " z-score available in ", n_valid, "/", n_total, " subclusters")
}

marker_panel_anno_enr <- data.frame(
  Panel = case_when(
    rownames(zscore_enr) %in% overlap_markers ~ "Overlap",
    rownames(zscore_enr) %in% markers1_only   ~ "Panel 1 only",
    rownames(zscore_enr) %in% markers2_only   ~ "Panel 2 only"
  ),
  row.names = rownames(zscore_enr)
)

# Filter subclusters with too few cells
subcluster_counts <- table(colData(sce_enriched)$subcluster)
message("Subcluster distribution (before size filter):")
print(subcluster_counts)

subclusters_to_keep <- names(subcluster_counts)[subcluster_counts >= min_subcluster_cells]
sce_enriched <- sce_enriched[, colData(sce_enriched)$subcluster %in% subclusters_to_keep]
colData(sce_enriched)$subcluster <- droplevels(factor(colData(sce_enriched)$subcluster))

message("Subclusters retained (>= ", min_subcluster_cells, " cells): ",
        paste(subclusters_to_keep, collapse = ", "))
message("Cells after subcluster size filter: ", ncol(sce_enriched))

z_lim_enr <- max(abs(zscore_enr), na.rm = TRUE)

pdf(file.path(out_fig, "06_heatmap_enriched_zscore.pdf"), width = 12, height = 14)
draw(
  Heatmap(zscore_enr,
          name             = "Z-score",
          col              = colorRamp2(c(-z_lim_enr, 0, z_lim_enr),
                                        c("#2166AC", "white", "#B2182B")),
          left_annotation  = rowAnnotation(
            Panel = marker_panel_anno_enr$Panel,
            col   = list(Panel = c("Overlap"      = "#4DAF4A",
                                   "Panel 1 only" = "#984EA3",
                                   "Panel 2 only" = "#FF7F00"))
          ),
          top_annotation   = HeatmapAnnotation(
            `N cells` = anno_barplot(
              as.integer(table(cell_meta_enr$subcluster)),
              gp = gpar(fill = "grey60"))
          ),
          cluster_rows     = TRUE,
          cluster_columns  = TRUE,
          row_split        = marker_panel_anno_enr$Panel,
          column_title     = "Subclusters (cancer-enriched cells)",
          row_title_rot    = 0,
          column_names_rot = 0,
          row_names_gp     = gpar(fontsize = 8),
          column_names_gp  = gpar(fontsize = 11),
          na_col           = "grey90",
          border           = TRUE),
  merge_legends = TRUE
)
dev.off()

saveRDS(sce_enriched, file.path(out_rds, "06_sce_enriched_subclustered.rds"))


# =============================================================================
# STEP 8: CTC subtyping - k-means on TF expression defines the 4 subtypes
# =============================================================================
message("\n=== STEP 8: CTC subtyping ===")
message("Using subclusters: ", paste(ctc_subclusters, collapse = ", "))

ctc_subclusters <- c(2,4,5)

stopifnot("Non-cancer cells found in sce_enriched - check Step 7 filtering" =
            all(colData(sce_enriched)$condition == "cancer"))

ctc_cell_ids <- colData(sce_enriched) %>%
  as.data.frame() %>%
  mutate(cell_id = colnames(sce_enriched)) %>%
  filter(subcluster %in% ctc_subclusters) %>%
  pull(cell_id)

message("CTC cells: ", length(ctc_cell_ids))
sce_ctc <- sce_enriched[, ctc_cell_ids]

# Verify TF marker names
message("TF markers found in SCE:")
for (tf in tf_markers) {
  hits <- rownames(sce_ctc)[grepl(tf, rownames(sce_ctc), ignore.case = TRUE)]
  message("  ", tf, " -> ", paste(hits, collapse = ", "))
}
tf_markers <- tf_markers[tf_markers %in% rownames(sce_ctc)]
stopifnot("No TF markers found in SCE" = length(tf_markers) > 0)

# ---- 8a. K-means (k=4) on z-scored TF expression ----------------------------
tf_mat   <- t(assay(sce_ctc, "exprs")[tf_markers, ])
tf_mat_z <- scale(tf_mat)

set.seed(42)
km <- kmeans(tf_mat_z, centers = 4, nstart = 50, iter.max = 100)
colData(sce_ctc)$kmeans_cluster <- factor(km$cluster)

# ---- 8b. Map k-means cluster centers to subtype labels ----------------------
km_centers <- as.data.frame(km$centers)
colnames(km_centers) <- tf_markers

message("\nK-means cluster centers (z-scored TF expression):")
print(round(km_centers, 3))

km_subtype_map <- km_centers %>%
  tibble::rownames_to_column("km_cluster") %>%
  rowwise() %>%
  mutate(
    max_val     = max(c_across(all_of(tf_markers))),
    max_tf      = tf_markers[which.max(c_across(all_of(tf_markers)))],
    CTC_subtype = case_when(
      max_val < 0         ~ "Mes",
      max_tf == "ASCL1"   ~ "SCLC-A",
      max_tf == "NEUROD1" ~ "SCLC-N",
      max_tf == "POU2F3"  ~ "SCLC-P",
      TRUE                ~ "Mes"
    )
  ) %>%
  ungroup() %>%
  select(km_cluster, CTC_subtype)

message("\nK-means cluster -> CTC subtype mapping:")
print(km_subtype_map)

if (anyDuplicated(km_subtype_map$CTC_subtype)) {
  warning(
    "Two k-means clusters mapped to the same subtype. ",
    "Inspect km_centers and manually override km_subtype_map$CTC_subtype if needed.\n",
    "Example: km_subtype_map$CTC_subtype <- c('SCLC-A', 'SCLC-N', 'Mes', 'SCLC-P')"
  )
}

subtype_lookup <- setNames(km_subtype_map$CTC_subtype, km_subtype_map$km_cluster)
colData(sce_ctc)$CTC_subtype <- subtype_lookup[
  as.character(colData(sce_ctc)$kmeans_cluster)
]

message("\nCTC subtype distribution:")
print(table(colData(sce_ctc)$CTC_subtype))

# ---- 8c. TF heatmap with k-means split --------------------------------------
col_ha_tf <- HeatmapAnnotation(
  df  = data.frame(
    CTC_subtype    = colData(sce_ctc)$CTC_subtype,
    kmeans_cluster = colData(sce_ctc)$kmeans_cluster,
    row.names      = colnames(sce_ctc)
  ),
  col = list(
    CTC_subtype    = subtype_colors,
    kmeans_cluster = setNames(brewer.pal(4, "Set2"), as.character(1:4))
  )
)

z_lim_tf   <- max(abs(tf_mat_z), na.rm = TRUE)
col_fun_tf <- colorRamp2(c(-z_lim_tf, 0, z_lim_tf),
                         c("#2166AC", "white", "#B2182B"))

pdf(file.path(out_fig, "07_heatmap_TF_kmeans.pdf"), width = 14, height = 4)
draw(
  Heatmap(t(tf_mat_z),
          name              = "Z-score",
          col               = col_fun_tf,
          top_annotation    = col_ha_tf,
          cluster_rows      = FALSE,
          cluster_columns   = FALSE,
          column_km         = 4,
          column_km_repeats = 100,
          show_column_names = FALSE,
          row_names_gp      = gpar(fontsize = 12, fontface = "bold"),
          column_title      = "Cancer CTCs - TF expression (k-means k=4)",
          border            = TRUE),
  merge_legends = TRUE
)
dev.off()

# ---- 8d. Full marker Z-score heatmap - one column per CTC subtype -----------
subtypes_present <- names(subtype_colors)[
  names(subtype_colors) %in% unique(colData(sce_ctc)$CTC_subtype)
]

expr_by_subtype <- sapply(subtypes_present, function(st) {
  idx <- colData(sce_ctc)$CTC_subtype == st
  apply(assay(sce_ctc, "exprs")[, idx, drop = FALSE], 1, median, na.rm = TRUE)
})
rownames(expr_by_subtype) <- rownames(sce_ctc)

# Remove markers that are entirely NA or zero-variance across all subtypes,
# but always retain markers_always_show (e.g. EPCAM) regardless
zero_var_sub <- apply(expr_by_subtype, 1,
                      function(x) {
                        v <- var(x, na.rm = TRUE)
                        all(is.na(x)) || (!is.na(v) && v == 0)
                      }) &
  !rownames(expr_by_subtype) %in% markers_always_show
message("Removing ", sum(zero_var_sub), " zero-variance markers from subtype heatmap")
expr_by_subtype <- expr_by_subtype[!zero_var_sub, ]

# Report EPCAM coverage across subtypes
for (m in intersect(markers_always_show, rownames(expr_by_subtype))) {
  n_valid <- sum(!is.na(expr_by_subtype[m, ]))
  n_total <- ncol(expr_by_subtype)
  message(m, " median available in ", n_valid, "/", n_total, " subtypes")
}

# Same row-wise z-score that handles NA for panel-specific markers
zscore_subtype <- zscore_row(expr_by_subtype)
colnames(zscore_subtype) <- colnames(expr_by_subtype)

marker_panel_block <- case_when(
  rownames(zscore_subtype) %in% overlap_markers ~ "Overlap",
  rownames(zscore_subtype) %in% markers1_only   ~ "Panel 1 only",
  rownames(zscore_subtype) %in% markers2_only   ~ "Panel 2 only"
)
is_tf <- rownames(zscore_subtype) %in% tf_markers

subtype_counts <- table(colData(sce_ctc)$CTC_subtype)[subtypes_present]

pdf(file.path(out_fig, "07_heatmap_CTC_subtypes_zscore.pdf"), width = 10, height = 16)
draw(
  Heatmap(zscore_subtype,
          name             = "Z-score",
          col              = colorRamp2(
            c(-max(abs(zscore_subtype), na.rm = TRUE), 0,
              max(abs(zscore_subtype), na.rm = TRUE)),
            c("#2166AC", "white", "#B2182B")
          ),
          left_annotation  = rowAnnotation(
            Panel = marker_panel_block,
            TF    = ifelse(is_tf, "TF", "other"),
            col   = list(
              Panel = c("Overlap"      = "#4DAF4A",
                        "Panel 1 only" = "#984EA3",
                        "Panel 2 only" = "#FF7F00"),
              TF    = c("TF" = "#E41A1C", "other" = "grey90")
            )
          ),
          top_annotation   = HeatmapAnnotation(
            `N cells` = anno_barplot(
              as.integer(subtype_counts),
              gp = gpar(fill = subtype_colors[subtypes_present])
            ),
            Subtype = subtypes_present,
            col     = list(Subtype = subtype_colors[subtypes_present])
          ),
          cluster_rows     = TRUE,
          cluster_columns  = FALSE,
          row_split        = marker_panel_block,
          column_order     = subtypes_present,
          row_title_rot    = 0,
          column_names_rot = 0,
          column_names_gp  = gpar(fontsize = 13, fontface = "bold"),
          row_names_gp     = gpar(fontsize = 8),
          na_col           = "grey90",
          border           = TRUE,
          column_title     = "CTC subtype marker expression profile (Z-score)"),
  merge_legends = TRUE
)
dev.off()


# =============================================================================
# STEP 9: Save final outputs
# =============================================================================
message("\n=== STEP 9: Saving final outputs ===")

saveRDS(sce_ctc, file.path(out_rds, "07_sce_ctc_subtyped.rds"))

write.csv(
  colData(sce_ctc) %>%
    as.data.frame() %>%
    count(CTC_subtype, condition, sample_id) %>%
    group_by(sample_id) %>%
    mutate(freq = n / sum(n)),
  file.path(out_rds, "ctc_subtype_frequencies.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(zscore_subtype),
  file.path(out_rds, "ctc_subtype_zscore_expression.csv")
)

message("\n=== Pipeline complete ===")
message("Figures : ", out_fig)
message("RDS     : ", out_rds)