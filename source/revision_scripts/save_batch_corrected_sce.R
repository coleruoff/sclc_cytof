suppressPackageStartupMessages({
  library(cyCombine)
  library(tidyverse)
  library(flowCore)
  library(glue)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(S4Vectors)
  library(CATALYST)
  library(cowplot)
})

set.seed(42)
umap_size <- 50000

# ============================================================
# CONFIG
# ============================================================
metadata_file <- "data/cytof_metadata.csv"
data_dir      <- "temp"
out_dir       <- "results"
dir.create(out_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

panels <- list(
  panel1 = list(csv = "data/cytof_panel_tables/sclc_primary_panel.csv",
                fcs_dir = "data/cytof_raw_data/preprint_runs/",
                name = "panel1"),
  panel2 = list(csv = "data/cytof_panel_tables/sclc_immune_panel.csv",
                fcs_dir = "data/cytof_raw_data/immune_panel_runs/",
                name = "panel2")
)

# ============================================================
# Helper 1 — parse a panel CSV and produce cleaned marker names
# ============================================================
read_panel <- function(csv_path) {
  p <- read_csv(csv_path, show_col_types = FALSE)
  colnames(p) <- c("Channel", "Marker", "Type")
  p$Marker[p$Marker == "Twist"] <- "Twist-1"           # preserve disambiguation
  p$Marker_clean <- toupper(str_remove_all(p$Marker, "[ _-]"))
  p$Type <- tolower(p$Type)                            # ensure type/state/none
  p
}

# ============================================================
# Helper 2 — load all FCS for one panel into a cyCombine tibble
# ============================================================
load_panel_to_tibble <- function(fcs_dir, panel_df, metadata_file,
                                 filter_blood_only = TRUE) {
  experiments <- list.files(fcs_dir, pattern = "^experiment_")
  if (!length(experiments)) stop("No experiment_ folders in ", fcs_dir)
  
  all_metadata <- list(); all_flowsets <- list(); all_markers_list <- list()
  
  for (exp_dir in experiments) {
    cat(" -", exp_dir, "\n")
    eid    <- strsplit(exp_dir, "_")[[1]][2]
    files  <- list.files(file.path(fcs_dir, exp_dir), pattern = "\\.fcs$",
                         full.names = TRUE)
    fs <- read.flowSet(files, transformation = FALSE,
                       truncate_max_range = FALSE)
    fs <- fsApply(fs, function(ff) {
      ff@parameters@data$desc <- cleanup_marker_names(ff@parameters@data$desc)
      colnames(ff) <- ff@parameters@data$desc
      ff
    })
    proteins <- unname(
      fs@frames[[fs@phenoData@data$name[1]]]@parameters@data$desc)
    all_markers_list[[exp_dir]] <- proteins
    all_flowsets   <- append(all_flowsets, fs)
    all_metadata   <- append(all_metadata, list(create_metadata(files, eid)))
  }
  
  shared_markers <- Reduce(intersect, all_markers_list)
  subset_flowsets <- lapply(all_flowsets, function(fs)
    fsApply(fs, function(ff) ff[, shared_markers]))
  final_flowset <- Reduce(rbind2, subset_flowsets)
  
  # Merge metadata
  meta <- do.call(rbind, all_metadata)
  clinical <- read.csv(metadata_file)
  if (length(intersect(meta$data_id, clinical$data_id)) == 0)
    stop("No overlap between .fcs files and metadata.")
  meta <- merge(clinical, meta, by = "data_id")
  meta$filenames <- sapply(meta$filenames,
                           function(x) strsplit(x, "experiment_[0-9]+/")[[1]][[2]])
  if (filter_blood_only) meta <- meta[meta$sample_type == "blood", ]
  
  files_keep <- intersect(meta$filenames, names(final_flowset@frames))
  final_flowset <- final_flowset[files_keep]
  meta <- meta %>% filter(filenames %in% files_keep)
  
  markers <- panel_df$Marker_clean[panel_df$Type != "none"]
  markers <- markers[markers %in% colnames(final_flowset)]
  
  tib <- prepare_data(flowset = final_flowset, metadata = meta,
                      filename_col = "filenames",
                      batch_ids = "experiment_id",
                      condition = "condition",
                      markers = markers,
                      derand = TRUE, down_sample = FALSE)
  list(tibble = tib, markers = markers, metadata = meta)
}

# ============================================================
# Helper 3 — batch correction (cyCombine + SOM label)
# ============================================================
correct_panel <- function(tib, markers, covar = "condition",
                          xdim = 8, ydim = 8, norm_method = "scale") {
  bc <- batch_correct(tib, covar = covar, xdim = xdim, ydim = ydim,
                      norm_method = norm_method, markers = markers)
  if (!"som" %in% colnames(bc)) bc$som <- bc$label
  bc
}

# ============================================================
# Helper 4 — pre/post QC plots
# ============================================================
qc_plots <- function(raw, corrected, markers, panel_name, out_dir,
                     umap_size = 50000) {
  set.seed(42)
  raw_sub <- raw %>% slice_sample(n = min(umap_size, nrow(raw)))
  bc_sub  <- raw_sub %>% select(id) %>% left_join(corrected, by = "id")
  
  u1 <- plot_dimred(raw_sub, name = glue("uncorrected ({panel_name})"),
                    type = "umap", markers = markers)
  u2 <- plot_dimred(bc_sub,  name = glue("corrected ({panel_name})"),
                    type = "umap", markers = markers)
  ggsave(file.path(out_dir, glue("umap_{panel_name}.png")),
         plot_grid(u1, u2), width = 12, height = 6, dpi = 120)
  
  png(file.path(out_dir, glue("density_{panel_name}.png")),
      width = 1400, height = 900)
  print(plot_density(uncorrected = raw, corrected = corrected,
                     markers = markers, format = 1, ncol = 6))
  dev.off()
  invisible(NULL)
}

# ============================================================
# Helper 5 — cyCombine tibble -> CATALYST-style SCE
# ============================================================
tibble_to_sce <- function(tib, marker_cols, panel_df = NULL,
                          sample_col = "sample", batch_col = "batch") {
  meta_cols <- setdiff(colnames(tib), marker_cols)
  stopifnot(sample_col %in% meta_cols, batch_col %in% meta_cols)
  
  E <- t(as.matrix(tib[, marker_cols]))
  mode(E) <- "numeric"
  colnames(E) <- paste0("cell_", seq_len(ncol(E)))
  rownames(E) <- marker_cols
  
  cd <- DataFrame(tib[, meta_cols])
  rownames(cd) <- colnames(E)
  cd$sample_id <- factor(cd[[sample_col]])
  cd$batch     <- factor(cd[[batch_col]])
  
  if (!is.null(panel_df)) {
    pm <- panel_df[match(marker_cols, panel_df$Marker_clean), ]
    rd <- DataFrame(
      channel_name = pm$Channel,
      marker_name  = marker_cols,
      marker_class = factor(ifelse(is.na(pm$Type), "none", pm$Type),
                            levels = c("type", "state", "none")),
      row.names = marker_cols)
  } else {
    rd <- DataFrame(
      channel_name = marker_cols, marker_name = marker_cols,
      marker_class = factor(rep("type", length(marker_cols)),
                            levels = c("type", "state", "none")),
      row.names = marker_cols)
  }
  
  sce <- SingleCellExperiment(assays = list(exprs = E),
                              colData = cd, rowData = rd)
  
  ei <- as.data.frame(cd) %>% distinct(sample_id, .keep_all = TRUE)
  ei$n_cells <- as.integer(table(cd$sample_id)[as.character(ei$sample_id)])
  rownames(ei) <- NULL
  metadata(sce)$experiment_info <- ei
  metadata(sce)$cofactor <- 5
  if (!is.null(panel_df)) metadata(sce)$panel <- panel_df
  sce
}

# ============================================================
# MAIN
# ============================================================
panel1_df <- read_panel(panels$panel1$csv)
panel2_df <- read_panel(panels$panel2$csv)

# Markers overlapping between panels (will be used for combined correction)
overlap_markers <- intersect(panel1_df$Marker_clean[panel1_df$Type != "none"],
                             panel2_df$Marker_clean[panel2_df$Type != "none"])
message("Overlap markers (", length(overlap_markers), "): ",
        paste(overlap_markers, collapse = ", "))

# ---- Panel 1 ----
message("\n=== PANEL 1 ===")
p1 <- load_panel_to_tibble(panels$panel1$fcs_dir, panel1_df, metadata_file)
detect_batch_effect(p1$tibble, batch_col = "batch",
                    out_dir = file.path(data_dir, "batch_effect_check_panel1"),
                    seed = 434, name = "DFCI panel 1")
p1_bc <- correct_panel(p1$tibble, p1$markers)
qc_plots(p1$tibble, p1_bc, p1$markers, "panel1", out_dir, umap_size)
sce_panel1 <- tibble_to_sce(p1_bc, p1$markers, panel_df = panel1_df)

sce_panel1$cell_id <- paste0("cell_",1:ncol(sce_panel1))
saveRDS(sce_panel1, file.path(out_dir, "sce_panel1.rds"))

# ---- Panel 2 ----
message("\n=== PANEL 2 ===")
p2 <- load_panel_to_tibble(panels$panel2$fcs_dir, panel2_df, metadata_file)
detect_batch_effect(p2$tibble, batch_col = "batch",
                    out_dir = file.path(data_dir, "batch_effect_check_panel2"),
                    seed = 434, name = "DFCI panel 2")
p2_bc <- correct_panel(p2$tibble, p2$markers)
qc_plots(p2$tibble, p2_bc, p2$markers, "panel2", out_dir, umap_size)
sce_panel2 <- tibble_to_sce(p2_bc, p2$markers, panel_df = panel2_df)
sce_panel2$cell_id <- paste0("cell_",1:ncol(sce_panel2))
saveRDS(sce_panel2, file.path(out_dir, "sce_panel2.rds"))

# ---- Combined (overlap-marker correction across panels) ----
message("\n=== COMBINED ===")
overlap <- overlap_markers[overlap_markers %in%
                             intersect(colnames(p1_bc), colnames(p2_bc))]

df_combined <- bind_rows(
  p1_bc[, c(overlap, "sample", "condition")] %>% mutate(batch = "1"),
  p2_bc[, c(overlap, "sample", "condition")] %>% mutate(batch = "2")
) %>%
  mutate(id = row_number(),
         sample = paste0(batch, "-", sample))   # disambiguate shared samples

co_corrected <- correct_panel(df_combined, overlap)
qc_plots(df_combined, co_corrected, overlap, "combined", out_dir, umap_size)

combined_panel_df <- bind_rows(panel1_df, panel2_df) %>%
  distinct(Marker_clean, .keep_all = TRUE)
sce_combined <- tibble_to_sce(co_corrected, overlap,
                              panel_df = combined_panel_df)
saveRDS(sce_combined, file.path(out_dir, "sce_combined.rds"))

# ---- Confirm combined correction visually ----
sce_combined <- runDR(sce_combined, dr = "UMAP", features = "type",
                      cells = 5000)
print(plotDR(sce_combined, "UMAP", color_by = "batch"))
print(plotDR(sce_combined, "UMAP", color_by = "sample_id"))

message("\nDone. SCEs saved to ", out_dir)