source("source/sclc_cytof_functions.R")

sce <- readRDS("data/cytof_objects/immune_runs/immune_runs_object_no_qc.rds")

library(SingleCellExperiment)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggridges)

es  <- assay(sce, "exprs")              # arcsinh, markers x cells
eid <- colData(sce)$experiment_id

# pick the markers to check (default: all type/state markers)
markers <- rownames(es)                 # or a subset, e.g. c("CD45","CD3","ASCL1",...)

# long-format expression x batch (subsample if huge, for plotting only)
set.seed(1)
idx  <- if (ncol(es) > 2e5) sample(ncol(es), 2e5) else seq_len(ncol(es))
long <- as.data.frame(t(es[markers, idx, drop = FALSE])) |>
  mutate(experiment_id = eid[idx]) |>
  pivot_longer(all_of(markers), names_to = "marker", values_to = "expr")

# ---- View 1: per-marker distributions across batches (the main diagnostic) ----
ggplot(long, aes(x = expr, y = factor(experiment_id), fill = factor(experiment_id))) +
  geom_density_ridges(alpha = 0.6, scale = 1.2, rel_min_height = 0.01) +
  facet_wrap(~ marker, scales = "free_x") +    # free_x: each marker on its own scale
  labs(x = "arcsinh expression", y = "experiment_id",
       title = "Per-marker expression distribution by batch") +
  theme_minimal() + theme(legend.position = "none")


# ---- View 2: quantile table per marker per batch (robust "dynamic range") ----
# uses ALL cells, not the subsample
qs <- c(0.01, 0.25, 0.5, 0.75, 0.99)
qnames <- paste0("q", qs * 100)

quant_tbl <- lapply(markers, function(m) {
  v <- es[m, ]
  # quantiles per batch -> numeric matrix (batches x quantiles)
  qmat <- t(sapply(split(v, eid), function(x) quantile(x, qs)))
  colnames(qmat) <- qnames
  as.data.frame(qmat) |>
    tibble::rownames_to_column("experiment_id") |>
    mutate(marker = m,
           IQR        = q75 - q25,
           range_1_99 = q99 - q1)
}) |> bind_rows()

# spread of the median across batches per marker = batch-effect magnitude
batch_summary <- quant_tbl |>
  group_by(marker) |>
  summarise(
    median_min   = min(q50), median_max = max(q50),
    median_spread = median_max - median_min,             # how much the median moves across batches
    iqr_cv       = sd(IQR) / mean(IQR),                  # variability of spread across batches
    .groups = "drop") |>
  arrange(desc(median_spread))                            # worst offenders on top

print(batch_summary)
  


# rank markers and flag outliers relative to the panel itself
batch_summary <- batch_summary |>
  mutate(
    spread_z = as.numeric(scale(median_spread)),   # how unusual is this marker's spread?
    iqrcv_z  = as.numeric(scale(iqr_cv)),
    flag     = spread_z > 2 | iqrcv_z > 2           # >2 SD above panel average
  ) |>
  arrange(desc(median_spread))

print(batch_summary, n = Inf)

technical <- c("TIME","BA138","BEADS","IR191","IR193","OFFSET","LENGTH",
               "WIDTH","CENTER","RESIDUAL","DEAD",
               grep("^PD1[0-9][0-9]$", batch_summary$marker, value = TRUE))  # Pd barcodes

bs_clean <- dplyr::filter(batch_summary, !marker %in% technical)
# re-run the ggplot on bs_clean

library(ggplot2)
ggplot(bs_clean, aes(median_spread, iqr_cv, label = marker)) +
  geom_point() +
  ggrepel::geom_text_repel(size = 3) +
  labs(x = "median spread across batches (location drift)",
       y = "IQR CV across batches (shape drift)",
       title = "Per-marker batch-effect diagnostic") +
  theme_minimal()

# ---- View 3: heatmap of per-marker median by batch (quick visual of drift) ----
library(ComplexHeatmap); library(circlize)

med_mat <- quant_tbl |>
  select(marker, experiment_id, q50) |>
  pivot_wider(names_from = experiment_id, values_from = q50) |>
  tibble::column_to_rownames("marker") |>
  as.matrix()

# z-score per marker (row)
med_z <- t(scale(t(med_mat)))

# remove rows that became non-finite (constant markers -> NaN, or NA gaps)
bad <- apply(med_z, 1, function(x) any(!is.finite(x)))
if (any(bad)) {
  message("Dropping markers with no cross-batch variance: ",
          paste(rownames(med_z)[bad], collapse = ", "))
  med_z <- med_z[!bad, , drop = FALSE]
}

Heatmap(med_z,
        name = "median\n(z per marker)",
        col  = colorRamp2(c(-2, 0, 2), c("#2166AC","white","#B2182B")),
        cluster_columns = FALSE,
        column_title = "experiment_id",
        cell_fun = function(j, i, x, y, w, h, f)
          grid.text(sprintf("%.1f", med_mat[rownames(med_z)[i], colnames(med_z)[j]]),
                    x, y, gp = gpar(fontsize = 8)))
