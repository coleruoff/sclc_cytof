immune_proportions_df

contingency_table <- immune_proportions_df %>%
  group_by(treatment_status, cell_type) %>%
  summarise(total_count = sum(count), .groups = "drop") %>%
  pivot_wider(names_from  = treatment_status,
              values_from = total_count,
              values_fill = 0) %>%
  column_to_rownames("cell_type")


# =============================================================================
# Chi-squared + OR analysis: immune cell type / cell state vs treatment status
# Mirrors the CTC subtype analysis but for immune populations
# =============================================================================

source("source/sclc_cytof_functions.R")
set.seed(42)

library(tidyverse)
library(glue)

# =============================================================================
# CONFIG
# =============================================================================

n_cells    <- 30     # min cells per sample for inclusion
analysis   <- "cell_type"   # "cell_type" or "cell_state"
# For cell_state: rows = "cell_type_cell_state" combinations
# For cell_type:  rows = cell_type only

out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)

# =============================================================================
# STEP 1: Load and prepare immune data
# =============================================================================
message("=== STEP 1: Loading data ===")

immune_proportions_df <- read.csv("data/immune_cell_type_proportions/proportions_combined_long.csv")

immune_proportions_df <- immune_proportions_df %>% 
  filter(source=="atlas",) %>% 
  rename("patient_id"="patient",
         "sample_id"="sample",
         "cell_state"="cell_type",
         "freq"="pct_of_parent",
         "cell_type"="parent",
         "treatment_status"="group") %>% 
  select(patient_id,sample_id,cell_type,cell_state,count,freq,treatment_status) %>% 
  filter(cell_type != "Total immune cells" & treatment_status != "Normal")

# Replace "immune_df" with your actual object name
# Expected columns: patient_id, sample_id, cell_type, cell_state,
#                   count, freq, treatment_status
dat <- immune_proportions_df

# Assign treatment labels matching the CTC script convention
dat <- dat %>%
  mutate(
    treatment_label = case_when(
      treatment_status == "Naive"                       ~ "Naive",
      treatment_status == "Post-tarla"                  ~ "Tarla",
      TRUE                                              ~ "CTX \u00b1 ICI"
    )
  )

# =============================================================================
# STEP 2: Build contingency table
# =============================================================================
message("\n=== STEP 2: Building contingency table ===")

if (analysis == "cell_state") {
  dat <- dat %>%
    mutate(feature = paste0(cell_type, "_", cell_state))
} else {
  dat <- dat %>%
    mutate(feature = cell_type)
}

# Downsample per sample to n_cells per feature to match CTC approach
# (sample n_cells observations per sample, weighted by count)
sampled_data <- dat %>%
  group_by(sample_id) %>%
  filter(sum(count) >= n_cells) %>%
  ungroup()

# Build contingency table: feature x treatment
# Use count as the unit (not cells), summed across samples per treatment group
contingency_table <- sampled_data %>%
  group_by(feature, treatment_label) %>%
  summarise(total = sum(count), .groups = "drop") %>%
  pivot_wider(names_from  = treatment_label,
              values_from = total,
              values_fill = 0) %>%
  column_to_rownames("feature")

# Ensure all three groups present
for (grp in c("Naive", "CTX \u00b1 ICI", "Tarla")) {
  if (!grp %in% colnames(contingency_table))
    contingency_table[[grp]] <- 0
}

contingency_table <- contingency_table[, c("Naive", "CTX \u00b1 ICI", "Tarla")]

features <- rownames(contingency_table)
message("Features: ", length(features))
message("Counts per group:")
print(colSums(contingency_table))

# =============================================================================
# STEP 3: Chi-squared + OR for each feature x comparison
# =============================================================================
message("\n=== STEP 3: Statistical tests ===")

compute_or <- function(tbl, col1, col2, feat, feat_label, comparison_label) {
  sub <- tbl[c(feat, "__rest__"), c(col1, col2), drop = FALSE]
  
  a <- sub[1, 1]; b <- sub[1, 2]
  c <- sub[2, 1]; d <- sub[2, 2]
  
  # Guard against zeros
  if (any(c(a, b, c, d) == 0)) {
    a <- a + 0.5; b <- b + 0.5; c <- c + 0.5; d <- d + 0.5
  }
  
  OR         <- (a * d) / (b * c)
  SE_logOR   <- sqrt(1/a + 1/b + 1/c + 1/d)
  CI_lower   <- exp(log(OR) - 1.96 * SE_logOR)
  CI_upper   <- exp(log(OR) + 1.96 * SE_logOR)
  chi_result <- chisq.test(sub, correct = FALSE)
  
  data.frame(
    feature    = feat_label,
    comparison = comparison_label,
    or         = OR,
    upper_or   = CI_upper,
    lower_or   = CI_lower,
    pval       = chi_result$p.value
  )
}

results_list <- list()

for (feat in features) {
  # Build one-vs-rest table
  tbl_ext <- rbind(
    contingency_table[feat, ],
    colSums(contingency_table[rownames(contingency_table) != feat, ])
  )
  rownames(tbl_ext) <- c(feat, "__rest__")
  
  results_list[[length(results_list) + 1]] <- compute_or(
    tbl_ext, "Naive", "CTX \u00b1 ICI", feat, feat,
    "Naive_CTX \u00b1 ICI"
  )
  results_list[[length(results_list) + 1]] <- compute_or(
    tbl_ext, "Naive", "Tarla", feat, feat,
    "Naive_Tarla"
  )
  results_list[[length(results_list) + 1]] <- compute_or(
    tbl_ext, "CTX \u00b1 ICI", "Tarla", feat, feat,
    "CTX \u00b1 ICI_Tarla"
  )
}

plot_df <- bind_rows(results_list) %>%
  mutate(
    padj        = p.adjust(pval, method = "BH"),
    signif      = ifelse(padj < 0.05, "s", "ns"),
    log_or      = log(or),
    log_upper   = log(upper_or),
    log_lower   = log(lower_or),
    left_label  = sapply(comparison, function(x) strsplit(x, "_")[[1]][1]),
    right_label = sapply(comparison, function(x) strsplit(x, "_")[[1]][2]),
    comparison  = factor(comparison,
                         levels = c("Naive_CTX \u00b1 ICI",
                                    "Naive_Tarla",
                                    "CTX \u00b1 ICI_Tarla"))
  )

message("Significant results (padj < 0.05):")
print(plot_df %>% filter(signif == "s") %>%
        select(feature, comparison, or, padj))

write.csv(plot_df,
          file.path(out_dir, glue("immune_{analysis}_treatment_or_results.csv")),
          row.names = FALSE)

# =============================================================================
# STEP 4: Forest plot — one panel per feature
# =============================================================================
message("\n=== STEP 4: Forest plot ===")

# Assign colors per feature — use a palette that scales to n features
n_feats <- length(features)
feat_colors <- setNames(
  colorRampPalette(c("#E41A1C", "#377EB8", "#4DAF4A",
                     "#984EA3", "#FF7F00", "#A65628"))(n_feats),
  features
)

# Order features by mean OR across comparisons for a cleaner plot
feat_order <- plot_df %>%
  group_by(feature) %>%
  summarise(mean_logOR = mean(log_or, na.rm = TRUE)) %>%
  arrange(mean_logOR) %>%
  pull(feature)

plot_df$feature <- factor(plot_df$feature, levels = feat_order)


# Clamp log OR to display range so extreme values don't break axis
log_or_lim <- 3

plot_df <- plot_df %>%
  mutate(
    log_or_clamp    = pmax(pmin(log_or,    log_or_lim), -log_or_lim),
    log_upper_clamp = pmax(pmin(log_upper, log_or_lim), -log_or_lim),
    log_lower_clamp = pmax(pmin(log_lower, log_or_lim), -log_or_lim)
  )

p <- ggplot(plot_df,
            aes(x = log_or_clamp, y = fct_rev(feature), color = feature)) +
  geom_point(aes(shape = factor(signif)),
             size = 8, fill = "white", stroke = 2.5, show.legend = FALSE) +
  geom_errorbarh(aes(xmin = log_lower_clamp, xmax = log_upper_clamp),
                 height = 0.4, linewidth = 0.6, show.legend = FALSE) +
  geom_vline(xintercept = 0, linetype = 2) +
  scale_shape_manual(values = c("ns" = 1, "s" = 16)) +
  scale_color_manual(values = feat_colors) +
  facet_wrap(~ comparison) +
  xlim(-log_or_lim, log_or_lim) +
  labs(y = ifelse(analysis == "cell_state", "Cell type — cell state", "Cell type"),
       x = "log(OR)") +
  theme_classic() +
  geom_text(data = distinct(plot_df, comparison, left_label),
            aes(x = -log_or_lim * 0.55, y = Inf,
                label = left_label),
            inherit.aes = FALSE, vjust = -0.4,
            angle = 0, size = 5, color = "black") +
  geom_text(data = distinct(plot_df, comparison, right_label),
            aes(x =  log_or_lim * 0.55, y = Inf,
                label = right_label),
            inherit.aes = FALSE, vjust = -0.4,
            angle = 0, size = 5, color = "black") +
  theme(
    axis.text        = element_text(size = 11),
    axis.title       = element_text(size = 13),
    axis.text.x      = element_text(angle = 0, hjust = 0.5),
    strip.background = element_blank(),
    strip.text       = element_blank(),
    strip.clip       = "off",    # allow labels to render above panel
    plot.margin      = margin(t = 30, r = 10, b = 10, l = 10)
  ) +
  coord_cartesian(clip = "off")  # prevent clipping of Inf-positioned labels

print(p)

fig_height <- max(6, n_feats * 0.4 + 3)
pdf(file.path(out_dir,
              glue("immune_{analysis}_treatment_chi_squared_{n_cells}.pdf")),
    width = 12, height = fig_height)
print(p)
dev.off()

message("\n=== Done ===")
message("Outputs saved to: ", out_dir)
