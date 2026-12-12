# =============================================================================
# Mixed-effects logistic regression: immune cell type/state vs treatment status
# Accounts for repeated measures within patients via random intercept
# =============================================================================
# Input: long-format immune dataframe with columns:
#   patient_id, sample_id, cell_type, cell_state, count, freq, treatment_status
#   and optionally: tarla (pre/post tarlatamab indicator)
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)       # mixed effects models
  library(lmerTest)   # p-values for mixed models
  library(broom.mixed) # tidy model output
  library(glue)
})

set.seed(42)

# =============================================================================
# CONFIG
# =============================================================================

analysis       <- "cell_type"  # "cell_type" or "cell_state"
reference_group <- "CTX \u00b1 ICI"  # reference treatment level (denominator)

# Comparisons to run — each is c(group1, group2)
# OR = odds of being in group2 vs group1 for this immune feature
comparisons <- list(
  c("Naive",         "CTX \u00b1 ICI"),
  c("Naive",         "Tarla"),
  c("CTX \u00b1 ICI", "Tarla")
)

fdr_threshold  <- 0.05
log_or_lim     <- 3       # x-axis clamp for forest plot
out_dir        <- "figures"
dir.create(out_dir, showWarnings = FALSE)

# =============================================================================
# STEP 1: Prepare data
# =============================================================================
message("=== STEP 1: Preparing data ===")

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

# Assign treatment labels 
dat <- dat %>%
  mutate(
    treatment_label = case_when(
      treatment_status == "Naive"                       ~ "Naive",
      treatment_status == "Post-tarla"                  ~ "Tarla",
      TRUE                                              ~ "CTX \u00b1 ICI"
    )
  )

# Create feature label
if (analysis == "cell_state") {
  dat <- dat %>% mutate(feature = paste0(cell_type, "_", cell_state))
} else {
  dat <- dat %>% mutate(feature = cell_type)
}

features <- sort(unique(dat$feature))
message("Features: ", length(features))
message("Patients per treatment group:")
print(dat %>% distinct(patient_id, treatment_label) %>%
        count(treatment_label))

# =============================================================================
# STEP 2: Expand counts to cell-level data for logistic regression
# =============================================================================
# glmer() requires individual observations — expand count data so each row
# represents one cell, with a binary outcome (1 = this feature, 0 = other)
# per patient x sample x feature combination.
# This is equivalent to the original data but in the format the model needs.
message("\n=== STEP 2: Expanding counts to cell level ===")

# Total cells per sample
sample_totals <- dat %>%
  group_by(sample_id) %>%
  summarise(total_cells = sum(count, na.rm = TRUE), .groups = "drop")

# Join totals and compute "other cells" count per feature per sample
# Rather than literally expanding to millions of rows (slow), we use the
# cbind(successes, failures) binomial trick — much faster and identical results
cell_df <- dat %>%
  left_join(sample_totals, by = "sample_id") %>%
  mutate(
    other_cells = total_cells - count,
    treatment_label = factor(treatment_label)
  ) %>%
  filter(total_cells > 0, !is.na(patient_id))

message("Samples in analysis: ", n_distinct(cell_df$sample_id))
message("Patients in analysis: ", n_distinct(cell_df$patient_id))

# =============================================================================
# STEP 3: Fit mixed-effects logistic regression per feature per comparison
# =============================================================================
message("\n=== STEP 3: Fitting mixed-effects models ===")

# For each feature and each pairwise comparison:
# cbind(count, other_cells) ~ treatment_label + (1 | sample_id)
# Random intercept on patient accounts for repeated measures across timepoints

fit_glmer <- function(feat, grp1, grp2, cell_df) {
  
  sub <- cell_df %>%
    filter(feature == feat,
           treatment_label %in% c(grp1, grp2)) %>%
    mutate(treatment_label = factor(treatment_label,
                                    levels = c(grp1, grp2)))
  
  # Need at least 2 patients per group for random effect to be estimable
  n_pts <- sub %>% distinct(patient_id, treatment_label) %>%
    count(treatment_label)
  
  if (any(n_pts$n < 2) || nrow(sub) < 4) {
    return(data.frame(
      feature = feat, comparison = paste0(grp1, "_", grp2),
      or = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
      pval = NA_real_, n_patients = min(n_pts$n),
      converged = FALSE, note = "Insufficient data"
    ))
  }
  
  tryCatch({
    model <- glmer(
      cbind(count, other_cells) ~ treatment_label + (1 | sample_id),
      data   = sub,
      family = binomial(link = "logit"),
      control = glmerControl(optimizer = "bobyqa",
                             optCtrl   = list(maxfun = 2e5))
    )
    
    # Extract treatment coefficient (log OR)
    coef_tbl  <- summary(model)$coefficients
    coef_row  <- coef_tbl[grep("treatment_label", rownames(coef_tbl)), ,
                          drop = FALSE]
    
    if (nrow(coef_row) == 0)
      stop("No treatment coefficient found")
    
    log_or  <- coef_row[1, "Estimate"]
    se      <- coef_row[1, "Std. Error"]
    pval    <- coef_row[1, "Pr(>|z|)"]
    
    # Wald 95% CI on log scale, exponentiate
    ci_lower <- exp(log_or - 1.96 * se)
    ci_upper <- exp(log_or + 1.96 * se)
    or       <- exp(log_or)
    
    # Check convergence
    converged <- length(model@optinfo$conv$lme4) == 0
    
    data.frame(
      feature    = feat,
      comparison = paste0(grp1, "_", grp2),
      group1     = grp1,
      group2     = grp2,
      or         = or,
      ci_lower   = ci_lower,
      ci_upper   = ci_upper,
      pval       = pval,
      n_patients = sum(n_pts$n),
      converged  = converged,
      note       = ifelse(converged, "", "Convergence warning")
    )
    
  }, error = function(e) {
    data.frame(
      feature = feat, comparison = paste0(grp1, "_", grp2),
      group1 = grp1, group2 = grp2,
      or = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
      pval = NA_real_, n_patients = min(n_pts$n),
      converged = FALSE, note = conditionMessage(e)
    )
  })
}

# Run all features x comparisons
results_list <- list()

for (comp in comparisons) {
  grp1 <- comp[1]; grp2 <- comp[2]
  message("  Comparison: ", grp1, " vs ", grp2)
  
  comp_results <- map_dfr(features, function(feat) {
    fit_glmer(feat, grp1, grp2, cell_df)
  })
  
  results_list[[length(results_list) + 1]] <- comp_results
}

results_df <- bind_rows(results_list)

# =============================================================================
# STEP 4: Multiple testing correction and annotation
# =============================================================================
message("\n=== STEP 4: Multiple testing correction ===")

plot_df <- results_df %>%
  mutate(
    padj        = p.adjust(pval, method = "BH"),
    signif      = case_when(
      is.na(padj)  ~ "NA",
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ "ns"
    ),
    signif_bin  = ifelse(!is.na(padj) & padj < fdr_threshold, "s", "ns"),
    log_or      = log(or),
    log_upper   = log(ci_upper),
    log_lower   = log(ci_lower),
    left_label  = sapply(comparison, function(x) strsplit(x, "_")[[1]][1]),
    right_label = sapply(comparison, function(x) strsplit(x, "_")[[1]][2]),
    comparison  = factor(comparison,
                         levels = map_chr(comparisons,
                                          ~ paste0(.x[1], "_", .x[2])))
  )

# Warn about non-converged models
n_nonconverged <- sum(!plot_df$converged, na.rm = TRUE)
if (n_nonconverged > 0)
  message("WARNING: ", n_nonconverged,
          " models did not converge — interpret with caution")

message("\nSignificant results (FDR < ", fdr_threshold, "):")
sig <- plot_df %>% filter(signif_bin == "s")
if (nrow(sig) > 0) {
  print(sig %>% select(feature, comparison, or, ci_lower, ci_upper, pval, padj))
} else {
  message("None — showing top results by p-value:")
  print(plot_df %>% filter(!is.na(pval)) %>%
          slice_min(pval, n = 10) %>%
          select(feature, comparison, or, pval, padj, converged))
}

write.csv(plot_df,
          file.path(out_dir,
                    glue("immune_{analysis}_mixed_effects_results.csv")),
          row.names = FALSE)

# =============================================================================
# STEP 5: Forest plot
# =============================================================================
message("\n=== STEP 5: Forest plot ===")

n_feats    <- length(features)
feat_colors <- setNames(
  colorRampPalette(c("#E41A1C", "#377EB8", "#4DAF4A",
                     "#984EA3", "#FF7F00", "#A65628"))(n_feats),
  sort(features)
)

# Order features by mean log OR
feat_order <- plot_df %>%
  filter(!is.na(log_or)) %>%
  group_by(feature) %>%
  summarise(mean_logOR = mean(log_or, na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_logOR) %>%
  pull(feature)

# Include any features with all-NA OR at the bottom
feat_order <- c(feat_order,
                setdiff(features, feat_order))

plot_df$feature <- factor(plot_df$feature, levels = feat_order)

# Clamp to display range
plot_df <- plot_df %>%
  mutate(
    log_or_c    = pmax(pmin(log_or,    log_or_lim), -log_or_lim),
    log_upper_c = pmax(pmin(log_upper, log_or_lim), -log_or_lim),
    log_lower_c = pmax(pmin(log_lower, log_or_lim), -log_or_lim)
  )

p <- ggplot(plot_df,
            aes(x = log_or_c, y = fct_rev(feature), color = feature)) +
  # Points: filled = significant, open = ns, missing = NA
  geom_point(data = filter(plot_df, !is.na(log_or_c)),
             aes(shape = signif_bin),
             size = 10, fill = "white", stroke = 2.5, show.legend = FALSE) +
  # Error bars
  geom_errorbarh(data = filter(plot_df, !is.na(log_or_c)),
                 aes(xmin = log_lower_c, xmax = log_upper_c),
                 height = 0.2, linewidth = 0.9, show.legend = FALSE) +
  geom_vline(xintercept = 0, linetype = 2) +
  scale_shape_manual(values = c("ns" = 1, "s" = 16, "NA" = 4)) +
  scale_color_manual(values = feat_colors) +
  facet_wrap(~ comparison) +
  xlim(-log_or_lim, log_or_lim) +
  labs(
    y        = ifelse(analysis == "cell_state",
                      "Cell type — cell state", "Cell type"),
    x        = "log(OR)"#,
    # caption  = paste0("Mixed-effects logistic regression | ",
    #                   "cbind(count, other) ~ treatment + (1|patient_id) | ",
    #                   "OR relative to left group | * FDR<0.05")
  ) +
  # Group labels above panels
  geom_text(data = distinct(plot_df, comparison, left_label),
            aes(x = -log_or_lim * 0.55, y = Inf, label = left_label),
            inherit.aes = FALSE, vjust = -0.4, size = 5, color = "black") +
  geom_text(data = distinct(plot_df, comparison, right_label),
            aes(x =  log_or_lim * 0.55, y = Inf, label = right_label),
            inherit.aes = FALSE, vjust = -0.4, size = 5, color = "black") +
  theme_classic() +
  theme(
    axis.text        = element_text(size = 11),
    axis.title       = element_text(size = 13),
    axis.text.x      = element_text(angle = 0, hjust = 0.5),
    strip.background = element_blank(),
    strip.text       = element_blank(),
    strip.clip       = "off",
    plot.margin      = margin(t = 30, r = 10, b = 10, l = 10),
    plot.caption     = element_text(size = 8, color = "grey50")
  ) +
  coord_cartesian(clip = "off")

print(p)

fig_height <- max(6, n_feats * 0.45 + 3)
pdf(file.path(out_dir,
              glue("immune_{analysis}_mixed_effects_forest.pdf")),
    width = 12, height = fig_height)
print(p)
dev.off()
message("Saved: immune_", analysis, "_mixed_effects_forest.pdf")

# =============================================================================
# STEP 6: Convergence and model quality summary
# =============================================================================
message("\n=== STEP 6: Model summary ===")

model_summary <- results_df %>%
  group_by(comparison) %>%
  summarise(
    n_features    = n(),
    n_converged   = sum(converged, na.rm = TRUE),
    n_significant = sum(!is.na(pval) &
                          p.adjust(pval, "BH") < fdr_threshold,
                        na.rm = TRUE),
    .groups = "drop"
  )

message("Model quality:")
print(model_summary)

message("\n=== Done === Output: ", out_dir)