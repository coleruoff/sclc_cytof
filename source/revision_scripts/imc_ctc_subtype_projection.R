source("source/sclc_cytof_functions.R")

set.seed(42)

ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

#Get fcs file names of current experiment
curr_files <- list.files(glue("data/cytof_raw_data/experiment_570378/"), pattern = "\\.fcs$", full.names = T)
curr_files <- list.files(glue("data/cytof_raw_data/experiment_570378/"), pattern = "\\.fcs$", full.names = T)

curr_files <- curr_files[!grepl("Spiked",curr_files)]

curr_flowSet <- read.flowSet(curr_files, transformation = FALSE, truncate_max_range = FALSE)

imc_ctcs <- prepData(curr_flowSet)

# =============================================================================
# Secondary CTC projection: kNN label transfer with profile-similarity weighting
# =============================================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment); library(tidyverse); library(ComplexHeatmap)
  library(circlize); library(cowplot); library(BiocNeighbors); library(uwot)
})

set.seed(42)

# =============================================================================
# CONFIG
# =============================================================================

tf_markers         <- c("ASCL1", "NEUROD1", "POU2F3")

stable_markers     <- c("ASCL1", "NEUROD1", "POU2F3", "DLL3", "PDL1",
                        "SLUG", "ALCAM", "CD44")


divergent_markers  <- c("EPCAM", "ECAD", "TWIST", "VIMENTIN", "MUC1", "CD24")
validation_markers <- c(stable_markers, divergent_markers)

k_neighbors          <- 30
k_candidates         <- 100   # wider pool for profile-similarity stage
confidence_threshold <- 0.5

subtype_colors <- c("A" = "#dd4b33", "N" = "#F1FAEE",
                    "P" = "#A8DADC", "Mes" = "#457B9D", "Ambiguous" = "grey70")

out_dir <- "secondary_ctc_projection"
dir.create(out_dir, showWarnings = FALSE)

# =============================================================================
# STEP 1: Inputs, standardization, marker alignment
# =============================================================================
message("=== STEP 1: Setup ===")

sce_primary   <- ctcs
sce_secondary <- imc_ctcs

std <- function(x) str_remove_all(x, "[\\s\\-_\\.]") %>% toupper()

std_sce <- function(s) {
  rownames(s) <- std(rownames(s))
  if ("Marker" %in% colnames(rowData(s))) rowData(s)$Marker <- std(rowData(s)$Marker)
  s
}

sce_primary   <- std_sce(sce_primary)
sce_secondary <- std_sce(sce_secondary)

# Fix known name mismatches in secondary
rename_map <- c(TWIST1 = "TWIST", TMUC1 = "MUC1", PYAP1 = "PYAP")
for (old in names(rename_map)) {
  i <- which(rownames(sce_secondary) == old)
  if (length(i)) rownames(sce_secondary)[i] <- rename_map[old]
}

# Ensure cell IDs exist
if (!length(colnames(sce_primary)))
  colnames(sce_primary) <- paste0("primary_", seq_len(ncol(sce_primary)))
if (!length(colnames(sce_secondary)))
  colnames(sce_secondary) <- paste0("secondary_", seq_len(ncol(sce_secondary)))

# Standardize marker vectors
tf_markers <- std(tf_markers); stable_markers <- std(stable_markers)
divergent_markers <- std(divergent_markers)
validation_markers <- std(validation_markers)

shared       <- intersect(rownames(sce_primary), rownames(sce_secondary))
tf_use       <- intersect(tf_markers,        shared)
stable_use   <- intersect(stable_markers,    shared)
div_use      <- intersect(divergent_markers, shared)
val_use      <- intersect(validation_markers, shared)

stopifnot(length(tf_use) >= 2, length(stable_use) >= 3)

labels_primary <- as.character(colData(sce_primary)$subtype)
subtypes_all   <- sort(unique(labels_primary))

message("Primary: ", ncol(sce_primary), " cells | Subtypes: ",
        paste(subtypes_all, collapse = ", "))
message("Secondary: ", ncol(sce_secondary), " cells")
message("Stable markers: ", paste(stable_use, collapse = ", "))

# Extract expression matrices (cells x markers)
get_expr <- function(s, m) t(assay(s[m, ], "exprs"))

expr_tf_p    <- get_expr(sce_primary,   tf_use)
expr_tf_s    <- get_expr(sce_secondary, tf_use)
expr_st_p    <- get_expr(sce_primary,   stable_use)
expr_st_s    <- get_expr(sce_secondary, stable_use)
expr_val_p   <- get_expr(sce_primary,   val_use)
expr_val_s   <- get_expr(sce_secondary, val_use)

# =============================================================================
# STEP 2: Diagnostic — expression distributions and offsets
# =============================================================================
message("\n=== STEP 2: Diagnostics ===")

dist_df <- bind_rows(
  as.data.frame(expr_val_p) %>% mutate(source = "Primary"),
  as.data.frame(expr_val_s) %>% mutate(source = "Secondary")
) %>% pivot_longer(-source, names_to = "marker", values_to = "expression")

p_dist <- ggplot(dist_df, aes(x = expression, fill = source)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~ marker, scales = "free", ncol = 4) +
  scale_fill_manual(values = c("Primary" = "#333333", "Secondary" = "#888888")) +
  labs(title = "Expression distributions: primary vs secondary",
       subtitle = "Divergent shapes = biological difference, not just batch offset") +
  theme_bw(base_size = 10) +
  theme(strip.background = element_rect(fill = "grey92"))

mean_diffs <- data.frame(
  marker = val_use,
  diff   = colMeans(expr_val_s, na.rm = TRUE) - colMeans(expr_val_p, na.rm = TRUE)
) %>% mutate(direction = ifelse(diff > 0, "Secondary higher", "Primary higher"))

p_offset <- ggplot(mean_diffs, aes(x = reorder(marker, diff),
                                   y = diff, fill = direction)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values = c("Secondary higher" = "#B2182B",
                               "Primary higher"   = "#2166AC"), name = NULL) +
  labs(title = "Per-marker mean offset: secondary - primary",
       x = NULL, y = "Mean difference (arcsinh)") +
  theme_bw(base_size = 11)

pdf(file.path(out_dir, "01_diagnostics.pdf"), width = 14, height = 12)
print(p_dist)
print(p_offset)
dev.off()
message("Saved: 01_diagnostics.pdf")

# =============================================================================
# STEP 3: Scaling helpers
# =============================================================================

scale_to_ref <- function(ref, query) {
  mu  <- colMeans(ref, na.rm = TRUE)
  sds <- apply(ref, 2, sd, na.rm = TRUE)
  sds[sds == 0 | is.na(sds)] <- 1
  list(
    ref   = sweep(sweep(ref,   2, mu, "-"), 2, sds, "/"),
    query = sweep(sweep(query, 2, mu, "-"), 2, sds, "/")
  )
}

rank_01 <- function(mat) {
  apply(mat, 2, function(x) {
    r <- rank(x, ties.method = "average", na.last = "keep")
    r / max(r, na.rm = TRUE)
  })
}

sc_tf <- scale_to_ref(expr_tf_p, expr_tf_s)
tf_pz <- sc_tf$ref;  tf_sz <- sc_tf$query

sc_st <- scale_to_ref(expr_st_p, expr_st_s)
st_pz <- sc_st$ref;  st_sz <- sc_st$query

st_pr <- rank_01(expr_st_p)
st_sr <- rank_01(expr_st_s)

# =============================================================================
# STEP 4: kNN — three methods
# =============================================================================
message("\n=== STEP 4: kNN label transfer (3 methods) ===")

run_knn <- function(ref, query, labels, k) {
  knn <- BiocNeighbors::findKNN(X = ref, query = query, k = k,
                                BNPARAM = BiocNeighbors::KmknnParam())
  n <- nrow(query)
  raw <- character(n); conf <- numeric(n); mdist <- numeric(n)
  for (i in seq_len(n)) {
    cat(i,"\n")
    vt      <- sort(table(labels[knn$index[i,]]), decreasing = TRUE)
    raw[i]  <- names(vt)[1]
    conf[i] <- vt[1] / k
    mdist[i]<- mean(knn$distance[i,])
  }
  data.frame(label = raw, conf = conf, dist = mdist)
}
# debugonce(run_knn)
rA <- run_knn(tf_pz, tf_sz, labels_primary, k_neighbors)
rB <- run_knn(st_pz, st_sz, labels_primary, k_neighbors)
rC <- run_knn(st_pr, st_sr, labels_primary, k_neighbors)

message("Method A (TF z-score):     ", paste(names(table(rA$label)),
                                             table(rA$label), sep="=", collapse=" | "))
message("Method B (Stable z-score): ", paste(names(table(rB$label)),
                                             table(rB$label), sep="=", collapse=" | "))
message("Method C (Stable rank):    ", paste(names(table(rC$label)),
                                             table(rC$label), sep="=", collapse=" | "))

# Consensus across three methods
n_s <- ncol(sce_secondary)
cons_label <- character(n_s); cons_conf <- numeric(n_s); n_agree <- integer(n_s)

for (i in seq_len(n_s)) {
  labs  <- c(rA$label[i], rB$label[i], rC$label[i])
  confs <- c(rA$conf[i],  rB$conf[i],  rC$conf[i])
  vt    <- sort(table(labs), decreasing = TRUE)
  top   <- names(vt)[1]
  cons_label[i] <- top
  cons_conf[i]  <- mean(confs[labs == top])
  n_agree[i]    <- as.integer(vt[1])
}

cons_assigned <- case_when(
  n_agree < 2                 ~ "Ambiguous",
  cons_conf < confidence_threshold ~ "Ambiguous",
  TRUE                        ~ cons_label
)

message("\nConsensus: ", paste(names(table(cons_assigned)),
                               table(cons_assigned), sep="=", collapse=" | "))

# =============================================================================
# STEP 5: Profile-similarity weighted transfer
# =============================================================================
message("\n=== STEP 5: Profile-similarity weighted transfer ===")

k_cand <- min(k_candidates, nrow(tf_pz))

knn_wide <- BiocNeighbors::findKNN(X = tf_pz, query = tf_sz, k = k_cand,
                                   BNPARAM = BiocNeighbors::KmknnParam())

sim_label <- character(n_s); sim_conf <- numeric(n_s); sim_mcor <- numeric(n_s)

for (i in seq_len(n_s)) {
  nb_idx  <- knn_wide$index[i, ]
  nb_labs <- labels_primary[nb_idx]
  cell_p  <- expr_st_s[i, ]
  nb_p    <- expr_st_p[nb_idx, , drop = FALSE]
  
  pcors <- apply(nb_p, 1, function(x)
    tryCatch(cor(cell_p, x, method = "pearson", use = "pairwise.complete.obs"),
             error = function(e) NA_real_))
  pcors[is.na(pcors)] <- 0
  
  pos <- pcors > 0
  if (!any(pos)) { sim_label[i] <- "Ambiguous"; next }
  
  wv  <- tapply(pcors[pos], nb_labs[pos], sum)
  wv  <- wv / sum(wv)
  top <- names(which.max(wv))
  
  sim_label[i] <- top
  sim_conf[i]  <- max(wv)
  sim_mcor[i]  <- mean(pcors[pos])
}

sim_assigned <- ifelse(sim_conf >= confidence_threshold, sim_label, "Ambiguous")

message("Similarity-weighted: ", paste(names(table(sim_assigned)),
                                       table(sim_assigned), sep="=", collapse=" | "))

# Store all assignments in secondary SCE
colData(sce_secondary)$subtype_consensus   <- cons_assigned
colData(sce_secondary)$subtype_similarity  <- sim_assigned
colData(sce_secondary)$label_method_A      <- rA$label
colData(sce_secondary)$label_method_B      <- rB$label
colData(sce_secondary)$label_method_C      <- rC$label
colData(sce_secondary)$n_methods_agree     <- n_agree
colData(sce_secondary)$consensus_conf      <- cons_conf
colData(sce_secondary)$similarity_conf     <- sim_conf
colData(sce_secondary)$mean_profile_cor    <- sim_mcor

# =============================================================================
# STEP 6: Profile concordance validation
# =============================================================================
message("\n=== STEP 6: Profile concordance ===")

get_prof <- function(expr, labels, sts) {
  mat <- sapply(sts, function(st) {
    i <- labels == st & !is.na(labels)
    if (!any(i)) return(rep(NA_real_, ncol(expr)))
    colMeans(expr[i, , drop = FALSE], na.rm = TRUE)
  })
  rownames(mat) <- colnames(expr); mat
}

zscore_row <- function(mat) {
  t(apply(mat, 1, function(x) {
    mu <- mean(x, na.rm = TRUE); s <- sd(x, na.rm = TRUE)
    if (is.na(s) || s == 0) return(rep(NA_real_, length(x)))
    (x - mu) / s
  }))
}

make_concordance_heatmap <- function(assigned, title_str, filename) {
  sts <- setdiff(unique(assigned), "Ambiguous")
  if (!length(sts)) { message("No subtypes to plot for ", filename); return(NULL) }
  
  pp <- get_prof(expr_st_p, labels_primary, sts)
  ps <- get_prof(expr_st_s, assigned,       sts)
  
  cors <- sapply(sts, function(st)
    cor(pp[,st], ps[,st], method="pearson", use="pairwise.complete.obs"))
  
  zp <- zscore_row(pp); zs <- zscore_row(ps)
  colnames(zp) <- paste0(colnames(zp), "\n(primary)")
  colnames(zs) <- paste0(colnames(zs), "\n(secondary)")
  comb <- cbind(zp, zs)[, c(rbind(colnames(zp), colnames(zs)))]
  zlim <- max(abs(comb), na.rm = TRUE)
  
  ha <- HeatmapAnnotation(
    Source  = rep(c("Primary","Secondary"), length(sts)),
    Subtype = rep(sts, each = 2),
    r = anno_text(c(rbind(rep("", length(sts)),
                          paste0("r=", round(cors, 2)))),
                  gp = gpar(fontsize = 8)),
    col = list(Source  = c("Primary"="#333333","Secondary"="#888888"),
               Subtype = subtype_colors[sts])
  )
  
  pdf(file.path(out_dir, filename),
      width = max(8, length(sts) * 2.5), height = 7)
  draw(Heatmap(comb, name = "Z-score",
               col = colorRamp2(c(-zlim,0,zlim), c("#2166AC","white","#B2182B")),
               top_annotation = ha, cluster_rows = TRUE, cluster_columns = FALSE,
               column_names_rot = 45, row_names_gp = gpar(fontsize = 9),
               na_col = "grey90", border = TRUE, column_title = title_str),
       merge_legends = TRUE)
  dev.off()
  message("Saved: ", filename)
  cors
}

cors_cons <- make_concordance_heatmap(
  cons_assigned,
  "Consensus (3-method) | Stable marker concordance",
  "02_concordance_consensus.pdf"
)

cors_sim <- make_concordance_heatmap(
  sim_assigned,
  "Profile-similarity weighted | Stable marker concordance",
  "03_concordance_similarity.pdf"
)

message("\nProfile r — Consensus:   ", paste(round(cors_cons, 2), collapse=" | "))
message("Profile r — Similarity:  ", paste(round(cors_sim,  2), collapse=" | "))
message("Mean r — Consensus:  ", round(mean(cors_cons, na.rm=TRUE), 3))
message("Mean r — Similarity: ", round(mean(cors_sim,  na.rm=TRUE), 3))

# =============================================================================
# STEP 7: Method comparison bar chart
# =============================================================================
message("\n=== STEP 7: Method comparison ===")

method_df <- bind_rows(
  data.frame(method="A: TF z-score",      label=rA$label),
  data.frame(method="B: Stable z-score",  label=rB$label),
  data.frame(method="C: Stable rank",     label=rC$label),
  data.frame(method="D: Consensus",       label=cons_assigned),
  data.frame(method="E: Sim-weighted",    label=sim_assigned)
) %>% mutate(method = factor(method, levels = unique(method)))

p_methods <- ggplot(method_df, aes(x = method, fill = label)) +
  geom_bar(position = "fill") +
  scale_fill_manual(values = subtype_colors, name = "Subtype") +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = "Subtype distribution across projection methods",
       x = NULL, y = "Proportion") +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "04_method_comparison.pdf"),
       p_methods, width = 8, height = 5)
message("Saved: 04_method_comparison.pdf")

# =============================================================================
# STEP 8: Phenotypic divergence (divergent markers)
# =============================================================================
message("\n=== STEP 8: Phenotypic divergence ===")

if (length(div_use) > 0) {
  expr_div_p <- get_expr(sce_primary,   div_use)
  expr_div_s <- get_expr(sce_secondary, div_use)
  sts_sim    <- setdiff(unique(sim_assigned), "Ambiguous")
  
  div_df <- bind_rows(
    get_prof(expr_div_p, labels_primary, sts_sim) %>%
      as.data.frame() %>% rownames_to_column("marker") %>%
      pivot_longer(-marker, names_to="subtype", values_to="expr") %>%
      mutate(source="Primary"),
    get_prof(expr_div_s, sim_assigned, sts_sim) %>%
      as.data.frame() %>% rownames_to_column("marker") %>%
      pivot_longer(-marker, names_to="subtype", values_to="expr") %>%
      mutate(source="Secondary")
  ) %>%
    pivot_wider(names_from=source, values_from=expr) %>%
    mutate(diff = Secondary - Primary,
           dir  = ifelse(diff > 0, "Higher in secondary", "Higher in primary"))
  
  p_div <- ggplot(div_df, aes(x=marker, y=diff, fill=dir)) +
    geom_col() + geom_hline(yintercept=0, linewidth=0.5) +
    facet_wrap(~subtype, nrow=1) + coord_flip() +
    scale_fill_manual(values=c("Higher in secondary"="#B2182B",
                               "Higher in primary"="#2166AC"), name=NULL) +
    labs(title="Phenotypic divergence: secondary - primary",
         subtitle="Markers excluded from projection — shown as biological finding",
         x=NULL, y="Median difference (arcsinh)") +
    theme_bw(base_size=11) +
    theme(strip.background=element_rect(fill="grey92"),
          legend.position="bottom")
  
  ggsave(file.path(out_dir, "05_phenotypic_divergence.pdf"),
         p_div, width=12, height=6)
  message("Saved: 05_phenotypic_divergence.pdf")
}

# =============================================================================
# STEP 9: Joint UMAP (rank space)
# =============================================================================
message("\n=== STEP 9: Joint UMAP ===")

set.seed(42)
umap_out <- uwot::umap(rbind(st_pr, st_sr),
                       n_neighbors=15, min_dist=0.3, metric="euclidean")

umap_df <- data.frame(
  UMAP1   = umap_out[,1], UMAP2 = umap_out[,2],
  source  = c(rep("Primary", nrow(st_pr)), rep("Secondary", nrow(st_sr))),
  subtype = c(labels_primary, sim_assigned),
  conf    = c(rep(NA_real_, nrow(st_pr)), sim_conf),
  n_agree = c(rep(NA_integer_, nrow(st_pr)), n_agree)
)

p_u1 <- ggplot(umap_df, aes(UMAP1, UMAP2, color=subtype, shape=source)) +
  geom_point(size=1, alpha=0.7) +
  scale_color_manual(values=subtype_colors) +
  scale_shape_manual(values=c("Primary"=16,"Secondary"=17)) +
  labs(title="Joint UMAP", subtitle="Circle=primary | Triangle=secondary") +
  theme_bw(base_size=11)

p_u2 <- umap_df %>% filter(source=="Secondary") %>%
  ggplot(aes(UMAP1, UMAP2, color=conf)) +
  geom_point(size=1.5, alpha=0.8) +
  scale_color_gradient2(low="#D73027", mid="#FEE090", high="#1A9850",
                        midpoint=0.5, limits=c(0,1), name="Confidence") +
  labs(title="Secondary: projection confidence") + theme_bw(base_size=11)

p_u3 <- ggplot(umap_df, aes(UMAP1, UMAP2, color=subtype)) +
  geom_point(size=0.7, alpha=0.6) +
  scale_color_manual(values=subtype_colors) +
  facet_wrap(~source) +
  theme_bw(base_size=10) +
  theme(legend.position="bottom",
        strip.background=element_rect(fill="grey92"))

pdf(file.path(out_dir, "06_joint_umap.pdf"), width=14, height=10)
print(cowplot::plot_grid(p_u1, p_u2, p_u3, ncol=2, labels="AUTO"))
dev.off()
message("Saved: 06_joint_umap.pdf")

# =============================================================================
# STEP 10: Confidence summary and save
# =============================================================================
message("\n=== STEP 10: Save ===")

summary_table <- data.frame(subtype=sim_assigned, conf=sim_conf) %>%
  group_by(subtype) %>%
  summarise(n=n(), mean_conf=round(mean(conf),3),
            pct_above=round(mean(conf>=confidence_threshold)*100,1),
            .groups="drop") %>%
  arrange(desc(n))

message("Final summary:"); print(summary_table)

p_conf <- data.frame(subtype=sim_assigned, conf=sim_conf) %>%
  ggplot(aes(subtype, conf, fill=subtype)) +
  geom_boxplot(outlier.shape=NA, alpha=0.7) +
  geom_jitter(width=0.2, size=0.7, alpha=0.4) +
  geom_hline(yintercept=confidence_threshold, linetype="dashed") +
  scale_fill_manual(values=subtype_colors) +
  labs(title="Projection confidence", x=NULL,
       y=paste0("Confidence (threshold=",confidence_threshold,")")) +
  theme_bw(base_size=12) + theme(legend.position="none")

ggsave(file.path(out_dir, "07_confidence.pdf"), p_conf, width=6, height=5)

saveRDS(sce_secondary, file.path(out_dir, "sce_secondary_projected.rds"))

write.csv(
  data.frame(
    cell_id         = colnames(sce_secondary),
    subtype_final   = sim_assigned,
    subtype_consensus = cons_assigned,
    method_A        = rA$label, method_B = rB$label, method_C = rC$label,
    n_methods_agree = n_agree,
    similarity_conf = round(sim_conf, 3),
    mean_profile_r  = round(sim_mcor, 3)
  ),
  file.path(out_dir, "per_cell_assignments.csv"), row.names=FALSE
)

message("\n=== Complete === Output: ", out_dir)
message("01 diagnostics | 02 consensus concordance | 03 similarity concordance")
message("04 method comparison | 05 divergence | 06 UMAP | 07 confidence")



plot_df <- sce_secondary@colData %>% 
  as.data.frame() %>% 
  select(sample_id,subtype_consensus) %>% 
  filter(subtype_consensus!="Ambiguous")

plot_df$sample_id <- sapply(as.character(plot_df$sample_id), function(x) strsplit(x,"_")[[1]][1])

plot_df <- plot_df %>% 
  count(sample_id,subtype_consensus) %>% 
  group_by(sample_id) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq=(n/total)*100)


plot_df$subtype_consensus <- factor(plot_df$subtype_consensus,levels=c("A","N","P","Mes"))

p <- ggplot(plot_df)+
  geom_col(aes(x=sample_id,y=freq,fill=subtype_consensus))+
  geom_text(aes(x=sample_id,label=total),y=103)+
  scale_fill_manual(values=subtype_colors)+
  labs(x="Samples",y="Proportion",fill="Subtype")+
  theme_classic()


ggsave("figures/imc_samples_consensus_subtypes.pdf",
       p,
       height = 6,width=8)


p <- ggplot(plot_df %>% filter(sample_id=="SC621-2"))+
  geom_col(aes(x=sample_id,y=freq,fill=subtype_consensus))+
  geom_text(aes(x=sample_id,label=total),y=103)+
  scale_fill_manual(values=subtype_colors)+
  labs(x="Samples",y="Proportion",fill="Subtype")+
  theme_classic()


ggsave("figures/imc_sc621_consensus_subtypes.pdf",
       p,
       height = 6,width=3)


ggsave("figures/imc_sc621_consensus_subtypes.tiff",
       p,
       height = 6,width=3)

  plot_df %>% filter(sample_id=="SC621-2")




       