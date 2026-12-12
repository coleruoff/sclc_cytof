sce = readRDS(glue("{OUTPUT_DIR}/{EXPERIMENT_NAME}_ctcs_with_subtype.rds"))


dim(sce)


colData(sce) %>% 
  as.data.frame() %>% 
  count(treatment_status)


colData(sce) %>% 
  as.data.frame() %>% 
  count(treatment_status,tarla)

colData(sce) %>% 
  as.data.frame() %>% 
  count(tarla)


library(Seurat)
library(dplyr)


sce <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

dim(sce)

sce$tarla %>% table()
# Define your target proportions for each treatment_status x tarla combination
# Based on your data, the groups are:
# naive/pre (n=12), naive/NA (n=104), treated/post (n=283), treated/pre (n=116), treated/NA (n=672)

# Step 1: Extract metadata
library(dplyr)

# Step 1: Extract metadata with cell IDs
meta <- as.data.frame(colData(sce)) 

# Step 2: Create a combined group key (handles NAs safely)
meta <- meta %>%
  mutate(group_key = paste(treatment_status, tarla, sep = "__"))

# Check groups formed
table(meta$group_key)

# Step 3: Define target N per group
# Replace these numbers with your desired targets
target_per_group <- meta %>%
  count(group_key) %>%
  mutate(target_n = case_when(
    group_key == "naive__pre"    ~ 12,
    group_key == "naive__NA"     ~ 104,
    group_key == "treated__post" ~ 283,
    group_key == "treated__pre"  ~ 116,
    group_key == "treated__NA"   ~ 672,
    TRUE ~ n  # fallback: keep all
  ))

# Step 4: Downsample
set.seed(42)

sampled_cells <- meta %>%
  left_join(target_per_group %>% select(group_key, target_n), by = "group_key") %>%
  group_by(group_key) %>%
  group_modify(~ slice_sample(.x, n = min(.x$target_n[1], nrow(.x)))) %>%
  ungroup()

# Step 5: Subset SCE
sce_downsampled <- sce[, sce$cell_id %in% sampled_cells$cell_id]

# Verify
as.data.frame(colData(sce_downsampled)) %>%
  count(treatment_status, tarla)





ctcs <- sce_downsampled


ctcs


colData(ctcs) %>% 
  as.data.frame() %>% 
  count(treatment_status)

colData(ctcs) %>% 
  as.data.frame() %>% 
  count(tarla)

colData(ctcs) %>% 
  as.data.frame() %>% 
  count(treatment_status,tarla)

ctcs$subtype <- NULL
ctcs$patient_id <- paste0("MDA-",ctcs$patient_id)
ctcs$collection_id <- paste0("MDA-",ctcs$collection_id)
################################################################################
# Create heatmap
################################################################################

# Select expression data
y <- assay(ctcs, "exprs")

#Create tidy dataframe for each sample
df <- data.frame(t(y), colData(ctcs), check.names = FALSE)
value <- ifelse("exprs" == "exprs", "expression", "exprs")
gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(ctcs)))

# Create heatmap of protein expression for each cell
heatmap <- gg_df %>% 
  select(cell_id,antigen,expression) %>% 
  pivot_wider(names_from = antigen, values_from = expression) %>% 
  column_to_rownames("cell_id")

# Standardize expression within each protein
heatmap_scaled <- scale(heatmap)

# Subset to only SCLC subtype TFs 
heatmap_tf_scaled <- heatmap_scaled[,colnames(heatmap_scaled) %in% c("POU2F3","NeuroD1","ASCL1")]
# heatmap_tf_scaled <- heatmap_scaled[,colnames(heatmap_scaled) %in% c("POU2F3","NEUROD1","ASCL1")]

#Set up metadata table to create annotations
heatmap_metadata <- data.frame(colData(ctcs)) %>% 
  dplyr::select(cell_id,collection_id,sample_id,patient_id,condition,sample_num, treatment_status,experiment_id) %>% 
  select(-c(sample_id)) %>% 
  distinct()

all_samples_heatmap <- t(heatmap_tf_scaled)
naive_heatmap <- all_samples_heatmap[,colnames(all_samples_heatmap) %in% ctcs[,ctcs$treatment_status == "naive"]$cell_id]
treated_heatmap <- all_samples_heatmap[,colnames(all_samples_heatmap) %in% ctcs[,ctcs$treatment_status == "treated"]$cell_id]

#############################################################################
# Create heatmap with all samples
#############################################################################
# col_fun = colorRamp2(c(-2, 0, 2), c("royalblue4","lightgray", "firebrick4"))
col_fun = colorRamp2(c(-2, -1, 0, 1, 2), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))


# Create collection ID annotation
colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(heatmap_metadata$collection_id)))
names(colors_to_use) <- unique(heatmap_metadata$collection_id)
sample_anno <- HeatmapAnnotation("Sample ID" = heatmap_metadata$collection_id, 
                                 col = list("Sample ID"= colors_to_use),
                                 show_annotation_name = T,
                                 annotation_legend_param = list(ncol=3))

# Create patient ID annotation
colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(heatmap_metadata$patient_id)))
names(colors_to_use) <- unique(heatmap_metadata$patient_id)
patient_anno <- HeatmapAnnotation("Patient ID" = heatmap_metadata$patient_id, 
                                  col = list("Patient ID"= colors_to_use),
                                  show_annotation_name = T,
                                  annotation_legend_param = list(ncol=2))


num_subclusters <- 4

ht <- Heatmap(all_samples_heatmap, column_km = num_subclusters, top_annotation = sample_anno, name="Expression",
              cluster_columns = T, cluster_rows = F, show_column_names=F,col = col_fun,
              row_dend_reorder = F, column_title = c("SCLC-A", "SCLC-P","SCLC-Mes","SCLC-N"),
              row_names_gp = gpar(fontsize=20),column_title_gp = gpar(fontsize=20),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 18), 
                labels_gp = gpar(fontsize = 14),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))

all_samples_ht <- draw(ht)



#############################################################################
# Assign subtype to each cell based on kmeans clustering
#############################################################################
# Get column row from heatmap
clusters <- column_order(all_samples_ht)

# Get mean TF value for each cluster
mean_vals <- matrix(NA,nrow=4,ncol=3)
colnames(mean_vals) <- c("NeuroD1","POU2F3","ASCL1")
for(i in 1:4){
  mean_vals[i,]<- rowMeans(all_samples_heatmap[,clusters[[i]]])
}

# Assign subtype to cluster with max mean value of TF
cluster_assignments <- c()
for(curr_marker in c("NeuroD1","POU2F3","ASCL1")){
  cluster_assignments[curr_marker] <- which(mean_vals[,curr_marker]==max(mean_vals[,curr_marker]))
}
names(cluster_assignments) <- sapply(names(cluster_assignments), function(x) substr(x, 1, 1))

# assign Mes to remaining unassigned cluster
cluster_assignments["Mes"] <- which(!c(1:4) %in% cluster_assignments)
cluster_assignments <- sort(cluster_assignments)

# Rename clusters
# names(clusters) <- c("P","Mes","A","N")
names(clusters) <- names(cluster_assignments)
# Rename clusters
# names(clusters) <- c("A","P","Mes","N")
# names(clusters) <- c("P","Mes","A","N")

# Create dataframe of cell IDs and associated subtypes
subtypes_df <- list()
for(curr_subtype in names(clusters)){
  subtypes_df <- append(subtypes_df, list(cbind(colnames(all_samples_heatmap[,clusters[[curr_subtype]]]),curr_subtype)))
}
subtypes_df <- do.call(rbind,subtypes_df)
colnames(subtypes_df) <- c("cell_id","subtype")

# Add original order of cell in colData, then merge based on cell ID. Finally rearragne to orignal order
colData(ctcs)$original_order  <- 1:nrow(colData(ctcs))
subtype_order <- merge(colData(ctcs), subtypes_df, by="cell_id")
subtype_order <- subtype_order[order(subtype_order$original_order), ]

colData(ctcs)$subtype
# Check that cell order is back to orginal order
all(subtype_order$cell_id == colData(ctcs)$cell_id)

# Add subtypes to colData
colData(ctcs)$subtype <- subtype_order$subtype


################################################################################
# Create protein x subtype heatmap 
################################################################################
markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist", "SLUG", "PD-L1", "p-YAP", "CD44", "CD24")

# markers_to_use <- cleanup_marker_names(markers_to_use)

scaled_heatmap <- create_expression_heatmap(ctcs, "subtype", markers_to_use,"", scale = T)


col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

ht <- Heatmap(t(scaled_heatmap),column_names_rot = 0,col = col_fun,show_heatmap_legend = F,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 16),column_names_gp = gpar(fontsize = 20),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 15), 
                labels_gp = gpar(fontsize = 14),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))

ht
