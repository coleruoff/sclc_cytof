################################################################################
# This script plots a heatmap of the SCLC subtype TFs expression. Then assigns each cell
# to a heatmap based on the expression of the TFs.
################################################################################
source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# Read in CyTOF data with cluster assignments
################################################################################

sce <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_sclc_samples_with_clusters.rds")

#Subset to clusters with known CD16+ marker profiles
ctcs <- sce[,sce$cluster1 %in% c(8)]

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
heatmap_tf_scaled <- heatmap_scaled[,colnames(heatmap_scaled) %in% c("POU2F3","NEUROD1","ASCL1")]

#Set up metadata table to create annotations
heatmap_metadata <- data.frame(colData(ctcs)) %>% 
  dplyr::select(cell_id,collection_id,sample_id,patient_id,condition,sample_num, treatment_status,experiment_id) %>% 
  select(-c(sample_id)) %>% 
  distinct()

all_samples_heatmap <- t(heatmap_tf_scaled)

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

# Create experiment ID annotation
# colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(heatmap_metadata$experiment_id)))
# names(colors_to_use) <- unique(heatmap_metadata$experiment_id)
# experiment_anno <- HeatmapAnnotation("Experiment ID" = heatmap_metadata$experiment_id, 
#                                  col = list("Experiment ID"= colors_to_use),
#                                  show_annotation_name = T,
#                                  annotation_legend_param = list(ncol=3))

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
set.seed(42)
ht <- Heatmap(all_samples_heatmap, column_km = num_subclusters, top_annotation = sample_anno, name="Expression",
              cluster_columns = T, cluster_rows = F, show_column_names=F,col = col_fun,
              row_dend_reorder = F,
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

cluster_means <- list()
for(curr_cluster in names(clusters)){
  
  cluster_means[[curr_cluster]] <- rowMeans(all_samples_heatmap[,clusters[[curr_cluster]]])
  
}

tf_mat <- do.call(rbind,cluster_means)

cluster_labels <- c("N", "P", "A")[max.col(tf_mat, ties.method = "first")]

cluster_labels[which.min(apply(tf_mat, 1, max))] <- "Mes"

# Rename clusters
names(clusters) <- cluster_labels

#############################################################################
# Replot with updated subtype labels subtype to each cell based on kmeans clustering
#############################################################################
set.seed(42)
ht <- Heatmap(all_samples_heatmap, column_km = num_subclusters, top_annotation = sample_anno, name="Expression",
              cluster_columns = T, cluster_rows = F, show_column_names=F,col = col_fun,
              row_dend_reorder = F, column_title = paste0("SCLC-",names(clusters)),
              row_names_gp = gpar(fontsize=20),column_title_gp = gpar(fontsize=20),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 18), 
                labels_gp = gpar(fontsize = 14),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))

all_samples_ht <- draw(ht)

#############################################################################
# Save figures
#############################################################################
# ALL SAMPLES
pdf("figures/immune_analysis/immune_runs_sclc_ctcs_subtype_heatmap.pdf", width=20,height=10)
print(all_samples_ht)
dev.off()

#############################################################################
# Create dataframe of cell IDs and associated subtypes
#############################################################################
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

# Check that cell order is back to orginal order
all(subtype_order$cell_id == colData(ctcs)$cell_id)

# Add subtypes to colData
colData(ctcs)$subtype <- subtype_order$subtype


# Save data with subtype assignments
# saveRDS(ctcs, "data/cytof_objects/immune_runs/immune_runs_sclc_ctcs_with_subtype.rds")
#############################################################################

#############################################################################

set.seed(42)
################################################################################
# Read in data
################################################################################
# ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")
ctcs <- readRDS("data/cytof_objects/immune_runs/immune_runs_sclc_ctcs_with_subtype.rds")

################################################################################
# Create protein x subtype heatmap 
################################################################################
################################################################################
# Get state markers
################################################################################
cytof_panel <- read.csv("data/cytof_panel_tables/sclc_immune_panel.csv")

state_markers <- cytof_panel %>% 
  filter(marker_class=="state") %>% 
  pull(antigen)

markers_to_use <- state_markers


markers_to_use <- c(c("ASCL1","POU2F3","NeuroD1"),setdiff(markers_to_use,c("ASCL1","POU2F3","NeuroD1")))


markers_to_use <- c("ASCL1","NEUROD1","POU2F3","PDL1","TWIST1","DLL3","VIMENTIN","CD44","ECAD","MUC1","CD24")
markers_to_use <- cleanup_marker_names(markers_to_use)

markers_to_use <- intersect(markers_to_use,rownames(ctcs))

scaled_heatmap <- create_expression_heatmap(ctcs, "subtype", markers_to_use,"", scale = T)


col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

ht <- Heatmap(t(scaled_heatmap),column_names_rot = 0,col = col_fun,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 16),column_names_gp = gpar(fontsize = 20),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 15), 
                labels_gp = gpar(fontsize = 14),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))

################################################################################
# Save figure
################################################################################
# pdf("figures/immune_runs_ctcs_subtype_expression_heatmap.pdf", width=20,height=10)
print(ht)
