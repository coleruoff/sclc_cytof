################################################################################
# This script plots a heatmap of the SCLC subtype TFs expression. Then assigns each cell
# to a heatmap based on the expression of the TFs.
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in CyTOF data with cluster assignments
################################################################################
cancer_enriched <- readRDS(glue("{dataDirectory}/cytof_objects/cancer_enriched_with_clusters.rds"))

#Subset to clusters with known CTC marker profiles
ctcs <- cancer_enriched[,cancer_enriched$cluster2 %in% c(2,4,5,6,7,8)] # preprint clusters

# ctcs <- cancer_enriched[,cancer_enriched$cluster2 %in% c(2,3,6,9,10)]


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

# sample_anno <- HeatmapAnnotation("Sample ID" = heatmap_metadata$collection_id, 
#                                  col = list("Sample ID"= colors_to_use),
#                                  show_annotation_name = T,
#                                  annotation_name_gp = grid::gpar(fontsize = 6),
#                                  annotation_legend_param = list(nrow=6, 
#                                                                 labels_gp = gpar(fontsize=4)))
sample_anno <- HeatmapAnnotation(
  "Sample ID" = heatmap_metadata$collection_id,
  col = list("Sample ID" = colors_to_use),
  simple_anno_size = grid::unit(2, "mm"),
  show_annotation_name = TRUE,
  annotation_name_gp = grid::gpar(fontsize = 4),
  annotation_legend_param = list(
    "Sample ID" = list(
      title = NULL,
      nrow = 8,
      grid_width = grid::unit(2, "mm"),
      grid_height = grid::unit(2, "mm"),
      grid_border = NA,
      labels_gp = grid::gpar(fontsize = 3),
      gap = grid::unit(0, "mm")
    )
  )
)
                                                                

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
              row_names_gp = gpar(fontsize=8),
              column_title_gp = gpar(fontsize=8),
              column_dend_gp = grid::gpar(lwd = 0.1),
              column_dend_height = grid::unit(3, "mm"),
              show_parent_dend_line = FALSE,
              heatmap_legend_param = list(border = FALSE,  
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 8), 
                labels_gp = gpar(fontsize = 6),
                legend_height = unit(1, "cm"),
                grid_width = unit(.3,"cm")))

all_samples_ht <- draw(ht,
                       annotation_legend_side = "bottom",
                       padding = grid::unit(c(1, 1, 1, 1), "mm"))

pdf_mm(glue("{plotDirectory}/all_samples_ctcs_subtype_heatmap.pdf"), width=145,height=70)
print(all_samples_ht)
dev.off()

 # ht <- Heatmap(all_samples_heatmap, column_km = num_subclusters , name="Expression",
#               cluster_columns = T, cluster_rows = F, show_column_names=F,col = col_fun,
#               row_dend_reorder = F, column_title = c("SCLC-A", "SCLC-P","SCLC-Mes","SCLC-N"),
#               row_names_gp = gpar(fontsize=20),column_title_gp = gpar(fontsize=20),
#               heatmap_legend_param = list(
#                 title = "   Scaled\nExpression",      
#                 title_gp = gpar(fontsize = 18), 
#                 labels_gp = gpar(fontsize = 14),
#                 legend_height = unit(3, "cm"),
#                 grid_width = unit(.5,"cm")))




# expression("SCLC-A"^"-"~"P"^"-"~"N"^"-")
#############################################################################
# Create heatmap with naive samples only
#############################################################################
curr_metadata <- heatmap_metadata[heatmap_metadata$cell_id %in% colnames(naive_heatmap),]

# Create collection ID annotation
colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(curr_metadata$collection_id)))
names(colors_to_use) <- unique(curr_metadata$collection_id)
sample_anno <- HeatmapAnnotation("Sample ID" = curr_metadata$collection_id, 
                                 col = list("Sample ID"= colors_to_use),
                                 show_annotation_name = T,
                                 annotation_legend_param = list(ncol=3))

# Create patient ID annotation
colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(curr_metadata$patient_id)))
names(colors_to_use) <- unique(curr_metadata$patient_id)
patient_anno <- HeatmapAnnotation("Patient ID" = curr_metadata$patient_id, 
                                  col = list("Patient ID"= colors_to_use),
                                  show_annotation_name = T,
                                  annotation_legend_param = list(ncol=2))


ht <- Heatmap(naive_heatmap, column_km = num_subclusters, top_annotation = sample_anno, name="Expression",
              cluster_columns = T, cluster_rows = F, show_column_names=F,col = col_fun,
              row_dend_reorder = F, column_title = c("SCLC-N", "SCLC-P","SCLC-Mes","SCLC-A"))

naive_ht <- draw(ht)

#############################################################################
# Create heatmap with treated samples only
#############################################################################
curr_metadata <- heatmap_metadata[heatmap_metadata$cell_id %in% colnames(treated_heatmap),]

# Create collection ID annotation
colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(curr_metadata$collection_id)))
names(colors_to_use) <- unique(curr_metadata$collection_id)
sample_anno <- HeatmapAnnotation("Sample ID" = curr_metadata$collection_id, 
                                 col = list("Sample ID"= colors_to_use),
                                 show_annotation_name = T,
                                 annotation_legend_param = list(ncol=3))

# Create patient ID annotation
colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(curr_metadata$patient_id)))
names(colors_to_use) <- unique(curr_metadata$patient_id)
patient_anno <- HeatmapAnnotation("Patient ID" = curr_metadata$patient_id, 
                                  col = list("Patient ID"= colors_to_use),
                                  show_annotation_name = T,
                                  annotation_legend_param = list(ncol=2))



ht <- Heatmap(treated_heatmap, column_km = num_subclusters, top_annotation = sample_anno, name="Expression",
              cluster_columns = T, cluster_rows = F, show_column_names=F,col = col_fun,
              row_dend_reorder = F, column_title = c("SCLC-A", "SCLC-A","SCLC-Mes","SCLC-N"))

treated_ht <- draw(ht)

#############################################################################
# Save figures
#############################################################################
# ALL SAMPLES
pdf_mm(glue("{plotDirectory}/all_samples_ctcs_subtype_heatmap.pdf"), width=145,height=70)
print(all_samples_ht)
dev.off()

tiff(glue("{plotDirectory}/all_samples_ctcs_subtype_heatmap.tiff"), width=16,height=6, units = "in",res = 600)
print(all_samples_ht)
dev.off()

# tiff("figures/sclc_analysis/all_samples_ctcs_subtype_heatmap.tiff", width=100,height=6,units = "px",res = 600)
# print(all_samples_ht)
# dev.off()

 # NAIVE SAMPLES
# tiff("figures/sclc_analysis/all_samples_ctcs_naive_subtype_heatmap.tiff", width=300,height=100, units = "mm", res=1000)
# print(naive_ht)
# dev.off()
# 
# #TREATED SAMPLES
# tiff("figures/sclc_analysis/all_samples_ctcs_treated_subtype_heatmap.tiff", width=300,height=100, units = "mm", res=1000)
# print(treated_ht)
# dev.off()

#############################################################################
# Assign subtype to each cell based on kmeans clustering
#############################################################################
# Get column row from heatmap
clusters <- column_order(all_samples_ht)

# Rename clusters
names(clusters) <- c("A","P","Mes","N")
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

# Check that cell order is back to orginal order
all(subtype_order$cell_id == colData(ctcs)$cell_id)

# Add subtypes to colData
colData(ctcs)$subtype <- subtype_order$subtype


# Save data with subtype assignments
saveRDS(ctcs, glue("{dataDirectory}/cytof_objects/ctcs_with_subtype.rds"))
