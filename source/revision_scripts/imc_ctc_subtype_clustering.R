#Get fcs file names of current experiment
curr_files <- list.files(glue("data/cytof_raw_data/experiment_570378/"), pattern = "\\.fcs$", full.names = T)

curr_files <- curr_files[!grepl("Spiked",curr_files)]

curr_flowSet <- read.flowSet(curr_files, transformation = FALSE, truncate_max_range = FALSE)

imc_ctcs <- prepData(curr_flowSet)

imc_ctcs@colData$sample_id <- unname(sapply(as.character(imc_ctcs@colData$sample_id), function(x) strsplit(x,"_")[[1]][1]))

imc_ctcs@colData$cell_id <- paste0("imc_cell_", 1:ncol(imc_ctcs))

################################################################################
# This script plots a heatmap of the SCLC subtype TFs expression. Then assigns each cell
# to a heatmap based on the expression of the TFs.
################################################################################
source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# Read in CyTOF data with cluster assignments
################################################################################
cancer_enriched <- readRDS("data/cytof_objects/cancer_enriched_with_clusters.rds")

#Subset to clusters with known CTC marker profiles
ctcs <- cancer_enriched[,cancer_enriched$new_clusters %in% c(2,4,5,6,7,8)] # preprint clusters


imc_ctcs 

dim(ctcs)
# ctcs <- cancer_enriched[,cancer_enriched$new_clusters %in% c(2,3,6,9,10)]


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

preprint_mat <- heatmap[,c("POU2F3","NeuroD1","ASCL1")]

# Select expression data
y <- assay(imc_ctcs, "exprs")

#Create tidy dataframe for each sample
df <- data.frame(t(y), colData(imc_ctcs), check.names = FALSE)
value <- ifelse("exprs" == "exprs", "expression", "exprs")
gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(imc_ctcs)))

# Create heatmap of protein expression for each cell
imc_heatmap <- gg_df %>% 
  select(cell_id,antigen,expression) %>% 
  pivot_wider(names_from = antigen, values_from = expression) %>% 
  column_to_rownames("cell_id")


imc_mat <- imc_heatmap[,c("POU2F3","NeuroD1","ASCL1")]



rownames(imc_mat) 
dim(preprint_mat)
dim(imc_mat)

heatmap <- rbind(preprint_mat,imc_mat)

heatmap_scaled <- rbind(scale(preprint_mat),scale(imc_mat))

# Standardize expression within each protein
heatmap_scaled <- rbind(scale(preprint_mat),scale(imc_mat))
# heatmap_scaled <- scale(heatmap)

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

# Create patient ID annotation
colors_to_use <- colorRampPalette(brewer.pal(12,"Paired"))(length(unique(heatmap_metadata$patient_id)))
names(colors_to_use) <- unique(heatmap_metadata$patient_id)
patient_anno <- HeatmapAnnotation("Patient ID" = heatmap_metadata$patient_id, 
                                  col = list("Patient ID"= colors_to_use),
                                  show_annotation_name = T,
                                  annotation_legend_param = list(ncol=2))

num_subclusters <- 4

ht <- Heatmap(all_samples_heatmap,column_km = num_subclusters)

all_samples_ht <- draw(ht)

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





imc_subtypes <- as.data.frame(subtypes_df) %>% 
  filter(grepl("imc", cell_id))




plot_df <- imc_ctcs@colData %>% 
  as.data.frame() %>% 
  left_join(.,imc_subtypes,by="cell_id") %>% 
  count(sample_id,subtype) %>% 
  group_by(sample_id) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq=n/total)





plot_df$subtype <- factor(plot_df$subtype,levels=c("A","N","P","Mes"))

ggplot(plot_df)+
  geom_col(aes(x=sample_id,y=freq,fill=subtype))+
  scale_fill_manual(values=subtype_colors)+
  theme_classic()


