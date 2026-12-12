library(SingleCellExperiment)
library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)

################################################################################
# Read in CTCs and non-CTCs
################################################################################
cancer_enriched <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")

# Subset to clusters with known CTC marker profiles
ctcs <- cancer_enriched[, cancer_enriched$cluster2 %in% c(2, 4, 5, 6, 7, 8)] # preprint clusters

# Non-CTC clusters
non_ctcs <- cancer_enriched[, cancer_enriched$cluster2 %in% c(1, 3)]

################################################################################
# Read in immune runs and subset to the CTC-like immune clusters
################################################################################
immune <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_sclc_samples_with_clusters.rds")

# immune_clusters <- c(4, 5)     # change to c(2, 3, 6) to use those clusters instead
# immune <- immune[, immune$cluster1 %in% immune_clusters]

colData(immune) %>%
  as.data.frame() %>%
  count(collection_id)
################################################################################
# Add group metadata
################################################################################
# CD16+ / CD16- by CD16 cutoff
cd16_cutoff <- 3.488845
immune$group <- ifelse(assay(immune, "exprs")["CD16", ] > cd16_cutoff, "cd16_pos", "cd16_neg")

################################################################################
# Percent of CD16+ and CD16- cells in each sample
################################################################################
cd16_freq_df <- colData(immune) %>%
  as.data.frame() %>%
  mutate(collection_id = gsub("MDA-", "", collection_id)) %>%
  count(collection_id, group) %>%
  complete(collection_id, group = c("cd16_pos", "cd16_neg"), fill = list(n = 0)) %>%   # 0 if a sample has none
  group_by(collection_id) %>%
  mutate(n_immune = sum(n),
         percent   = 100 * n / n_immune) %>%
  ungroup()


top_cd16_samples <- cd16_freq_df %>% 
  filter(group == "cd16_pos") %>% 
  arrange(desc(percent)) %>% 
  head(6) %>% 
  pull(collection_id) %>% 
  as.character()

################################################################################

sce <- readRDS("data/processed_data/sclc_analysis/cytof_objects/sclc_all_samples_object.rds")


plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  count(collection_id) %>% 
  mutate(freq = (n/sum(n))*100) %>% 
  filter(collection_id %in% top_cd16_samples) %>% 
  select(collection_id,freq)


ggplot(plot_df)+
  geom_col(aes(x=collection_id,y=freq))



################################################################################
# Read in data
################################################################################
ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

cluster_colors <- c("#dd4b33", "#F1FAEE", "#A8DADC", "#457B9D")

################################################################################
# Plot subtype proportions for each patient across all samples
################################################################################

data_to_use <- ctcs[,ctcs$collection_id %in% paste0("MDA-",top_cd16_samples)]

#Calculate proportions of each subtype for each sample
plot_df <- as.data.frame(data_to_use@colData) %>% 
  select(patient_id,sample_num,subtype) %>% 
  dplyr::count(patient_id,sample_num,subtype) %>% 
  group_by(patient_id,sample_num) %>% 
  mutate(total = sum(n)) %>% 
  mutate(freq = (n/total)*100) %>% 
  mutate(sample_id = paste0(patient_id,"-",sample_num)) %>% 
  as.data.frame() %>% 
  tidyr::complete(sample_id,subtype,fill=list(n=0)) %>% 
  group_by(sample_id) %>% 
  mutate(count = max(total[which(!is.na(total))])) %>% 
  dplyr::filter(!is.na(patient_id))

#Rearrange subtypes
plot_df$subtype <- factor(plot_df$subtype, levels=c("A","N","P","Mes"))


unique(plot_df$patient_id)

p <- ggplot(plot_df)+
  geom_col(aes(x=sample_id,y=freq,fill=subtype))+
  geom_text(aes(label=total,x=sample_id), y=105,size = 3)+
  ylim(0,105)+
  scale_fill_manual(name = "Subtype",values=cluster_colors)+
  labs(x="Sample",
       y="Percentage",
       fill="Subtype")+
  theme_classic()+
  theme(axis.title = element_text(size=20),
        axis.text = element_text(size=12, color="black"),
        strip.text = element_text(face = "bold", size=12), 
        strip.background = element_blank(),
        legend.title = element_text(size=20),
        legend.text = element_text(size=18))


p


################################################################################
# 
# rownames(data_to_use) <- cleanup_marker_names(rownames(data_to_use))
# 
# tf_markers <- cleanup_marker_names(c("NeuroD1","ASCL1", "MUC-1", "POU2F3",
#                                      "DLL3", "SSTR2","Twist-1","p-YAP1","Vimentin","EpCAM","CD24","CD38","SLFN11"))
# 
# immune_markers <- cleanup_marker_names(c("CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1","CD56"))
# # "PD-L1","CD45","CD56"))
# 
# 
# markers_to_use <- intersect(c(tf_markers, immune_markers), rownames(data_to_use))

markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist", "SLUG", "PD-L1", "p-YAP", "CD44", "CD24")
heatmap_mat <- create_expression_heatmap(data_to_use, markers = markers_to_use,group = "collection_id")

rownames(data_to_use)

col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))


# heatmap_mat <- heatmap_mat[samples_to_use,]


# markers_to_use <- c("ASCL1","NeuroD1","DLL3","POU2F3","p-YAP","CD44","Vimentin")

# heatmap_mat <- heatmap_mat[,markers_to_use]


ht <- Heatmap(t(heatmap_mat),column_names_rot = 0,col = col_fun,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 10),column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 8), 
                labels_gp = gpar(fontsize = 6),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))


# pdf(glue("figures/tarla_paper_ctc_heatmap.pdf"), width=10,height=6)
draw(ht)

