source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_all_samples"
plotDirectory <- "figures/analysis_figures/immune_runs_all_samples"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
df <- readRDS(glue("{dataDirectory}/all_samples_umap_data.rds"))

cancer_enriched_clusters <- c(7)

# plot with non-cancer_enricheds being translucent
df$cancer_enriched <- ifelse(df$cluster1 %in% cancer_enriched_clusters, "cancer_enriched", "non-cancer_enriched")

cluster_colors <- readRDS(glue("{dataDirectory}/cluster_colors.rds"))

# "#A1887F" "#FFB74D" "#81C784" "#BA68C8" "#FFF176" "#F48FB1" "#E57373" "#64B5F6" "#4DB6AC" "#7986CB" "#90A4AE" "#D4A373" "#4DB6AC"

p1 <- ggplot(df)+
  # geom_point(data=subset(df, cancer_enriched=="cancer_enriched"), aes(x=x, y=y,  color=cluster1, alpha=cancer_enriched,size=cancer_enriched),stroke=.1)+
  # geom_point(data=subset(df, cancer_enriched!="cancer_enriched"), aes(x=x, y=y, color=cluster1, alpha=cancer_enriched,size=cancer_enriched))+
  geom_point(aes(x=x, y=y, color=cluster1, alpha=cancer_enriched,size=cancer_enriched))+
  xlab("UMAP 1")+
  ylab("UMAP 2")+
  labs(color = "Clusters")+
  scale_fill_manual(name = "Clusters",values=cluster_colors)+
  scale_color_manual(name = "Clusters",values=cluster_colors)+
  guides(color = guide_legend(override.aes = list(size=5)))+
  scale_alpha_manual(values = c("cancer_enriched" = 1, "non-cancer_enriched" = 0.2))+
  scale_size_manual(values = c("cancer_enriched" = 2, "non-cancer_enriched" = .5))+
  theme_classic() +
  guides(alpha = "none",
         size="none")+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=14), 
        strip.background = element_blank(),
        axis.text = element_text(color = "black", size=12),
        axis.title = element_text(size=12),
        legend.text = element_text(size=10),
        legend.title = element_text(size=12))  

p1
facet_names <- c('normal'="Normal",'cancer'="Cancer")
p2 <- ggplot(df)+
  geom_point(aes(x=x, y=y, color=new_clusters,alpha=cancer_enriched),size=.01)+
  facet_wrap(~condition,labeller=as_labeller(facet_names))+
  xlab("UMAP 1")+
  ylab("UMAP 2")+
  labs(color = "Clusters")+
  # scale_color_manual(name = "Clusters",values=cluster_colors)+
  guides(color = guide_legend(override.aes = list(size=5)))+
  scale_alpha_manual(values = c("cancer_enriched" = 1, "non-cancer_enriched" = 0.2))+
  theme_classic() +
  guides(alpha = "none")+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=14), 
        strip.background = element_blank(),
        axis.text = element_text(color = "black", size=12),
        axis.title = element_text(size=12),
        legend.text = element_text(size=10),
        legend.title = element_text(size=12))   

pdf(glue("{plotDirectory}/all_samples_cluster_opacity.pdf"), width=12,height=10)
print(p1)
dev.off()

tiff(glue("{plotDirectory}/all_samples_cluster_opacity.tiff"), width=12,height=10, units = "in",res=600)
print(p1)
dev.off()


