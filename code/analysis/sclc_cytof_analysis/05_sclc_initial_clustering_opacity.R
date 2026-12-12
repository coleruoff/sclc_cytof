################################################################################
# This script reads in UMAP coordinate data then plot UMAP with reduced opacity
# of the non cancer-enriched clusters.
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
df <- readRDS(glue("{dataDirectory}/all_samples_umap_data.rds"))

cancer_enriched_clusters <- readRDS(glue("{dataDirectory}/sclc_cancer_enriched_clusters.rds"))

# plot with non-cancer_enricheds being translucent
df$cancer_enriched <- ifelse(df$cluster1 %in% cancer_enriched_clusters, "cancer_enriched", "non-cancer_enriched")

cluster_colors <- readRDS(glue("{dataDirectory}/cluster_colors.rds"))

p1 <- ggplot(df)+
  geom_point(aes(x=x, y=y, color=cluster1,alpha=cancer_enriched),size=.01)+
  xlab("UMAP 1")+
  ylab("UMAP 2")+
  labs(color = "Clusters")+
  # scale_color_manual(name = "Clusters",values=cluster_colors)+
  guides(color = guide_legend(override.aes = list(size=5)))+
  scale_alpha_manual(values = c("cancer_enriched" = 1, "non-cancer_enriched" = 0.05))+
  theme_classic() +
  guides(alpha = "none")+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=14), 
        strip.background = element_blank(),
        axis.text = element_text(color = "black", size=12),
        axis.title = element_text(size=12),
        legend.text = element_text(size=10),
        legend.title = element_text(size=12))  


facet_names <- c('normal'="Normal",'cancer'="Cancer")
# p2 <- ggplot(df)+
#   geom_point(aes(x=x, y=y, color=cluster1,alpha=cancer_enriched),size=.01)+
#   facet_wrap(~condition,labeller=as_labeller(facet_names))+
#   xlab("UMAP 1")+
#   ylab("UMAP 2")+
#   labs(color = "Clusters")+
#   # scale_color_manual(name = "Clusters",values=cluster_colors)+
#   guides(color = guide_legend(override.aes = list(size=5)))+
#   scale_alpha_manual(values = c("cancer_enriched" = 1, "non-cancer_enriched" = 0.05))+
#   theme_classic() +
#   guides(alpha = "none")+
#   theme(panel.grid.minor = element_blank(), 
#         strip.text = element_text(face = "bold", size=14), 
#         strip.background = element_blank(),
#         axis.text = element_text(color = "black", size=12),
#         axis.title = element_text(size=12),
#         legend.text = element_text(size=10),
#         legend.title = element_text(size=12))   


p2 <- ggplot(df)+
  geom_point(aes(x=x, y=y, color=cluster1,alpha=cancer_enriched),size=.1,shape=16)+
  facet_wrap(~condition,labeller=as_labeller(facet_names))+
  xlab("UMAP 1")+
  ylab("UMAP 2")+
  labs(color = "Clusters")+
  scale_color_manual(name = "Clusters",values=cluster_colors)+
  # scale_fill_manual(name = "Clusters",values=cluster_colors)+
  guides(color = guide_legend(override.aes = list(size=5)))+
  scale_alpha_manual(values = c("cancer_enriched" = 1, "non-cancer_enriched" = 0.05))+
  theme_classic() +
  guides(alpha = "none",
         color = guide_legend(
           override.aes = list(size = 2,alpha=1)
         ))+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=8), 
        strip.background = element_blank(),
        axis.text = element_text(color = "black", size=6),
        axis.title = element_text(size=6),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size=6),
        legend.title = element_text(size=8),
        legend.key.width = grid::unit(1, "mm"),
        legend.key.height = grid::unit(3, "mm"))

pdf(glue("{plotDirectory}/all_samples_cluster_opacity.pdf"), width=12,height=10)
print(p1)
dev.off()


# pdf("figures/sclc_analysis/all_samples_normal_vs_cancer_cluster_opacity.pdf", width=14,height=10)
# print(p2)
# dev.off()

pdf_mm(glue("{plotDirectory}/all_samples_normal_vs_cancer_cluster_opacity.pdf"), width=110,height=60)
print(p2)
dev.off()
