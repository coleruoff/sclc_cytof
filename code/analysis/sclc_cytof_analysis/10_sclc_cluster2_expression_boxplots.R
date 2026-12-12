################################################################################
# This script generates boxplots for selected proteins displaying the 
# distribution of expression across all cells in the given comparison groups
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in data
################################################################################
cancer_enriched <- readRDS(glue("{dataDirectory}/cytof_objects/cancer_enriched_with_clusters.rds"))

################################################################################
# Plot boxplots for SCLC TFs expression from clusters
################################################################################
markers_to_use <- c("NeuroD1","ASCL1","POU2F3")

cancer_enriched$ctc <- ifelse(cancer_enriched$cluster2 %in% c(1,3),"Non-CTCs", "CTCs")

p1 <- create_marker_boxplots(cancer_enriched,markers_to_use,"cluster2",fill = "ctc", nrow_to_use=1)

p1 <- p1+
  labs(y="Expression",
       x="",
       fill="")+
  scale_fill_manual(
    values = c("CTCs" = "#f46d43","Non-CTCs" = "#74add1"))+
  rremove("legend")

################################################################################
# Plot boxplots for selected proteins expression from clusters
################################################################################
# markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist", "SLUG", "PD-L1", "p-YAP", "CD44", "CD24")
markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "MUC-1", "Vimentin", "PD-L1", "CD24")


cancer_enriched$cluster2 <- factor(paste0("s",cancer_enriched$cluster2),levels = paste0("s",levels(cancer_enriched$cluster2)))

p2 <- create_marker_boxplots(cancer_enriched,markers_to_use,"cluster2",fill="ctc", nrow_to_use=2)

p2 <- p2+
  labs(y="Expression",
       x="",
       fill="")+
  scale_fill_manual(
    # values = c("CTCs" = "#f46d43","Non-CTCs" = "#74add1"))+
  values = c("CTCs" = "#c27658","Non-CTCs" = "#54aa9f"))+
  # rremove("legend")+
  theme(strip.text = element_text(size=8),
        legend.text = element_text(size=6),
        legend.margin = margin(t = 5, b = -10) ,
        axis.text = element_text(size=6),
        axis.title = element_text(size=6),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.key.width = grid::unit(6, "mm"),
        legend.key.height = grid::unit(6, "mm"))
  

p2

################################################################################
# Save figures
################################################################################
pdf(glue("{plotDirectory}/cancer_enriched_cluster_tf_expression_boxplot.pdf"), width=8,height=8)
print(p1)
dev.off()

pdf_mm(glue("{plotDirectory}/cancer_enriched_cluster_expression_boxplot.pdf"), width=135,height=90)
print(p2)
dev.off()

