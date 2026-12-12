################################################################################
# This script creates boxplots for expression of seleceted proteins in the 
# 4 subtypes
################################################################################
source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################
# Read in data
################################################################################
ctcs <- readRDS(glue("{dataDirectory}/cytof_objects/ctcs_with_subtype.rds"))

################################################################################
# Create boxplots for SCLC TFs in each subtype
################################################################################
markers_to_use <- c("NeuroD1","ASCL1","POU2F3","p-Rb")

p1 <- create_marker_boxplots(ctcs,markers_to_use,"subtype")

p1 <- p1+
  rremove("legend")+
  labs(x="Subtype",
       y="Expression")+
  scale_fill_manual(
    values = c("A" = "#dd4b33","N" = "#F1FAEE","P"= "#A8DADC", "Mes" = "#457B9D"))

################################################################################
# Create boxplots for selected proteins in each subtype
################################################################################
markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist", "SLUG", "PD-L1", "p-YAP", "CD44", "CD24")

p2 <- create_marker_boxplots(ctcs,markers_to_use,"subtype")

p2 <- p2+
  rremove("legend")+
  labs(x="Subtype",
       y="Expression")+
  scale_fill_manual(
    values = c("A" = "#dd4b33","N" = "#F1FAEE","P"= "#A8DADC", "Mes" = "#457B9D"))


################################################################################
# Save figures
################################################################################
pdf(glue("{plotDirectory}/sclc_ctcs_subtype_tf_expression_boxplot.pdf"), width=8,height=8)
print(p1)
dev.off()

pdf(glue("{plotDirectory}/sclc_ctcs_subtype_expression_boxplot.pdf"), width=10,height=10)
print(p2)
dev.off()

 