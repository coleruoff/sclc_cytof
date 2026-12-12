
sce <- readRDS("data/processed_data/immune_analysis/cytof_objects/immune_sclc_samples_with_clusters.rds")



# fcs <- CATALYST::sce2fcs(sce, split_by = "cluster1")
# 
# write.flowSet(fcs, outdir = "data/output_fcs_files/immune_runs_sclc_only_cluster1_fcs_files")


################################################################################
# Get long df of cell expression
################################################################################

y <- assay(sce, "exprs")

df <- data.frame(t(y), colData(sce), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(sce)))


################################################################################
markers_to_use <- c("ASCL1", "NEUROD1", "POU2F3", "ECAD", "MUC1", "VIMENTIN", "PYAP1", "KI67", "SSTR2", "HLADR", "TIGIT", "IDO1",
                    "DLL3", "PDL1", "CD8A", "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11B", "CD33", "CD16", "TWIST1","SLFN11")


tf_markers <- cleanup_marker_names(c("NeuroD1","ASCL1", "POU2F3"))

sclc_markers <- cleanup_marker_names(c("MUC-1", "DLL3", "SSTR2","Twist-1","p-YAP1","Vimentin","EpCAM","CD24","CD38","SLFN11"))

immune_markers <- cleanup_marker_names(c("CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1","CD56"))



plot_df <- gg_df %>% 
  filter(cluster1 %in% c(2,3,6) & antigen %in% markers_to_use) %>% 
  mutate(marker_class = ifelse(antigen %in% immune_markers, "Immune",
                               ifelse(antigen %in% tf_markers, "SCLC Subtype", "CTC"))) %>% 
  group_by(antigen,cluster1) %>% 
  mutate(median_expr = median(expression)) %>% 
  ungroup() 

plot_df$cluster1 <- paste0("Cluster ",plot_df$cluster1)



ggplot(plot_df)+
  geom_boxplot(aes(x=antigen,y=expression,fill=median_expr),outlier.size=.1)+
  theme_classic()+
  facet_grid(cluster1~marker_class,scales="free")+
  labs(x="",
       y="Expression",
       fill="   Median\nExpression")+
  scale_fill_gradient2(low="blue",mid="lightyellow",high="firebrick2")+
  theme(axis.text.x=element_text(angle=45,hjust=1),
        strip.text = element_text(size=16))



################################################################################

ldn_data <- read.csv("data/ldn_data/LDN_Expression_Boxplot_Data.csv")

plot_df %>% 
  select(sample_id,cluster1)


ldn_data %>% 
  rename(sample="sample_id")

