source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/immune_runs_sclc_only"
plotDirectory <- "figures/analysis_figures/immune_runs_sclc_only"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

################################################################################

sce <- readRDS(glue("{dataDirectory}/cytof_objects/immune_sclc_samples_with_clusters.rds"))

cd16_cutoff <- 3.488845

sce$group <- ifelse(assay(sce, "exprs")["CD16", ] > cd16_cutoff, "cd16_pos", "cd16_neg")

plot_df <- colData(sce) %>% 
  as.data.frame() %>% 
  filter(cluster1 %in% c(2,3,6)) %>%
  count(cluster1,collection_id,group) %>% 
  group_by(cluster1,group) %>% 
  mutate(freq=(n/sum(n))*100)

plot_df$cluster1 <- paste0("Cluster ",plot_df$cluster1)

immune_runs_samples <- as.character(unique(plot_df$collection_id))

plot_df$collection_id <- factor(plot_df$collection_id, levels=unique(plot_df$collection_id))

ggplot(plot_df)+
  geom_col(aes(x=collection_id,y=freq,fill = collection_id))+
  geom_text(aes(x=collection_id,label=n,y=freq+2))+
  facet_grid(cluster1~group,scales="free")+
  labs(x="",
       y="Proportion (%)")+
  guides(fill="none")+
  theme_classic()+
  theme(axis.text.x=element_text(angle=45,hjust=1),
        strip.text = element_text(size=16))

################################################################################
# Get long df of cell expression
################################################################################

y <- assay(sce, "exprs")

df <- data.frame(t(y), colData(sce), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(sce)))

################################################################################
# Cluster 6 expression
################################################################################
cluster6_expr_mat <- sce@assays@data$exprs[,sce$cluster1=="6"]

rownames(cluster6_expr_mat)

markers_to_use <- c("ASCL1", "NEUROD1", "POU2F3", "ECAD", "MUC1", "VIMENTIN", "PYAP1", "KI67", "SSTR2", "HLADR", "TIGIT", "IDO1",
                  "DLL3", "PDL1", "CD8A", "CD14", "CD44", "CD38", "CD24", "CD3", "CD4", "CD11B", "CD33", "CD16", "TWIST1","SLFN11")


tf_markers <- cleanup_marker_names(c("NeuroD1","ASCL1", "POU2F3"))

sclc_markers <- cleanup_marker_names(c("MUC-1", "DLL3", "SSTR2","Twist-1","p-YAP1","Vimentin","EpCAM","CD24","CD38","SLFN11"))

immune_markers <- cleanup_marker_names(c("CD3","CD4","CD8a","CD33","CD14", "CD11b", "CD16", "CD44", "HLA-DR","TIGIT","IDO1","CD56"))


plot_df <- gg_df %>% 
  filter(cluster1 == 6 & antigen %in% markers_to_use) %>% 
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
# Cluster 2,3,6 expression
################################################################################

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

ggplot(plot_df)+
  geom_boxplot(aes(x=antigen,y=expression,fill=median_expr),outlier.size=.1)+
  theme_classic()+
  facet_wrap(~cluster1,nrow=3)+
  labs(x="",
       y="Expression",
       fill="   Median\nExpression")+
  scale_fill_gradient2(low="blue",mid="lightyellow",high="firebrick2")+
  theme(axis.text.x=element_text(angle=45,hjust=1),
        strip.text = element_text(size=16))






