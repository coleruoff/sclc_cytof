cancer_enriched <- readRDS("data/processed_data/sclc_analysis/cytof_objects/cancer_enriched_with_clusters.rds")

#Subset to clusters with known CTC marker profiles
ctcs <- cancer_enriched[,cancer_enriched$cluster2 %in% c(2,4,5,6,7,8)]



colData(cancer_enriched)$is_ctc <- ifelse(cancer_enriched$cluster2 %in% c(2,4,5,6,7,8), "CTCs","Non-CTCs")


y <- assay(cancer_enriched, "exprs")

df <- data.frame(t(y), colData(cancer_enriched), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(cancer_enriched)))

################################################################################
markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam", "E-Cad", "MUC-1", "Vimentin", "PD-L1", "CD24")

plot_df <- gg_df %>%
  dplyr::filter(antigen %in% markers_to_use)

plot_df$antigen <- factor(plot_df$antigen, levels = markers_to_use)


plot_df$is_ctc <- factor(plot_df$is_ctc, levels=c("CTCs","Non-CTCs"))


stat.test <- plot_df %>% 
  group_by(antigen) %>% 
  wilcox_test(formula = expression~is_ctc) %>% 
  adjust_pvalue(method = "BH") %>% 
  add_significance() %>% 
  add_xy_position(x="is_ctc")


p <- ggviolin(plot_df, x="is_ctc" ,y="expression", fill="is_ctc", outlier.shape = NA,outlier.size = 0,size = 0.3,draw_quantiles = .5)+
  facet_wrap(~antigen,nrow=2,scales = "free")+
  scale_fill_manual(values = c("CTCs" = "#c27658","Non-CTCs" = "#54aa9f"))+
  stat_pvalue_manual(stat.test,label = "{p.adj.signif}")+
  labs(y="Expression",
       x="",
       fill="")+
  theme(strip.text = element_text(size=8),
        legend.text = element_text(size=6),
        legend.margin = margin(t = 5, b = -10) ,
        axis.text = element_text(size=6),
        axis.title = element_text(size=6),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.key.width = grid::unit(6, "mm"),
        legend.key.height = grid::unit(6, "mm"),
        strip.background = element_blank())

p



