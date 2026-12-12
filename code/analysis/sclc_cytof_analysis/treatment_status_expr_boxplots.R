################################################################################
# This script plots violin plots of the expression of all protein markers between
# naive CTCs and CTCs treated with SOC
################################################################################
source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# Read in data
################################################################################
ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

################################################################################
# Create plot dataframe
################################################################################
# markers_to_use <- c("ASCL1", "NeuroD1", "POU2F3", "DLL3", "Alcam","SLUG", "PD-L1", "p-YAP", "CD44", "CD24","E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist")
markers_to_use <- c("DLL3","SLUG", "PD-L1", "p-YAP", "CD44", "CD24","E-Cad", "EpCAM", "MUC-1", "Vimentin", "Twist","Alcam")

y <- assay(ctcs, "exprs")

df <- data.frame(t(y), colData(ctcs), check.names = FALSE)

value <- ifelse("exprs" == "exprs", "expression", "exprs")

gg_df <- melt(df, value.name = "expression", variable.name = "antigen", 
              id.vars = names(colData(ctcs)))

plot_df <- gg_df %>%
  dplyr::filter(antigen %in% markers_to_use)

plot_df$antigen <- factor(plot_df$antigen, levels = markers_to_use)


plot_df$treatment_status <- ifelse(plot_df$treatment_status == "naive","Naive","CTX ± ICI")

plot_df$treatment_status <- ifelse(is.na(plot_df$tarla), plot_df$treatment_status,
                                    ifelse(plot_df$tarla == "pre", plot_df$treatment_status, "Tarla"))

# plot_df$treatment_status <- ifelse(plot_df$treatment_status == "naive", "Naive", "SOC")

plot_df$treatment_status <- factor(plot_df$treatment_status, levels = c("Naive", "CTX ± ICI","Tarla"))

# Remove post-tarla samples
# plot_df <- plot_df %>%
#   filter(tarla != "post" | is.na(tarla))

################################################################################
# Plot violin plots
################################################################################
stat.test <- plot_df %>%
  group_by(antigen) %>%
  wilcox_test(expression ~ treatment_status) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()
stat.test


p <- ggviolin(plot_df, x="treatment_status" ,y="expression", fill="treatment_status", lwd=.1, outlier.size = .1,draw_quantiles =0.5,size=.1)+
  facet_wrap(~antigen,nrow=2)+
  ylim(0,NA)+
  labs(y="Expression",
       x= "")+
  scale_fill_manual(name = "Subtype",values=c("#E63946","#457B9D","#A8DADC"))+
  theme(axis.title = element_text(size=8),
        axis.text.x = element_text(size=6,angle=45,hjust=1,vjust=1),
        axis.text.y = element_text(size=6),
        strip.text = element_text(face = "bold", size=6,margin = margin(t = 0, b = 0, l =0, r = 0)), 
        strip.background = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        plot.margin = margin(t = 0, r = 2, b = -2, l = 2, unit = "mm"))+
  rremove("legend")

p
stat.test <- stat.test %>% add_xy_position(x = "treatment_status")
p <- p + stat_pvalue_manual(stat.test, label = "p.adj.signif",size=2, tip.length = 0,bracket.size = 0.1)

p
################################################################################
# Save figure
################################################################################
pdf_mm(glue("figures/sclc_analysis/treatment_status_expression_violinplot.pdf"), width=220,height=65)
print(p)
dev.off()
