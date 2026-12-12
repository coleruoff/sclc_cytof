source("code/scripts/cytof_functions.R")

dataDirectory <- "data/processed_data/analysis_data/sclc_cytof_analysis"
plotDirectory <- "figures/analysis_figures/sclc_cytof_analysis/for_bing"

dir.create(dataDirectory, recursive = T)
dir.create(plotDirectory, recursive = T)

####################################################################################
# CONFIG
####################################################################################

subtype_colors <- c("A"="#DD4B33", "N"="#F1FAEE", "P"="#A8DADC", "I"="#457B9D")

ctcs <- readRDS(glue("{dataDirectory}/cytof_objects/ctcs_with_subtype.rds"))

# samples_to_use <- c("MDA-SC454-1","MDA-SC454-7","MDA-SC501-4","MDA-SC501-6","MDA-SC467-5","MDA-SC487-6","MDA-SC524-1")
samples_to_use <- c("MDA-SC501-4","MDA-SC501-6","MDA-SC487-6","MDA-SC524-1")

# markers_to_use <- readRDS(glue("{dataDirectory}/state_markers.rds"))
markers_to_use <- c("ASCL1","NeuroD1","DLL3","POU2F3","p-YAP","CD44","Vimentin")

####################################################################################
# Create heatmap
####################################################################################
# heatmap_mat <- create_expression_heatmap(ctcs[,colData(ctcs)$collection_id %in% samples_to_use],markers = markers_to_use,group = "collection_id")
heatmap_mat <- create_expression_heatmap(ctcs,markers = markers_to_use,group = "collection_id")

col_fun = colorRamp2(c(-3, -1, 0, 1, 3), 
                     c("#313695",  # deep blue
                       "#74add1",  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))

heatmap_mat <- heatmap_mat[samples_to_use,]
heatmap_mat <- heatmap_mat[,markers_to_use]

ht <- Heatmap(t(heatmap_mat),
              # column_names_rot = 0,
              col = col_fun,
              cluster_columns = F, cluster_rows=F, column_title = "",column_names_centered = T,
              row_names_gp = gpar(fontsize = 10),column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "   Scaled\nExpression",      
                title_gp = gpar(fontsize = 8), 
                labels_gp = gpar(fontsize = 6),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5,"cm")))

ht
pdf(glue("{plotDirectory}/ctc_marker_expression_heatmap.pdf"), width=10,height=6)
draw(ht)
dev.off()

################################################################################
# Plot unscaled median expression
################################################################################
heatmap_mat <- create_expression_heatmap(ctcs[,colData(ctcs)$collection_id %in% samples_to_use],markers = markers_to_use,group = "collection_id",scale = F)

col_fun = colorRamp2(c(0, 1, 3), 
                     c(  # light blue
                       "#f7f7f7",  # white (center, 0)
                       "#f46d43",  # light red
                       "#a50026"))




ht <- Heatmap(t(heatmap_mat),
              column_names_rot = 0,
              col = col_fun,
              cluster_columns = F,
              cluster_rows = F,
              column_title = "",
              column_names_centered = T,
              row_names_gp = gpar(fontsize = 10),
              column_names_gp = gpar(fontsize = 10),
              heatmap_legend_param = list(
                title = "   Median\nExpression",
                title_gp = gpar(fontsize = 8),
                labels_gp = gpar(fontsize = 6),
                legend_height = unit(3, "cm"),
                grid_width = unit(.5, "cm")
              ),
              cell_fun = function(j, i, x, y, width, height, fill) {
                grid.text(sprintf("%.2f", t(heatmap_mat)[i, j]),
                          x, y,
                          gp = gpar(fontsize = 7))
              })


ht
################################################################################
# Plot subtype proportion barplots
####################################################################################
plot_df <- colData(ctcs) %>% 
  as.data.frame() %>% 
  filter(collection_id %in% samples_to_use) %>% 
  count(collection_id,subtype) %>% 
  group_by(collection_id) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq=n/total*100)

plot_df$subtype[plot_df$subtype=="Mes"] <- "I"

plot_df$subtype <- factor(plot_df$subtype, levels=c("A","N","P","I"))

plot_df$collection_id <- factor(plot_df$collection_id, levels=samples_to_use)

subtype_order <- c("A", "N", "P", "I")
n_subtypes    <- length(subtype_order)

run_fisher_equal <- function(sample_id, df, subtype_order) {
  
  sample_counts <- df %>%
    filter(collection_id == sample_id)
  
  total <- sum(sample_counts$n)
  expected_per_subtype <- total / n_subtypes  # e.g. 13/4 = 3.25 each
  
  map_dfr(subtype_order, function(st) {
    
    obs_i   <- sample_counts$n[sample_counts$subtype == st]
    obs_rest <- total - obs_i
    if (length(obs_i) == 0) obs_i <- 0
    
    # Expected under equal proportions
    exp_i    <- expected_per_subtype
    exp_rest <- total - exp_i
    
    tbl <- matrix(c(obs_i,    obs_rest,
                    exp_i,    exp_rest),
                  nrow = 2,
                  dimnames = list(
                    c("observed", "expected"),
                    c("subtype_i", "rest")
                  ))
    
    ft <- fisher.test(tbl)
    
    data.frame(
      collection_id = sample_id,
      subtype       = st,
      n_subtype     = obs_i,
      n_total       = total,
      prop_observed = round(obs_i / max(total, 1), 3),
      prop_expected = round(1 / n_subtypes, 3),
      or            = as.numeric(ft$estimate),
      ci_lower      = ft$conf.int[1],
      ci_upper      = ft$conf.int[2],
      pval          = ft$p.value
    )
  })
}

all_samples <- unfactor(unique(plot_df$collection_id))

# debugonce(run_fisher_equal)

results <- map_dfr(all_samples,
                   ~ run_fisher_equal(.x, plot_df, subtype_order)) %>%
  group_by(subtype) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  mutate(signif = case_when(
    padj < 0.001 ~ "***",
    padj < 0.01  ~ "**",
    padj < 0.05  ~ "*",
    TRUE         ~ "ns"
  )) %>%
  arrange(subtype, padj)

print(results)


plot_df <- inner_join(plot_df,results,by=c("collection_id","subtype")) %>% 
  select(collection_id,subtype,n,freq,signif)


plot_df$collection_id <- factor(plot_df$collection_id, levels=samples_to_use)
ggplot(plot_df, aes(x = collection_id, y = freq, fill = subtype)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.85) +
  geom_text(aes(label = signif),
            position = position_dodge(width = 0.9),
            vjust = -0.4, size = 4, fontface = "bold") +
  scale_fill_manual(values = subtype_colors) +
  labs(x = NULL, y = "Frequency (%)", fill = "Subtype") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10))



p <- ggplot(plot_df, aes(x = collection_id, y = freq, fill = subtype)) +
  geom_col(aes(x=collection_id,y=freq,fill=subtype),position = 'dodge',color="gray20")+
  geom_text(aes(label = signif),
            position = position_dodge(width = 0.9),
            vjust = -0.4, size = 4, fontface = "bold") +
  # geom_text(aes(label = glue("n = {n}")),
  #           position = position_dodge(width = 0.9),
  #           vjust = 1, size = 4, fontface = "bold") +
  scale_fill_manual(values = subtype_colors)+
  theme_classic()+
  labs(x="Sample",
       y="Percentage",
       fill="Subtype")+
  theme(axis.text.x = element_text(size=14, angle=0,hjust=.5,vjust=0),
        axis.text.y = element_text(size=16),
        axis.title = element_text(size=14),
        legend.title = element_text(size=20),
        legend.text = element_text(size=18),
        strip.text = element_text(size=20))

p
pdf(glue("{plotDirectory}/ctc_subtype_barplots.pdf"), width=10,height=6)
print(p)
dev.off()
