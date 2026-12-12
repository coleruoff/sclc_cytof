preprint_ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

preprint_ctcs$collection_id <- gsub("MDA-","",preprint_ctcs$collection_id)
preprint_ctcs$patient_id <- gsub("MDA-","",preprint_ctcs$patient_id)

immune_ctcs <- readRDS(glue("data/cytof_objects/immune_runs/immune_runs_ctcs_with_subtype.rds"))

rownames(preprint_ctcs) <- cleanup_marker_names(rownames(preprint_ctcs))
rownames(immune_ctcs) <- cleanup_marker_names(rownames(immune_ctcs))

shared_markers <- intersect(rownames(preprint_ctcs),rownames(immune_ctcs))

rowData(preprint_ctcs) <- NULL
rowData(immune_ctcs) <- NULL

colData(preprint_ctcs)$panel <- "panel1"
colData(immune_ctcs)$panel <- "panel2"

common_cols <- intersect(
  colnames(colData(preprint_ctcs)),
  colnames(colData(immune_ctcs))
)

colData(preprint_ctcs) <- colData(preprint_ctcs)[, common_cols]
colData(immune_ctcs) <- colData(immune_ctcs)[, common_cols]

common_cols <- intersect(
  colnames(int_colData(preprint_ctcs)),
  colnames(int_colData(immune_ctcs))
)

int_colData(preprint_ctcs) <- int_colData(preprint_ctcs)[, common_cols]
int_colData(immune_ctcs) <- int_colData(immune_ctcs)[, common_cols]

merged_ctcs <- cbind(preprint_ctcs[shared_markers,],immune_ctcs[shared_markers,])




sce_merged <- merged_ctcs


repeat_samples <- intersect(preprint_ctcs$collection_id,immune_ctcs$collection_id)

plot_df <- sce_merged %>% 
  colData() %>% 
  as.data.frame() %>% 
  filter(collection_id %in% repeat_samples) %>% 
  select(collection_id,patient_id,subtype,panel) %>% 
  count(collection_id,subtype,panel) %>% 
  group_by(collection_id,panel) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq = n/total)



ggplot(plot_df)+
  geom_col(aes(x=panel,y=freq,fill=subtype))+
  geom_text(aes(label=total,y=1.03,x=panel))+
  facet_wrap(~collection_id)

############
repeat_samples <- intersect(preprint_ctcs$patient_id,immune_ctcs$patient_id)

plot_df <- sce_merged %>% 
  colData() %>% 
  as.data.frame() %>% 
  filter(patient_id %in% repeat_samples) %>% 
  select(patient_id,subtype,panel) %>% 
  count(patient_id,subtype,panel) %>% 
  group_by(patient_id,panel) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq = n/total) 
  

ggplot(plot_df)+
  geom_col(aes(x=panel,y=freq,fill=subtype))+
  geom_text(aes(label=total,y=1.03,x=panel))+
  facet_wrap(~patient_id)


plot_df <- sce_merged %>% 
  colData() %>% 
  as.data.frame() %>% 
  filter(collection_id %in% repeat_samples) %>% 
  select(collection_id,collection_id,subtype,panel) %>% 
  count(collection_id,subtype,panel) %>% 
  group_by(collection_id,panel) %>% 
  mutate(total=sum(n)) %>% 
  mutate(freq = n/total) %>% 
  filter(total>10) %>% 
  select(-n) %>% 
  pivot_wider(id_cols=c("collection_id","subtype"),names_from = panel,values_from = freq) %>% 
  filter(!is.na(panel1), !is.na(panel2))




ggplot(plot_df)+
  geom_point(aes(x=panel1,y=panel2,color=collection_id))+
  facet_wrap(~subtype)

stats_df <- plot_df %>%
  group_by(subtype) %>%
  summarise(
    pearson    = cor(panel1, panel2),
    pearson_p  = cor.test(panel1, panel2)$p.value,
    # ccc_value  = ccc(panel1, panel2),
    # ccc_lo     = ccc_bootstrap(panel1, panel2)[1],
    # ccc_hi     = ccc_bootstrap(panel1, panel2)[2],
    n_markers  = n(),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(label = sprintf("Pearson r = %.3f  (%s)\n",
                         pearson, fmt_p(pearson_p),
                         
                         n_markers)) %>%
  ungroup()

print(stats_df)

# ------------------------------------------------------------
# 4. Plot — one panel per subtype with stats annotation
# ------------------------------------------------------------
# Place the annotation in the upper-left of each facet
annot_df <- plot_df %>%
  group_by(subtype) %>%
  summarise(x = min(panel1, na.rm = TRUE),
            y = max(panel2, na.rm = TRUE),
            .groups = "drop") %>%
  left_join(stats_df, by = "subtype")

ggplot(plot_df, aes(x = panel1, y = panel2)) +
  # geom_abline(slope = 1, intercept = 0,
  #             linetype = "dashed", color = "grey60") +
  geom_point(size = 2.5, alpha = 0.85, color = "black") +
  geom_text(data = annot_df,
            aes(x = x, y = y, label = label),
            hjust = 0, vjust = 1, size = 3.5,
            fontface = "bold", lineheight = 0.95) +
  facet_wrap(~ subtype,) +
  theme_bw(base_size = 12) +
  labs(title = "Subtype marker expression: panel 1 vs panel 2",
       # subtitle = "Median arcsinh expression per shared marker. Dashed line = y = x.",
       x = "panel 1 median expression",
       y = "panel 2 median expression") +
  theme(strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank())









