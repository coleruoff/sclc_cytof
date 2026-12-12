################################################################################
# This script plots barplots displaying the proportion of cell of each subtype
# in each sample from longitudinal patients
################################################################################
source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# Read in data
################################################################################
ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

cluster_colors <- c("#dd4b33", "#F1FAEE", "#A8DADC", "#457B9D")

################################################################################
# Plot subtype proportions for each patient across all samples
################################################################################


long_patients <- as.data.frame(ctcs@colData) %>% 
  select(patient_id,sample_num) %>% 
  distinct() %>% 
  dplyr::count(patient_id) %>% 
  dplyr::filter(n > 1) %>%
  pull(patient_id) %>% 
  as.character()

samples_to_remove <- c()
# ctcs %>% 
#   colData() %>% 
#   as.data.frame() %>% 
#   count(patient_id,sample_num) %>% 
#   filter(n < 10) %>% 
#   mutate(collection_id = paste0(patient_id,"-",sample_num)) %>% 
#   pull(collection_id) %>% 
#   unique() %>% 
#   as.character()

long_data <- ctcs[,ctcs$patient_id %in% long_patients & !ctcs$collection_id %in% samples_to_remove]

# long_patients <- long_data@colData %>% 
#   as.data.frame() %>% 
#   count(patient_id,sample_num) %>% 
#   count(patient_id) %>% 
#   filter(n > 1) %>%
#   pull(patient_id)


#Calculate proportions of each subtype for each sample
plot_df <- as.data.frame(long_data@colData) %>% 
  select(patient_id,sample_num,subtype) %>% 
  dplyr::count(patient_id,sample_num,subtype) %>% 
  group_by(patient_id,sample_num) %>% 
  mutate(total = sum(n)) %>% 
  mutate(freq = (n/total)*100) %>% 
  mutate(sample_id = paste0(patient_id,"-",sample_num)) %>% 
  as.data.frame() %>% 
  tidyr::complete(sample_id,subtype,fill=list(n=0)) %>% 
  group_by(sample_id) %>% 
  mutate(count = max(total[which(!is.na(total))])) %>% 
  dplyr::filter(!is.na(patient_id))

#Rearrange subtypes
plot_df$subtype <- factor(plot_df$subtype, levels=c("A","N","P","Mes"))

#Change sample number to sample order
df_renumbered <- plot_df %>%
  select(patient_id,sample_num) %>% 
  distinct() %>% 
  group_by(patient_id) %>%
  arrange(sample_num, .by_group = TRUE) %>%
  mutate(new_sample_id = row_number()) %>%
  ungroup() %>% 
  select(sample_id,new_sample_id)


plot_df <- merge(plot_df,df_renumbered,by="sample_id")

plot_df$new_sample_id <- factor(plot_df$new_sample_id)

plot_df <- plot_df %>% 
  filter(plot_df$patient_id %in% long_patients)

# plot_df$patient_id <- factor(plot_df$patient_id, 
#                              levels=c("MDA-SC392","MDA-SC430","MDA-SC293","MDA-SC338","MDA-SC500","MDA-SC454","MDA-SC501","MDA-SC547","MDA-SC254"))


plot_df <- plot_df %>% 
  filter(patient_id != "MDA-SC399")

unique(plot_df$patient_id)

p <- ggplot(plot_df)+
  geom_col(aes(x=new_sample_id,y=freq,fill=subtype))+
  geom_text(aes(label=total,x=new_sample_id), y=105,size = 3)+
  facet_wrap(~patient_id, scales="free",nrow=2)+
  ylim(0,105)+
  scale_fill_manual(name = "Subtype",values=cluster_colors)+
  labs(x="Sample Number",
       y="Percentage",
       fill="Subtype")+
  theme_classic()+
  theme(axis.title = element_text(size=20),
        axis.text = element_text(size=12, color="black"),
        strip.text = element_text(face = "bold", size=12), 
        strip.background = element_blank(),
        legend.title = element_text(size=20),
        legend.text = element_text(size=18))


p

################################################################################
# Save figure
################################################################################
pdf("figures/sclc_analysis/all_patients_longitudinal_subtype_barplots.pdf", width=20,height=8)
print(p)
dev.off()

################################################################################
# Figure 4B
################################################################################

plot_df2 <- plot_df %>% 
  filter(patient_id %in% c("MDA-SC430","MDA-SC293","MDA-SC338","MDA-SC454","MDA-SC501")) %>%
  mutate(patient_id = factor(patient_id, levels = c("MDA-SC430","MDA-SC293","MDA-SC338","MDA-SC454","MDA-SC501")),
         treatment_group = ifelse(patient_id %in% c("MDA-SC430","MDA-SC293","MDA-SC338"),"CTX","Tarlatamab"))


p <- ggplot(plot_df2)+
  geom_col(aes(x=new_sample_id,y=freq,fill=subtype))+
  geom_text(aes(label=total,x=new_sample_id), y=105,size = 3)+
  facet_wrap(~patient_id, scales="free",nrow=1)+
  # facet_nested(treatment_group,patient_id)+
  ylim(0,105)+
  scale_fill_manual(name = "Subtype",values=cluster_colors)+
  labs(x="",
       y="Percentage",
       fill="Subtype")+
  # guides(fill="none")+
  theme_classic()+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=10,margin = margin(t = 0, b = 0, l = 0, r = 0)), 
        strip.background = element_blank(),
        axis.text.y = element_text(color = "black", size=8),
        axis.text.x = element_text(color = "black", size=8),
        axis.title = element_text(size=10),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size=8),
        legend.title = element_text(size=10),
        legend.key.width = grid::unit(4, "mm"),
        legend.key.height = grid::unit(4, "mm"),
        legend.spacing.x = grid::unit(1, "mm"),
        legend.spacing.y = grid::unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        plot.margin = margin(0, 0, 0, 0))

p

################################################################################
# Save figure
################################################################################
pdf_mm("figures/sclc_analysis/ctx_ici_tarla_longitudinal_subtype_barplots.pdf", width=220,height=50)
print(p)
dev.off()

################################################################################
# Figure 4D
################################################################################

plot_df2 <- plot_df %>% 
  filter(patient_id %in% c("MDA-SC392","MDA-SC500"),
         total>10) %>%
  mutate(patient_id = factor(patient_id, levels = c("MDA-SC392","MDA-SC500")))


p <- ggplot(plot_df2)+
  geom_col(aes(x=new_sample_id,y=freq,fill=subtype))+
  geom_text(aes(label=total,x=new_sample_id), y=105,size = 3)+
  facet_wrap(~patient_id, scales="free",nrow=2)+
  # facet_nested(treatment_group,patient_id)+
  ylim(0,105)+
  scale_fill_manual(name = "Subtype",values=cluster_colors)+
  labs(x="",
       y="Percentage",
       fill="Subtype")+
  # guides(fill="none")+
  theme_classic()+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=8,margin = margin(t = 0, b = 5, l = 0, r = 0)), 
        strip.background = element_blank(),
        axis.text.y = element_text(color = "black", size=8),
        axis.text.x = element_text(color = "black", size=8),
        axis.title = element_text(size=8),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size=6),
        legend.title = element_text(size=8),
        legend.key.width = grid::unit(3, "mm"),
        legend.key.height = grid::unit(3, "mm"),
        legend.spacing.x = grid::unit(1, "mm"),
        legend.spacing.y = grid::unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        plot.margin = margin(0, 0, 0, 0))

p

################################################################################
# Save figure
################################################################################
pdf_mm("figures/sclc_analysis/figure_4D_longitudinal_subtype_barplots.pdf", width=50,height=80)
print(p)
dev.off()

