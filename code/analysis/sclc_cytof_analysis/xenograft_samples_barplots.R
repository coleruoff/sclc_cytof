################################################################################
# This script plots the subtype proportion barplots for the patients that had
# PDXs 
################################################################################
source("source/sclc_cytof_functions.R")

set.seed(42)
################################################################################
# Read in data
################################################################################
ctcs <- readRDS("data/cytof_objects/ctcs_with_subtype.rds")

################################################################################
# Plot total subtype proportions between pre and post
################################################################################
curr_data <- ctcs

cluster_colors <- c("#dd4b33", "#F1FAEE", "#A8DADC", "#457B9D")

patients_to_use <- c("MDA-SC293","MDA-SC506","MDA-SC443")

plot_df <- as.data.frame(curr_data@colData) %>% 
  filter(patient_id %in% patients_to_use & treatment_status == "naive") %>% 
  select(patient_id,subtype) %>% 
  dplyr::count(patient_id,subtype) %>% 
  group_by(patient_id) %>% 
  mutate(total = sum(n)) %>% 
  mutate(freq = (n/total)*100) 

plot_df$total <- ifelse(plot_df$subtype == "M", plot_df$total,"")

plot_df$subtype <- factor(plot_df$subtype, levels=c("A","N","P","Mes"))

plot_df$patient_id <- factor(plot_df$patient_id, levels=c("MDA-SC293","MDA-SC506","MDA-SC443"))

################################################################################
# Plot barplots
################################################################################

p <- ggplot(plot_df)+
  geom_col(aes(x=patient_id,y=freq,fill=subtype))+
  geom_text(aes(label=total,x=patient_id), y=105,size = 5)+
  ylim(0,105)+
  scale_fill_manual(name = "Subtype",values=cluster_colors)+
  labs(x="",
       y="Percentage",
       fill="Subtype")+
  theme_classic()+
  theme(panel.grid.minor = element_blank(), 
        strip.text = element_text(face = "bold", size=8), 
        strip.background = element_blank(),
        axis.text.y = element_text(color = "black", size=6),
        axis.text.x = element_text(color = "black", size=4),
        axis.title = element_text(size=6),
        axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3),
        legend.text = element_text(size=6),
        legend.title = element_text(size=8),
        legend.key.width = grid::unit(3, "mm"),
        legend.key.height = grid::unit(3, "mm"),
        legend.spacing.x = grid::unit(1, "mm"),
        legend.spacing.y = grid::unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0))
  # theme(axis.title = element_text(size=8),
  #       axis.text = element_text(size=6, color="black"),
  #       strip.text = element_text(face = "bold", size=8), 
  #       strip.background = element_blank(),
  #       legend.title = element_text(size=8),
  #       legend.text = element_text(size=6))
p
################################################################################
# Save figure
################################################################################
pdf_mm(glue("figures/sclc_analysis/xenograft_subtype_barplots.pdf"), width=65,height=50)
print(p)
dev.off()
