data <- read_xlsx("data/raw_data/imc_raw_data/imc6 621-2 Rosette IMC_2.xlsx")

colnames(data)
data <- data[,c("CenterX", "CenterY", "Pou2F3_nu","NeuroD1_nu","ASCL1_nu...221","CD3_who")]


data$cell_id <- paste0("cell_",1:nrow(data))

################################################################################
# Set up cell coordinate matrix
################################################################################

cell_coords <- data %>% 
  select(cell_id,CenterX,CenterY) %>% 
  column_to_rownames("cell_id") 

cell_coords_row_names <- rownames(cell_coords)

cell_coords <- apply(cell_coords, 2, function(x) trunc(as.numeric(x)))

rownames(cell_coords) <- cell_coords_row_names 

cell_coords <- as.data.frame(cell_coords)
################################################################################
# Set up cell expression matrix
################################################################################

cell_expr_mat <- data %>%
  select(cell_id,ASCL1_nu...221,Pou2F3_nu,NeuroD1_nu) %>% 
  column_to_rownames("cell_id") 

cell_mat_row_names <- rownames(cell_expr_mat)

cell_expr_mat <- apply(cell_expr_mat, 2, function(x) as.numeric(x))

rownames(cell_expr_mat) <- cell_mat_row_names 

colnames(cell_expr_mat) <- sapply(colnames(cell_expr_mat),function(x) strsplit(x,"_")[[1]][1])

################################################################################
# Calculate percentile expression
################################################################################
# percentile_mat <- scale(percentile_mat)
percentile_mat <- apply(cell_expr_mat, 2, function(x) {
  dplyr::percent_rank(x) * 100
})

Heatmap(percentile_mat)

rownames(percentile_mat) <- rownames(cell_expr_mat)

percentile_datatable <- percentile_mat %>% 
  as.data.frame() %>% 
  rownames_to_column("cell_id") %>% 
  inner_join(.,cell_coords %>% rownames_to_column("cell_id"))

dir.create("data/processed_data/imc_percentile_tables")
write.csv(percentile_datatable,
          file = "data/processed_data/imc_percentile_tables/SC621-2_cell_tf_percentile.csv")
df <- as.data.frame(cell_expr_mat)


target_column <- "ASCL1"
plots <- list()
for(target_column in c("ASCL1","NeuroD1","Pou2F3")){
  
  if(target_column=="ASCL1"){
    
    curr_df <- df
    # %>%
    #   filter(ASCL1>quantile(df$ASCL1,probs=.95))
    
    
    curr_df$score <- curr_df$ASCL1 - (curr_df$NeuroD1 + curr_df$Pou2F3) / 2
    
  } else if(target_column=="NeuroD1"){
    
    curr_df <- df 
    # %>% 
    #   filter(NeuroD1>quantile(df$NeuroD1,probs=.95))
    
    curr_df$score <- curr_df$NeuroD1 - (curr_df$ASCL1 + curr_df$Pou2F3) / 2
    
  } else{
    
    curr_df <- df 
    # %>% 
    #   filter(Pou2F3>quantile(df$Pou2F3,probs=.95))
    
    df$score <- df$Pou2F3 - (df$ASCL1 + df$NeuroD1) / 2
  }
  
  top10 <- curr_df[order(curr_df$score, decreasing = TRUE), ][1:5, ]
  
  candidate_cells <- rownames(top10)
  
  ################################################################################
  # Retrieve percentile values for candidate cells
  ################################################################################
  
  # candidate_coords <- list(c(-453,298),c(-169,-189),c(296,-396.5),c(-377,34.7),c(-268,490.6),c(-377,-34))
  candidate_coords <- cell_coords[rownames(cell_coords) %in% candidate_cells,]
  
  candidate_coords <- row_list <- lapply(seq_len(nrow(candidate_coords)), function(i) {
    as.numeric(candidate_coords[i, ])
  })
  
  candidate_coords <- append(candidate_coords,list(c(362,-452)))
  
  # curr_coords <- candidate_coords[[3]]
  
  cell_coord_list <- c()
  marker_percentile_list <- list()
  for(curr_coords in candidate_coords){
    
    curr_cell_id <- cell_coords %>% 
      filter(CenterX==curr_coords[1] & CenterY==curr_coords[2]) %>% 
      rownames()
    
    if(length(curr_cell_id)==0){
      next
    }
    
    cell_coord_list <- append(cell_coord_list,glue("({paste(curr_coords,collapse = ',')})"))
    
    marker_percentile_list <- append(marker_percentile_list,list(percentile_mat[curr_cell_id==rownames(cell_expr_mat),]))
    
  }
  
  
  plot_df <- cbind("coords"=cell_coord_list,as.data.frame(do.call(rbind,marker_percentile_list))) %>% 
    pivot_longer(cols = !c(coords),names_to = "marker",values_to = "percentile")
  
  p <- ggplot(plot_df)+
    geom_col(aes(x=marker,y=percentile,fill=marker),position = 'dodge')+
    facet_wrap(~coords,scale="free_x",nrow=1)+
    scale_y_continuous(
      breaks = seq(0, 100, by = 10)
    )+
    labs(y="Percentile",x="",fill="Marker")+
    theme_minimal()+
    theme(
      axis.text.x=element_blank())+
    ggtitle(glue("Top {target_column} Candidates"))
  # p
  plots <- append(plots,list(p))
  
}




library(gridExtra)

gridExtra::grid.arrange(
  grobs = plots,
  ncol = 1,
  top = "SC621-2"
)


# 
# rownames(percentile_mat[38,])
# 
# 
# candidate_cells <- percentile_mat %>% 
#   as.data.frame() %>% 
#   arrange((Pou2F3)) %>% 
#   head(10) %>% 
#   rownames()
# 
# 
# ################################################################################
# # Retrieve percentile values for candidate cells
# ################################################################################
# 
# # candidate_coords <- list(c(-453,298),c(-169,-189),c(296,-396.5),c(-377,34.7),c(-268,490.6),c(-377,-34))
# candidate_coords <- cell_coords[rownames(cell_coords) %in% candidate_cells,]
# 
# candidate_coords <- row_list <- lapply(seq_len(nrow(candidate_coords)), function(i) {
#   as.numeric(candidate_coords[i, ])
# })
# 
# candidate_coords <- append(candidate_coords,list(c(362,-452)))
# 
# # curr_coords <- candidate_coords[[3]]
# 
# cell_coord_list <- c()
# marker_percentile_list <- list()
# for(curr_coords in candidate_coords){
#   
#   curr_cell_id <- cell_coords %>% 
#     filter(CenterX==curr_coords[1] & CenterY==curr_coords[2]) %>% 
#     rownames()
#   
#   if(length(curr_cell_id)==0){
#     next
#   }
#   
#   cell_coord_list <- append(cell_coord_list,glue("({paste(curr_coords,collapse = ',')})"))
#   
#   marker_percentile_list <- append(marker_percentile_list,list(percentile_mat[curr_cell_id==rownames(cell_expr_mat),]))
#   
# }
# 
# 
# plot_df <- cbind("coords"=cell_coord_list,as.data.frame(do.call(rbind,marker_percentile_list))) %>% 
#   pivot_longer(cols = !c(coords),names_to = "marker",values_to = "percentile")
# 
# 
# ggplot(plot_df)+
#   geom_col(aes(x=marker,y=percentile,fill=marker),position = 'dodge')+
#   facet_wrap(~coords,scale="free_x")+
#   scale_y_continuous(
#     breaks = seq(0, 100, by = 10)
#   )+
#   labs(y="Percentile",x="",fill="Marker")+
#   theme_minimal()+
#   theme(
#     axis.text.x=element_blank())
# 
# 
# 
# 
# 
