
################################################################################
# Read in a clean up data
################################################################################
# data <- read_xlsx("data/raw_data/imc_raw_data/imc8 742-1 Rosette IMC.xlsx")

data <- read_xlsx("data/raw_data/imc_raw_data/621-2 Rosette CTC SCLC-P subtypes 9-25-2026.xlsx")

data <- data[15:nrow(data),]

colnames(data) <- data[1,]

data <- data[-1,]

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
  select(cell_id,ASCL1_nu,Pou2F3_nu,NeuroD1_nu) %>% 
  column_to_rownames("cell_id") 

cell_mat_row_names <- rownames(cell_expr_mat)

cell_expr_mat <- apply(cell_expr_mat, 2, function(x) as.numeric(x))

rownames(cell_expr_mat) <- cell_mat_row_names 

################################################################################
# Calculate percentile expression
################################################################################
# percentile_mat <- scale(percentile_mat)
percentile_mat <- apply(cell_expr_mat, 2, function(x) {
  dplyr::percent_rank(x) * 100
})

Heatmap(percentile_mat)

################################################################################
# Retrieve percentile values for candidate cells
################################################################################

# candidate_coords <- list(c(-453,298),c(-169,-189),c(296,-396.5),c(-377,34.7),c(-268,490.6),c(-377,-34))
candidate_coords <- list(c(-453,298),
                         c(-169,-189),
                         c(296,-396),
                         c(-377,34),
                         c(-268,490),
                         c(-377,-34),
                         c(138,-128),
                         c(-491,395),
                         c(-41,286),
                         c(-453,-256),
                         c(-186,182),
                         c(-351,-256),
                         c(-377,34),
                         c(-130,316),
                         c(-408,243),
                         c(-345,226),
                         c(-418,235),
                         c(-209,96),
                         c(-294,-234),
                         c(51,358),
                         c(-266,345),
                         c(-104,-258))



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


ggplot(plot_df)+
  geom_col(aes(x=marker,y=percentile,fill=marker),position = 'dodge')+
  facet_wrap(~coords,scale="free_x")+
  scale_y_continuous(
    breaks = seq(0, 100, by = 10)
  )+
  labs(y="Percentile",x="",fill="Marker")+
  theme_minimal()+
  theme(
        axis.text.x=element_blank())
  
  



