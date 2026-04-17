
metadata <- list()
for(curr_file in list.files("data/cytof_raw_data/immune_panel_cd45/",recursive = T)){
  
  if(!grepl("CTCS",curr_file)){
    experiment_id <- strsplit(curr_file, "/")[[1]][[1]]
    experiment_id <- strsplit(experiment_id, "_")[[1]][[2]]
    
    patient_id <- strsplit(curr_file, "/")[[1]][[2]]
    patient_id <- strsplit(patient_id, "-")[[1]][[1]]
    
    
    sample_num <- strsplit(curr_file, "/")[[1]][[2]]
    sample_num <- strsplit(sample_num, "-")[[1]][[2]]
    sample_num <- strsplit(sample_num, "_")[[1]][[1]]
    
    
    condition <- ifelse(grepl("NORMAL",curr_file), "normal","cancer")
    
    sample_type <- ifelse(grepl("NORMAL",curr_file), "blood",
                          ifelse(grepl("SC",curr_file), "blood","cell_line"))
    
    
    
    metadata <- append(metadata,list(c(glue("{patient_id}-{sample_num}_{experiment_id}"),
                                       glue("{patient_id}-{sample_num}"),
                                       patient_id,
                                       as.numeric(sample_num),
                                       experiment_id,
                                       condition,
                                       sample_type)))
  }
  
}


final_metadata <- as.data.frame(do.call(rbind,metadata))
colnames(final_metadata) <- c("data_id","collection_id","patient_id","sample_num","experiment_id","condition","sample_type")

final_metadata <- final_metadata[-c(1,2,3),]



write.csv(x = final_metadata, file = "data/cd45_cytof_metadata.csv", row.names = F)
