


run_cytof_qc <- function(sce = NULL,
                         experiment_name = NULL,
                         cytof_panel_path = NULL,
                         output_dir = NULL,
                         downsample = FALSE){
  ################################################################################
  # This script performs quality control on the CyTOF data. 
  #   - removing outlier experiment(s)
  #   - removing low viability samples
  #   - removing non-SCLC samples
  #   - performing proportional down-sampling
  ################################################################################
  
  set.seed(42)
  
  ################################################################################
  # Check for required function inputs
  ################################################################################
  
  if(is.null(sce)){
    stop("Path to .fcs files required (fcs_data_path)")
  }
  
  if(is.null(cytof_panel_path)){
    stop("Path to cytof panel .csv file required (cytof_panel_path)")
  }
  
  if(is.null(output_dir)){
    stop("Output directory required (output_dir)")
  }
  
  if(is.null(experiment_name)){
    stop("Experiment name required (experiment_name)")
  }
  
  
  ################################################################################
  # Get protein markers
  ################################################################################
  marker_info <- read.csv(cytof_panel_path)
  marker_info <- data.frame(marker_info, stringsAsFactors = FALSE)
  # markers_to_use <- marker_info$fcs_colname
  
  state_markers <- marker_info %>%
    dplyr::filter(marker_class == "state") %>%
    pull(antigen)
  
  # saveRDS(state_markers, "data/state_markers.rds")
  
  ################################################################################
  # Remove outlier experiment
  ################################################################################
  sce <- sce[,sce$experiment_id != "531050"]
  
  ################################################################################
  # Remove experiments with Fc blocker
  ################################################################################
  # sce <- sce[,sce$experiment_id != "565795"]
  # sce <- sce[,sce$experiment_id != "564087"]
  
  sce <- sce[,sce$experiment_id != "565671"]
  
  sce <- sce[,sce$experiment_id != "564087"]

  sce <- sce[,sce$experiment_id != "564436"]
  
  ################################################################################
  # Fix SC245
  ################################################################################
  
  unique(sce$collection_id)
  sce$patient_id[sce$patient_id == "SC245"] <- "SC254"
  
  sce$collection_id <- as.character(sce$collection_id)
  sce$collection_id[sce$collection_id == "SC245-3"] <- "SC254-3"
  sce$collection_id <- factor(sce$collection_id, levels = unique(sce$collection_id))
  
  ################################################################################
  # Remove low viability samples
  ################################################################################
  low_viability_samples <- paste0("NORMAL", c(10,11,15,18))
  
  sce <- sce[,!sce$patient_id %in% low_viability_samples]
  
  ################################################################################
  # Remove non-SCLC samples
  ################################################################################
  NSCLC_samples <- c("SC378","SC368","SC404","SC383")
  
  sce <- sce[,!sce$patient_id %in% NSCLC_samples]
  
  ################################################################################
  # Remove samples with SCLC spike ins
  ################################################################################
  spike_samples <- c("NORMAL14-1_565671","NORMAL27-1_565795")
  
  sce <- sce[,!sce$sample_id %in% spike_samples]
  
  ################################################################################
  # Proportional down-sampling
  ################################################################################
  if(downsample){
    
    sce$cell_id <- paste0("cell_",1:ncol(sce))
    
    original_sce <- sce
    
    all_cell_ids <- sce$cell_id
    
    downsample_df <- as.data.frame(colData(sce)) %>%
      dplyr::count(collection_id,experiment_id) %>%
      dplyr::count(collection_id) %>%
      arrange(desc(n))
    
    downsampled_objs <- list()
    for(i in 1:nrow(downsample_df)){
      
      curr_sce <- sce[,sce$collection_id == downsample_df[i,1]]
      
      downsample_frac <- 1/downsample_df[i,2]
      
      max_n <- downsample_frac*ncol(curr_sce)
      
      curr_sce <- downsampleSCE(curr_sce,
                                group_by = "collection_id",
                                maxN = max_n)
      
      downsampled_objs <- append(downsampled_objs,list(curr_sce))
    }
    
    sce <- do.call(cbind, downsampled_objs)
    
    remaining_cell_ids <- sce$cell_id
    
    left_out_cell_ids <- all_cell_ids[!all_cell_ids %in% remaining_cell_ids]
    
    removed_sce <- original_sce[,original_sce$cell_id %in% left_out_cell_ids]
    
  } else {
    sce$cell_id <- paste0("cell_",1:ncol(sce))
  }
  
  ################################################################################
  
  saveRDS(sce, glue("{output_dir}/{experiment_name}_object.rds"))
  
  message(glue("Object saved to: {output_dir}/{experiment_name}_object.rds"))
  
  
}
