source("source/sclc_cytof_functions.R")
source("source/revision_scripts/create_cytof_sce_object.R")
source("source/revision_scripts/run_cytof_qc.R")



# debugonce(create_cytof_sce_object)


create_cytof_sce_object(experiment_name = "immune_runs_cd45",
                        fcs_data_path = "data/cytof_raw_data/immune_panel_cd45/",
                        cytof_panel_path = "data/cytof_panel_tables/sclc_immune_panel.csv",
                        metadata_file = "data/cd45_cytof_metadata.csv",
                        output_dir = "data/cytof_objects/immune_runs_cd45")



run_cytof_qc(sce = readRDS("data/cytof_objects/immune_runs_cd45/immune_runs_cd45_object_no_qc.rds"),
             experiment_name = "immune_runs_cd45",
             cytof_panel_path = "data/cytof_panel_tables/sclc_immune_panel.csv",
             output_dir = "data/cytof_objects/immune_runs_cd45",
             downsample = F)


sce <- readRDS("data/cytof_objects/immune_runs_cd45/immune_runs_cd45_object.rds")

unique(colData(sce)$experiment_id)
dim(sce)


