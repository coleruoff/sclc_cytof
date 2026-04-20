source("source/sclc_cytof_functions.R")
source("source/cytof_pipeline/create_cytof_sce_object.R")
source("source/cytof_pipeline/run_cytof_qc.R")



# debugonce(create_cytof_sce_object)



create_cytof_sce_object(experiment_name = "immune_runs",
                        fcs_data_path = "data/cytof_raw_data/immune_panel_runs",
                        cytof_panel_path = "data/cytof_panel_tables/sclc_immune_panel.csv",
                        metadata_file = "data/cytof_metadata.csv",
                        output_dir = "data/cytof_objects/immune_runs")

run_cytof_qc(sce = readRDS("data/cytof_objects/immune_runs/immune_runs_object_no_qc.rds"),
             experiment_name = "immune_runs",
             cytof_panel_path = "data/cytof_panel_tables/sclc_immune_panel.csv",
             output_dir = "data/cytof_objects/immune_runs",
             downsample = F)


sce <- readRDS("data/cytof_objects/immune_runs/immune_sclc_runs_all_samples_object.rds")


