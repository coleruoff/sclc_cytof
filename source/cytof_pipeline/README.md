# CyTOF Pipeline

## Data

-   Raw CyTOF data (.fcs)

    -   *data/raw_cytof_data/experiment_name/experiment_000000/files_here.fcs*

-   Metadata.csv

    -   *data/cytof_metadata.csv*

    -   *data/experiment_name_metadata.csv*

-   CyTOF panel tables

    -   *data/cytof_panel_tables/experiment_panel.csv*

-   Processed data

    -   *data/cytof_objects/experiment_name/objects.rds*

-   Figures

    -   *figures/poorly_named_figures.pdf*

## Steps

All steps can be run at once using: *source/cytof_pipeline/run_cytof_pipeline.R*

0.  Make sure all samples you're about to run are in the metadata .csv file
    -   *source/cytof_pipeline/create_metadata_from_fcs_files.R* can be used to create metadata from properly labeled .fcs files.
    -   To ensure *create_metadata_from_fcs_files.R works, f*iles should be labelled like this:
        -   *data/cytof_raw_data/run_name/experiment_111111/SCXXX-1_YYYY-MMDD_xxxx.fcs*
1.  Create SingleCellExperiment (SCE) object + run QC
    -   *source/cytof_pipeline/process_samples.R*
2.  Initial clustering
    -   *source/cytof_pipeline/initial_cluster_samples.R*
    -   Make sure you set file path for SCE object and cytof panel being used
3.  Cluster differential abundance
    -   *source/cytof_pipeline/*cluster_differential_abundance*.R*
    -   Make sure you set file path for SCE object being used
4.  Cluster characterization
    -   Heatmap
        -   *source/cytof_pipeline/cluster1_heatmap.R*
    -   Violin plots
        -   *source/cytof_pipeline/cluster1_violin_plots.R*
5.  Subclustering
    -   *source/cytof_pipeline/ce_subclustering.R*
6.  Subcluster characterization
    -   Heatmap
        -   *source/cytof_pipeline/cluster2_heatmap.R*
    -   Violin plots
        -   *source/cytof_pipeline/cluster2_violin_plots.R*
7.  CTC Subtype Detection
    -   *source/cytof_pipeline/ctc_subtype_detection.R*
8.  CTC Subtype Characterization
    -   Heatmap
        -   *source/cytof_pipeline/ctc_subtype_heatmap.R*
    -   Violin plots
        -   *source/cytof_pipeline/ctc_subtype_violin_plots.R*

Further downstream scripts can found listed here:

-   *source/preprint_scripts/run_all_scripts.R*
