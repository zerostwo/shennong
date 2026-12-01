# Package index

## Analysis Methods and Result Contract

- [`sn_list_methods()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_methods.md)
  : List registered Shennong analysis methods

- [`sn_get_method_status()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_method_status.md)
  : Report the status of a registered Shennong method

- [`sn_method_status()`](https://zerostwo.github.io/shennong/dev/reference/sn_method_status.md)
  :

  Deprecated alias of
  [`sn_get_method_status()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_method_status.md)

- [`sn_store_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_store_result.md)
  : Store a Shennong analysis result on a Seurat object

- [`sn_get_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_result.md)
  : Retrieve a stored Shennong analysis result

- [`sn_list_results()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_results.md)
  : List stored Shennong analysis and interpretation results on a Seurat
  object

- [`sn_audit_results()`](https://zerostwo.github.io/shennong/dev/reference/sn_audit_results.md)
  : Audit stored Shennong analysis results

- [`sn_upgrade_results()`](https://zerostwo.github.io/shennong/dev/reference/sn_upgrade_results.md)
  : Upgrade stored Shennong analysis results

- [`sn_delete_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_delete_result.md)
  : Delete a stored Shennong analysis result

- [`sn_delete_artifact()`](https://zerostwo.github.io/shennong/dev/reference/sn_delete_artifact.md)
  : Delete a registered workflow artifact

- [`sn_validate_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_validate_result.md)
  : Validate a Shennong analysis result

- [`sn_build_result_bundle()`](https://zerostwo.github.io/shennong/dev/reference/result_bundle.md)
  [`sn_validate_result_bundle()`](https://zerostwo.github.io/shennong/dev/reference/result_bundle.md)
  [`sn_export_result_bundle()`](https://zerostwo.github.io/shennong/dev/reference/result_bundle.md)
  [`sn_read_result_bundle()`](https://zerostwo.github.io/shennong/dev/reference/result_bundle.md)
  : Build, validate, export, and read a Shennong Result Bundle v1

- [`sn_check_acceleration()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_acceleration.md)
  : Check the current acceleration status

- [`sn_enable_acceleration()`](https://zerostwo.github.io/shennong/dev/reference/sn_enable_acceleration.md)
  : Activate ShennongOpt acceleration patches

- [`sn_disable_acceleration()`](https://zerostwo.github.io/shennong/dev/reference/sn_disable_acceleration.md)
  : Deactivate ShennongOpt acceleration patches

- [`sn_with_acceleration()`](https://zerostwo.github.io/shennong/dev/reference/sn_with_acceleration.md)
  : Run an expression with selected acceleration patches active

- [`sn_create_usage_store()`](https://zerostwo.github.io/shennong/dev/reference/sn_create_usage_store.md)
  : Create a local or managed-remote usage store

- [`sn_confirm_usage_consent()`](https://zerostwo.github.io/shennong/dev/reference/sn_confirm_usage_consent.md)
  : Record explicit consent for usage research

- [`sn_enable_usage_tracking()`](https://zerostwo.github.io/shennong/dev/reference/sn_enable_usage_tracking.md)
  : Enable local workflow usage and timing records

- [`sn_disable_usage_tracking()`](https://zerostwo.github.io/shennong/dev/reference/sn_disable_usage_tracking.md)
  : Disable local workflow usage tracking

- [`sn_with_usage_tracking()`](https://zerostwo.github.io/shennong/dev/reference/sn_with_usage_tracking.md)
  : Evaluate code with temporary local usage tracking

- [`sn_check_usage_tracking()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_usage_tracking.md)
  : Check local workflow usage tracking state

- [`sn_flush_usage_tracking()`](https://zerostwo.github.io/shennong/dev/reference/sn_flush_usage_tracking.md)
  : Flush the local usage outbox to a managed remote DBI store

- [`sn_list_usage_runs()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_usage_runs.md)
  : List local workflow usage records

- [`sn_summarize_usage()`](https://zerostwo.github.io/shennong/dev/reference/sn_summarize_usage.md)
  : Summarize local workflow usage and runtime

- [`sn_time_call()`](https://zerostwo.github.io/shennong/dev/reference/sn_time_call.md)
  : Time an R expression

## Data and Import

- [`marker_genes`](https://zerostwo.github.io/shennong/dev/reference/marker_genes.md)
  : Pan-Immune CellTypist Metadata
- [`hom_genes`](https://zerostwo.github.io/shennong/dev/reference/hom_genes.md)
  : Human-Mouse Homologous Genes Table
- [`shennong_gene_annotations`](https://zerostwo.github.io/shennong/dev/reference/shennong_gene_annotations.md)
  : Bundled Shennong Gene Annotations
- [`shennong_signature_catalog`](https://zerostwo.github.io/shennong/dev/reference/shennong_signature_catalog.md)
  : Bundled Shennong Signature Catalog
- [`sn_list_10x_paths()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_10x_paths.md)
  : List detected 10x Genomics output paths under a root folder
- [`sn_get_feature_coverage()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_feature_coverage.md)
  : Retrieve measured-cell coverage of features in physical assay layers
- [`sn_read()`](https://zerostwo.github.io/shennong/dev/reference/sn_read.md)
  [`.import.rio_bpcells()`](https://zerostwo.github.io/shennong/dev/reference/sn_read.md)
  [`.import.rio_10x()`](https://zerostwo.github.io/shennong/dev/reference/sn_read.md)
  [`.import.rio_10x_spatial()`](https://zerostwo.github.io/shennong/dev/reference/sn_read.md)
  [`.import.rio_starsolo()`](https://zerostwo.github.io/shennong/dev/reference/sn_read.md)
  [`.import.rio_h5ad()`](https://zerostwo.github.io/shennong/dev/reference/sn_read.md)
  [`.import.rio_h5()`](https://zerostwo.github.io/shennong/dev/reference/sn_read.md)
  [`.import.rio_qs2()`](https://zerostwo.github.io/shennong/dev/reference/sn_read.md)
  [`.import.rio_gmt()`](https://zerostwo.github.io/shennong/dev/reference/sn_read.md)
  : Read tabular and bioinformatics file formats
- [`sn_write()`](https://zerostwo.github.io/shennong/dev/reference/sn_write.md)
  [`.export.rio_bpcells()`](https://zerostwo.github.io/shennong/dev/reference/sn_write.md)
  [`.export.rio_h5ad()`](https://zerostwo.github.io/shennong/dev/reference/sn_write.md)
  [`.export.rio_h5()`](https://zerostwo.github.io/shennong/dev/reference/sn_write.md)
  [`.export.rio_qs2()`](https://zerostwo.github.io/shennong/dev/reference/sn_write.md)
  : Write tabular and bioinformatics file formats
- [`sn_set_layer_backend()`](https://zerostwo.github.io/shennong/dev/reference/sn_set_layer_backend.md)
  : Set the storage backend for Seurat assay layers
- [`sn_convert_bpcells()`](https://zerostwo.github.io/shennong/dev/reference/sn_convert_bpcells.md)
  : Convert Seurat assay layers to BPCells-backed matrices
- [`sn_add_data_from_anndata()`](https://zerostwo.github.io/shennong/dev/reference/sn_add_data_from_anndata.md)
  : Add metadata and embeddings exported from AnnData

## Preprocessing and QC

- [`sn_get_species()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_species.md)
  : Retrieve or infer species information
- [`sn_initialize_seurat_object()`](https://zerostwo.github.io/shennong/dev/reference/sn_initialize_seurat_object.md)
  : Initialize a Seurat object with optional QC metrics
- [`sn_add_qc_metrics()`](https://zerostwo.github.io/shennong/dev/reference/sn_add_qc_metrics.md)
  : Add or refresh count-based QC percentages
- [`sn_standardize_gene_symbols()`](https://zerostwo.github.io/shennong/dev/reference/sn_standardize_gene_symbols.md)
  : Standardize gene symbols in a vector, count matrix, or Seurat object
- [`sn_normalize_data()`](https://zerostwo.github.io/shennong/dev/reference/sn_normalize_data.md)
  : Normalize data in a Seurat object
- [`sn_score_cell_cycle()`](https://zerostwo.github.io/shennong/dev/reference/sn_score_cell_cycle.md)
  : Score Cell Cycle Phases
- [`sn_filter_genes()`](https://zerostwo.github.io/shennong/dev/reference/sn_filter_genes.md)
  : Filter genes based on the number of expressing cells
- [`sn_filter_cells()`](https://zerostwo.github.io/shennong/dev/reference/sn_filter_cells.md)
  : Filter cells in a Seurat object based on QC metrics
- [`sn_assess_qc()`](https://zerostwo.github.io/shennong/dev/reference/sn_assess_qc.md)
  : Assess overall QC status and before/after filtering outcomes
- [`sn_find_doublets()`](https://zerostwo.github.io/shennong/dev/reference/sn_find_doublets.md)
  : Find doublets with scDblFinder or Scrublet
- [`sn_remove_ambient_contamination()`](https://zerostwo.github.io/shennong/dev/reference/sn_remove_ambient_contamination.md)
  : Remove ambient RNA contamination from counts

## Clustering and Integration

- [`sn_run_cluster()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_cluster.md)
  : Run clustering for a single dataset or batch integration workflow

- [`sn_get_integration_control_template()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_integration_control_template.md)
  : Inspect complete integration-control templates

- [`sn_integration_control_template()`](https://zerostwo.github.io/shennong/dev/reference/sn_integration_control_template.md)
  :

  Deprecated alias of
  [`sn_get_integration_control_template()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_integration_control_template.md)

- [`sn_run_multimodal()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_multimodal.md)
  : Run multimodal clustering through the unified clustering workflow

- [`sn_run_scvi()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scvi.md)
  [`sn_run_scanvi()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scvi.md)
  [`sn_run_scpoli()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scvi.md)
  : Run scVI, scANVI, or scPoli integration through Shennong

- [`sn_run_scarches()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_infercnvpy()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_cellphonedb()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_cell2location()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_tangram()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_squidpy()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_spatialdata()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_stlearn()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  : Object-level Python backend entry points

- [`sn_transfer_labels()`](https://zerostwo.github.io/shennong/dev/reference/sn_transfer_labels.md)
  : Transfer labels from a Seurat reference to a query object

- [`sn_prepare_label_transfer_reference()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_label_transfer_reference.md)
  : Prepare a compact label-transfer reference

- [`sn_simulate()`](https://zerostwo.github.io/shennong/dev/reference/sn_simulate.md)
  : Simulate single-cell counts with scDesign3

- [`sn_simulate_scdesign3()`](https://zerostwo.github.io/shennong/dev/reference/sn_simulate_scdesign3.md)
  : Deprecated direct scDesign3 wrapper

- [`sn_sweep_cluster_resolution()`](https://zerostwo.github.io/shennong/dev/reference/sn_sweep_cluster_resolution.md)
  : Sweep clustering resolutions and summarize cluster-quality
  diagnostics

## Python and Pixi Backends

- [`sn_check_pixi()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_pixi.md)
  [`sn_install_pixi()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_pixi.md)
  [`sn_ensure_pixi()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_pixi.md)
  : Check, install, and configure pixi for Shennong Python backends
- [`sn_prepare_pixi_environment()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_pixi_environment()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_scvi()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_scanvi()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_mmochi()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_scarches()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_scpoli()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_infercnvpy()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_trajectory()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_cellphonedb()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_cell2location()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_tangram()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_squidpy()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_spatialdata()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_stlearn()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  : Prepare or call a Shennong pixi environment
- [`sn_run_scarches()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_infercnvpy()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_cellphonedb()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_cell2location()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_tangram()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_squidpy()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_spatialdata()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  [`sn_run_stlearn()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scarches.md)
  : Object-level Python backend entry points

## Diagnostics and Benchmarking

- [`sn_assess_integration()`](https://zerostwo.github.io/shennong/dev/reference/sn_assess_integration.md)
  : Assess integration quality across multiple metrics
- [`sn_compare_integrations()`](https://zerostwo.github.io/shennong/dev/reference/sn_compare_integrations.md)
  : Compare integration methods with scib-metrics
- [`sn_detect_rare_cells()`](https://zerostwo.github.io/shennong/dev/reference/sn_detect_rare_cells.md)
  : Detect rare cells with native or optional rare-cell backends
- [`sn_calculate_lisi()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_lisi.md)
  : Calculate LISI scores from a Seurat embedding
- [`sn_calculate_silhouette()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_silhouette.md)
  : Calculate silhouette widths from a Seurat embedding
- [`sn_calculate_graph_connectivity()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_graph_connectivity.md)
  : Calculate graph connectivity for a grouping label
- [`sn_calculate_pcr_batch()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_pcr_batch.md)
  : Calculate PCR batch_by effect scores
- [`sn_calculate_variance_explained()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_variance_explained.md)
  : Rank metadata variables by embedding variance explained
- [`sn_calculate_clustering_agreement()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_clustering_agreement.md)
  : Calculate agreement between clusters and reference labels
- [`sn_calculate_isolated_label_score()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_isolated_label_score.md)
  : Calculate isolated-label preservation scores
- [`sn_calculate_cluster_purity()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_cluster_purity.md)
  : Calculate cluster purity against a reference label
- [`sn_calculate_cluster_entropy()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_cluster_entropy.md)
  : Calculate cluster_by entropy for a categorical label
- [`sn_identify_challenging_groups()`](https://zerostwo.github.io/shennong/dev/reference/sn_identify_challenging_groups.md)
  : Identify rare or difficult-to-separate groups
- [`sn_calculate_rogue()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_rogue.md)
  : Calculate ROGUE score for Seurat Object

## Annotation, Markers, and Pathways

- [`sn_run_annotation()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_annotation.md)
  : Run reference-based cell-type annotation

- [`sn_map_cell_ontology()`](https://zerostwo.github.io/shennong/dev/reference/sn_map_cell_ontology.md)
  : Map cell labels to Cell Ontology identifiers

- [`sn_review_annotation()`](https://zerostwo.github.io/shennong/dev/reference/sn_review_annotation.md)
  : Review stored annotation evidence and low-confidence labels

- [`sn_plot_annotation_confidence()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_annotation_confidence.md)
  : Plot annotation confidence

- [`sn_plot_annotation_confusion()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_annotation_confusion.md)
  : Plot annotation confusion against known labels

- [`sn_run_celltypist()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_celltypist.md)
  : Run CellTypist for automated cell type annotation

- [`sn_find_de()`](https://zerostwo.github.io/shennong/dev/reference/sn_find_de.md)
  : Run differential expression analysis on a Seurat object

- [`sn_annotate_de_features()`](https://zerostwo.github.io/shennong/dev/reference/sn_annotate_de_features.md)
  : Annotate DE or marker genes by feature class

- [`sn_run_enrichment()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_enrichment.md)
  : Run gene set enrichment analysis

- [`sn_enrich()`](https://zerostwo.github.io/shennong/dev/reference/sn_enrich.md)
  :

  Deprecated alias of
  [`sn_run_enrichment()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_enrichment.md)

- [`sn_list_signatures()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_signatures.md)
  : List bundled Shennong signatures

- [`sn_get_signatures()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_signatures.md)
  : Retrieve bundled Shennong signature genes by category or tree path

- [`sn_add_signature()`](https://zerostwo.github.io/shennong/dev/reference/sn_add_signature.md)
  : Add a signature to the editable source registry

- [`sn_update_signature()`](https://zerostwo.github.io/shennong/dev/reference/sn_update_signature.md)
  : Update a signature in the editable source registry

- [`sn_delete_signature()`](https://zerostwo.github.io/shennong/dev/reference/sn_delete_signature.md)
  : Delete a signature from the editable source registry

- [`sn_score_programs()`](https://zerostwo.github.io/shennong/dev/reference/sn_score_programs.md)
  : Score gene programs in cells or aggregated samples

- [`sn_test_programs()`](https://zerostwo.github.io/shennong/dev/reference/sn_test_programs.md)
  : Test program activity between conditions

- [`sn_plot_program_activity()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_program_activity.md)
  : Plot program activity distributions

- [`sn_plot_program_heatmap()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_program_heatmap.md)
  : Plot a program activity heatmap

- [`sn_discover_programs()`](https://zerostwo.github.io/shennong/dev/reference/sn_discover_programs.md)
  : Discover latent gene programs

- [`sn_plot_discovered_programs()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_discovered_programs.md)
  : Plot discovered gene programs

- [`sn_run_grn()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_grn.md)
  : Infer and summarize a gene regulatory network

- [`sn_plot_regulon()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_regulon.md)
  : Plot a gene regulatory network result

## Trajectory and Dynamic Genes

- [`sn_run_trajectory()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_trajectory.md)
  : Infer trajectories and test dynamic genes
- [`sn_run_velocity()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_velocity.md)
  : Run RNA velocity with managed scVelo or RegVelo backends
- [`sn_plot_velocity()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_velocity.md)
  : Plot RNA velocity vectors
- [`sn_run_fate()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_fate.md)
  : Infer terminal states and fate probabilities with CellRank
- [`sn_plot_fate()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_fate.md)
  : Plot CellRank fate probabilities
- [`sn_plot_trajectory()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_trajectory.md)
  : Plot an inferred trajectory on its embedding
- [`sn_plot_pseudotime()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_pseudotime.md)
  : Plot pseudotime on the trajectory embedding
- [`sn_plot_lineage_probability()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_lineage_probability.md)
  : Plot lineage assignment probability
- [`sn_plot_dynamic_heatmap()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_dynamic_heatmap.md)
  : Plot fitted dynamic-gene trends as a heatmap
- [`sn_plot_gene_trend()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_gene_trend.md)
  : Plot fitted expression trends for selected genes
- [`sn_plot_branch_comparison()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_branch_comparison.md)
  : Plot branch-specific dynamic-gene evidence

## Spatial Analysis

- [`sn_run_spatial()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_spatial.md)
  : Unified spatial workflow dispatcher
- [`sn_find_spatial_features()`](https://zerostwo.github.io/shennong/dev/reference/sn_find_spatial_features.md)
  : Find spatially variable features
- [`sn_find_spatial_domains()`](https://zerostwo.github.io/shennong/dev/reference/sn_find_spatial_domains.md)
  : Identify spatial domains
- [`sn_run_spatial_neighborhood()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_spatial_neighborhood.md)
  : Analyze spatial neighborhoods
- [`sn_run_spatial_deconvolution()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_spatial_deconvolution.md)
  : Run spatial deconvolution through cell2location
- [`sn_run_spatial_mapping()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_spatial_mapping.md)
  : Map single cells to space through Tangram
- [`sn_integrate_spatial()`](https://zerostwo.github.io/shennong/dev/reference/sn_integrate_spatial.md)
  : Integrate spatial samples with an explicit backend adapter
- [`sn_run_spatial_communication()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_spatial_communication.md)
  : Add spatial distance evidence to a communication result
- [`sn_plot_spatial()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_spatial.md)
  : Plot spatial coordinates colored by metadata
- [`sn_plot_spatial_feature()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_spatial_feature.md)
  : Plot expression or numeric metadata in spatial coordinates
- [`sn_plot_spatial_domain()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_spatial_domain.md)
  : Plot spatial-domain assignments
- [`sn_plot_spatial_svg()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_spatial_svg.md)
  : Plot spatial-feature statistics
- [`sn_plot_spatial_neighborhood()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_spatial_neighborhood.md)
  : Plot spatial-neighborhood enrichment or co-occurrence
- [`sn_plot_spatial_deconvolution()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_spatial_deconvolution.md)
  : Plot spatial deconvolution proportions or abundances
- [`sn_plot_spatial_communication()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_spatial_communication.md)
  : Plot spatially constrained communication

## Composition and Comparative Analysis

- [`sn_check_sample_design()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_sample_design.md)
  : Check the sample design before a replicated comparison
- [`sn_test_abundance()`](https://zerostwo.github.io/shennong/dev/reference/sn_test_abundance.md)
  : Test differential abundance across biological samples
- [`sn_plot_abundance()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_abundance.md)
  : Plot differential-abundance effects
- [`sn_prioritize_states()`](https://zerostwo.github.io/shennong/dev/reference/sn_prioritize_states.md)
  : Prioritize phenotype-responsive or rare cell states
- [`sn_plot_state_priority()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_state_priority.md)
  : Plot cell-state priority scores
- [`sn_run_scissor()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_scissor.md)
  : Run phenotype-guided Scissor cell selection
- [`sn_plot_scissor()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_scissor.md)
  : Plot a unified Scissor result
- [`sn_calculate_composition()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_composition.md)
  : Calculate composition proportions
- [`sn_calculate_roe()`](https://zerostwo.github.io/shennong/dev/reference/sn_calculate_roe.md)
  : Calculate observed-over-expected enrichment
- [`sn_compare_composition()`](https://zerostwo.github.io/shennong/dev/reference/sn_compare_composition.md)
  : Compare sample-level composition between groups
- [`sn_run_milo()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_milo.md)
  : Run neighborhood differential abundance testing with miloR
- [`sn_store_milo()`](https://zerostwo.github.io/shennong/dev/reference/sn_store_milo.md)
  : Store a miloR differential-abundance result on a Seurat object
- [`sn_get_milo_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_milo_result.md)
  : Retrieve a stored miloR result from a Seurat object
- [`sn_run_bulk_deconvolution()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_bulk_deconvolution.md)
  : Run bulk RNA-seq deconvolution with single-cell references
- [`sn_set_cibersortx_credentials()`](https://zerostwo.github.io/shennong/dev/reference/sn_set_cibersortx_credentials.md)
  : Store local CIBERSORTx credentials for container execution
- [`sn_store_deconvolution()`](https://zerostwo.github.io/shennong/dev/reference/sn_store_deconvolution.md)
  : Store a deconvolution result on a Seurat object
- [`sn_get_deconvolution_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_deconvolution_result.md)
  : Retrieve a stored deconvolution result from a Seurat object

## Bulk Transcriptomics

- [`sn_run_bulk()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_bulk.md)
  : Run a bulk transcriptomics workflow

- [`sn_assess_bulk_qc()`](https://zerostwo.github.io/shennong/dev/reference/sn_assess_bulk_qc.md)
  : Assess bulk transcriptomics sample quality

- [`sn_find_bulk_de()`](https://zerostwo.github.io/shennong/dev/reference/sn_find_bulk_de.md)
  : Find differential expression in bulk transcriptomics data

- [`sn_deconvolve_bulk()`](https://zerostwo.github.io/shennong/dev/reference/sn_deconvolve_bulk.md)
  :

  Deprecated alias of
  [`sn_run_bulk_deconvolution()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_bulk_deconvolution.md)

- [`sn_score_bulk_pathways()`](https://zerostwo.github.io/shennong/dev/reference/sn_score_bulk_pathways.md)
  : Score pathways in bulk expression samples

- [`sn_run_wgcna()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_wgcna.md)
  : Run weighted gene co-expression network analysis

- [`sn_run_survival()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_survival.md)
  : Run Cox proportional-hazards models for bulk features

- [`sn_run_clinical_association()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_clinical_association.md)
  : Associate bulk features with clinical variables

- [`sn_plot_bulk_qc()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_bulk_qc.md)
  : Plot bulk sample quality metrics

- [`sn_plot_bulk_pca()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_bulk_pca.md)
  : Plot bulk sample PCA

- [`sn_plot_sample_correlation()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_sample_correlation.md)
  : Plot bulk sample correlation

- [`sn_plot_bulk_de()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_bulk_de.md)
  : Plot bulk differential expression

- [`sn_plot_wgcna()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_wgcna.md)
  : Plot WGCNA modules or trait associations

- [`sn_plot_survival()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_survival.md)
  : Plot bulk survival associations

## Communication and Regulatory Activity

- [`sn_run_cell_communication()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_cell_communication.md)
  : Run cell-cell communication inference
- [`sn_store_cell_communication()`](https://zerostwo.github.io/shennong/dev/reference/sn_store_cell_communication.md)
  : Store a cell-cell communication result on a Seurat object
- [`sn_get_cell_communication_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_cell_communication_result.md)
  : Retrieve a stored cell-cell communication result
- [`sn_plot_communication()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_communication.md)
  : Plot standardized cell-cell communication results
- [`sn_plot_ligand_target()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_ligand_target.md)
  : Plot NicheNet or MultiNicheNet ligand-target evidence
- [`sn_plot_communication_comparison()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_communication_comparison.md)
  : Plot sample-aware differential communication effects
- [`sn_run_regulatory_activity()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_regulatory_activity.md)
  : Infer transcription-factor or pathway activity
- [`sn_store_regulatory_activity()`](https://zerostwo.github.io/shennong/dev/reference/sn_store_regulatory_activity.md)
  : Store regulatory activity results on a Seurat object
- [`sn_get_regulatory_activity_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_regulatory_activity_result.md)
  : Retrieve stored regulatory activity results

## CNV, Malignancy, and Metabolism

- [`sn_run_cnv()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_cnv.md)
  : Run copy-number and malignancy analysis

- [`sn_plot_cnv()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_cnv.md)
  : Plot CNV, malignancy, and subclone results

- [`sn_get_metabolic_signatures()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_metabolic_signatures.md)
  : Retrieve curated core metabolic signatures

- [`sn_metabolic_signatures()`](https://zerostwo.github.io/shennong/dev/reference/sn_metabolic_signatures.md)
  :

  Deprecated alias of
  [`sn_get_metabolic_signatures()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_metabolic_signatures.md)

- [`sn_run_metabolism()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_metabolism.md)
  : Run unified single-cell metabolic activity analysis

- [`sn_plot_metabolism()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_metabolism.md)
  : Plot metabolic pathway activity and differential results

## Interpretation and Reporting

- [`sn_get_de_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_de_result.md)
  : Retrieve a DE result table

- [`sn_get_enrichment_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_enrichment_result.md)
  : Retrieve an enrichment result table

- [`sn_get_interpretation_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_interpretation_result.md)
  : Retrieve a stored interpretation result from a Seurat object

- [`sn_store_enrichment()`](https://zerostwo.github.io/shennong/dev/reference/sn_store_enrichment.md)
  : Store an enrichment result on a Seurat object

- [`sn_prepare_annotation_evidence()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_annotation_evidence.md)
  : Prepare cluster-annotation evidence from a Seurat object

- [`sn_prepare_de_evidence()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_de_evidence.md)
  : Prepare differential-expression evidence from a stored DE result

- [`sn_prepare_enrichment_evidence()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_enrichment_evidence.md)
  : Prepare enrichment evidence

- [`sn_prepare_results_evidence()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_results_evidence.md)
  : Prepare manuscript-style results evidence

- [`sn_build_prompt()`](https://zerostwo.github.io/shennong/dev/reference/sn_build_prompt.md)
  : Build an LLM prompt from structured Shennong evidence

- [`sn_test_llm_provider()`](https://zerostwo.github.io/shennong/dev/reference/sn_test_llm_provider.md)
  : Test whether an ellmer-backed LLM provider is reachable and usable

- [`sn_make_ellmer_provider()`](https://zerostwo.github.io/shennong/dev/reference/sn_make_ellmer_provider.md)
  :

  Create an ellmer-backed provider for Shennong interpretation helpers

- [`sn_run_llm()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_llm.md)
  : Run an LLM provider on a prepared message list

- [`sn_interpret_annotation()`](https://zerostwo.github.io/shennong/dev/reference/sn_interpret_annotation.md)
  : Interpret cluster markers for cell-type annotation

- [`sn_interpret_de()`](https://zerostwo.github.io/shennong/dev/reference/sn_interpret_de.md)
  : Interpret a stored differential-expression result

- [`sn_interpret_enrichment()`](https://zerostwo.github.io/shennong/dev/reference/sn_interpret_enrichment.md)
  : Interpret a stored enrichment result

- [`sn_write_results()`](https://zerostwo.github.io/shennong/dev/reference/sn_write_results.md)
  : Write a manuscript-style results summary from stored analysis
  outputs

- [`sn_write_figure_legend()`](https://zerostwo.github.io/shennong/dev/reference/sn_write_figure_legend.md)
  : Write a figure legend from stored analysis outputs

- [`sn_write_presentation_summary()`](https://zerostwo.github.io/shennong/dev/reference/sn_write_presentation_summary.md)
  : Write a presentation-style summary from stored analysis outputs

## Visualization

- [`sn_list_plot_methods()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_plot_methods.md)
  : List result-aware plot methods

- [`sn_plot_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_result.md)
  : Plot a stored or direct Shennong analysis result

- [`sn_plot_distribution()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_distribution.md)
  : Plot numeric distributions from Seurat metadata, expression, or
  tables

- [`sn_plot_association()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_association.md)
  : Plot a numeric association or sample-to-sample expression
  correlation

- [`sn_list_plot_styles()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_plot_styles.md)
  : List publication-inspired themes and structural plotting styles

- [`sn_plot_matrix()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_matrix.md)
  : Plot a supplied quantitative matrix or bubble matrix

- [`sn_plot_effect()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_effect.md)
  : Plot supplied effect estimates, confidence intervals or signed
  scores

- [`sn_plot_overlap()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_overlap.md)
  : Plot exact set intersections as an UpSet panel

- [`sn_plot_network()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_network.md)
  : Plot a supplied cell association or cellular-module network

- [`sn_list_figure_profiles()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_figure_profiles.md)
  : List publication figure profiles

- [`sn_get_figure_spec()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_figure_spec.md)
  : Inspect or calculate a Shennong figure specification

- [`sn_figure_spec()`](https://zerostwo.github.io/shennong/dev/reference/sn_figure_spec.md)
  :

  Deprecated alias of
  [`sn_get_figure_spec()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_figure_spec.md)

- [`sn_recommend_figure_size()`](https://zerostwo.github.io/shennong/dev/reference/sn_recommend_figure_size.md)
  : Recommend output dimensions for a figure

- [`sn_apply_figure_profile()`](https://zerostwo.github.io/shennong/dev/reference/sn_apply_figure_profile.md)
  : Apply a generic publication profile to a plot

- [`sn_validate_figure()`](https://zerostwo.github.io/shennong/dev/reference/sn_validate_figure.md)
  : Validate a Shennong figure before export

- [`sn_save_figure()`](https://zerostwo.github.io/shennong/dev/reference/sn_save_figure.md)
  : Save a publication figure with deterministic dimensions

- [`sn_export_figure()`](https://zerostwo.github.io/shennong/dev/reference/sn_export_figure.md)
  : Export a publication figure

- [`sn_export_figure_bundle()`](https://zerostwo.github.io/shennong/dev/reference/sn_export_figure_bundle.md)
  : Export a figure, source data, specification, and manifest bundle

- [`sn_plot_qc()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_qc.md)
  : Plot QC assessment summaries

- [`sn_plot_qc_thresholds()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_qc_thresholds.md)
  : Plot cell-level QC thresholds

- [`sn_plot_doublets()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_doublets.md)
  : Plot doublet classifications in an embedding

- [`sn_plot_ambient_correction()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_ambient_correction.md)
  : Plot ambient RNA correction totals

- [`sn_plot_hvg()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_hvg.md)
  : Plot highly variable feature diagnostics

- [`sn_plot_elbow()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_elbow.md)
  : Plot PCA elbow diagnostics

- [`sn_plot_cluster_tree()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_cluster_tree.md)
  : Plot cluster transitions across resolutions

- [`sn_plot_resolution_sweep()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_resolution_sweep.md)
  : Plot a clustering resolution sweep

- [`sn_plot_integration()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_integration.md)
  : Plot integration assessment metrics

- [`sn_plot_reference_projection()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_reference_projection.md)
  : Plot reference annotation projection

- [`sn_plot_de()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_de.md)
  : Plot a differential-expression result

- [`sn_plot_enrichment()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_enrichment.md)
  : Plot enrichment results

- [`sn_plot_gsea()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_gsea.md)
  : Plot a GSEA running-score curve or summary

- [`sn_plot_dim()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_dim.md)
  : Create a dimensionality reduction plot for categorical data

- [`sn_get_plot_camera()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_plot_camera.md)
  : Retrieve a reproducible 3D embedding camera

- [`sn_plot_feature()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_feature.md)
  : Plot feature expression in reduced dimensions

- [`sn_plot_heatmap()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_heatmap.md)
  : Plot a heatmap for selected genes or features

- [`sn_plot_violin()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_violin.md)
  : Plot a violin plot with categorical groups

- [`sn_plot_dot()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_dot.md)
  : Plot a dot plot with categorical groups

- [`sn_plot_boxplot()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_boxplot.md)
  : Create a boxplot from a data frame

- [`sn_plot_barplot()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_barplot.md)
  : Create a bar plot from a data frame

- [`sn_plot_composition()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_composition.md)
  : Plot metadata-driven composition summaries

- [`sn_plot_sankey()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_sankey.md)
  : Plot a Sankey diagram with a publication-style preset

- [`sn_plot_bar()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_bar.md)
  : Plot composition bars with string column names

- [`sn_plot_sample_bar()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_sample_bar.md)
  : Plot sample-level composition summaries with string column names

- [`sn_plot_sample_boxplot()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_sample_boxplot.md)
  : Plot sample-level composition boxes with string column names

- [`sn_plot_histogram()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_histogram.md)
  : Plot metadata histograms with string column names

- [`sn_plot_milo()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_milo.md)
  : Plot miloR neighborhood differential-abundance results

- [`sn_list_palettes()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_palettes.md)
  : List available color palettes

- [`sn_get_palette()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_palette.md)
  : Resolve a palette into explicit colors

## Utilities and Project Setup

- [`sn_check_version()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_version.md)
  : Check whether Shennong is up to date

- [`sn_install_shennong()`](https://zerostwo.github.io/shennong/dev/reference/sn_install_shennong.md)
  : Install Shennong from CRAN, GitHub, or a local source

- [`sn_check_file()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_file.md)
  : Check if files exist

- [`sn_get_codex_skill_path()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_codex_skill_path.md)
  : Return installed Shennong Codex asset paths

- [`sn_get_mcp_server_config()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_mcp_server_config.md)
  : Return a stdio configuration for the Shennong MCP server

- [`sn_mcp_server_config()`](https://zerostwo.github.io/shennong/dev/reference/sn_mcp_server_config.md)
  :

  Deprecated alias of
  [`sn_get_mcp_server_config()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_mcp_server_config.md)

- [`sn_run_mcp_server()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_mcp_server.md)
  : Run the read-only Shennong MCP server over stdio

- [`sn_mcp_server()`](https://zerostwo.github.io/shennong/dev/reference/sn_mcp_server.md)
  :

  Deprecated alias of
  [`sn_run_mcp_server()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_mcp_server.md)

- [`sn_list_dependencies()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_dependencies.md)
  : List Shennong runtime and recommended R package dependencies

- [`sn_install_dependencies()`](https://zerostwo.github.io/shennong/dev/reference/sn_install_dependencies.md)
  : Install missing Shennong dependencies in one step

- [`sn_check_pixi()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_pixi.md)
  [`sn_install_pixi()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_pixi.md)
  [`sn_ensure_pixi()`](https://zerostwo.github.io/shennong/dev/reference/sn_check_pixi.md)
  : Check, install, and configure pixi for Shennong Python backends

- [`sn_get_pixi_paths()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_pixi_paths.md)
  : Inspect Shennong pixi runtime paths

- [`sn_pixi_paths()`](https://zerostwo.github.io/shennong/dev/reference/sn_pixi_paths.md)
  :

  Deprecated alias of
  [`sn_get_pixi_paths()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_pixi_paths.md)

- [`sn_list_pixi_environments()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_pixi_environments.md)
  : List bundled pixi environment configs

- [`sn_get_pixi_config_path()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_pixi_config_path.md)
  : Locate a bundled pixi config

- [`sn_pixi_config_path()`](https://zerostwo.github.io/shennong/dev/reference/sn_pixi_config_path.md)
  :

  Deprecated alias of
  [`sn_get_pixi_config_path()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_pixi_config_path.md)

- [`sn_prepare_pixi_environment()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_pixi_environment()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_scvi()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_scanvi()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_mmochi()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_scarches()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_scpoli()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_infercnvpy()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_trajectory()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_cellphonedb()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_cell2location()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_tangram()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_squidpy()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_spatialdata()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  [`sn_call_stlearn()`](https://zerostwo.github.io/shennong/dev/reference/sn_prepare_pixi_environment.md)
  : Prepare or call a Shennong pixi environment

- [`sn_detect_accelerator()`](https://zerostwo.github.io/shennong/dev/reference/sn_detect_accelerator.md)
  : Detect local accelerator support for pixi-managed Python methods

- [`sn_configure_pixi_mirror()`](https://zerostwo.github.io/shennong/dev/reference/sn_configure_pixi_mirror.md)
  : Configure pixi mirrors for Shennong runtime environments

- [`sn_initialize_project()`](https://zerostwo.github.io/shennong/dev/reference/sn_initialize_project.md)
  : Initialize a Shennong analysis project

- [`sn_install_codex_skill()`](https://zerostwo.github.io/shennong/dev/reference/sn_install_codex_skill.md)
  : Install the bundled Shennong Codex skill for end-user agents

- [`sn_set_path()`](https://zerostwo.github.io/shennong/dev/reference/sn_set_path.md)
  : Create a directory path if needed
