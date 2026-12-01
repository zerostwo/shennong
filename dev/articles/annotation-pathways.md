# Markers, signatures, pathways, and annotation

For a small, complete marker and enrichment walkthrough, start with
[Differential expression and
enrichment](https://zerostwo.github.io/shennong/dev/articles/differential-expression.md).
This guide adds real-data annotation, feature classes, and pathway
interpretation.

After clustering, users usually ask three linked questions:

1.  Which genes define each cluster?
2.  Which known signatures or pathways explain those genes?
3.  How can the evidence be reused for plots and annotation?

Shennong stores DE and enrichment results on the Seurat object so the
same tables can feed dot plots, interpretation prompts, and later
reports.

All core results below are computed from the public Kotliarov PBMC
CITE-seq fixture. Its 20 `real_sample` values are the biological
replicates, `real_response` is constant within each sample, and RNA and
ADT measurements remain aligned. No donor, condition, or cell-label
column is fabricated.

## Cluster the real PBMC cells and find markers

``` r

library(Shennong)
library(Seurat)
library(dplyr)

pbmc <- qs2::qs_read(real_data_file)

pbmc <- sn_run_cluster(
  object = pbmc,
  normalization_method = "seurat",
  nfeatures = 1500,
  dims = 1:15,
  resolution = 0.6,
  species = "human",
  verbose = FALSE
)

pbmc <- sn_find_de(
  object = pbmc,
  analysis = "markers",
  group_by = "seurat_clusters",
  layer = "data",
  min_pct = 0.25,
  logfc_threshold = 0.25,
  result_id = "cluster_markers",
  return_object = TRUE,
  verbose = FALSE
)

table(pbmc$seurat_clusters, pbmc$real_response)
```

The result is stored in the canonical Shennong result registry.
`result_id` is the explicit stable key used consistently by
[`sn_list_results()`](https://zerostwo.github.io/shennong/dev/reference/sn_list_results.md)
and
[`sn_get_result()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_result.md).
Retrieve the result by ID instead of relying on a temporary variable
from an earlier script.

``` r

marker_tbl <- sn_get_de_result(
  pbmc,
  result_id = "cluster_markers",
  top_n = 5
)

head(marker_tbl)
sn_list_results(pbmc, type = "de")
marker_result <- sn_get_result(pbmc, type = "de", result_id = "cluster_markers")
marker_result$input[c(
  "assay", "layer", "tested_features_count", "tested_features_source"
)]
```

## Prioritize interpretable marker classes

Marker tables often contain hundreds of significant genes. Use
[`sn_annotate_de_features()`](https://zerostwo.github.io/shennong/dev/reference/sn_annotate_de_features.md)
to flag marker genes that are especially useful for mechanistic
interpretation or validation, such as transcription factors, surface or
plasma-membrane genes, cytokines, and chemokines. When called on a
Seurat object, the annotated table is stored as another DE result, so it
can be discovered and retrieved with the same result helpers.

The real-data website build uses the bounded local panel below so
documentation never downloads the current MSigDB snapshot. In a research
project, freeze a project-specific resource the same way, or materialize
`msigdbr` outside the analysis run and record its version.

``` r

feature_class_resource <- data.frame(
  gene = c(
    "TCF7", "LEF1", "GATA3", "TBX21", "SPI1",
    "CD3D", "CD4", "CD8A", "MS4A1", "CD14", "FCGR3A", "IL7R", "CCR7",
    "IFNG", "TNF", "IL32",
    "CCL5", "CCL4", "CXCL8"
  ),
  feature_class = c(
    rep("transcription_factor", 5),
    rep("surface_membrane", 8),
    rep("cytokine", 3),
    rep("chemokine", 3)
  ),
  feature_class_source = "article-local curated immune marker panel"
)

pbmc <- sn_annotate_de_features(
  pbmc,
  source_result_id = "cluster_markers",
  species = "human",
  resource = "custom",
  custom_resource = feature_class_resource
)

sn_list_results(pbmc)

sn_get_de_result(
  pbmc,
  result_id = "cluster_markers_feature_classes",
  top_n = 5
) |>
  dplyr::select(
    cluster,
    gene,
    avg_log2FC,
    feature_classes,
    starts_with("is_")
  ) |>
  head()
```

## Plot stored markers without hand-copying gene lists

Because the DE result is stored,
[`sn_plot_dot()`](https://zerostwo.github.io/shennong/dev/reference/sn_plot_dot.md)
can select top markers per cluster directly.

``` r

sn_plot_dot(
  x = pbmc,
  features = "top_markers",
  result_id = "cluster_markers",
  n = 4,
  group_by = "seurat_clusters",
  palette = "RdBu",
  title = "Top markers in the real PBMC subset"
)
```

For canonical checks, pass marker genes explicitly.

``` r

sn_plot_dot(
  x = pbmc,
  features = c("IL7R", "CCR7", "MS4A1", "CD79A", "LYZ", "S100A8", "NKG7"),
  group_by = "seurat_clusters",
  palette = "Purples",
  direction = 1,
  title = "Canonical PBMC markers"
)
```

## Run traceable reference annotation

[`sn_run_annotation()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_annotation.md)
is the stable annotation entry point. It dispatches to a reference
backend (default `method = "singleR"`), stores per-cell labels with
backend scores, summarizes each `group_by` group by its modal predicted
label, assigns hierarchical labels from the bundled marker-atlas
hierarchy, and maps known labels to a versioned Cell Ontology snapshot.

Because the fixture ships no author-provided cell labels, the demo below
uses CellTypist’s pretrained immune atlas as an external labeling
source. The chunk runs only when the CellTypist command-line tool is
installed.

``` r

pbmc <- sn_run_celltypist(pbmc, model = "Immune_All_Low.pkl", quiet = TRUE)
pbmc <- sn_run_annotation(
  pbmc,
  group_by = "seurat_clusters",
  method = "singleR",
  reference = subset(pbmc, cells = sample(colnames(pbmc), floor(ncol(pbmc) / 5))),
  reference_label_by = "majority_voting",
  species = "human",
  tissue = "peripheral blood",
  ontology = TRUE,
  result_id = "pbmc_annotated"
)

annotation_index <- sn_list_results(pbmc, type = "annotation")
annotation_index

annotation <- sn_get_result(
  pbmc,
  type = "annotation",
  result_id = "pbmc_annotated"
)

# Result fields and actual metadata names, including suffixes for existing columns.
annotation$tables$metadata_columns
head(annotation$tables$backend_predictions)
head(annotation$tables$clusters)
head(annotation$tables$cells)
annotation$diagnostics

sn_plot_reference_projection(
  pbmc,
  result_id = "pbmc_annotated",
  reduction = "umap",
  color_by = "prediction"
)
```

SingleR records the upstream label in `backend_predictions$prediction`,
the pruned label in `pruned_label`, and the rejection flag in `pruned`.
A rejected cell has `prediction = "unassigned"` and
`low_confidence = TRUE` in the cell table. With pruning disabled, the
raw prediction supplies the cell label. Annotation output names receive
unique suffixes when the object already has a corresponding metadata
column.

Every final label remains linked to its backend score, reference
coverage, and provenance. LLM helpers can explain this evidence but
cannot replace the stored computational label. Review uncertain
assignments before using them as biological truth.

`confidence_threshold` is an optional backend-specific cutoff, not a
universal probability threshold: calibrate it for the chosen
method/reference before setting it. Missing, non-finite, non-positive,
or explicitly unassigned scores remain low confidence and are not
imputed to zero. The stored parameters mark the confidence scale as
`backend_specific`.

``` r

pbmc <- sn_run_annotation(
  pbmc,
  group_by = "seurat_clusters",
  method = "singleR",
  reference = reference,
  reference_label_by = "cell_type",
  confidence_threshold = validated_singleR_cutoff,
  result_id = "pbmc_annotated"
)
```

``` r

sn_review_annotation(pbmc, "pbmc_annotated")

sn_plot_annotation_confidence(
  pbmc,
  result_id = "pbmc_annotated",
  level = "cluster"
)
```

If trusted cell-level labels are present, a confusion heatmap makes
disagreements visible. This fixture has no author-curated cell-type
truth column, so no confusion matrix is presented as an accuracy
estimate or biological ground truth.

Ontology mapping can also be inspected directly. The `all` profile
reports the versioned mappings for the stored labels without changing
the annotation.

``` r

sn_map_cell_ontology(
  unique(annotation$tables$clusters$prediction),
  strict = FALSE
)
```

## Choose a reference backend deliberately

Use `sn_list_methods("annotation")` and
[`sn_get_method_status()`](https://zerostwo.github.io/shennong/dev/reference/sn_get_method_status.md)
to inspect current availability. Reference methods should not be used
when tissue, disease, species, assay chemistry, or cell-state coverage
is badly mismatched; a high similarity to an incomplete reference is not
evidence that the missing cell type is absent.

| Backend | Best use | Input and runtime | Stored output |
|----|----|----|----|
| SingleR | Default reference prediction with per-label scores | Query and annotated Seurat/SummarizedExperiment reference; CPU; optional `SingleR` | Full score evidence, pruned label, delta, coverage |
| CellTypist | External pretrained immune atlases | Counts plus model; CPU CLI on `PATH` | Original label columns and confidence evidence |
| Seurat | Anchor transfer from a compatible Seurat reference | Query/reference assays and labels; CPU; optional `Seurat` | Transferred labels and all returned score columns |
| Symphony | Repeated mapping to a compressed atlas | Built reference or Seurat reference; CPU; optional `symphony` | kNN confidence and mapped embedding |
| scmap | Conservative projection to indexed expression centroids | Shared features and annotated reference; CPU; optional `scmap` | Label, similarity, and unassigned status |
| scANVI | Semi-supervised mapping with batch structure | Raw counts, labels, batch metadata; CPU or CUDA through pixi | Labels and managed backend artifacts |
| PopV | Multi-algorithm consensus vote for highest-confidence reference annotation | Raw counts, annotated reference; CPU through pixi (`sn_prepare_pixi_environment("popv")`) | Consensus label, per-algorithm votes, and agreement score |

Backend-specific functions stay internal rather than creating parallel
result types. Select the backend with `sn_run_annotation(method = ...)`
and retrieve every result with the same
`sn_get_result(object, "annotation", result_id)` contract.

PopV exports only the required reference label and requested batch
columns. Its default raw-count run is package-owned and removed after
import; an explicit empty `backend_control$popv$output_dir` opts into
retained backend artifacts.

The underlying methods should be cited in publications: SingleR (Aran et
al., 2019), CellTypist (Dominguez Conde et al., 2022), Seurat mapping
(Hao et al., 2021), Symphony (Kang et al., 2021), scmap (Kiselev et al.,
2018), scANVI (Xu et al., 2021), and PopV (Heidari et al., Nature
Communications 2024). Cell Ontology identifiers come from the bundled
2026-06-08 CL snapshot; verify current author and ontology guidelines
when preparing a submission.

The optional reference examples split the 20 real biological samples
into non-overlapping reference and query sets. They run only in the
`all` profile when the requested backend is installed.

``` r

reference_samples <- sort(unique(as.character(pbmc$real_sample)))[seq(1, 20, by = 2)]
reference_cells <- colnames(pbmc)[pbmc$real_sample %in% reference_samples]
reference <- subset(pbmc, cells = reference_cells)
query <- subset(pbmc, cells = setdiff(colnames(pbmc), reference_cells))

query_singleR <- sn_run_annotation(
  query,
  group_by = "seurat_clusters",
  method = "singleR",
  reference = reference,
  reference_label_by = "pbmc_annotated_label",
  species = "human",
  result_id = "kotliarov_reference_singleR"
)

reference_result <- sn_get_result(
  query_singleR,
  type = "annotation",
  result_id = "kotliarov_reference_singleR"
)

head(reference_result$tables$backend_predictions)
head(reference_result$tables$evidence)
```

## Transfer labels from a reference

Marker tables are useful when you want to name clusters manually. When a
trusted reference already exists,
[`sn_transfer_labels()`](https://zerostwo.github.io/shennong/dev/reference/sn_transfer_labels.md)
follows Seurat’s anchor workflow and writes the projected label plus a
confidence score back to the query metadata. The wrapper keeps the
source label and transfer settings in `query@misc$label_transfer`, so
the annotation is not just a loose metadata column. The example below
uses the reference labels computed above as the reference annotation and
keeps the reference/query biological samples disjoint. These are
computational labels, not author-provided truth.

``` r

reference_samples <- sort(unique(as.character(pbmc$real_sample)))[seq(1, 20, by = 2)]
reference_cells <- colnames(pbmc)[pbmc$real_sample %in% reference_samples]
reference <- subset(pbmc, cells = reference_cells)
query <- subset(pbmc, cells = setdiff(colnames(pbmc), reference_cells))

query <- sn_transfer_labels(
  object = query,
  reference = reference,
  label_by = "pbmc_annotated_label",
  prediction_prefix = "kotliarov_reference",
  dims = 1:15,
  verbose = FALSE
)

table(query$kotliarov_reference_label, query$real_response)
head(query[[]][, c(
  "real_sample", "real_response",
  "kotliarov_reference_label", "kotliarov_reference_score"
)])
```

The result ID defaults to the requested prefix or `"label_transfer"`. If
the metadata already contain prediction columns with that prefix,
Shennong keeps them and records the new columns under a numbered prefix.
Read `parameters$prediction_columns` to find the columns from this run.
The projection accepts earlier transfers that stored their labels in
`tables$primary`.

``` r

sn_list_results(query, type = "annotation")
transferred <- sn_get_result(query, "annotation", "kotliarov_reference")
transferred$parameters$prediction_columns
head(transferred$tables$primary)
if ("pca" %in% names(query@reductions)) {
  sn_plot_reference_projection(query, "kotliarov_reference", reduction = "pca")
}
```

The mapped query labels carry label-transfer provenance in
`query@misc$label_transfer`. To compare them with the stored annotation
result, place only those mapped query labels back into a cell-aligned
metadata vector; reference cells remain missing and are excluded from
the contingency table.

``` r

reference_mapped_labels <- stats::setNames(
  rep(NA_character_, ncol(pbmc)),
  colnames(pbmc)
)
reference_mapped_labels[colnames(query)] <- as.character(
  query$kotliarov_reference_label
)
pbmc$kotliarov_reference_label <- unname(
  reference_mapped_labels[colnames(pbmc)]
)

sn_plot_annotation_confusion(
  pbmc,
  truth = "kotliarov_reference_label",
  result_id = "pbmc_annotated"
)
```

The same query-first interface can use Coralysis reference mapping when
the reference was trained with
`sn_run_cluster(integration_method = "coralysis")`. By default, Shennong
keeps the native Coralysis-trained SingleCellExperiment and PCA model
under `reference@misc$coralysis`, so the returned object can be used
directly as a label-transfer reference.

``` r

reference <- sn_run_cluster(
  reference,
  batch_by = "real_batch",
  integration_method = "coralysis",
  normalization_method = "seurat",
  verbose = FALSE
)

query <- sn_transfer_labels(
  object = query,
  reference = reference,
  label_by = "pbmc_annotated_label",
  method = "coralysis",
  prediction_prefix = "coral_reference",
  transfer_control = list(k.nn = 10),
  verbose = FALSE
)

table(query$coral_reference_label, query$real_response)
```

For durable handoffs, prepare a compact transfer-ready reference instead
of saving the full analysis object. Coralysis references keep the
trained models, PCA model, feature names, and selected labels while
dropping the large reference assay matrices and joint-probability
tables.

The core profile also builds a compact Seurat reference in a temporary
path, then maps the same disjoint query samples back to it. No local
fixture or reference object is written into the repository.

``` r

compact_path <- tempfile(fileext = ".qs2")
compact_reference <- sn_prepare_label_transfer_reference(
  reference,
  label_by = "pbmc_annotated_label",
  method = "seurat",
  path = compact_path,
  overwrite = TRUE
)

compact_query <- sn_transfer_labels(
  object = query,
  reference = compact_reference,
  label_by = "pbmc_annotated_label",
  prediction_prefix = "compact_reference",
  dims = 1:15,
  verbose = FALSE
)

data.frame(
  reference_cells = ncol(compact_reference),
  query_cells = ncol(compact_query),
  labels_transferred = sum(!is.na(compact_query$compact_reference_label))
)
```

## Discover and manage bundled signatures

Shennong ships a signature catalog so blocking genes, marker sets, and
report features do not need to be redefined in every analysis.

``` r

signature_index <- sn_list_signatures(species = "human")
head(signature_index)

immune_signatures <- sn_get_signatures(
  species = "human",
  category = c("mito", "ribo")
)

head(immune_signatures)
```

Custom signatures can be added, renamed, and deleted through the same
API. The example copies the shipped catalog to a temporary `.rda`,
exercises the full lifecycle with real PBMC genes, and leaves the
package catalog unchanged.

``` r

catalog_path <- tempfile(fileext = ".rda")
catalog_env <- new.env(parent = emptyenv())
utils::data(
  "shennong_signature_catalog",
  package = "Shennong",
  envir = catalog_env
)
save(
  list = "shennong_signature_catalog",
  file = catalog_path,
  envir = catalog_env,
  compress = "xz"
)

added_catalog <- sn_add_signature(
  species = "human",
  path = "custom/t_cell_activation",
  genes = c("IL7R", "CCR7", "LTB"),
  catalog_path = catalog_path,
  source = "project"
)

updated_catalog <- sn_update_signature(
  species = "human",
  path = "custom/t_cell_activation",
  rename_to = "naive_t_cell",
  catalog_path = catalog_path
)

deleted_catalog <- sn_delete_signature(
  species = "human",
  path = "custom/naive_t_cell",
  catalog_path = catalog_path
)

data.frame(
  operation = c("add", "update", "delete"),
  catalog = c(added_catalog, updated_catalog, deleted_catalog)
)
file.info(catalog_path)[, c("size", "mtime")]
```

## Score programs in cells and samples

[`sn_score_programs()`](https://zerostwo.github.io/shennong/dev/reference/sn_score_programs.md)
accepts named gene-set lists, program/gene tables, named gene vectors,
or bundled signature queries. UCell is the default for per-cell work
because its rank-based score works directly with sparse expression and
is less sensitive to dataset composition than a raw mean. AUCell is
useful when area-under-recovery-curve activity is the intended
statistic, but its ranking step is more expensive. GSVA and ssGSEA are
intended primarily for samples or aggregated groups; supply `group_by`
for large single-cell objects. The `mean` backend is dependency-free and
transparent, but it is more sensitive to assay scale and signature size.

Mean scoring also supports one cell or one aggregated group while
preserving all program names. Signature tables must include a program
column (`program`, `signature`, `set`, or `name`) and a gene column
(`gene`, `feature`, or `symbol`); a named list such as the example below
is an alternative.

``` r

immune_programs <- list(
  B_cell = c("MS4A1", "CD79A", "CD37", "CD74"),
  T_cell = c("CD3D", "CD3E", "TRAC", "LTB"),
  Myeloid = c("LYZ", "FCN1", "S100A8", "CTSS")
)

pbmc <- sn_score_programs(
  pbmc,
  signatures = immune_programs,
  method = "ucell",
  assay = "RNA",
  layer = "data",
  result_id = "immune_programs",
  min_genes = 2
)

program_result <- sn_get_result(
  pbmc,
  type = "program_scoring",
  result_id = "immune_programs"
)

program_result$tables$coverage
head(program_result$tables$scores)
```

UCell and AUCell require their optional Bioconductor packages and run on
CPU. GSVA/ssGSEA require `GSVA` and run on CPU; Shennong blocks per-cell
GSVA on more than 5,000 sparse columns unless users aggregate
explicitly. Cite UCell (Andreatta and Carmona, 2021), AUCell (Aibar et
al., 2017), GSVA (Hänzelmann et al., 2013), or ssGSEA (Barbie et al.,
2009) according to the selected backend.

``` r

sn_plot_program_activity(
  pbmc,
  result_id = "immune_programs",
  group_by = "seurat_clusters"
)

sn_plot_program_heatmap(
  pbmc,
  result_id = "immune_programs",
  group_by = "seurat_clusters"
)
```

For comparative studies, preserve the sample or patient as the
inferential unit.
[`sn_test_programs()`](https://zerostwo.github.io/shennong/dev/reference/sn_test_programs.md)
first averages cell scores within each sample/condition/stratum, then
runs the selected test; omitting `sample_by` is explicitly marked as
exploratory cell-level inference. Complete donor pairs sharing the same
`sample_by` ID across both conditions use paired Wilcoxon tests or
donor-adjusted limma models. Within a stratum, programs sharing the same
finite sample/condition profiles are fitted together so limma can
moderate their variances. A limma design with zero residual degrees of
freedom returns a missing p-value. The primary table records `paired`.
Partially paired designs raise an error; select complete donor pairs or
use independent biological sample IDs.

``` r

pbmc <- sn_test_programs(
  pbmc,
  source_result_id = "immune_programs",
  condition_by = "real_response",
  sample_by = "real_sample",
  group_by = "seurat_clusters",
  contrast = c("d0 high", "d0 low"),
  method = "wilcox",
  result_id = "immune_program_response"
)

sn_get_result(
  pbmc,
  type = "program_comparison",
  result_id = "immune_program_response"
)$tables$primary
```

## Run enrichment from stored marker results

[`sn_run_enrichment()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_enrichment.md)
can accept a gene vector, a ranked vector, a data frame, or a Seurat
object with stored DE results. For cluster markers, the Seurat-object
path is the most reproducible because the enrichment knows which DE
result it came from. When the stored DE table contains multiple
clusters/comparisons, Shennong preserves those groups automatically
rather than pooling their genes.
[`sn_find_de()`](https://zerostwo.github.io/shennong/dev/reference/sn_find_de.md)
records available candidates separately from features with finite
backend statistics before marker significance filtering. The union is
`input$tested_features`; `input$tested_features_by_comparison` retains
the cluster/subset-specific backgrounds. If `universe` is omitted,
stored-DE ORA uses each comparison’s own background. Known older
candidate-only records require rerunning DE or supplying an explicit
universe. Only legacy DE results without the field fall back to the
source assay feature space; that fallback is labeled explicitly, and an
unavailable assay causes a fail-closed request for an explicit universe.
The upstream `pvalueCutoff`, multiple-testing adjustment, and q-value
rules are retained.

``` r

pbmc <- sn_run_enrichment(
  x = pbmc,
  source_de_result_id = "cluster_markers",
  analysis = "ora",
  species = "human",
  database = "GOBP",
  result_id = "cluster_gobp",
  return_object = TRUE
)

pathways <- sn_get_enrichment_result(
  pbmc,
  result_id = "cluster_gobp",
  top_n = 5
)

head(pathways)

stored_pathways <- sn_get_result(
  pbmc,
  result_id = "cluster_gobp", type = "enrichment")
stored_pathways$parameters[c(
  "backend_versions", "pvalue_cutoff", "p_adjust_method",
  "qvalue_cutoff", "universe_source", "universe_size",
  "min_gs_size", "max_gs_size"
)]
stored_pathways$parameters$de_ora_selection
```

Pass `mapping = gene ~ cluster` and `universe = ...` when overriding
those stored-DE defaults deliberately. Standalone gene vectors and data
frames cannot reconstruct an assay background, so their confirmatory ORA
should supply the tested/detectable universe explicitly.

For ranked GSEA across one or several DE groups, map the ranking
statistic and optional grouping columns explicitly. A numeric score
without `|` produces one global ranking; adding `| cell_type` creates
one independently validated ranking per cell type. The source result,
analysis mode, and database form the automatic result ID, so this
example is stored as `cluster.gsea.H`.

``` r

pbmc <- sn_run_enrichment(
  x = pbmc,
  source_de_result_id = "cluster",
  mapping = gene ~ avg_log2FC | cell_type,
  species = "human",
  database = "H"
)

grouped_gsea <- sn_get_result(
  pbmc,
  result_id = "cluster.gsea.H", type = "enrichment")
head(grouped_gsea$tables$primary)
grouped_gsea$parameters$group_columns
```

GSEA should receive the broad signed ranking from each comparison, not
only adjusted-P-significant genes. When creating the source DE result,
use permissive feature filters such as `logfc_threshold = 0` and
`min_pct = 0` when the DE backend supports them, then let the enrichment
method evaluate the ranking.

If you already have a real enrichment table from another stage or tool,
store it with
[`sn_store_enrichment()`](https://zerostwo.github.io/shennong/dev/reference/sn_store_enrichment.md)
so the interpretation layer can find it. Here the retrieved Kotliarov GO
table is re-registered under a review-specific name; no placeholder term
or p-value is introduced.

``` r

review_terms <- pathways

pbmc <- sn_store_enrichment(
  object = pbmc,
  result = review_terms,
  result_id = "reviewed_cluster_gobp",
  analysis = "ora",
  database = "GOBP",
  species = "human",
  source_de_result_id = "cluster_markers",
  return_object = TRUE
)

head(sn_get_enrichment_result(pbmc, "reviewed_cluster_gobp"))
```

## Cell communication and regulatory activity

Cell communication should be run through a real backend rather than an
ad hoc ligand-receptor table.
[`sn_run_cell_communication()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_cell_communication.md)
keeps the same stored-result pattern used by DE and enrichment. Use
CellChat for a global interaction network, NicheNet when the question is
sender-to-receiver ligand activity, or LIANA when the optional LIANA
package is available and consensus scoring is preferred.

Communication and regulatory backends are part of the `all` profile.
They run only when their upstream R package and, for NicheNet, versioned
prior matrices are already available. Sample-aware comparisons use
`real_sample` as the inferential unit and `real_response` as its
sample-level phenotype.

``` r

pbmc <- sn_run_cell_communication(
  object = pbmc,
  method = "cellchat",
  group_by = "seurat_clusters",
  sample_by = "real_sample",
  condition_by = "real_response",
  contrast = c("d0 high", "d0 low"),
  species = "human",
  result_id = "cluster_cellchat"
)

cellchat_tbl <- sn_get_cell_communication_result(
  pbmc,
  result_id = "cluster_cellchat"
)

head(cellchat_tbl)
sn_plot_communication(pbmc, result_id = "cluster_cellchat", type = "bubble", n = 25)
```

NicheNet needs its ligand-target matrix and ligand-receptor network.
Shennong requires those priors explicitly so the output remains
traceable to the real NicheNet model rather than an inferred placeholder
network. Set `SHENNONG_NICHENET_LIGAND_TARGET` and
`SHENNONG_NICHENET_LR_NETWORK` to versioned local RDS files to enable
this extended chunk.

``` r

ligand_target_matrix <- readRDS(Sys.getenv("SHENNONG_NICHENET_LIGAND_TARGET"))
lr_network <- readRDS(Sys.getenv("SHENNONG_NICHENET_LR_NETWORK"))
cluster_levels <- names(sort(table(pbmc$seurat_clusters), decreasing = TRUE))
receiver_markers <- marker_tbl$gene[
  as.character(marker_tbl$cluster) == cluster_levels[[3]]
]

pbmc <- sn_run_cell_communication(
  object = pbmc,
  method = "nichenet",
  group_by = "seurat_clusters",
  sender = cluster_levels[1:2],
  receiver = cluster_levels[[3]],
  geneset = receiver_markers,
  background_genes = rownames(pbmc),
  sample_by = "real_sample",
  condition_by = "real_response",
  contrast = c("d0 high", "d0 low"),
  ligand_target_matrix = ligand_target_matrix,
  lr_network = lr_network,
  result_id = "sender_receiver_nichenet"
)

head(sn_get_cell_communication_result(pbmc, "sender_receiver_nichenet"))
```

For transcription-factor and pathway activity,
[`sn_run_regulatory_activity()`](https://zerostwo.github.io/shennong/dev/reference/sn_run_regulatory_activity.md)
uses fast footprint methods through `decoupleR`. DoRothEA reports TF
activity; PROGENy reports pathway activity.

``` r

pbmc <- sn_run_regulatory_activity(
  object = pbmc,
  method = "dorothea",
  group_by = "seurat_clusters",
  species = "human",
  result_id = "cluster_dorothea"
)

tf_activity <- sn_get_regulatory_activity_result(
  pbmc,
  result_id = "cluster_dorothea",
  sources = c("NFKB1", "STAT1")
)

head(tf_activity)
```

## Optional reference annotation with CellTypist

CellTypist is a Python command-line tool, so Shennong keeps it explicit.
When the input is a Seurat object, predictions are written back to
metadata. When the input is a file path, Shennong returns the prediction
table because there is no object to update.

Seurat counts are not converted to a dense data frame or CSV. Shennong
writes a sparse MatrixMarket bundle (`counts.mtx`, `genes.csv`, and
`cells.csv`) from the selected raw/count-like assay layer. The unified
`sn_run_annotation(method = "celltypist")` adapter defaults
independently to `counts` even though marker scoring uses `data`; a
custom corrected-count layer belongs in
`backend_control$celltypist$layer`. The default `transpose_input = TRUE`
keeps the exported matrix in gene-by-cell orientation and passes
CellTypist’s `--transpose-input` flag. Set it to `FALSE` only when a
cell-by-gene MatrixMarket export is required; the flag is then omitted.
This keeps the handoff proportional to the number of nonzero counts
instead of the full genes-by-cells rectangle.

For an existing file path, Shennong does not rewrite the matrix and does
not require the Seurat package. In that mode, `transpose_input` controls
only the CellTypist CLI flag, so it must match the orientation already
stored on disk. MatrixMarket and CSV paths must contain raw/count-like
values because CellTypist normalizes them internally; for `.h5ad`,
CellTypist instead expects its documented 10,000-count log-normalized
`X` or `raw.X` representation. Normalized/scaled Seurat layers fail
closed rather than returning a known double-normalized result. Workbook
output (`xlsx = TRUE`) is imported from CellTypist’s prediction sheet
through the optional `rio` dependency, and one-column small-cell
predictions remain valid even when majority voting was requested. When
the probability matrix is available, the probability of the selected
label is stored as a model-specific confidence column and used by
unified annotation. Missing or non-matching confidence is treated
conservatively as unresolved rather than as perfect confidence.

The CellTypist chunk additionally requires a local model path in
`SHENNONG_CELLTYPIST_MODEL` and an existing `celltypist` executable. The
article never downloads a model during pkgdown rendering.

``` r

pbmc <- sn_run_celltypist(
  x = pbmc,
  model = celltypist_model,
  assay = "RNA",
  layer = "counts",
  transpose_input = TRUE,
  over_clustering = "seurat_clusters",
  majority_voting = TRUE,
  quiet = TRUE
)

grep("celltypist", colnames(pbmc[[]]), value = TRUE, ignore.case = TRUE)
```

The intended pattern is evidence first, label second: markers and
pathways are computed and stored before automated or LLM-assisted
annotation consumes them.

## Audit scoring columns and DE backgrounds

For a partially measured assay, the result records the number of
measured cells. Group means use those cells, and the score metadata is
missing for cells outside the source layer.

Score metadata names remain readable but receive unique suffixes when
program names normalize to the same text or collide with existing
metadata. An explicit rerun with the same `result_id` and
`overwrite = TRUE` reuses its registered columns; an accidental
duplicate ID is rejected. Retrieve the mapping instead of reconstructing
sanitized names:

``` r

sn_list_results(pbmc, type = "program_scoring")
scoring <- sn_get_result(pbmc, "program_scoring", "immune_programs")
scoring$tables$metadata_columns
pbmc[[]][, scoring$tables$metadata_columns$column, drop = FALSE]

# A seed controls AUCell ranking ties without changing the caller's RNG.
pbmc <- sn_score_programs(pbmc, immune_programs, method = "aucell",
                         seed = 777, result_id = "aucell_seeded")
sn_get_result(pbmc, "program_scoring", "aucell_seeded")$parameters$seed

sn_list_results(pbmc, type = "de")
de <- sn_get_result(pbmc, "de", "cluster_markers")
de$input$candidate_features
head(de$input$tested_features_by_comparison)
```

`sn_find_de(analysis = "markers", subset_by = "cell_type")` preserves
the backend’s gene IDs and records each subset and cluster in that
background inventory. Changing an ORA mapping must preserve these
comparison columns, unless an explicit common `universe` is supplied.
