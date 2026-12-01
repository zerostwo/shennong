#' Retrieve measured-cell coverage of features in physical assay layers
#'
#' Measurements and denominators refer to each physical layer independently.
#' Values count as nonzero when finite and different from zero, including
#' negative values in transformed layers. Sparse implicit zeros are measured
#' when their row and column both belong to the layer. Missing or infinite
#' entries, absent features, and cells outside the layer are unmeasured.
#'
#' @param object A Seurat object.
#' @param features Unique, non-empty row names to look up, in the requested order.
#' @param assay One assay name. Defaults to the active assay.
#' @param layer One or more exact physical layer names, or NULL for every layer.
#' @param sample_by,group_by Optional single metadata column names for reporting
#'   coverage within each observed sample/group combination. Missing group
#'   labels form their own strata. With no grouping, all object cells are pooled.
#' @return A tibble with one row per layer, stratum and requested feature.
#'   `feature_present` indicates physical row membership. `n_cells` counts
#'   object cells in the stratum and `n_layer_cells` counts those with a
#'   column in this layer. `n_measured` counts finite measurements, including
#'   zero. `fraction_measured` is `n_measured / n_cells`. `n_nonzero` and
#'   `fraction_nonzero` (denominator `n_measured`) are NA for zero measured cells.
#'   A cell in multiple layers contributes once to each layer's own row.
#' @examples
#' if (requireNamespace("SeuratObject", quietly = TRUE)) {
#'   counts <- matrix(c(0, 4, 2, 0), 2,
#'                    dimnames = list(c("CD3D", "NKG7"), c("cell1", "cell2")))
#'   obj <- SeuratObject::CreateSeuratObject(counts)
#'   sn_get_feature_coverage(obj, c("CD3D", "MISSING"), layer = "counts")
#' }
#' @export
sn_get_feature_coverage <- function(object, features, assay = NULL, layer = NULL,
                                    sample_by = NULL, group_by = NULL) {
  .sn_validate_seurat_object(object)
  assay <- assay %||% SeuratObject::DefaultAssay(object)
  if (!is.character(assay) || length(assay) != 1L || !assay %in% names(object@assays)) {
    stop("Supply one existing assay name.", call. = FALSE)
  }
  if (!is.character(features) || !length(features) || anyNA(features) ||
      any(!nzchar(features)) || anyDuplicated(features)) {
    stop("Supply unique, non-empty feature names in `features`.", call. = FALSE)
  }
  available <- SeuratObject::Layers(object[[assay]], search = NA)
  layers <- layer %||% available
  if (!is.character(layers) || !length(layers) || anyDuplicated(layers) ||
      !all(layers %in% available)) {
    stop("Supply exact physical layer names from the selected assay.", call. = FALSE)
  }
  metadata <- object[[]]
  stratum <- function(column) {
    if (is.null(column)) return(rep("all", nrow(metadata)))
    if (!is.character(column) || length(column) != 1L || !column %in% names(metadata)) {
      stop("Supply one existing metadata column for each grouping argument.", call. = FALSE)
    }
    as.character(metadata[[column]])
  }
  strata <- tibble::tibble(sample = stratum(sample_by), group = stratum(group_by))
  groups <- dplyr::group_data(dplyr::group_by(strata, .data$sample, .data$group))
  dplyr::bind_rows(lapply(layers, function(name) {
    mat <- SeuratObject::LayerData(object, assay = assay, layer = name)
    feature_rows <- match(features, rownames(mat))
    layer_cols <- match(rownames(metadata), colnames(mat))
    present <- !is.na(feature_rows)
    dplyr::bind_rows(lapply(seq_len(nrow(groups)), function(i) {
      object_rows <- groups$.rows[[i]]
      cols <- layer_cols[object_rows]
      cols <- cols[!is.na(cols)]
      measured <- integer(length(features))
      nonzero <- rep(NA_integer_, length(features))
      if (length(cols) && any(present)) {
        counts <- .sn_coverage_counts(mat, feature_rows[present], cols)
        measured[present] <- counts$measured
        nonzero[present] <- counts$nonzero
        nonzero[measured == 0L] <- NA_integer_
      }
      tibble::tibble(
        assay = assay, layer = name, sample = groups$sample[[i]], group = groups$group[[i]],
        feature = features, feature_present = present, n_cells = length(object_rows),
        n_layer_cells = length(cols), n_measured = measured, n_nonzero = nonzero,
        fraction_measured = measured / length(object_rows), fraction_nonzero = nonzero / measured
      )
    }))
  }))
}

.sn_coverage_counts <- function(mat, rows, cols) {
  missing <- nonzero <- integer(length(rows))
  # Bound transient memory even when querying a large panel on disk. Reading
  # only selected rows/columns also preserves per-layer measurement identity.
  block_size <- max(1L, floor(1e6 / length(rows)))
  for (start in seq.int(1L, length(cols), by = block_size)) {
    index <- seq.int(start, min(length(cols), start + block_size - 1L))
    block <- mat[rows, cols[index], drop = FALSE]
    if (.sn_is_iterable_matrix(block)) block <- methods::as(block, "dgCMatrix")
    if (inherits(block, "sparseMatrix")) {
      block <- methods::as(methods::as(block, "generalMatrix"), "CsparseMatrix")
      entries <- Matrix::summary(block)
      values <- entries$x %||% rep(1, nrow(entries))
      finite <- is.finite(values)
      missing <- missing + tabulate(entries$i[!finite], nbins = length(rows))
      nonzero <- nonzero + tabulate(entries$i[finite & values != 0], nbins = length(rows))
    } else {
      values <- as.matrix(block)
      finite <- is.finite(values)
      missing <- missing + rowSums(!finite)
      nonzero <- nonzero + rowSums(finite & values != 0)
    }
  }
  list(measured = length(cols) - missing, nonzero = nonzero)
}
