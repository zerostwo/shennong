# Sample-level design checks used before fitting or aggregating expression.
.sn_sample_pairing <- function(sample, group, contrast) {
  left <- unique(sample[group == contrast[[1L]]])
  right <- unique(sample[group == contrast[[2L]]])
  pairs <- intersect(left, right)
  type <- if (!length(pairs)) "independent" else if (setequal(left, right)) "paired" else "partial"
  list(type = type, pairs = pairs, n_case = length(left), n_control = length(right))
}

.sn_pseudobulk_formula <- function(design, sample_by, pairing) {
  if (is.null(design)) {
    if (pairing == "partial") stop("Pseudobulk samples have a mixture of paired and unpaired group profiles. Supply an explicit full-rank design or use unique biological sample IDs.", call. = FALSE)
    return(if (pairing == "paired") ~.pb_sample + .pb_group else ~.pb_group)
  }
  if (pairing != "independent" && !sample_by %in% all.vars(design)) {
    stop("The pseudobulk design must include `sample_by` when the same biological unit contributes both contrast groups.", call. = FALSE)
  }
  design
}

.sn_preview_sample_matrix <- function(data, cols, workflow, method, design, contrast, pairing) {
  sample_by <- cols[[1]]
  condition_by <- cols[[2]]
  row_ids <- rownames(data)
  if (workflow == "pseudobulk") {
    formula <- .sn_pseudobulk_formula(design, sample_by, pairing)
    if (.sn_bulk_has_random_effect(formula)) stop("Pseudobulk requires a fixed-effects design.", call. = FALSE)
    data$.pb_sample <- factor(as.character(data[[sample_by]]))
    data$.pb_group <- data[[condition_by]]
    if (is.null(design)) condition_by <- ".pb_group"
  } else if (method == "propeller") {
    # Match speckle's factor ordering for the sample columns.
    sample_order <- as.character(sort(unique(data[[sample_by]])))
    inputs <- list(metadata = data, sample_info = data)
    info <- .sn_propeller_design(inputs, sample_by, condition_by, design, contrast, sample_order, check_rank = FALSE)
    return(list(matrix = info$matrix, contrast = info$contrast, formula = info$formula,
                ids = row_ids[match(sample_order, as.character(data[[sample_by]]))]))
  } else if (method == "milo") {
    covariates <- .sn_milo_covariates(design, sample_by, condition_by, cols[3L], names(data))
    formula <- stats::reformulate(c(covariates, condition_by))
  } else {
    if (!is.null(design)) stop("This test does not accept an additional design.", call. = FALSE)
    data <- data[order(match(as.character(data[[condition_by]]), contrast), as.character(data[[sample_by]])), , drop = FALSE]
    data <- data.frame(condition = factor(as.character(data[[condition_by]]), levels = contrast),
                       donor = factor(as.character(data[[sample_by]])), row.names = rownames(data))
    formula <- if (pairing == "paired" && nlevels(data$donor) > 1L) ~0 + condition + donor else ~0 + condition
    matrix <- stats::model.matrix(formula, data)
    direction <- stats::setNames(c(1, -1, rep(0, ncol(matrix) - 2L)), colnames(matrix))
    return(list(matrix = matrix, contrast = direction, formula = formula, ids = rownames(data)))
  }
  data[[condition_by]] <- factor(as.character(data[[condition_by]]), levels = rev(contrast))
  for (col in all.vars(formula)) {
    if (is.character(data[[col]]) || is.logical(data[[col]])) data[[col]] <- factor(data[[col]])
  }
  triple <- .sn_bulk_validate_contrast(data, c(condition_by, contrast), formula)
  matrix <- stats::model.matrix(formula, data)
  direction <- .sn_bulk_contrast_vector(data, formula, triple)
  list(matrix = matrix, contrast = direction, formula = formula, ids = row_ids)
}

#' Check the sample design before a replicated comparison
#'
#' Inspect retained sample-by-condition profiles for each cell type or program,
#' their pairing, model rank, residual degrees of freedom and the directed
#' contrast. No expression, neighborhood or program model is fitted.
#' @param object A Seurat object or cell-level metadata data frame. With a
#'   Seurat object, pseudobulk checks use cells in the selected assay layer.
#' @param sample_by Sample or donor identifier column. For pseudobulk and
#'   program comparisons, the same ID on both sides denotes a repeated unit.
#'   Abundance requires a separate sample identifier for each condition.
#' @param condition_by Condition column.
#' @param contrast Two distinct condition labels ordered as case, control.
#' @param workflow One of `"pseudobulk"`, `"abundance"` and `"program"`.
#' @param subset_by Optional cell-type or stratum column. For abundance,
#'   supply the same cell-type column as in `sn_test_abundance()` to include
#'   every sample in each type, including observed zeros.
#' @param min_cells Pseudobulk minimum cells per sample-condition profile in
#'   each stratum, equivalent to `min_cells_per_sample`. Defaults to 10.
#' @param design Optional pseudobulk fixed-effects formula or an abundance
#'   design accepted by the selected method.
#' @param method Workflow method. Defaults to `"DESeq2"`, `"propeller"`, or
#'   `"wilcox"`, respectively. The scCODA adapter supplies its own model.
#' @param assay,layer Assay and layer for pseudobulk on a Seurat object.
#'   The defaults match `sn_find_de()` (`"RNA"` and `"counts"`).
#' @param source_result_id Optional stored cell-level program scoring result.
#'   Supply it to check each program's actual score coverage. Without scores a
#'   program check reports only the potential sample design from metadata.
#' @return A list with `summary` (one row per stratum/program), `profiles`
#'   (cell counts, inclusion decisions and matrix row IDs), and lists named
#'   `matrices`, `contrasts` and `formulas` aligned to summary row number.
#'   `n_input_cells` and `n_incomplete_cells` refer to the selected source.
#'   Sample and pair counts ending in `_before` precede the stratum and
#'   score-coverage filters. For a valid scCODA sample layout, `estimable`
#'   is missing until the external adapter specifies a model.
#'   For Wilcoxon and permutation tests, the matrix describes the grouping.
#'   The result assesses sample design only. Gene dispersion, variation in
#'   scores, neighborhood counts and externally supplied models affect the fit.
#' @examples
#' meta <- expand.grid(donor = c("S1", "S2", "S3"), condition = c("pre", "post"),
#'                     type = c("T", "B"), cell = 1:3, stringsAsFactors = FALSE)
#' check <- sn_check_sample_design(meta, "donor", "condition", c("post", "pre"),
#'                                 subset_by = "type", min_cells = 2)
#' check$summary
#' check$contrasts[[1]]
#' @export
sn_check_sample_design <- function(object, sample_by, condition_by, contrast,
                                   workflow = c("pseudobulk", "abundance", "program"),
                                   subset_by = NULL, min_cells = NULL, design = NULL,
                                   method = NULL, assay = "RNA", layer = "counts",
                                   source_result_id = NULL) {
  workflow <- match.arg(workflow)
  methods <- switch(workflow, pseudobulk = c("deseq2", "edger", "limma"),
                    abundance = c("propeller", "permutation", "milo", "sccoda"),
                    program = c("wilcox", "limma"))
  method <- match.arg(tolower(method %||% methods[[1]]), methods)
  if (!is.character(contrast) || length(contrast) != 2L || anyNA(contrast) ||
      any(!nzchar(contrast)) || anyDuplicated(contrast)) {
    stop("`contrast` must contain two distinct non-empty labels ordered as case, control.", call. = FALSE)
  }
  for (column in list(sample_by, condition_by, subset_by %||% "all")) {
    if (!is.character(column) || length(column) != 1L || is.na(column) || !nzchar(column)) stop("Grouping columns must be single, non-empty names.", call. = FALSE)
  }
  if (identical(sample_by, condition_by)) stop("Sample and condition columns must be distinct.", call. = FALSE)
  if (!is.null(min_cells) && workflow != "pseudobulk") stop("`min_cells` applies to pseudobulk profiles.", call. = FALSE)
  min_cells <- min_cells %||% if (workflow == "pseudobulk") 10L else 1L
  if (!is.numeric(min_cells) || length(min_cells) != 1L || !is.finite(min_cells) ||
      min_cells < 1 || min_cells != floor(min_cells)) stop("`min_cells` must be a positive integer.", call. = FALSE)
  if (workflow == "pseudobulk" && !is.null(design) && !inherits(design, "formula")) stop("Pseudobulk design must be a formula.", call. = FALSE)
  if (!is.null(source_result_id) && (workflow != "program" || !inherits(object, "Seurat"))) {
    stop("A stored program scoring result requires a Seurat object and workflow = 'program'.", call. = FALSE)
  }

  meta <- as.data.frame(.sn_extract_metric_metadata(object))
  source <- "metadata"
  if (workflow == "pseudobulk" && inherits(object, "Seurat")) {
    .sn_validate_seurat_assay_layer(object, assay, layer)
    layers <- .sn_match_seurat_layers(object, assay, layer)
    mats <- lapply(layers, function(l) SeuratObject::LayerData(object, assay = assay, layer = l))
    .sn_validate_layer_overlap(mats)
    cells <- intersect(colnames(object), unlist(lapply(mats, colnames), use.names = FALSE))
    meta <- meta[cells, , drop = FALSE]
    source <- "assay_layer"
  }
  scores <- NULL
  if (!is.null(source_result_id)) {
    scores <- sn_get_result(object, "program_scoring", source_result_id)$tables$scores
    if (!identical(unique(scores$level), "cell")) stop("Program checks require cell-level stored scores.", call. = FALSE)
    scores <- scores[scores$entity %in% rownames(meta), , drop = FALSE]
    meta <- meta[rownames(meta) %in% scores$entity, , drop = FALSE]
    source <- "program_scores"
  }
  variables <- if (inherits(design, "formula")) all.vars(design) else design
  cols <- c(sample_by, condition_by, subset_by)
  required <- unique(c(cols, variables))
  missing <- setdiff(required, names(meta))
  if (length(missing)) stop("Missing design column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  n_input <- nrow(meta)
  complete <- stats::complete.cases(meta[, required, drop = FALSE])
  if (workflow != "abundance") {
    for (id in cols) complete <- complete & nzchar(as.character(meta[[id]]))
  }
  n_incomplete <- sum(!complete)
  meta <- meta[complete, , drop = FALSE]
  source_issue <- NULL
  if (n_incomplete > 0L && workflow != "abundance") source_issue <- "Sample, condition, stratum or design metadata are incomplete."
  if (workflow == "abundance") {
    source_issue <- tryCatch({
      for (col in setdiff(c(condition_by, variables), sample_by)) {
        .sn_validate_constant_within_sample(meta, sample_by, col)
      }
      NULL
    }, error = conditionMessage)
  }

  observed_strata <- if (!is.null(subset_by)) unique(as.character(meta[[subset_by]]))
  meta <- meta[meta[[condition_by]] %in% contrast, , drop = FALSE]
  profile_keys <- .sn_base_group_id(meta, c(sample_by, condition_by))
  profile_id <- as.integer(profile_keys)
  first <- match(seq_len(nlevels(profile_keys)), profile_id)
  profiles <- data.frame(sample = as.character(meta[[sample_by]][first]),
                         condition = as.character(meta[[condition_by]][first]),
                         n_before_subset = tabulate(profile_id, length(first)),
                         stringsAsFactors = FALSE)
  row_ids <- paste0("profile_", seq_len(nrow(profiles)))
  if (!nrow(profiles)) row_ids <- character()
  rownames(profiles) <- row_ids
  before <- .sn_sample_pairing(profiles$sample, profiles$condition, contrast)
  strata <- if (is.null(subset_by)) rep("all", nrow(meta)) else as.character(meta[[subset_by]])
  strata_levels <- if (workflow == "abundance") unique(strata) else observed_strata
  if (is.null(subset_by) || !length(strata_levels)) strata_levels <- "all"
  programs <- if (is.null(scores)) NA_character_ else unique(as.character(scores$program))
  if (!length(programs)) programs <- NA_character_
  if (!is.null(scores)) {
    program_rows <- split(seq_len(nrow(scores)), as.character(scores$program))
    score_cells <- match(scores$entity, rownames(meta))
  }
  grid <- expand.grid(stratum = strata_levels, program = programs, stringsAsFactors = FALSE)
  summaries <- profile_tables <- matrices <- contrasts <- formulas <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    stratum <- grid$stratum[[i]]
    program <- grid$program[[i]]
    selected <- which(strata == stratum)
    current <- profiles
    current$n_cells <- tabulate(profile_id[selected], nrow(current))
    current$retained <- current$n_cells >= min_cells
    current$reason <- ifelse(current$retained, "included", "below minimum cell count")
    if (workflow == "abundance") {
      current$retained <- rep(TRUE, nrow(current))
      current$reason <- ifelse(current$n_cells > 0L, "included", "zero count included")
      selected <- seq_len(nrow(meta))
    }
    if (!is.null(scores)) {
      score_rows <- program_rows[[program]]
      index <- score_cells[score_rows]
      keep <- index %in% selected
      index <- index[keep]
      value <- scores$score[score_rows[keep]]
      current$n_cells <- tabulate(profile_id[index], nrow(current))
      means <- tapply(value, factor(profile_id[index], levels = seq_len(nrow(current))), mean, na.rm = TRUE)
      current$retained <- is.finite(as.numeric(means))
      current$reason <- ifelse(current$retained, "included", "no finite sample score")
    }
    current$profile_id <- row_ids
    current$stratum <- rep(stratum, nrow(current))
    current$program <- rep(program, nrow(current))
    retained <- current$retained
    pairing <- .sn_sample_pairing(current$sample[retained], current$condition[retained], contrast)
    issue <- source_issue
    if (!pairing$n_case || !pairing$n_control) issue <- issue %||% "One or both contrast groups have no retained samples."
    if (workflow == "program" && pairing$type == "partial") issue <- issue %||% "Mixture of paired and unpaired samples."
    if (workflow == "abundance" && pairing$type != "independent") issue <- issue %||% "Abundance sample IDs must have one condition."
    sample_indices <- match(which(retained), profile_id[selected])
    data <- meta[selected[sample_indices], unique(c(sample_by, condition_by, variables)), drop = FALSE]
    rownames(data) <- row_ids[retained]
    if (workflow == "pseudobulk" && length(variables)) {
      indices <- selected[profile_id[selected] %in% which(retained)]
      for (col in variables) {
        by_profile <- split(meta[[col]][indices], profile_id[indices])
        if (any(vapply(by_profile, function(x) length(unique(x)) != 1L, logical(1)))) {
          issue <- issue %||% paste("Nonconstant profile design variable:", col)
        }
      }
    }
    external_model <- is.null(issue) && method == "sccoda" &&
      min(pairing$n_case, pairing$n_control) >= 2L
    if (method == "sccoda") {
      issue <- issue %||% if (external_model) "The external scCODA adapter defines its model and contrast." else "Each contrast group needs at least two biological samples."
    }
    info <- if (is.null(issue)) tryCatch(
      .sn_preview_sample_matrix(data, cols, workflow, method, design, contrast, pairing$type),
      error = function(e) list(error = conditionMessage(e))) else NULL
    issue <- issue %||% info$error
    matrix <- info$matrix
    rank <- if (is.null(matrix)) NA_integer_ else qr(matrix)$rank
    coefficients <- if (is.null(matrix)) NA_integer_ else ncol(matrix)
    residual <- if (is.null(matrix)) NA_integer_ else nrow(matrix) - rank
    if (!is.null(matrix)) {
      rownames(matrix) <- info$ids
      if (rank < coefficients) issue <- issue %||% "Design matrix is not full rank; coefficients are confounded."
      if (workflow != "program" && min(pairing$n_case, pairing$n_control) < 2L) issue <- issue %||% "Each contrast group needs at least two biological samples."
      if (residual <= 0L && !method %in% c("wilcox", "permutation")) issue <- issue %||% "No residual degrees of freedom for inference."
    }
    current$matrix_row <- ifelse(row_ids %in% rownames(matrix), row_ids, NA_character_)
    profile_tables[[i]] <- current
    matrices[i] <- list(matrix)
    contrasts[i] <- list(info$contrast)
    formulas[i] <- list(info$formula)
    summaries[[i]] <- data.frame(stratum = stratum, program = program, case = contrast[1], control = contrast[2],
      n_case_before = before$n_case, n_control_before = before$n_control, n_pairs_before = length(before$pairs),
      n_case = pairing$n_case, n_control = pairing$n_control, n_pairs = length(pairing$pairs),
      pairing = pairing$type, rank = rank, coefficients = coefficients, residual_df = residual,
      estimable = if (external_model) NA else is.null(issue), reason = issue %||% "sample design estimable", stringsAsFactors = FALSE)
  }
  list(workflow = workflow, method = method, source = source, n_input_cells = n_input,
       n_incomplete_cells = n_incomplete, summary = dplyr::bind_rows(summaries),
       profiles = dplyr::bind_rows(profile_tables), matrices = matrices, contrasts = contrasts,
       formulas = formulas)
}
