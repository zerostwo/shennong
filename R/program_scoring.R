.sn_normalize_program_signatures <- function(signatures, species = NULL) {
  if (is.data.frame(signatures)) {
    program_col <- intersect(c("program", "signature", "set", "name"), colnames(signatures))
    gene_col <- intersect(c("gene", "feature", "symbol"), colnames(signatures))
    if (length(program_col) == 0L || length(gene_col) == 0L) {
      stop("Signature data frames require program/signature and gene/feature columns.", call. = FALSE)
    }
    signatures <- split(as.character(signatures[[gene_col[[1L]]]]), as.character(signatures[[program_col[[1L]]]]))
  } else if (is.character(signatures) && !is.null(names(signatures)) && any(nzchar(names(signatures)))) {
    signatures <- split(as.character(signatures), names(signatures))
  } else if (is.character(signatures)) {
    if (is_null(species)) {
      stop("`species` is required when character `signatures` are bundled signature queries.", call. = FALSE)
    }
    queries <- unique(as.character(signatures))
    signatures <- stats::setNames(lapply(queries, function(query) {
      sn_get_signatures(species = species, category = query)
    }), queries)
  }
  if (!is.list(signatures) || length(signatures) == 0L || is.null(names(signatures)) || any(!nzchar(names(signatures)))) {
    stop("`signatures` must resolve to a non-empty named list of gene vectors.", call. = FALSE)
  }
  if (anyNA(names(signatures)) || anyDuplicated(names(signatures))) {
    stop("Signature names must be distinct and non-missing.", call. = FALSE)
  }
  signatures <- lapply(signatures, function(genes) {
    genes <- unique(as.character(unlist(genes, use.names = FALSE)))
    genes[!is.na(genes) & nzchar(genes)]
  })
  signatures[lengths(signatures) > 0L]
}

.sn_match_program_features <- function(signatures, features, min_genes = 1L) {
  feature_keys <- toupper(sub("\\.[0-9]+$", "", features))
  matched <- lapply(signatures, function(genes) {
    exact <- match(genes, features)
    fallback <- match(toupper(sub("\\.[0-9]+$", "", genes)), feature_keys)
    indices <- ifelse(!is.na(exact), exact, fallback)
    unique(features[stats::na.omit(indices)])
  })
  coverage <- tibble::tibble(
    program = names(signatures),
    n_genes = unname(lengths(signatures)),
    n_matched = unname(lengths(matched)),
    coverage = unname(lengths(matched) / pmax(1L, lengths(signatures))),
    matched_genes = vapply(matched, paste, collapse = ";", character(1)),
    missing_genes = vapply(names(signatures), function(program) {
      keys <- toupper(sub("\\.[0-9]+$", "", signatures[[program]]))
      exact <- signatures[[program]] %in% features
      paste(signatures[[program]][!exact & !keys %in% feature_keys], collapse = ";")
    }, character(1))
  )
  keep <- lengths(matched) >= as.integer(min_genes)
  if (!any(keep)) {
    stop("No signature retained at least `min_genes` matched features.", call. = FALSE)
  }
  if (any(!keep)) {
    .sn_log_warn(
      "Dropping {sum(!keep)} signature(s) with fewer than {min_genes} matched features: ",
      "{paste(names(matched)[!keep], collapse = ', ')}."
    )
  }
  list(signatures = matched[keep], coverage = coverage, retained = names(matched)[keep])
}

.sn_score_programs_mean <- function(matrix, signatures) {
  scores <- vapply(signatures, function(features) {
    Matrix::colMeans(matrix[features, , drop = FALSE])
  }, numeric(ncol(matrix)))
  # vapply simplifies to a vector for one cell or one aggregate profile.
  scores <- t(base::matrix(scores, nrow = ncol(matrix), ncol = length(signatures)))
  rownames(scores) <- names(signatures)
  colnames(scores) <- colnames(matrix)
  scores
}

.sn_ucell_bpparam <- function(control) {
  if ("BPPARAM" %in% names(control)) {
    return(control$BPPARAM)
  }
  active <- tryCatch(
    .sn_acceleration_effective_active_patches(),
    error = function(error) character()
  )
  if ("ucell" %in% active) {
    # The validated AutoZyme envelope requires UCell's public NULL default.
    return(NULL)
  }
  check_installed("BiocParallel", reason = "to run UCell program scoring serially.")
  BiocParallel::SerialParam(progressbar = FALSE)
}

.sn_score_programs_ucell <- function(matrix, signatures, control) {
  check_installed("UCell", reason = "to run UCell program scoring.")
  check_installed("SeuratObject", reason = "to run UCell program scoring.")

  matrix <- .sn_as_sparse_matrix(matrix)
  object <- SeuratObject::CreateSeuratObject(
    counts = matrix,
    min.cells = 0,
    min.features = 0
  )
  control <- control %||% list()
  control <- control[setdiff(names(control), c("obj", "features", "matrix"))]
  scored <- .sn_with_default_acceleration(
    {
      defaults <- list(
        obj = object,
        features = signatures,
        name = "",
        ncores = 1L,
        BPPARAM = .sn_ucell_bpparam(control),
        storeRanks = FALSE,
        slot = "counts"
      )
      do.call(
        UCell::AddModuleScore_UCell,
        utils::modifyList(defaults, control, keep.null = TRUE)
      )
    },
    patches = "ucell",
    strict = TRUE
  )

  source_result_id <- as.character(control$name %||% "")[[1]]
  score_columns <- paste0(names(signatures), source_result_id)
  metadata <- scored[[]]
  missing_columns <- setdiff(score_columns, colnames(metadata))
  if (length(missing_columns) > 0L) {
    stop(
      "UCell did not return the expected score column(s): ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }

  scores <- t(as.matrix(metadata[, score_columns, drop = FALSE]))
  rownames(scores) <- names(signatures)
  colnames(scores) <- rownames(metadata)
  scores
}

.sn_score_programs_aucell <- function(matrix, signatures, control) {
  check_installed("AUCell", reason = "to run AUCell program scoring.")
  ranking_defaults <- list(exprMat = matrix, plotStats = FALSE, verbose = FALSE)
  rankings <- do.call(
    AUCell::AUCell_buildRankings,
    utils::modifyList(ranking_defaults, control$rankings %||% list(), keep.null = TRUE)
  )
  auc_defaults <- list(
    geneSets = signatures,
    rankings = rankings,
    aucMaxRank = max(1L, min(nrow(matrix), max(ceiling(0.05 * nrow(matrix)), max(lengths(signatures))))),
    verbose = FALSE
  )
  auc <- do.call(
    AUCell::AUCell_calcAUC,
    utils::modifyList(auc_defaults, control$auc %||% list(), keep.null = TRUE)
  )
  AUCell::getAUC(auc)
}

.sn_score_programs_gsva <- function(matrix, signatures, method, control) {
  check_installed("GSVA", reason = paste0("to run ", method, " program scoring."))
  namespace <- asNamespace("GSVA")
  if (exists(if (method == "gsva") "gsvaParam" else "ssgseaParam", envir = namespace, inherits = FALSE)) {
    constructor <- get(if (method == "gsva") "gsvaParam" else "ssgseaParam", envir = namespace)
    defaults <- list(exprData = matrix, geneSets = signatures, minSize = 1L, verbose = FALSE)
    parameter_args <- utils::modifyList(defaults, control$parameters %||% list(), keep.null = TRUE)
    parameter_args <- parameter_args[names(parameter_args) %in% names(formals(constructor))]
    parameter <- do.call(constructor, parameter_args)
    return(do.call(GSVA::gsva, c(list(param = parameter), control$run %||% list())))
  }
  defaults <- list(expr = matrix, gset.idx.list = signatures, method = method, min.sz = 1L, verbose = FALSE)
  do.call(GSVA::gsva, utils::modifyList(defaults, control$legacy %||% list(), keep.null = TRUE))
}

.sn_program_score_table <- function(scores, level, group_by = NULL) {
  rows <- lapply(seq_len(nrow(scores)), function(index) {
    tibble::tibble(
      entity = colnames(scores),
      program = rownames(scores)[[index]],
      score = as.numeric(scores[index, ]),
      level = level,
      group_by = group_by %||% NA_character_
    )
  })
  dplyr::bind_rows(rows)
}

.sn_add_program_metadata <- function(object, scores, result_id) {
  metadata <- data.frame(row.names = colnames(object))
  prefix <- gsub("[^[:alnum:]_]+", "_", result_id)
  previous <- tryCatch(sn_get_result(object, "program_scoring", result_id), error = function(e) NULL)
  previous <- previous$tables$metadata_columns
  columns <- character(nrow(scores))
  occupied <- colnames(object[[]])
  for (i in seq_len(nrow(scores))) {
    program <- rownames(scores)[[i]]
    old <- previous$column[match(program, previous$program)]
    if (length(old) == 1L && !is.na(old) && old %in% occupied && !old %in% columns) {
      column <- old
    } else {
      candidate <- paste(prefix, gsub("[^[:alnum:]_]+", "_", program), sep = "_")
      column <- utils::tail(make.unique(c(occupied, candidate)), 1L)
    }
    columns[[i]] <- column
    occupied <- c(occupied, column)
    metadata[[column]] <- as.numeric(scores[i, match(colnames(object), colnames(scores))])
  }
  list(object = SeuratObject::AddMetaData(object, metadata = metadata),
       mapping = tibble::tibble(program = rownames(scores), column = columns))
}

#' Score gene programs in cells or aggregated samples
#'
#' Provides one stable interface for sparse-aware UCell, AUCell, GSVA, ssGSEA,
#' and dependency-free mean-expression scoring. Per-cell scores are added to
#' Seurat metadata; aggregated scores remain in the stored result.
#' Metadata names are unique across programs and existing columns. The stored
#' \code{tables$metadata_columns} maps each program to its metadata column.
#'
#' @param object A \code{Seurat} object.
#' @param signatures Named list, program/gene data frame, named gene vector, or
#'   bundled signature query vector.
#' @param method Scoring backend. UCell is the default for per-cell data.
#' @param assay,layer Expression source. Scores and group summaries use cells
#'   measured in this layer. Other cells receive missing score metadata.
#' @param group_by Optional metadata column identifying groups to aggregate.
#' @param aggregate Required with \code{group_by}: \code{"expression"} averages
#'   expression before scoring, while \code{"scores"} averages per-cell scores
#'   after scoring. These differ for nonlinear scoring methods.
#' @param species Species required for bundled signature queries.
#' @param min_genes Minimum matched features required per signature.
#' @param backend_control Named backend-specific control list, keyed by method.
#' @param seed Random seed applied locally during scoring. Use \code{NULL} to
#'   use the caller's random state. Effective seeds are recorded in provenance.
#' @param return_object Return the updated object or the unified result.
#' @param result_id Stable identifier for the stored program-scoring result and
#'   its metadata prefix. When omitted, a unique method-derived ID is allocated.
#' @param overwrite Explicitly replace an existing result. Requires an explicit
#'   \code{result_id}; obsolete score columns owned by that result are removed.
#'
#' @return A Seurat object or unified program-scoring result.
#'
#' @examples
#' \dontrun{
#' object <- sn_score_programs(
#'   object,
#'   signatures = list(T_cell = c("CD3D", "CD3E")),
#'   method = "ucell",
#'   result_id = "immune_programs"
#' )
#' sn_get_result(object, "program_scoring", "immune_programs")
#' }
#'
#' @export
sn_score_programs <- function(object,
                              signatures,
                              method = c("ucell", "aucell", "gsva", "ssgsea", "mean"),
                              assay = NULL,
                              layer = "data",
                              group_by = NULL,
                              aggregate = NULL,
                              species = NULL,
                              min_genes = 1L,
                              backend_control = list(),
                              seed = 717,
                              return_object = TRUE,
                              result_id = NULL,
                              overwrite = FALSE) {
  .sn_validate_seurat_object(object)
  method <- match.arg(method)
  result_id <- .sn_resolve_new_result_id(object, "program_scoring", result_id, paste0("programs_", method), overwrite)
  if (!is.null(backend_control$seed)) stop("Use the top-level `seed` argument, not `backend_control$seed`.", call. = FALSE)
  if (is.null(group_by) && !is.null(aggregate)) stop("`aggregate` requires `group_by`.", call. = FALSE)
  if (!is.null(group_by) && is.null(aggregate)) {
    stop("Supply `aggregate = 'expression'` or `aggregate = 'scores'` with `group_by`.", call. = FALSE)
  }
  if (!is.null(aggregate)) aggregate <- match.arg(aggregate, c("expression", "scores"))
  previous <- if (isTRUE(overwrite)) .sn_result_store(object)[["program_scoring"]][[result_id]] else NULL
  species <- species %||% tryCatch(sn_get_species(object), error = function(e) NULL)
  signatures <- .sn_normalize_program_signatures(signatures, species = species)
  expression <- .sn_annotation_expression(object, assay = assay, layer = layer)
  matched <- .sn_match_program_features(signatures, rownames(expression$matrix), min_genes = min_genes)
  matrix <- expression$matrix
  level <- "cell"
  if (!is_null(group_by)) {
    if (!group_by %in% colnames(object[[]])) {
      stop("`group_by` column '", group_by, "' was not found in object metadata.", call. = FALSE)
    }
    groups <- as.character(object[[group_by, drop = TRUE]])
    names(groups) <- colnames(object)
    groups <- groups[colnames(matrix)]
    if (anyNA(groups) || any(!nzchar(groups))) stop("`group_by` must not contain missing or empty labels.", call. = FALSE)
    if (identical(aggregate, "expression")) matrix <- .sn_group_average_matrix(matrix, groups[colnames(matrix)])
    level <- "group"
  }
  if (method %in% c("gsva", "ssgsea") && !identical(aggregate, "expression") && inherits(matrix, "sparseMatrix") && ncol(matrix) > 5000L) {
    stop(
      "Per-cell ", method, " scoring of more than 5,000 sparse columns is disabled to avoid accidental densification; ",
      "supply `group_by` with `aggregate = 'expression'` or use UCell.",
      call. = FALSE
    )
  }

  scores <- .sn_with_seed(seed, switch(
    method,
    mean = .sn_score_programs_mean(matrix, matched$signatures),
    ucell = .sn_score_programs_ucell(matrix, matched$signatures, backend_control$ucell %||% list()),
    aucell = .sn_score_programs_aucell(matrix, matched$signatures, backend_control$aucell %||% list()),
    gsva = .sn_score_programs_gsva(matrix, matched$signatures, "gsva", backend_control$gsva %||% list()),
    ssgsea = .sn_score_programs_gsva(matrix, matched$signatures, "ssgsea", backend_control$ssgsea %||% list())
  ))
  scores <- as.matrix(scores)
  scores <- scores[names(matched$signatures), , drop = FALSE]
  if (is.null(colnames(scores))) colnames(scores) <- colnames(matrix)
  if (identical(aggregate, "scores")) scores <- .sn_group_average_matrix(scores, groups[colnames(scores)])
  score_table <- .sn_program_score_table(scores, level = level, group_by = group_by)
  metadata_columns <- tibble::tibble(program = character(), column = character())
  if (identical(level, "cell")) {
    added <- .sn_add_program_metadata(object, scores, result_id = result_id)
    object <- added$object
    metadata_columns <- added$mapping
  }
  obsolete <- setdiff(previous$tables$metadata_columns$column, metadata_columns$column)
  for (column in intersect(obsolete, colnames(object[[]]))) object[[column]] <- NULL

  result <- list(
    schema_version = .sn_analysis_result_schema_version(),
    analysis_type = "program_scoring",
    result_id = result_id,
    method = method,
    backend = method,
    input = list(
      assay = expression$assay,
      layer = expression$layer,
      cells = ncol(expression$matrix),
      features = nrow(expression$matrix),
      group_by = group_by,
      species = species
    ),
    parameters = list(min_genes = min_genes, level = level, aggregate = aggregate,
                      seed = seed, backend_control = backend_control),
    tables = list(primary = score_table, scores = score_table, coverage = matched$coverage,
                  metadata_columns = metadata_columns),
    embeddings = list(),
    graphs = list(),
    models = list(),
    diagnostics = list(
      retained_programs = names(matched$signatures),
      dropped_programs = setdiff(names(signatures), names(matched$signatures)),
      minimum_coverage = min(matched$coverage$coverage[matched$coverage$program %in% names(matched$signatures)])
    ),
    warnings = character(),
    provenance = .sn_analysis_provenance(random_seed = seed %||% NA_integer_)
  )
  sn_validate_result(result)
  object <- sn_store_result(object, "program_scoring", result_id, result, overwrite = overwrite)
  object <- .sn_log_seurat_command(object = object, assay = expression$assay, name = "sn_score_programs")
  if (isTRUE(return_object)) object else sn_get_result(object, "program_scoring", result_id)
}

.sn_compare_program_stratum <- function(table, contrast, method) {
  programs <- unique(table$program)
  group <- table$group[[1L]]
  table <- table[table$condition %in% contrast, , drop = FALSE]
  profiles <- unique(table[c("condition", "sample")])
  profiles <- profiles[order(match(profiles$condition, contrast), profiles$sample), , drop = FALSE]
  profiles$profile <- seq_len(nrow(profiles))
  observed <- merge(table, profiles, by = c("condition", "sample"), sort = FALSE)
  scores <- matrix(NA_real_, nrow = length(programs), ncol = nrow(profiles))
  scores[cbind(match(observed$program, programs), observed$profile)] <- observed$score

  # Only programs with the same finite sample/condition profiles share a fit.
  masks <- vapply(seq_along(programs), function(i) {
    paste(which(is.finite(scores[i, ])), collapse = ",")
  }, character(1))
  families <- split(seq_along(programs), masks)
  dplyr::bind_rows(lapply(families, function(rows) {
    keep <- is.finite(scores[rows[[1L]], ])
    values <- scores[rows, keep, drop = FALSE]
    samples <- profiles$sample[keep]
    condition <- factor(profiles$condition[keep], levels = contrast)
    left <- which(condition == contrast[[1L]])
    right <- which(condition == contrast[[2L]])
    paired <- length(intersect(samples[left], samples[right])) > 0L
    if (paired && !setequal(samples[left], samples[right])) {
      stop("Program comparison contains a mixture of paired and unpaired samples; select complete donor pairs or independent sample IDs.", call. = FALSE)
    }
    if (paired) right <- right[match(samples[left], samples[right])]
    mean_1 <- if (length(left)) rowMeans(values[, left, drop = FALSE]) else NA_real_
    mean_2 <- if (length(right)) rowMeans(values[, right, drop = FALSE]) else NA_real_
    p <- rep(NA_real_, length(rows))
    if (length(left) && length(right)) {
      if (method == "wilcox") {
        p <- vapply(seq_along(rows), function(i) {
          suppressWarnings(stats::wilcox.test(values[i, left], values[i, right],
                                              paired = paired, exact = FALSE)$p.value)
        }, numeric(1))
      } else if ((paired && length(left) > 1L) || (!paired && ncol(values) > 2L)) {
        donor <- factor(samples)
        design <- stats::model.matrix(if (paired) ~ 0 + condition + donor else ~ 0 + condition)
        coefficient <- matrix(c(1, -1, rep(0, ncol(design) - 2L)), ncol = 1L)
        fit <- limma::contrasts.fit(limma::lmFit(values, design), coefficient)
        p <- limma::eBayes(fit)$p.value[, 1L]
      }
    }
    p[!is.finite(p)] <- NA_real_
    tibble::tibble(group = group, program = programs[rows], comparison = paste(contrast, collapse = " vs "),
                   estimate = mean_1 - mean_2, mean_1 = mean_1, mean_2 = mean_2,
                   n_1 = length(left), n_2 = length(right), paired = paired, p_value = unname(p))
  }))
}

#' Test program activity between conditions
#'
#' Aggregates cell-level scores to the sample level before inference when
#' \code{sample_by} is supplied. This prevents cells from being treated as
#' independent biological replicates.
#' Complete pairs sharing the same sample ID across conditions use a paired
#' Wilcoxon test or a sample-adjusted limma model. A mixture of paired and
#' unpaired samples is rejected. The result table records \code{paired}.
#' Within each stratum, limma moderates variance across programs sharing
#' the same finite sample/condition profiles. Fits with no residual degrees
#' of freedom return a missing p-value.
#'
#' @param object A Seurat object containing a stored program-scoring result.
#' @param source_result_id Stored scoring result identifier.
#' @param condition_by Condition metadata column.
#' @param sample_by Sample/patient metadata column. Strongly recommended for
#'   inference.
#' @param group_by Optional cell-type or state column used for stratified tests.
#' @param contrast Optional two condition levels; defaults to the first two.
#' @param method \code{"wilcox"} or \code{"limma"}.
#' @param result_id Stable identifier for the stored test result.
#' @param return_object Return the object or unified result.
#'
#' @return A Seurat object or unified program-comparison result.
#'
#' @examples
#' \dontrun{
#' object <- sn_test_programs(
#'   object, "immune_programs", condition_by = "condition",
#'   sample_by = "patient", group_by = "cell_type"
#' )
#' }
#'
#' @export
sn_test_programs <- function(object,
                             source_result_id,
                             condition_by,
                             sample_by = NULL,
                             group_by = NULL,
                             contrast = NULL,
                             method = c("wilcox", "limma"),
                             result_id = NULL,
                             return_object = TRUE) {
  .sn_validate_seurat_object(object)
  result_id <- .sn_validate_result_id(
    result_id %||% paste0(source_result_id, "_comparison")
  )
  method <- match.arg(method)
  metadata_columns <- c(condition_by, sample_by, group_by)
  missing <- setdiff(metadata_columns[!is.na(metadata_columns) & nzchar(metadata_columns)], colnames(object[[]]))
  if (length(missing) > 0L) {
    stop("Metadata column(s) not found: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  scored <- sn_get_result(object, "program_scoring", source_result_id)
  scores <- scored$tables$scores
  if (!identical(unique(scores$level), "cell")) {
    stop("`sn_test_programs()` currently requires cell-level stored scores.", call. = FALSE)
  }
  metadata <- object[[]]
  scores <- scores[scores$entity %in% rownames(metadata), , drop = FALSE]
  indices <- match(scores$entity, rownames(metadata))
  scores$condition <- as.character(metadata[[condition_by]][indices])
  scores$sample <- if (is_null(sample_by)) scores$entity else as.character(metadata[[sample_by]][indices])
  scores$group <- if (is_null(group_by)) "all" else as.character(metadata[[group_by]][indices])
  if (anyNA(scores[, c("sample", "condition", "group")]) ||
      any(!nzchar(scores$sample)) || any(!nzchar(scores$condition)) || any(!nzchar(scores$group))) {
    stop("Sample, condition, and group metadata must be complete and non-empty.", call. = FALSE)
  }
  if (is_null(sample_by)) {
    .sn_log_warn("`sample_by` was not supplied; cells are exploratory units, not biological replicates.")
  }
  aggregate_key <- do.call(interaction, c(lapply(scores[c("sample", "condition", "group", "program")], function(x) match(x, unique(x))), list(drop = TRUE, lex.order = TRUE)))
  aggregated <- dplyr::bind_rows(lapply(split(scores, aggregate_key), function(table) {
    tibble::tibble(
      sample = table$sample[[1]],
      condition = table$condition[[1]],
      group = table$group[[1]],
      program = table$program[[1]],
      score = mean(table$score, na.rm = TRUE),
      n_cells = nrow(table)
    )
  }))
  conditions <- unique(aggregated$condition)
  contrast <- contrast %||% conditions[seq_len(min(2L, length(conditions)))]
  if (length(contrast) != 2L || anyDuplicated(contrast) || any(!contrast %in% conditions)) {
    stop("`contrast` must contain two observed condition levels.", call. = FALSE)
  }
  if (method == "limma") check_installed("limma", reason = "to test program scores with limma.")
  strata <- split(aggregated, match(aggregated$group, unique(aggregated$group)))
  tests <- dplyr::bind_rows(lapply(strata, .sn_compare_program_stratum,
                                   contrast = contrast, method = method))
  tests$adjusted_p_value <- stats::p.adjust(tests$p_value, method = "BH")
  result_id <- result_id %||% paste0(source_result_id, "_", condition_by)
  result <- list(
    schema_version = .sn_analysis_result_schema_version(), analysis_type = "program_comparison", result_id = result_id,
    method = method, backend = method,
    input = list(source_result_id = source_result_id, condition_by = condition_by, sample_by = sample_by, group_by = group_by),
    parameters = list(contrast = contrast),
    tables = list(primary = tests, sample_scores = aggregated),
    embeddings = list(), graphs = list(), models = list(),
    diagnostics = list(inferential_unit = if (is_null(sample_by)) "cell" else "sample"),
    warnings = if (is_null(sample_by)) "Cells were used as exploratory units because sample_by was not supplied." else character(),
    provenance = .sn_analysis_provenance()
  )
  object <- sn_store_result(object, "program_comparison", result_id, result)
  if (isTRUE(return_object)) object else sn_get_result(object, "program_comparison", result_id)
}
