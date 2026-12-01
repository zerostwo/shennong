#' Read tabular and bioinformatics file formats
#'
#' A Shennong wrapper around `rio::import()` with support for common
#' single-cell and omics formats such as 10x directories, `.h5`, `.h5ad`,
#' BPCells directories, and GMT files.
#'
#' @param path Path, URL, or supported directory to import.
#' @param format Optional explicit format override.
#' @param to Optional target class forwarded to `rio`.
#' @param which Optional archive member index for compressed archives.
#' @param row_names Optional column index or name to promote to row names when
#'   importing a data frame.
#' @param bpcells_paths For QS2, optionally supply a named character vector mapping
#'   a stored absolute BPCells path to its verified replacement directory.
#'   Pass this option through \code{...} in \code{sn_read()}.
#' @param file Input path used by the exported `rio` adapter methods.
#' @param ... Additional arguments forwarded to the underlying importer.
#'
#' @return The imported object. Tabular inputs are typically returned as data
#'   frames, while supported matrix-like formats are returned in their native
#'   classes.
#'
#' @examples
#' tmp <- tempfile(fileext = ".csv")
#' write.csv(mtcars[1:3, 1:3], tmp, row.names = FALSE)
#' sn_read(tmp)
#'
#' @seealso [sn_write()]
#' @export
sn_read <- function(path,
                    format,
                    to = NULL,
                    which,
                    row_names = NULL,
                    ...) {
  format_supplied <- !missing(format)
  format <- if (format_supplied) .sn_standardize_format(format) else .sn_infer_format(path)
  check_installed(pkg = "rio", reason = "to use `sn_read()` function.")

  if ((path != "clipboard") && !.sn_is_url(path) && !file.exists(path)) {
    stop("No such path: ", path, call. = FALSE)
  }

  if (.sn_is_custom_format(format)) {
    local_path <- .sn_download_custom_source(path, format)
    on.exit(if (!identical(local_path, path)) unlink(local_path), add = TRUE)
    return(.sn_dispatch_custom_reader(local_path, format = format, ...))
  }

  args <- c(
    list(file = path, setclass = to %||% getOption("rio.import.class", "data.frame")),
    if (format_supplied) list(format = format) else list(),
    if (!missing(which)) list(which = which) else list(),
    list(...)
  )
  x <- do.call(rio::import, args = args)

  if (!is_null(x = row_names) && inherits(x, "data.frame")) {
    if (length(row_names) != 1L || !(is.character(row_names) || is.numeric(row_names))) {
      stop("`row_names` must be a single column name or column index.", call. = FALSE)
    }
    row_index <- if (is.character(row_names)) {
      match(row_names, colnames(x))
    } else {
      as.integer(row_names)
    }
    if (is.na(row_index) || row_index < 1L || row_index > ncol(x)) {
      stop("`row_names` must identify a column in the imported data frame.", call. = FALSE)
    }
    rownames(x) <- x[[row_index]]
    x <- x[, -row_index, drop = FALSE]
  }

  x
}

#' List detected 10x Genomics output paths under a root folder
#'
#' This helper scans a root directory for typical 10x Genomics \code{outs/}
#' layouts and returns one selected path per detected sample. By default it
#' returns the \code{outs/} directory itself so the output can be passed
#' directly to [sn_initialize_seurat_object()]. The \code{path_type} argument
#' can instead return the filtered matrix path, raw matrix path, H5 files, or
#' \code{metrics_summary.csv} file.
#'
#' @param path Root directory to scan.
#' @param recursive Logical; if \code{TRUE}, scan subdirectories recursively.
#'   Defaults to \code{TRUE}.
#' @param include_root Logical; if \code{TRUE}, also test \code{path} itself.
#'   Defaults to \code{TRUE}.
#' @param path_type Which detected 10x path to return. Defaults to
#'   \code{"outs"}. Supported values are \code{"outs"}, \code{"filtered"},
#'   \code{"raw"}, \code{"filtered_h5"}, \code{"raw_h5"}, and
#'   \code{"metrics"}.
#'
#' @return A named character vector of matching paths, where names are inferred
#'   sample identifiers.
#'
#' @examples
#' root <- tempfile("tenx-root-")
#' dir.create(root)
#' sample_dir <- file.path(root, "sample1", "outs")
#' dir.create(file.path(sample_dir, "filtered_feature_bc_matrix"), recursive = TRUE)
#' dir.create(file.path(sample_dir, "raw_feature_bc_matrix"), recursive = TRUE)
#' file.create(file.path(sample_dir, "metrics_summary.csv"))
#' sn_list_10x_paths(root)
#' sn_list_10x_paths(root, path_type = "filtered")
#'
#' @export
sn_list_10x_paths <- function(path,
                              recursive = TRUE,
                              include_root = TRUE,
                              path_type = c("outs", "filtered", "raw", "filtered_h5", "raw_h5", "metrics")) {
  if (!dir.exists(path)) {
    stop("`path` must be an existing directory.", call. = FALSE)
  }

  path_type <- match.arg(path_type)

  candidates <- .sn_find_10x_candidates(
    path = path,
    recursive = recursive,
    include_root = include_root
  )

  resolved <- lapply(candidates, .sn_locate_10x_outs_paths)
  resolved <- resolved[!vapply(resolved, is.null, logical(1))]
  if (length(resolved) == 0) {
    return(character(0))
  }

  outs_paths <- vapply(resolved, `[[`, character(1), "outs_path")
  resolved <- resolved[!duplicated(outs_paths)]

  selected <- vapply(
    resolved,
    FUN = function(info) .sn_select_10x_path(info, path_type = path_type) %||% NA_character_,
    FUN.VALUE = character(1),
    USE.NAMES = FALSE
  )
  keep <- !is.na(selected)
  selected <- selected[keep]
  sample_names <- vapply(
    resolved[keep],
    FUN = function(info) info$sample_name %||% basename(info$outs_path),
    FUN.VALUE = character(1),
    USE.NAMES = FALSE
  )
  names(selected) <- sample_names
  selected <- selected[order(names(selected), selected)]
  selected
}

.sn_find_10x_candidates <- function(path, recursive = TRUE, include_root = TRUE) {
  normalized_root <- normalizePath(path, winslash = "/", mustWork = TRUE)

  candidates <- if (isTRUE(recursive)) {
    .sn_find_10x_candidates_recursive(normalized_root)
  } else {
    list.dirs(path = normalized_root, recursive = FALSE, full.names = TRUE)
  }

  if (isTRUE(include_root)) {
    candidates <- c(normalized_root, candidates)
  }

  candidates <- unique(candidates[dir.exists(candidates)])
  if (!isTRUE(include_root)) {
    candidates <- setdiff(candidates, normalized_root)
  }

  candidates
}

.sn_find_10x_candidates_recursive <- function(path) {
  find_bin <- Sys.which("find")[["find"]]
  if (.Platform$OS.type == "unix" && nzchar(find_bin)) {
    find_args <- c(
      path,
      "-type", "d",
      "-name", "outs",
      "-print"
    )
    found <- tryCatch(
      suppressWarnings(system2(find_bin, args = find_args, stdout = TRUE, stderr = FALSE)),
      error = function(e) character(0)
    )
    found <- found[nzchar(found)]
    if (length(found) > 0) {
      return(found)
    }
  }

  directories <- list.dirs(path = path, recursive = TRUE, full.names = TRUE)
  directories[tolower(basename(directories)) == "outs"]
}

.sn_select_10x_path <- function(info, path_type = c("outs", "filtered", "raw", "filtered_h5", "raw_h5", "metrics")) {
  path_type <- match.arg(path_type)

  if (path_type %in% c("filtered_h5", "raw_h5")) {
    file_name <- sub("_h5$", "_feature_bc_matrix.h5", path_type)
    candidate <- file.path(info$outs_path, file_name)
    return(if (file.exists(candidate) && !dir.exists(candidate)) candidate else NULL)
  }
  switch(path_type,
    outs = info$outs_path %||% NULL,
    filtered = info$filtered_path %||% NULL,
    raw = info$raw_path %||% NULL,
    metrics = info$metrics_path %||% NULL
  )
}

.sn_is_url <- function(path) {
  is.character(path) &&
    length(path) == 1 &&
    grepl("^(https?|ftp)://", path, ignore.case = TRUE)
}

.sn_standardize_format <- function(format) {
  if (format %in% c(",", ";", "|")) {
    return(format)
  }
  format <- tolower(format)
  if (identical(format, "rda")) return("rdata")
  if (identical(format, "qs")) {
    stop("The .qs format is no longer supported; use .qs2 instead. ",
         "Existing files must be converted, not renamed.", call. = FALSE)
  }
  format
}

.sn_infer_format <- function(path) {
  if (tolower(path) == "clipboard") {
    return("clipboard")
  }

  if (.sn_is_url(path)) {
    path <- strsplit(path, "?", fixed = TRUE)[[1]][1]
  }

  if (dir.exists(path)) {
    return(.guess_dir_format(path))
  }

  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("gz", "bz2", "xz")) {
    path <- tools::file_path_sans_ext(path)
    ext <- tolower(tools::file_ext(path))
  }

  if (nzchar(ext)) .sn_standardize_format(ext) else NULL
}

.sn_is_custom_format <- function(format) {
  !is_null(format) && format %in% c(
    "10x", "10x_spatial", "starsolo", "bpcells", "h5ad", "h5", "gmt", "qs2", .genomic_exts
  )
}

.sn_download_custom_source <- function(path, format) {
  if (!.sn_is_url(path)) {
    return(path)
  }

  ext <- tools::file_ext(strsplit(path, "?", fixed = TRUE)[[1]][1])
  if (!nzchar(ext)) {
    ext <- format
  }
  tmp <- tempfile(fileext = paste0(".", ext))
  curl::curl_download(url = path, destfile = tmp, quiet = TRUE)
  tmp
}

.sn_dispatch_custom_reader <- function(path, format, ...) {
  if (format %in% .genomic_exts) {
    return(.import_genomic_tracks(file = path, ext = format, ...))
  }

  reader <- switch(format,
    bpcells = .import.rio_bpcells,
    `10x` = .import.rio_10x,
    `10x_spatial` = .import.rio_10x_spatial,
    starsolo = .import.rio_starsolo,
    h5ad = .import.rio_h5ad,
    h5 = .import.rio_h5,
    gmt = .import.rio_gmt,
    qs2 = .import.rio_qs2,
    NULL
  )

  if (is_null(reader)) {
    stop("Unsupported import format: ", format, call. = FALSE)
  }

  reader(file = path, ...)
}

# If .get_info return format is "", that means it's a directory of files,
# So, we need to use a function to guess the format based on the files inside the directory.
.guess_dir_format <- function(path) {
  files <- list.files(path = path)
  if (all(any(grepl("matrix.mtx.gz$", files)) && any(grepl("barcodes.tsv.gz$", files)) && any(grepl("features.tsv.gz$", files)))) {
    .sn_log_info("Detected 10x format in directory: {path}.")
    return("10x")
  } else if (all(any(grepl("matrix.mtx$", files)) && any(grepl("barcodes.tsv$", files)) && any(grepl("features.tsv$", files)))) {
    .sn_log_info("Detected STARsolo format in directory: {path}.")
    return("starsolo")
  } else if (all(c("version", "shape", "idxptr") %in% files) || any(grepl("val$", files))) {
    .sn_log_info("Detected BPCells format in directory: {path}.")
    return("bpcells")
  } else if (any(grepl("filtered_feature_bc_matrix.h5$", files))) {
    .sn_log_info("Detected 10x spatial format in directory: {path}.")
    return("10x_spatial")
  } else {
    .sn_log_info("Could not infer a directory format for: {path}.")
    return(NULL)
  }
}

#' Import a BPCells matrix directory through `rio`
#'
#' This adapter is exported so `rio` can dispatch to it.
#'
#' @rdname sn_read
#' @export
.import.rio_bpcells <- function(file, ...) {
  check_installed(pkg = "BPCells", reason = "to read BPCells format files.")
  mat <- BPCells::open_matrix_dir(dir = file, ...)

  return(mat)
}

#' @rdname sn_read
#' @export
.import.rio_10x <- function(file, ...) {
  check_installed(pkg = "Seurat", reason = "to read 10x format files.")
  mat <- Seurat::Read10X(data.dir = file, ...)

  return(mat)
}

#' @rdname sn_read
#' @export
.import.rio_10x_spatial <- function(file, ...) {
  check_installed(pkg = "Seurat", reason = "to read 10x spatial format files.")
  Seurat::Load10X_Spatial(data.dir = file, ...)
}

#' @rdname sn_read
#' @export
.import.rio_starsolo <- function(file, ...) {
  check_installed(pkg = "Seurat", reason = "to read STARsolo format files.")
  mat <- Seurat::ReadSTARsolo(data.dir = file, ...)

  return(mat)
}

#' @rdname sn_read
#' @export
.import.rio_h5ad <- function(file, ...) {
  check_installed(pkg = "anndataR", reason = "to read h5ad files.")
  mat <- anndataR::read_h5ad(path = file, ...)

  return(mat)
}

#' @rdname sn_read
#' @export
.import.rio_h5 <- function(file, ...) {
  check_installed(pkg = c("Seurat", "hdf5r"), reason = "to read 10x h5 files.")
  mat <- Seurat::Read10X_h5(file, ...)

  return(mat)
}

#' @rdname sn_read
#' @export
.import.rio_qs2 <- function(file, ..., bpcells_paths = NULL) {
  check_installed(pkg = "qs2", reason = "to read qs2 files.")
  .sn_restore_qs2_bpcells(qs2::qs_read(file = file, ...), file, bpcells_paths)
}

#' @title Import GMT files (from clusterProfiler)
#' @description
#' This function imports Gene Matrix Transposed (GMT) files into a two-column
#' data.frame of term–gene pairs.
#'
#' Adapted from `clusterProfiler::read.gmt()` (Y. Yu et al., 2012–2024),
#' which is licensed under the Artistic License 2.0.
#'
#' @details
#' The original implementation is available in the clusterProfiler package:
#' https://github.com/YuLab-SMU/clusterProfiler
#'
#' @return A data.frame with two columns: `term` and `gene`.
#' @seealso The original `read.gmt()` implementation in the `clusterProfiler`
#'   package.
#' @author Yu Guangchuang (original implementation)
#' @rdname sn_read
#' @export
.import.rio_gmt <- function(file, ...) {
  x <- readLines(file)
  res <- strsplit(x, "\t")
  names(res) <- vapply(res, function(y) y[1], character(1))
  res <- lapply(res, "[", -c(1:2))
  ont2gene <- utils::stack(res)
  ont2gene <- ont2gene[, c("ind", "values")]
  colnames(ont2gene) <- c("term", "gene")

  return(ont2gene)
}

#' Internal shared importer for genome annotation / track files
#' @keywords internal
.import_genomic_tracks <- function(file, ext = NULL, ...) {
  check_installed(
    pkg = "rtracklayer",
    reason = "to import genomic annotation/track files (gtf/gff/bed/bw/etc.)"
  )

  if (is.null(ext)) {
    ext <- tolower(tools::file_ext(file))
  }

  fmt_map <- list(
    gtf = "gtf",
    gff = "gff",
    gff1 = "gff1",
    gff2 = "gff2",
    gff3 = "gff3",
    wig = "wig",
    bed = "bed",
    bed15 = "bed15",
    bedgraph = "bedGraph",
    bw = "bigWig"
  )

  format <- fmt_map[[ext]]
  if (is.null(format)) {
    # fallback: let rtracklayer guess
    format <- ext
  }

  gr <- rtracklayer::import(con = file, format = format, ...)

  if (ext %in% c("gtf", "gff", "gff1", "gff2", "gff3", "bed", "bed15")) {
    return(as.data.frame(gr))
  } else {
    return(gr)
  }
}

.genomic_exts <- c("gtf", "gff", "gff1", "gff2", "gff3", "wig", "bed", "bed15", "bedgraph", "bw")

#' Write tabular and bioinformatics file formats
#'
#' A Shennong wrapper around `rio::export()` with support for common
#' single-cell formats such as BPCells, `.h5ad`, and 10x `.h5`.
#' Native RDS, RData, and QS2 serialization preserves matrix classes and
#' dimnames. Tabular formats convert base matrices to data frames. Dense and
#' sparse matrices are converted to BPCells iterable matrices for matrix writers.
#'
#' @param x Object to write.
#' @param path Output path. Missing parent directories are created
#'   automatically before dispatching the selected writer.
#' @param to Optional format override when it cannot be inferred from `path`.
#' @param auto_install Logical; when \code{TRUE}, install missing writer
#'   dependencies before writing. This includes \pkg{rio} plus optional
#'   Shennong custom writer dependencies such as \code{.qs2}, \code{.h5ad},
#'   \code{.h5}, or BPCells.
#' @param install_repos CRAN-like repositories used when \code{auto_install}
#'   needs to install CRAN packages.
#' @param install_ask Passed to \code{BiocManager::install()} when
#'   \code{auto_install} installs Bioconductor packages.
#' @param file Output path used by the exported `rio` adapter methods.
#' @param overwrite Logical; overwrite an existing BPCells directory.
#' @param mode File mode passed through to `anndataR::write_h5ad()`.
#' @param ... Additional arguments forwarded to the underlying exporter.
#'
#' @return Invisibly returns the output path.
#'
#' @examples
#' tmp <- tempfile(fileext = ".csv")
#' sn_write(mtcars[1:3, 1:3], tmp)
#'
#' @seealso [sn_read()]
#' @export
sn_write <- function(x,
                     path = NULL,
                     to = NULL,
                     auto_install = TRUE,
                     install_repos = getOption("repos"),
                     install_ask = FALSE,
                     ...) {
  if (is.null(path) && is.null(to)) {
    stop("Must specify 'path' and/or 'to'")
  }

  format <- if (!is_null(to)) {
    .sn_standardize_format(to)
  } else {
    .sn_infer_format(path)
  }

  .sn_ensure_sn_write_base_dependencies(
    auto_install = auto_install,
    repos = install_repos,
    ask = install_ask
  )

  if (is.null(path)) {
    path <- paste0(as.character(substitute(x)), ".", format)
  }
  .sn_ensure_output_parent(path)

  if (identical(format, "rds")) {
    saveRDS(x, file = path, ...)
    return(invisible(path))
  }
  if (identical(format, "rdata") && is.matrix(x)) {
    save(x, file = path, ...)
    return(invisible(path))
  }

  if ((is.matrix(x) && !format %in% c("rds", "rdata", "qs2", "h5", "bpcells")) ||
      inherits(x, "ArrowTabular")) {
    x <- as.data.frame(x)
  }
  if (!is.data.frame(x) && is.list(x) && length(x) == 1 && is.data.frame(x[[1]]) &&
    !format %in% c("xlsx", "html", "rdata", "rds", "json", "qs2", "fods", "ods")) {
    x <- x[[1]] ## fix 385
  }

  if (!is.data.frame(x) && !format %in% c(
    "xlsx", "html", "rdata", "rds", "json", "qs2", "fods", "ods",
    "bpcells", "h5ad", "h5"
  )) {
      stop("'x' is not a data.frame or matrix", call. = FALSE)
  }

  if (.sn_is_custom_format(format)) {
    .sn_ensure_writer_dependencies(
      format = format,
      x = x,
      auto_install = auto_install,
      repos = install_repos,
      ask = install_ask
    )
    .sn_dispatch_custom_writer(path = path, x = x, format = format, ...)
    return(invisible(path))
  }

  args <- c(
    list(x = x, file = path),
    if (!is_null(to)) list(format = format) else list(),
    list(...)
  )
  do.call(rio::export, args = args)
  invisible(path)
}

.sn_layer_backend_specs <- function(object, assays = NULL, layers = "counts") {
  .sn_validate_seurat_object(object)

  assays <- assays %||% names(object@assays)
  if (!is.character(assays) || length(assays) == 0L || anyNA(assays) || any(!nzchar(assays))) {
    stop("`assays` must contain one or more assay names, or be `NULL`.", call. = FALSE)
  }
  assays <- unique(assays)
  missing_assays <- setdiff(assays, names(object@assays))
  if (length(missing_assays) > 0L) {
    stop("Assay(s) not found: ", paste(missing_assays, collapse = ", "), call. = FALSE)
  }
  if (!is_null(layers) &&
      (!is.character(layers) || length(layers) == 0L || anyNA(layers) || any(!nzchar(layers)))) {
    stop("`layers` must contain one or more layer names, or be `NULL`.", call. = FALSE)
  }
  if (!is_null(layers)) {
    layers <- unique(layers)
  }

  specs <- list()
  for (assay in assays) {
    available_layers <- SeuratObject::Layers(object = object[[assay]])
    selected_layers <- layers %||% available_layers
    missing_layers <- setdiff(selected_layers, available_layers)
    if (length(missing_layers) > 0L) {
      stop(
        "Layer(s) not found in assay '", assay, "': ",
        paste(missing_layers, collapse = ", "),
        call. = FALSE
      )
    }
    for (layer in selected_layers) {
      specs[[length(specs) + 1L]] <- list(
        assay = assay,
        layer = layer,
        key = paste(assay, layer, sep = "/")
      )
    }
  }

  specs
}

.sn_uint32_compatible_matrix <- function(x) {
  if (.sn_is_iterable_matrix(x)) {
    type <- tryCatch(BPCells::matrix_type(x), error = function(...) NULL)
    return(identical(type, "uint32_t"))
  }

  values <- if (inherits(x, "sparseMatrix")) {
    if ("x" %in% methods::slotNames(x)) {
      methods::slot(x, "x")
    } else {
      rep.int(1, length(methods::slot(x, "i")))
    }
  } else {
    as.vector(x)
  }
  if (length(values) == 0L) {
    return(TRUE)
  }

  all(
    is.finite(values) &
      values >= 0 &
      values <= 4294967295 &
      values == floor(values)
  )
}

.sn_prepare_bpcells_layer <- function(x, layer, matrix_type = "auto") {
  if (identical(matrix_type, "auto")) {
    if (!grepl("count", layer, ignore.case = TRUE) || !.sn_uint32_compatible_matrix(x)) {
      return(x)
    }
    matrix_type <- "uint32_t"
  }

  if (identical(matrix_type, "uint32_t") && !.sn_uint32_compatible_matrix(x)) {
    stop(
      "Layer '", layer, "' cannot be safely stored as `uint32_t`; ",
      "values must be finite, non-negative integers no greater than 4294967295.",
      call. = FALSE
    )
  }

  current_type <- if (.sn_is_iterable_matrix(x)) {
    tryCatch(BPCells::matrix_type(x), error = function(...) NULL)
  } else {
    NULL
  }
  if (identical(current_type, matrix_type)) {
    return(x)
  }

  BPCells::convert_matrix_type(matrix = x, type = matrix_type)
}

.sn_restore_bpcells_targets <- function(targets, backups, committed) {
  for (i in rev(seq_along(targets))) {
    if (isTRUE(committed[[i]]) && dir.exists(targets[[i]])) {
      unlink(targets[[i]], recursive = TRUE, force = TRUE)
    }
    backup <- backups[[i]]
    if (!is.na(backup) && dir.exists(backup) && !dir.exists(targets[[i]])) {
      file.rename(backup, targets[[i]])
    }
  }
  invisible(NULL)
}

.sn_set_layers_bpcells <- function(object,
                                   specs,
                                   directory,
                                   matrix_type = "auto",
                                   overwrite = FALSE,
                                   verbose = TRUE) {
  targets <- vapply(specs, function(spec) {
    file.path(
      directory,
      .sn_metadata_suffix(spec$assay),
      .sn_metadata_suffix(spec$layer)
    )
  }, character(1))
  if (anyDuplicated(targets)) {
    stop("Selected assay/layer names resolve to duplicate BPCells directories.", call. = FALSE)
  }
  existing <- targets[dir.exists(targets)]
  if (length(existing) > 0L && !isTRUE(overwrite)) {
    stop(
      "BPCells layer directory already exists: ",
      paste(existing, collapse = ", "),
      call. = FALSE
    )
  }

  for (target in existing) .sn_check_bpcells_overwrite(target)

  staged <- rep(NA_character_, length(targets))
  backups <- rep(NA_character_, length(targets))
  committed <- rep(FALSE, length(targets))
  on.exit({
    for (path in staged[!is.na(staged)]) {
      if (dir.exists(path)) unlink(path, recursive = TRUE, force = TRUE)
    }
  }, add = TRUE)

  for (i in seq_along(specs)) {
    spec <- specs[[i]]
    target <- targets[[i]]
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    staged[[i]] <- tempfile(
      pattern = paste0(".", basename(target), "-staged-"),
      tmpdir = dirname(target)
    )
    if (verbose) {
      .sn_log_info(
        "Staging assay '{spec$assay}' layer '{spec$layer}' for BPCells: {target}."
      )
    }
    mat <- SeuratObject::LayerData(
      object = object,
      assay = spec$assay,
      layer = spec$layer
    )
    mat <- .sn_prepare_bpcells_layer(
      x = mat,
      layer = spec$layer,
      matrix_type = matrix_type
    )
    BPCells::write_matrix_dir(mat = mat, dir = staged[[i]])
  }

  tryCatch(
    {
      for (i in seq_along(targets)) {
        target <- targets[[i]]
        if (dir.exists(target)) {
          if (!isTRUE(overwrite)) stop("BPCells layer directory already exists: ", target, call. = FALSE)
          backups[[i]] <- tempfile(
            pattern = paste0(".", basename(target), "-backup-"),
            tmpdir = dirname(target)
          )
          if (!file.rename(target, backups[[i]])) {
            stop("Could not move the existing BPCells directory aside: ", target, call. = FALSE)
          }
          .sn_check_bpcells_overwrite(backups[[i]])
        }
        if (!file.rename(staged[[i]], target)) {
          if (!is.na(backups[[i]]) && dir.exists(backups[[i]])) {
            file.rename(backups[[i]], target)
          }
          stop("Could not install the staged BPCells directory: ", target, call. = FALSE)
        }
        committed[[i]] <- TRUE
      }

      opened <- lapply(targets, BPCells::open_matrix_dir)
      for (i in seq_along(specs)) {
        spec <- specs[[i]]
        SeuratObject::LayerData(
          object = object,
          assay = spec$assay,
          layer = spec$layer
        ) <- opened[[i]]
      }
    },
    error = function(error) {
      .sn_restore_bpcells_targets(
        targets = targets,
        backups = backups,
        committed = committed
      )
      stop(conditionMessage(error), call. = FALSE)
    }
  )

  for (backup in backups[!is.na(backups)]) {
    if (dir.exists(backup)) unlink(backup, recursive = TRUE, force = TRUE)
  }
  converted <- stats::setNames(
    as.list(normalizePath(targets, mustWork = TRUE)),
    vapply(specs, `[[`, character(1), "key")
  )
  bindings <- object@misc$bpcells_layers %||% list()
  bindings[names(converted)] <- converted
  object@misc$bpcells_layers <- bindings
  object
}

#' Set the storage backend for Seurat assay layers
#'
#' \code{sn_set_layer_backend()} switches selected Seurat assay layers between
#' on-disk BPCells matrices and in-memory sparse matrices without changing the
#' assay or layer names. Use \code{backend = "bpcells"} to write and rebind
#' layers, or \code{backend = "memory"} to materialize them as
#' \code{dgCMatrix} objects.
#'
#' BPCells matrix directories remain external to a serialized Seurat object.
#' With \code{sn_write()} and \code{sn_read()}, QS2 snapshots use relative
#' directory paths and verify their content fingerprints. Move the matrix
#' directories and snapshot together, preserving their relative paths. Materializing a
#' layer with \code{backend = "memory"} does not delete its BPCells directory.
#'
#' @param object A Seurat object.
#' @param backend Target storage backend: \code{"bpcells"} or
#'   \code{"memory"}.
#' @param directory Output directory containing one BPCells matrix directory
#'   per selected assay/layer. Required for \code{backend = "bpcells"} and
#'   ignored for \code{backend = "memory"}.
#' @param assays Assays to convert. Defaults to all assays.
#' @param layers Layers to convert within each assay. Defaults to
#'   \code{"counts"}. Use \code{NULL} to convert all layers in each selected
#'   assay.
#' @param matrix_type BPCells storage type. \code{"auto"} stores compatible
#'   count-like layers as \code{"uint32_t"} and otherwise preserves their
#'   numeric representation. Explicit alternatives are \code{"uint32_t"},
#'   \code{"double"}, and \code{"float"}. Used only for
#'   \code{backend = "bpcells"}.
#' @param overwrite Logical; replace existing BPCells matrix directories.
#' @param verbose Whether to print progress messages.
#'
#' @return A Seurat object with the selected layers rebound to the requested
#'   storage backend.
#'
#' @examples
#' \dontrun{
#' pbmc <- sn_set_layer_backend(
#'   pbmc,
#'   backend = "bpcells",
#'   directory = "data/processed/pbmc_bpcells",
#'   layers = c("counts", "data")
#' )
#' pbmc <- sn_set_layer_backend(
#'   pbmc,
#'   backend = "memory",
#'   layers = "counts"
#' )
#' }
#' @export
sn_set_layer_backend <- function(object,
                                 backend = c("bpcells", "memory"),
                                 directory = NULL,
                                 assays = NULL,
                                 layers = "counts",
                                 matrix_type = c("auto", "uint32_t", "double", "float"),
                                 overwrite = FALSE,
                                 verbose = TRUE) {
  check_installed(pkg = "SeuratObject", reason = "to set Seurat layer storage backends.")
  backend <- match.arg(backend)
  matrix_type <- match.arg(matrix_type)
  specs <- .sn_layer_backend_specs(
    object = object,
    assays = assays,
    layers = layers
  )

  if (identical(backend, "bpcells")) {
    check_installed(pkg = "BPCells", reason = "to store Seurat layers with BPCells.")
    if (!is.character(directory) || length(directory) != 1L || is.na(directory) || !nzchar(directory)) {
      stop("`directory` must be a non-empty output directory for the BPCells backend.", call. = FALSE)
    }
    object <- .sn_set_layers_bpcells(
      object = object,
      specs = specs,
      directory = directory,
      matrix_type = matrix_type,
      overwrite = overwrite,
      verbose = verbose
    )
  } else {
    has_bpcells <- vapply(specs, function(spec) {
      .sn_is_iterable_matrix(SeuratObject::LayerData(
        object = object,
        assay = spec$assay,
        layer = spec$layer
      ))
    }, logical(1))
    if (any(has_bpcells)) {
      check_installed(pkg = "BPCells", reason = "to materialize BPCells-backed Seurat layers.")
    }

    for (spec in specs) {
      if (verbose) {
        .sn_log_info(
          "Materializing assay '{spec$assay}' layer '{spec$layer}' as `dgCMatrix`."
        )
      }
      mat <- SeuratObject::LayerData(
        object = object,
        assay = spec$assay,
        layer = spec$layer
      )
      mat <- .sn_as_sparse_matrix(mat)
      if (!inherits(mat, "dgCMatrix")) {
        mat <- methods::as(mat, "dgCMatrix")
      }
      SeuratObject::LayerData(
        object = object,
        assay = spec$assay,
        layer = spec$layer
      ) <- mat
    }

    keys <- vapply(specs, `[[`, character(1), "key")
    bindings <- object@misc$bpcells_layers %||% list()
    bindings[keys] <- NULL
    object@misc$bpcells_layers <- bindings
  }

  .sn_log_seurat_command(
    object = object,
    assay = specs[[1]]$assay,
    name = "sn_set_layer_backend"
  )
}

#' Convert Seurat assay layers to BPCells-backed matrices
#'
#' \code{sn_convert_bpcells()} is the compatibility wrapper for
#' \code{sn_set_layer_backend(backend = "bpcells")}. New code can use
#' \code{sn_set_layer_backend()} when layers need to move in either direction.
#'
#' @inheritParams sn_set_layer_backend
#' @return A Seurat object with selected layers backed by BPCells matrices.
#' @seealso [sn_set_layer_backend()]
#' @export
sn_convert_bpcells <- function(object,
                               directory,
                               assays = NULL,
                               layers = "counts",
                               overwrite = FALSE,
                               verbose = TRUE,
                               matrix_type = c("auto", "uint32_t", "double", "float")) {
  sn_set_layer_backend(
    object = object,
    backend = "bpcells",
    directory = directory,
    assays = assays,
    layers = layers,
    matrix_type = match.arg(matrix_type),
    overwrite = overwrite,
    verbose = verbose
  )
}

.sn_ensure_sn_write_base_dependencies <- function(auto_install = TRUE,
                                                  repos = getOption("repos"),
                                                  ask = FALSE) {
  if (rlang::is_installed("rio")) {
    return(invisible("rio"))
  }

  if (!isTRUE(auto_install)) {
    check_installed(pkg = "rio", reason = "to use `sn_write()` function.")
  }

  .sn_log_info("Installing missing writer package(s) for sn_write: rio.")
  sn_install_dependencies(
    packages = "rio",
    missing_only = TRUE,
    repos = repos,
    ask = ask,
    github_dependencies = NA
  )
  check_installed(pkg = "rio", reason = "to use `sn_write()` function.")
  invisible("rio")
}

.sn_writer_dependency_packages <- function(format, x = NULL) {
  switch(format,
    bpcells = "BPCells",
    h5 = "BPCells",
    h5ad = unique(c(
      "anndataR",
      "SingleCellExperiment",
      "rhdf5",
      if (!inherits(x = x, what = "SingleCellExperiment")) "Seurat"
    )),
    qs2 = "qs2",
    character(0)
  )
}

.sn_ensure_writer_dependencies <- function(format,
                                           x = NULL,
                                           auto_install = TRUE,
                                           repos = getOption("repos"),
                                           ask = FALSE) {
  packages <- .sn_writer_dependency_packages(format = format, x = x)
  missing <- .sn_find_missing_packages(packages)
  if (length(missing) == 0) {
    return(invisible(packages))
  }

  if (!isTRUE(auto_install)) {
    stop(
      "The package(s) ", paste(missing, collapse = ", "),
      " are required to write ", format, " files.",
      call. = FALSE
    )
  }

  .sn_log_info(
    "Installing missing writer package(s) for {format}: ",
    "{paste(missing, collapse = ', ')}."
  )
  .sn_install_writer_dependency_packages(
    packages = missing,
    repos = repos,
    ask = ask
  )

  failed <- .sn_find_missing_packages(missing)
  if (length(failed) > 0) {
    stop(
      "Failed to install writer package(s): ", paste(failed, collapse = ", "),
      ". Install them manually or call `sn_write(..., auto_install = FALSE)` ",
      "to fail immediately.",
      call. = FALSE
    )
  }

  invisible(packages)
}

.sn_install_writer_dependency_packages <- function(packages,
                                                   repos = getOption("repos"),
                                                   ask = FALSE) {
  packages <- unique(stats::na.omit(packages))
  if (length(packages) == 0) {
    return(invisible(NULL))
  }

  sn_install_dependencies(
    packages = packages,
    missing_only = TRUE,
    repos = repos,
    ask = ask,
    github_dependencies = NA
  )

  invisible(packages)
}

.sn_ensure_output_parent <- function(path) {
  if (!is.character(path) || length(path) != 1L || !nzchar(path)) {
    stop("`path` must be a non-empty character scalar.", call. = FALSE)
  }

  parent <- dirname(path)
  if (is.na(parent) || !nzchar(parent) || identical(parent, ".")) {
    return(invisible(path))
  }

  if (!dir.exists(parent)) {
    dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(parent)) {
    stop("Failed to create output directory: ", parent, call. = FALSE)
  }

  invisible(path)
}

.sn_dispatch_custom_writer <- function(path, x, format, ...) {
  writer <- switch(format,
    bpcells = .export.rio_bpcells,
    h5ad = .export.rio_h5ad,
    h5 = .export.rio_h5,
    qs2 = .export.rio_qs2,
    NULL
  )

  if (is_null(writer)) {
    stop("Unsupported export format: ", format, call. = FALSE)
  }

  writer(file = path, x = x, ...)
}

#' Export a matrix to a BPCells directory through `rio`
#'
#' This adapter is exported so `rio` can dispatch to it.
#'
#' @rdname sn_write
#' @export
.export.rio_bpcells <- function(file, x, overwrite = FALSE, ...) {
  check_installed_github(
    pkg = "BPCells",
    repo = "bnprks/BPCells/r",
    reason = "to write BPCells format files."
  )
  if (!inherits(x, "IterableMatrix")) {
    x <- methods::as(.sn_as_sparse_matrix(x), "IterableMatrix")
  }
  if ((isTRUE(overwrite) || is.character(overwrite)) && dir.exists(file)) .sn_check_bpcells_overwrite(file)
  BPCells::write_matrix_dir(mat = x, dir = file, overwrite = overwrite, ...)
}

#' @rdname sn_write
#' @export
.export.rio_h5ad <- function(file, x, mode = "w", ...) {
  check_installed_github(
    pkg = "anndataR", repo = "scverse/anndataR",
    reason = "to write h5ad files."
  )
  check_installed(pkg = c("SingleCellExperiment", "rhdf5"), reason = "to write h5ad files.")
  if (inherits(x = x, what = "SingleCellExperiment")) {
    sce <- x
  } else {
    check_installed(pkg = "Seurat", reason = "to convert Seurat objects before writing h5ad files.")
    sce <- Seurat::as.SingleCellExperiment(x = x)
  }
  anndataR::write_h5ad(object = sce, path = file, mode = mode, ...)
}

#' @rdname sn_write
#' @export
.export.rio_h5 <- function(file, x, ...) {
  check_installed_github(
    pkg = "BPCells",
    repo = "bnprks/BPCells/r",
    reason = "to write 10x h5 files."
  )
  if (!inherits(x, "IterableMatrix")) {
    x <- methods::as(.sn_as_sparse_matrix(x), "IterableMatrix")
  }
  BPCells::write_matrix_10x_hdf5(
    mat = x, path = file, ...
  )
}

#' @rdname sn_write
#' @export
.export.rio_qs2 <- function(file, x, ...) {
  check_installed(pkg = "qs2", reason = "to write qs2 files.")
  qs2::qs_save(object = .sn_prepare_qs2_bpcells(x, file), file = file, ...)
}

#' Add metadata and embeddings exported from AnnData
#'
#' Reads metadata and/or embedding tables from disk and adds them back to a
#' Seurat object.
#'
#' @param object A Seurat object.
#' @param metadata_path Optional path to a metadata table whose first column
#'   contains cell names.
#' @param umap_path Optional path to an embedding table whose first column
#'   contains cell names.
#' @param key Reduction key used when storing the imported embedding.
#'
#' @return The updated Seurat object.
#'
#' @examples
#' \dontrun{
#' object <- sn_add_data_from_anndata(
#'   object,
#'   metadata_path = "obs.csv",
#'   umap_path = "umap.csv"
#' )
#' }
#'
#' @export
sn_add_data_from_anndata <- function(object, metadata_path = NULL, umap_path = NULL, key = "umap") {
  read_anndata_table <- function(path) {
    if (identical(.sn_infer_format(path), "csv")) {
      return(utils::read.csv(
        file = path,
        row.names = 1,
        check.names = FALSE
      ))
    }

    sn_read(path = path, row_names = 1)
  }

  if (!is_null(x = umap_path)) {
    umap <- read_anndata_table(umap_path) |>
      Matrix::as.matrix()
    if (!setequal(rownames(umap), colnames(object)) || anyDuplicated(rownames(umap))) {
      stop("AnnData embedding cell IDs must exactly match the Seurat object.", call. = FALSE)
    }
    umap <- umap[colnames(object), , drop = FALSE]
    reduction_key <- if (grepl("_$", key)) key else paste0(key, "_")
    object[[key]] <- Seurat::CreateDimReducObject(
      embeddings = umap,
      key = reduction_key,
      assay = SeuratObject::DefaultAssay(object)
    )
  }
  if (!is_null(x = metadata_path)) {
    metadata <- read_anndata_table(metadata_path)
    if (!setequal(rownames(metadata), colnames(object))) stop("AnnData metadata cell IDs must exactly match the Seurat object.", call. = FALSE)
    object <- Seurat::AddMetaData(object = object, metadata = metadata)
  }
  .sn_log_seurat_command(object = object, name = "sn_add_data_from_anndata")
}
