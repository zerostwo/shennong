# R's JSON-compatible payload uses row-oriented tables and unboxed scalars.
# Store only the structure needed to invert those transformations. The existing
# array extension remains the sole authority for array shapes and axis labels.
.sn_bundle_structure <- function(x) {
  if (is.null(x)) return(list(kind = "null"))
  if (is.array(x)) {
    node <- list(kind = "array")
    if (is.double(x) && any(is.nan(x))) node$nan <- I(which(is.nan(x)))
    return(node)
  }
  if (is.list(x)) {
    if (is.data.frame(x)) {
      node <- list(kind = "table", n = nrow(x), tibble = inherits(x, "tbl_df"))
      if (.row_names_info(x) > 0L) node$row_names <- I(row.names(x))
    } else {
      node <- list(kind = "list")
    }
    node$children <- unname(lapply(x, .sn_bundle_structure))
  } else {
    node <- list(kind = typeof(x), n = length(x))
    if (is.double(x) && any(is.nan(x))) node$nan <- I(which(is.nan(x)))
  }
  if (!is.null(names(x))) node$names <- I(names(x))
  if (inherits(x, "AsIs")) node$as_is <- TRUE
  node
}

# jsonlite uses the reserved _row key to emit explicit row names. In this
# particular collision the independent row-name metadata owns the row labels.
.sn_bundle_wire_values <- function(x) {
  if (!is.list(x)) return(x)
  if (is.data.frame(x) && "_row" %in% names(x)) row.names(x) <- NULL
  for (i in which(vapply(x, is.list, logical(1)))) x[[i]] <- .sn_bundle_wire_values(x[[i]])
  x
}

.sn_bundle_invalid <- function(detail) {
  stop("Invalid Result Bundle serialization metadata: ", detail, call. = FALSE)
}

.sn_bundle_index <- function(x, positive = FALSE) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x == trunc(x) &&
    x >= as.integer(positive) && x <= .Machine$integer.max
}

.sn_bundle_names <- function(values, n) {
  if (!is.list(values) || !is.null(names(values)) || length(values) != n)
    .sn_bundle_invalid("incorrect number of labels")
  vapply(values, function(value) {
    if (is.null(value)) return(NA_character_)
    if (!is.character(value) || length(value) != 1L) .sn_bundle_invalid("invalid label")
    value
  }, character(1), USE.NAMES = FALSE)
}

.sn_bundle_atomic <- function(values, type) {
  if (!type %in% c("integer", "double", "character", "logical")) .sn_bundle_invalid("unknown storage type")
  prototype <- vector(type, 1L)
  vapply(values, function(value) {
    if (is.null(value)) return(prototype[NA_integer_])
    valid <- length(value) == 1L && switch(type,
      integer = is.numeric(value) && is.finite(value) && value == trunc(value) && abs(value) <= .Machine$integer.max,
      double = is.numeric(value), character = is.character(value), logical = is.logical(value))
    if (!valid) .sn_bundle_invalid(paste("incompatible", type, "value"))
    if (type == "integer") as.integer(value) else value
  }, prototype, USE.NAMES = FALSE)
}

.sn_bundle_decode_array <- function(value, record) {
  dimensions <- record$dim
  if (!is.list(dimensions) || !length(dimensions) ||
      !all(vapply(dimensions, .sn_bundle_index, logical(1)))) .sn_bundle_invalid("invalid array dimensions")
  dimensions <- as.integer(unlist(dimensions, use.names = FALSE))
  type <- record$storage_type
  if (!is.character(type) || length(type) != 1L) .sn_bundle_invalid("missing array storage type")
  # The wire nests by first axis, whereas R stores by last axis.
  flatten <- function(part, axis) {
    if (!is.list(part) || !is.null(names(part)) || length(part) != dimensions[[axis]])
      .sn_bundle_invalid("array dimensions disagree with its values")
    if (axis == length(dimensions)) return(.sn_bundle_atomic(part, type))
    unlist(lapply(part, flatten, axis = axis + 1L), use.names = FALSE)
  }
  cells <- flatten(value, 1L)
  if (!length(cells)) cells <- .sn_bundle_atomic(list(), type)
  array <- array(cells, dim = rev(dimensions))
  if (length(dimensions) > 1L) array <- aperm(array, rev(seq_along(dimensions)))
  if (!is.null(record$dimnames)) {
    if (!is.list(record$dimnames) || length(record$dimnames) != length(dimensions))
      .sn_bundle_invalid("incorrect number of array axes")
    labels <- Map(function(x, n) if (is.null(x)) NULL else .sn_bundle_names(x, n), record$dimnames, dimensions)
    if (!is.null(record$axis_names)) names(labels) <- .sn_bundle_names(record$axis_names, length(dimensions))
    dimnames(array) <- labels
  } else if (!is.null(record$axis_names)) .sn_bundle_invalid("axis names without dimnames")
  array
}

.sn_bundle_array_index <- function(serialization) {
  records <- serialization$arrays
  if (!setequal(names(serialization), c("schema", "arrays")) ||
      !identical(serialization$schema, "shennong.dev/r-array-metadata/v1") ||
      !is.list(records) || !is.null(names(records))) .sn_bundle_invalid("unknown or malformed array metadata")
  index <- new.env(parent = emptyenv())
  key <- function(path) as.character(jsonlite::toJSON(path, auto_unbox = TRUE))
  for (record in records) {
    required <- c("path", "storage_type", "dim", "dimnames", "axis_names")
    if (!is.list(record) || !setequal(names(record), required) || !is.list(record$path) ||
        !length(record$path) || !all(vapply(record$path, function(x)
          (is.character(x) && length(x) == 1L && nzchar(x)) || .sn_bundle_index(x, TRUE), logical(1))))
      .sn_bundle_invalid("invalid array record or path")
    id <- key(record$path)
    if (exists(id, index, inherits = FALSE)) .sn_bundle_invalid("duplicate array path")
    index[[id]] <- record
  }
  list(take = function(path) {
    id <- key(path)
    record <- index[[id]]
    if (!is.null(record)) rm(list = id, envir = index)
    record
  }, positional = function(path, i) {
    prefix <- c(path, list(i))
    any(vapply(as.list(index), function(record)
      length(record$path) >= length(prefix) && identical(record$path[seq_along(prefix)], prefix), logical(1)))
  }, finish = function() {
    if (length(ls(index, all.names = TRUE))) .sn_bundle_invalid("unresolved array path")
  })
}

.sn_bundle_restore_table <- function(value, node, path, decode) {
  n <- node$n
  if (!.sn_bundle_index(n) || !is.list(value) || !is.null(names(value)) || length(value) != n)
    .sn_bundle_invalid("table row count disagrees with its values")
  if (!is.logical(node$tibble) || length(node$tibble) != 1L || !is.list(node$children) ||
      !is.null(names(node$children))) .sn_bundle_invalid("invalid table descriptor")
  children <- node$children
  columns <- .sn_bundle_names(node$names, length(children))
  if (anyNA(columns) || any(!nzchar(columns)) || anyDuplicated(columns)) .sn_bundle_invalid("invalid table columns")
  row_ids <- if (is.null(node$row_names)) NULL else .sn_bundle_names(node$row_names, n)
  for (i in seq_along(value)) {
    row <- value[[i]]
    keys <- names(row)
    allowed <- columns
    if (!is.null(row_ids) && !"_row" %in% columns) allowed <- c(allowed, "_row")
    if (!is.list(row) || !all(columns %in% keys) || length(setdiff(keys, allowed))) .sn_bundle_invalid("table row fields disagree with columns")
    if (!is.null(row_ids) && !"_row" %in% columns && "_row" %in% keys &&
        !identical(row[["_row"]], row_ids[[i]])) .sn_bundle_invalid("table row names disagree")
  }
  fields <- lapply(seq_along(columns), function(i) {
    name <- columns[[i]]
    decode(lapply(value, `[[`, name), children[[i]], c(path, list(name)))
  })
  names(fields) <- columns
  if (!is.null(row_ids) && (anyDuplicated(row_ids) || anyNA(row_ids))) .sn_bundle_invalid("invalid table row names")
  class(fields) <- if (isTRUE(node$tibble)) c("tbl_df", "tbl", "data.frame") else "data.frame"
  attr(fields, "row.names") <- row_ids %||% .set_row_names(as.integer(n))
  if (any(vapply(fields, NROW, integer(1)) != n)) .sn_bundle_invalid("invalid table column length")
  fields
}

.sn_bundle_restore_structure <- function(payload, root, arrays) {
  restore_nan <- function(out, positions) {
    if (is.null(positions)) return(out)
    if (!is.double(out) || !is.list(positions) || !is.null(names(positions)) ||
        !all(vapply(positions, .sn_bundle_index, logical(1), positive = TRUE))) .sn_bundle_invalid("invalid NaN indices")
    positions <- unlist(positions)
    if (anyDuplicated(positions) || any(positions > length(out)) || any(!is.na(out[positions])))
      .sn_bundle_invalid("NaN indices disagree with values")
    out[positions] <- NaN
    out
  }
  decode <- function(value, node, path) {
    if (!is.list(node) || !is.character(node$kind) || length(node$kind) != 1L) .sn_bundle_invalid("missing node kind")
    kind <- node$kind
    allowed <- switch(kind, array = "nan", null = character(),
      table = c("n", "names", "children", "tibble", "row_names"),
      list = c("children", "names", "as_is"), c("n", "names", "as_is", "nan"))
    if (length(setdiff(names(node), c("kind", allowed)))) .sn_bundle_invalid("unknown structure fields")
    if ("as_is" %in% names(node) && !identical(node$as_is, TRUE)) .sn_bundle_invalid("invalid as_is flag")
    if (kind == "array") {
      record <- arrays$take(path)
      if (is.null(record)) .sn_bundle_invalid("missing array record")
      return(restore_nan(.sn_bundle_decode_array(value, record), node$nan))
    }
    if (kind == "null") {
      if (!is.null(value)) .sn_bundle_invalid("expected a null value")
      return(NULL)
    }
    if (kind == "table") return(.sn_bundle_restore_table(value, node, path, decode))
    if (kind == "list") {
      children <- node$children
      if (!is.list(children) || !is.null(names(children)) || !is.list(value) ||
          length(value) != length(children)) .sn_bundle_invalid("list length disagrees with its values")
      labels <- if (is.null(node$names)) NULL else .sn_bundle_names(node$names, length(children))
      if (!is.null(labels) && anyNA(labels)) .sn_bundle_invalid("missing list label")
      keys <- if (is.null(labels)) NULL else ifelse(nzchar(labels), labels, as.character(seq_along(labels)))
      if (!setequal(as.character(names(value)), as.character(keys)) || anyDuplicated(keys))
        .sn_bundle_invalid("list field names disagree")
      if (length(keys)) value <- value[keys]
      out <- lapply(seq_along(children), function(i) {
        named <- !is.null(labels) && nzchar(labels[[i]])
        decode(value[[i]], children[[i]], c(path, list(if (named) labels[[i]] else i)))
      })
      names(out) <- labels
    } else {
      if (!.sn_bundle_index(node$n)) .sn_bundle_invalid("invalid vector length")
      values <- if (is.list(value)) value else list(value)
      if (!is.null(names(values)) || length(values) != node$n) .sn_bundle_invalid("vector length disagrees with its values")
      out <- .sn_bundle_atomic(values, kind)
      if (!is.null(node$names)) names(out) <- .sn_bundle_names(node$names, length(out))
      out <- restore_nan(out, node$nan)
    }
    if (isTRUE(node$as_is)) out <- I(out)
    out
  }
  decode(payload, root, list())
}

.sn_bundle_restore_legacy <- function(payload, arrays) {
  # Legacy JSON supplies identities for arrays but only the JSON representation
  # for other values. Known result fields constrain the remaining conversions.
  decode <- function(value, path) {
    record <- arrays$take(path)
    if (!is.null(record)) return(.sn_bundle_decode_array(value, record))
    field <- if (length(path)) path[[length(path)]] else ""
    if (length(path) == 3L && identical(path[1:2], list("result", "tables")) &&
        is.list(value) && is.null(names(value)) &&
        all(vapply(value, function(row) is.list(row) && !is.null(names(row)), logical(1)))) {
      columns <- if (length(value)) names(value[[1L]]) else character()
      if (!all(vapply(value, function(row) identical(names(row), columns), logical(1))))
        .sn_bundle_invalid("inconsistent legacy table columns")
      fields <- lapply(columns, function(col) decode(lapply(value, `[[`, col), c(path, list(col))))
      names(fields) <- columns
      row_ids <- NULL
      if ("_row" %in% columns && is.character(fields[["_row"]]) && !anyDuplicated(fields[["_row"]])) {
        row_ids <- fields[["_row"]]
        # Preserve the field as well: old files did not distinguish an
        # ordinary column called _row from jsonlite's row-label projection.
      }
      return(structure(fields, class = "data.frame", row.names = row_ids %||% .set_row_names(length(value))))
    }
    if (identical(path, list("result", "warnings")) ||
        (length(path) == 2L && identical(path[[1L]], "validation") && field %in% c("errors", "warnings"))) {
      return(.sn_bundle_atomic(if (is.list(value)) value else list(value), "character"))
    }
    if (is.null(value)) {
      if (identical(field, "random_seed") || "random_seed" %in% unlist(path)) return(NA_integer_)
      if ("package_versions" %in% unlist(path)) return(NA_character_)
      return(NULL)
    }
    if (!is.list(value)) return(value)
    keys <- names(value)
    if (!length(value)) return(value)
    if (!is.null(keys)) {
      numbered <- which(keys == as.character(seq_along(keys)))
      for (i in numbered) if (arrays$positional(path, i)) keys[[i]] <- ""
    }
    out <- lapply(seq_along(value), function(i) {
      selector <- if (is.null(keys) || !nzchar(keys[[i]])) i else keys[[i]]
      decode(value[[i]], c(path, list(selector)))
    })
    if (!is.null(keys)) return(stats::setNames(out, keys))
    scalar <- vapply(out, function(x) is.null(x) || (is.atomic(x) && length(x) == 1L && !is.array(x)), logical(1))
    if (all(scalar)) {
      types <- unique(vapply(Filter(Negate(is.null), out), typeof, character(1)))
      if (!length(types)) types <- "logical"
      if (all(types %in% c("integer", "double"))) types <- if ("double" %in% types) "double" else "integer"
      if (length(types) == 1L) return(.sn_bundle_atomic(out, types))
    }
    out
  }
  decode(payload, list())
}

#' @rdname result_bundle
#' @param expected_sha256 Optional expected 64-character SHA-256 digest for the
#'   exact JSON file bytes, for example the export receipt's `digest$value`.
#' @export
sn_read_result_bundle <- function(path, expected_sha256 = NULL) {
  path <- .sn_result_bundle_scalar(path, "path")
  if (!file.exists(path) || dir.exists(path)) stop("Result Bundle file does not exist: ", path, call. = FALSE)
  bytes <- readBin(path, "raw", n = file.info(path)$size)
  if (!is.null(expected_sha256)) {
    expected <- .sn_result_bundle_digest(list(algorithm = "sha256", value = expected_sha256), "expected_sha256")
    if (!identical(digest::digest(bytes, "sha256", serialize = FALSE), expected$value))
      stop("Result Bundle SHA-256 digest disagrees with the expected digest.", call. = FALSE)
  }
  payload <- jsonlite::parse_json(rawToChar(bytes), simplifyVector = FALSE)
  check_keys <- function(x) {
    if (is.list(x)) {
      if (anyDuplicated(names(x))) .sn_bundle_invalid("duplicate JSON field names")
      invisible(lapply(x, check_keys))
    }
  }
  check_keys(payload)
  if (!is.list(payload) || !identical(payload$schema, .sn_result_bundle_schema()))
    .sn_bundle_invalid("unknown Result Bundle schema")
  if ("r_structure" %in% names(payload) && (!is.list(payload[["r_structure"]]) ||
      !setequal(names(payload[["r_structure"]]), c("schema", "root"))))
    .sn_bundle_invalid("malformed R structure extension")
  structure_record <- payload[["r_structure"]]
  serialization <- payload[["serialization"]]
  if (is.null(serialization) && "serialization" %in% names(payload)) .sn_bundle_invalid("null serialization")
  arrays <- .sn_bundle_array_index(serialization %||% list(schema = "shennong.dev/r-array-metadata/v1", arrays = list()))
  payload$serialization <- payload$r_structure <- NULL
  if (is.null(structure_record)) {
    warning("Legacy Result Bundle: restoring recorded arrays and JSON values. Original vector labels, empty column types and ambiguous R containers cannot be recovered.", call. = FALSE)
    restored <- .sn_bundle_restore_legacy(payload, arrays)
  } else {
    if (!identical(structure_record$schema, "shennong.dev/r-structure/v1") || is.null(serialization))
      .sn_bundle_invalid("unknown or incomplete R structure metadata")
    restored <- .sn_bundle_restore_structure(payload, structure_record$root, arrays)
  }
  arrays$finish()
  class(restored) <- c("sn_result_bundle", "list")
  sn_validate_result_bundle(restored)
  restored
}
