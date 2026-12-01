test_that("new JSON bundles round trip scientific labels, table columns and empty values", {
  values <- matrix(c(10, 20, 30, 8, 11, 19, 27, 12, 8, 25, 24, 14, 14, 16, 31, 9), 4,
    dimnames = list(paste0("G", 1:4), paste0("S", 1:4)))
  result <- sn_assess_bulk_qc(values)
  result$diagnostics$examples <- list(
    scores = c(G1 = 2, G3 = NA_real_), empty = integer(), empty_list = list(),
    mixed = list(TRUE, named = NA_character_), singleton = c(A = 1L),
    empty_matrix = matrix(integer(), 0L, 2L, dimnames = list(NULL, c("c1", "c2"))),
    cube = array(c(1L, NA, 3:8), c(2L, 2L, 2L)))
  frame <- data.frame(id = c("s2", "s1"), row.names = c("s2", "s1"))
  frame$coords <- I(matrix(1:4, 2L, dimnames = list(c("s2", "s1"), c("y", "x"))))
  frame$items <- I(list(matrix(2L), c(g = 7, h = 9)))
  result$tables$extra <- frame
  result$tables$empty <- data.frame(feature = character(), n = integer())
  native <- sn_build_result_bundle(result)
  path <- tempfile(fileext = ".json")
  receipt <- sn_export_result_bundle(native, path)
  restored <- sn_read_result_bundle(path, expected_sha256 = receipt$digest$value)
  expect_true(sn_validate_result_bundle(restored)$valid)
  expect_equal(restored, native, tolerance = 1e-12)
  expect_identical(names(restored$result$models$pca$center), names(native$result$models$pca$center))
  expect_identical(restored$result$diagnostics, native$result$diagnostics)
  expect_identical(restored$result$tables$empty, native$result$tables$empty)
  expect_error(sn_read_result_bundle(path, expected_sha256 = paste(rep("0", 64), collapse = "")), "SHA-256")
  raw <- jsonlite::read_json(path, simplifyVector = FALSE)
  raw$serialization$arrays[[1]]$path <- list("result", "absent")
  jsonlite::write_json(raw, path, auto_unbox = TRUE, null = "null")
  expect_error(sn_read_result_bundle(path), "[Aa]rray|metadata")
})

test_that("prior v1 JSON keeps recoverable table and matrix identities", {
  path <- testthat::test_path("..", "fixtures", "result-bundle-legacy-array-v1.json")
  expect_warning(legacy <- sn_read_result_bundle(path), "[Ll]egacy")
  expect_true(sn_validate_result_bundle(legacy)$valid)
  expect_identical(legacy$result$tables$primary$gene, c("a", "b"))
  expect_equal(legacy$result$tables$primary$count, c(NA_integer_, 3L))
  expect_identical(legacy$result$embeddings$pca, matrix(c(3L, 2L, 7L, 4L), 2L,
    dimnames = list(sample = c("sampleB", "sampleA"), axis = c("PC1", "PC2"))))
  expect_null(names(legacy$result$diagnostics$features))
})

test_that("bundle rejects disagreements between provenance copies", {
  path <- testthat::test_path("..", "fixtures", "result-bundle-legacy-array-v1.json")
  expect_warning(bundle <- sn_read_result_bundle(path), "[Ll]egacy")
  for (field in c("random_seed", "result_timestamp", "package_versions")) {
    changed <- bundle
    changed$provenance[[field]] <- switch(field, random_seed = 99L,
      result_timestamp = "1900-01-01 UTC", package_versions = list(R = "0.0.0"))
    expect_false(sn_validate_result_bundle(changed, error = FALSE)$valid)
    expect_error(sn_export_result_bundle(changed, tempfile()), field)
  }
})

test_that("named row columns, NaN and null entries keep their identities", {
  result <- sn_assess_bulk_qc(matrix(c(10, 20, 30, 8, 11, 19, 27, 12, 8, 25, 24, 14, 14, 16, 31, 9), 4,
    dimnames = list(letters[1:4], letters[5:8])))
  result$tables$labels <- data.frame(`_row` = c("col1", "col2"), row.names = c("a", "b"), check.names = FALSE)
  result$diagnostics$matrix <- matrix(c(NA_real_, NaN, 7, -2), 2)
  result$diagnostics$nested <- list(NULL, number = c(NA_real_, NaN), last = NULL)
  path <- tempfile(fileext = ".json")
  native <- sn_build_result_bundle(result)
  sn_export_result_bundle(native, path)
  decoded <- sn_read_result_bundle(path)
  expect_identical(decoded$result$tables$labels, native$result$tables$labels)
  expect_identical(decoded$result$diagnostics, native$result$diagnostics)
  payload <- jsonlite::read_json(path, simplifyVector = FALSE)
  expect_identical(payload$result$tables$labels[[1L]][["_row"]], "col1")
})

test_that("reader rejects conflicting labels, repeated JSON keys and unverifiable shapes", {
  path <- tempfile(fileext = ".json")
  # Preserve the wire's array/object distinctions when editing a scalar.
  legacy <- testthat::test_path("..", "fixtures", "result-bundle-legacy-array-v1.json")
  suppressWarnings(bundle <- sn_read_result_bundle(legacy))
  sn_export_result_bundle(bundle, path)
  original <- paste(readLines(path), collapse = "\n")
  writeLines(sub('"schema": "shennong.dev/analysis-result-bundle/v1"',
    '"schema":"bad","schema":"shennong.dev/analysis-result-bundle/v1"', original, fixed = TRUE), path)
  expect_error(sn_read_result_bundle(path), "duplicate JSON")
  writeLines(sub('"storage_type": "integer"', '"storage_type": "logical"', original, fixed = TRUE), path)
  expect_error(sn_read_result_bundle(path), "incompatible logical")
})

test_that("named vectors use the bundle field checks when their labels are retained", {
  file <- testthat::test_path("..", "fixtures", "result-bundle-legacy-array-v1.json")
  suppressWarnings(legacy <- sn_read_result_bundle(file))
  expect_error(sn_build_result_bundle(legacy$result,
    execution = list(settings = c(api_key = "test-only"))), "credentials")
})
