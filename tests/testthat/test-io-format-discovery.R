test_that("H5 and MEX layouts coexist in Cell Ranger asset discovery", {
  root <- tempfile()
  outs <- file.path(root, "one", "outs")
  for (kind in c("filtered", "raw")) {
    base <- file.path(outs, paste0(kind, "_feature_bc_matrix"))
    dir.create(base, recursive = TRUE)
    file.create(paste0(base, ".h5"))
    expect_identical(unname(sn_list_10x_paths(root, path_type = paste0(kind, "_h5"))),
      normalizePath(paste0(base, ".h5"), winslash = "/"))
  }
})

test_that("native RData aliases retain matrix classes and dimnames", {
  skip_if_not_installed("rio")
  mat <- matrix(1:6, 2L, dimnames = list(letters[1:2], letters[3:5]))
  for (suffix in c(".RData", ".rda", ".RDA")) {
    path <- tempfile(fileext = suffix)
    sn_write(mat, path, auto_install = FALSE)
    expect_identical(sn_read(path, trust = TRUE), mat)
  }
})

test_that("packed BPCells counts directories are discovered on read", {
  skip_if_not_installed("BPCells")
  counts <- matrix(1:6, 2L, dimnames = list(letters[1:2], letters[3:5]))
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  directory <- tempfile()
  on_disk <- sn_set_layer_backend(obj, directory = directory, verbose = FALSE)
  discovered <- sn_read(file.path(directory, "RNA", "counts"))
  expect_equal(suppressWarnings(as.matrix(discovered)), counts)
})
