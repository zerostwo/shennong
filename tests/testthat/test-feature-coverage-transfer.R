coverage_fixture <- function(backed = FALSE) {
  rna <- Matrix::Matrix(matrix(1:12, 2, dimnames = list(c("G1", "G2"), paste0("C", 1:6))), sparse = TRUE)
  object <- SeuratObject::CreateSeuratObject(rna)
  layers <- list(
    A = Matrix::Matrix(matrix(c(0, 2, 3, NA_real_), 2, dimnames = list(c("CD3", "CD4"), c("C1", "C2"))), sparse = TRUE),
    B = Matrix::Matrix(matrix(c(-3, 0), 1, dimnames = list("CD3", c("C3", "C4"))), sparse = TRUE)
  )
  if (backed) layers <- lapply(layers, function(x) BPCells::write_matrix_dir(x, tempfile()))
  object[["ADT"]] <- SeuratObject::CreateAssay5Object(counts = layers)
  object$x <- object$y <- seq_len(6)
  object$sample_id <- c("S1", "S2", "S1", "S2", "S1", NA)
  object$condition <- c("A", "A", "A", "B", "A", "B")
  object
}

test_that("combined layers report only cells measured in the selected assay", {
  x <- coverage_fixture()
  expr <- .sn_get_seurat_layer_data(x, "ADT", "counts")
  expect_identical(colnames(expr), paste0("C", 1:4))
  expect_error(sn_plot_spatial_feature(x, "CD3", c("x", "y"), assay = "ADT", layer = "counts"), "missing from")
  p <- sn_plot_spatial_feature(x, "CD4", c("x", "y"), assay = "ADT", layer = "counts",
                               cells = c("C4", "C1", "C3"), order = FALSE)
  expect_equal(p$data$expression, c(NA, 2, NA))
  # A shared cell is unambiguous if its measurements are different features.
  complementary <- Matrix::sparseMatrix(i = 1L, j = 1L, x = 9, dimnames = list("CD8", "C1"))
  x[["Complement"]] <- SeuratObject::CreateAssay5Object(counts = list(
    A = SeuratObject::LayerData(x[["ADT"]], layer = "counts.A"), B = complementary
  ))
  extra <- sn_plot_spatial_feature(x, c("CD3", "CD8"), c("x", "y"), assay = "Complement",
                                   layer = "counts", cells = "C1", order = FALSE)
  expect_equal(extra$data$expression, c(0, 9))
  overlapping <- SeuratObject::LayerData(x[["ADT"]], layer = "counts.A")
  SeuratObject::LayerData(x[["ADT"]], layer = "counts.repeat") <- overlapping
  expect_error(.sn_get_seurat_layer_data(x, "ADT", "counts"), "overlap")
  expect_error(sn_plot_spatial_feature(x, "CD4", c("x", "y"), assay = "ADT",
                                       layer = "counts", cells = "C2"), "overlap")
  unique_cell <- sn_plot_spatial_feature(x, "CD3", c("x", "y"), assay = "ADT",
                                         layer = "counts", cells = "C3")
  expect_equal(unique_cell$data$expression, -3)
})

test_that("coverage distinguishes missing features, unmeasured cells, and measured zeros", {
  x <- coverage_fixture()
  tab <- sn_get_feature_coverage(x, c("CD3", "CD4", "MISSING"), "ADT")
  expect_identical(tab$layer, rep(c("counts.A", "counts.B"), each = 3))
  expect_identical(tab$feature, rep(c("CD3", "CD4", "MISSING"), 2))
  expect_equal(tab$n_cells, rep(6, 6))
  expect_equal(tab$n_layer_cells, rep(2, 6))
  expect_identical(tab$feature_present, c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(tab$n_measured, c(2, 1, 0, 2, 0, 0))
  expect_equal(tab$n_nonzero, c(1, 1, NA, 1, NA, NA))
  expect_equal(tab$fraction_nonzero, c(.5, 1, NA, .5, NA, NA))
  expect_equal(tab$fraction_measured, tab$n_measured / tab$n_cells)
  grouped <- sn_get_feature_coverage(x, "CD3", "ADT", "counts.A", "sample_id", "condition")
  expect_equal(nrow(grouped), 4)
  s1 <- grouped[grouped$sample %in% "S1", ]
  expect_equal(c(s1$n_cells, s1$n_layer_cells, s1$n_measured, s1$n_nonzero), c(3, 1, 1, 0))
  expect_equal(s1$fraction_nonzero, 0)
  expect_equal(grouped$n_measured[is.na(grouped$sample)], 0)
  expect_error(sn_get_feature_coverage(x, "CD3", "ADT", "counts"), "physical layer")
  expect_error(sn_get_feature_coverage(x, "CD3", "ADT", group_by = "absent"), "metadata")
  expect_error(sn_get_feature_coverage(x, character(), "ADT"), "features")
  expect_error(sn_get_feature_coverage(x, "CD3", "absent"), "assay")
  overlapping <- SeuratObject::LayerData(x[["ADT"]], layer = "counts.B")
  SeuratObject::LayerData(x[["ADT"]], layer = "counts.repeat") <- overlapping
  repeated <- sn_get_feature_coverage(x, "CD3", "ADT", c("counts.B", "counts.repeat"))
  expect_equal(repeated$n_measured, c(2, 2))
})

test_that("BPCells coverage matches sparse coverage including missing values", {
  skip_if_not_installed("BPCells")
  run <- function(x) sn_get_feature_coverage(x, c("CD3", "CD4", "missing"), "ADT", sample_by = "sample_id")
  expect_equal(run(coverage_fixture(TRUE)), run(coverage_fixture()))
})

test_that("transferred predictions preserve occupied metadata and project by cell ID", {
  skip_if_not_installed("Seurat")
  query <- coverage_fixture()
  query$label_transfer_label <- "original"
  ref <- query
  ref$label <- c("X", "X", "Y", "Y", "Y", "X")
  cells <- colnames(query)
  scores <- seq(.5, 1, length.out = length(cells))
  query[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = matrix(seq_len(12), 6, dimnames = list(cells, c("PC_1", "PC_2"))),
    key = "PC_", assay = "RNA"
  )
  predictions <- data.frame(predicted.id = unname(ref$label), prediction.score.max = scores, row.names = cells)
  local_mocked_bindings(.sn_find_transfer_anchors_backend = function(...) 1,
                        .sn_transfer_data_backend = function(...) predictions[rev(cells), ])
  query$free_score_unrelated <- 12
  distinct <- sn_transfer_labels(query, ref, "label", prediction_prefix = "free", verbose = FALSE)
  expect_equal(unname(distinct$free_label), unname(ref$label))
  expect_true(all(distinct$free_score_unrelated == 12))
  mapped <- sn_transfer_labels(query, ref, "label", verbose = FALSE)
  expect_equal(unname(mapped$label_transfer_label), rep("original", 6))
  result <- sn_get_result(mapped, "annotation", "label_transfer")
  prefix <- result$parameters$prediction_prefix
  expect_false(identical(prefix, "label_transfer"))
  expect_equal(unname(mapped[[paste0(prefix, "_label"), drop = TRUE]]), unname(ref$label))
  expect_equal(result$tables$primary$prediction_score, scores)
  expect_equal(sn_review_annotation(mapped, "label_transfer", low_confidence_only = FALSE)$cells,
               result$tables$primary)
  expect_equal(nrow(sn_review_annotation(mapped, "label_transfer")$cells), 0)
  confusion <- sn_plot_annotation_confusion(mapped, "label_transfer_label", "label_transfer", normalize = FALSE)
  expect_equal(sum(confusion$data$Freq), ncol(query))
  for (color_by in c("prediction", "prediction_score")) {
    p <- sn_plot_reference_projection(mapped, "label_transfer", "pca", color_by)
    expect_equal(p$data$cell, cells)
    expect_equal(p$data[[color_by]], result$tables$primary[[color_by]])
  }
  alt <- sn_transfer_labels(mapped, ref, "label", prediction_prefix = prefix, result_id = "run2", verbose = FALSE)
  expect_equal(sn_get_result(alt, "annotation", "label_transfer")$tables, result$tables)
  expect_false(identical(sn_get_result(alt, "annotation", "run2")$parameters$prediction_prefix, prefix))
  expect_true(all(c(prefix, sn_get_result(alt, "annotation", "run2")$parameters$prediction_prefix) %in% names(alt@misc$label_transfer)))
  evidence <- .sn_annotation_transfer(query, ref, "label", "seurat",
                                      backend_control = list(prediction_prefix = "label_transfer"))
  expect_equal(evidence$evidence$label, unname(ref$label))
})
