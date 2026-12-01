design_fixture <- function() {
  sample <- rep(paste0("S", 1:8), each = 12)
  type <- unlist(lapply(c(2, 3, 4, 3, 8, 9, 7, 8), function(n) {
    c(rep("T", n), rep("B", 12 - n))
  }), use.names = FALSE)
  data.frame(sample = sample, condition = rep(c("control", "case"), each = 48), type = type,
             batch = factor(rep(c("X","X","Y","Z","X","Y","Z","Z"), each = 12)),
             row.names = paste0("c", seq_along(sample)))
}

design_object <- function(meta) {
  counts <- matrix(1L, 3L, nrow(meta), dimnames = list(paste0("g", 1:3), rownames(meta)))
  SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE), meta.data = meta)
}

test_that("Propeller preserves categorical covariates and literal condition names", {
  skip_if_not_installed("speckle")
  obj <- design_object(design_fixture())
  run <- function(x, ct, design) sn_test_abundance(x, method = "propeller", sample_by = "sample",
    condition_by = "condition", cell_type_by = "type", design = design, contrast = ct,
    return_object = FALSE)
  reference <- run(obj, c("case", "control"), ~0 + condition + batch)
  named <- run(obj, c("case", "control"), "batch")
  statistics <- c("statistic", "p_value", "adjusted_p_value")
  expect_equal(named$tables$primary[statistics], reference$tables$primary[statistics])
  meta <- design_fixture()
  props <- speckle::getTransformedProps(meta$type, sample = meta$sample, transform = "logit")
  samples <- meta[match(colnames(props$Proportions), meta$sample), ]
  samples$condition <- factor(samples$condition, levels = c("control", "case"))
  design <- model.matrix(~0 + condition + batch, samples)
  oracle <- speckle::propeller.ttest(props, design, c(-1, 1, 0, 0),
                                    robust = TRUE, trend = FALSE, sort = FALSE)
  oracle <- oracle[match(named$tables$primary$feature, rownames(oracle)), ]
  expect_equal(named$tables$primary$p_value, oracle$P.Value)
  expect_equal(named$tables$primary$statistic, oracle$Tstatistic)
  expect_identical(anyDuplicated(names(named$tables$design)), 0L)
  obj$condition <- ifelse(obj$condition == "case", "A-B", "A.B")
  rotated <- run(obj, c("A-B","A.B"), "batch")
  reversed <- run(obj, c("A.B","A-B"), "batch")
  expect_equal(rotated$tables$primary[statistics], reference$tables$primary[statistics])
  expect_equal(reversed$tables$primary$p_value, rotated$tables$primary$p_value)
  expect_equal(reversed$tables$primary$statistic, -rotated$tables$primary$statistic)
})

test_that("sample composition totals do not depend on the order of missing condition rows", {
  meta <- design_fixture()
  compare <- function(x) sn_compare_composition(x, "sample", "condition", "type",
    contrast = c("case", "control"), min_cells = 12, return_sample_data = TRUE)
  expected <- compare(meta)
  meta$condition[1] <- NA_character_
  observed <- compare(meta)
  expect_equal(observed$summary, expected$summary)
  expect_equal(compare(meta[c(2,1,3:nrow(meta)), ])$summary, expected$summary)
  expect_equal(with(observed$sample_data, unname(tapply(count, sample, sum))), array(rep(12, 8), 8))
})

test_that("sample design exposes the actual per-stratum paired profiles and oriented contrast", {
  meta <- expand.grid(donor = c("D1","D2","D3"), condition = c("post","pre"),
                      type = c("T","B"), cell = 1:3, stringsAsFactors = FALSE)
  meta <- subset(meta, !(type == "B" & donor == "D3" & condition == "pre" & cell > 1))
  result <- sn_check_sample_design(meta, "donor", "condition", c("post","pre"),
    workflow = "pseudobulk", subset_by = "type", min_cells = 2)
  t_id <- which(result$summary$stratum == "T")
  b_id <- which(result$summary$stratum == "B")
  expect_true(result$summary$estimable[t_id])
  expect_identical(result$summary$pairing[t_id], "paired")
  expect_identical(result$summary$n_pairs[t_id], 3L)
  expect_false(result$summary$estimable[b_id])
  expect_identical(result$summary$pairing[b_id], "partial")
  expect_identical(result$summary$n_pairs_before[b_id], 3L)
  expect_true(grepl("paired", result$summary$reason[b_id]))
  missing <- subset(result$profiles, stratum == "B" & sample == "D3" & condition == "pre")
  expect_equal(missing$n_cells, 1)
  expect_false(missing$retained)
  expect_true(is.na(missing$matrix_row))
  expect_equal(nrow(result$matrices[[t_id]]), 6L)
  expect_equal(unname(tail(result$contrasts[[t_id]], 1)), 1)
})

test_that("abundance preflight keeps structural zeros and shows rank deficiency", {
  meta <- design_fixture()
  meta$type[meta$sample == "S1"] <- "B"
  meta$batch <- factor(meta$condition)
  run <- function(formula = NULL) sn_check_sample_design(meta, "sample", "condition",
    c("case","control"), workflow = "abundance", subset_by = "type", design = formula)
  result <- run()
  zero <- subset(result$profiles, stratum == "T" & sample == "S1")
  expect_equal(zero$n_cells, 0L)
  expect_true(zero$retained)
  expect_true(all(result$summary$estimable))
  bad <- run(~0 + condition + batch)
  expect_false(any(bad$summary$estimable))
  expect_true(all(bad$summary$rank < bad$summary$coefficients))
  expect_match(bad$summary$reason[1], "rank")
  external <- sn_check_sample_design(meta, "sample", "condition", c("case","control"),
    workflow = "abundance", subset_by = "type", method = "sccoda")
  expect_true(all(is.na(external$summary$estimable)))
})

test_that("program preflight uses finite stored scores for each program", {
  meta <- design_fixture()
  obj <- design_object(meta)
  scores <- expand.grid(entity = rownames(meta), program = c("All","Limited"),
                        stringsAsFactors = FALSE)
  scores$score <- 1
  scores$level <- "cell"
  scores$score[scores$program == "Limited" & !scores$entity %in% rownames(meta)[meta$sample %in% c("S1","S5")]] <- NA_real_
  source <- Shennong:::.sn_new_analysis_result(analysis_type = "program_scoring",
    result_id = "scores", method = "fixture", tables = list(primary = scores[is.finite(scores$score), ], scores = scores))
  obj <- sn_store_result(obj, "program_scoring", "scores", source)
  out <- sn_check_sample_design(obj, "sample", "condition", c("case","control"),
    workflow = "program", method = "limma", source_result_id = "scores")
  expect_identical(out$summary$estimable[out$summary$program == "All"], TRUE)
  expect_identical(out$summary$estimable[out$summary$program == "Limited"], FALSE)
  expect_identical(out$summary$residual_df[out$summary$program == "Limited"], 0L)
})

test_that("sample checks preserve source column names, one-pair designs and empty contrasts", {
  meta <- expand.grid(condition = c("donor1", "donor2"), state = c("before", "after"))
  run <- function(x, method, contrast = c("after", "before")) {
    sn_check_sample_design(x, "condition", "state", contrast, workflow = "program", method = method)
  }
  paired <- run(meta, "limma")
  expect_true(paired$summary$estimable)
  expect_equal(paired$summary$residual_df, 1L)
  one <- subset(meta, condition == "donor1")
  expect_true(run(one, "wilcox")$summary$estimable)
  expect_equal(run(one, "limma")$summary$residual_df, 0L)
  expect_false(run(one, "limma")$summary$estimable)
  absent <- run(meta, "wilcox", c("test", "control"))
  expect_false(absent$summary$estimable)
  expect_equal(nrow(absent$profiles), 0L)
})

test_that("pseudobulk preflight permits layers with complementary features in the same cells", {
  meta <- design_fixture()
  obj <- design_object(meta)
  m <- SeuratObject::LayerData(obj, layer = "counts")
  obj[["tiles"]] <- SeuratObject::CreateAssay5Object(counts = list(a = m[1,,drop = FALSE], b = m[2:3,,drop = FALSE]))
  run <- function(obj) sn_check_sample_design(obj, "sample", "condition", c("case","control"),
    workflow = "pseudobulk", assay = "tiles", layer = "counts", min_cells = 1)
  result <- run(obj)
  expect_equal(result$n_input_cells, ncol(obj))
  expect_true(result$summary$estimable)
  obj[["tiles"]] <- SeuratObject::CreateAssay5Object(counts = list(a = m[1:2,,drop = FALSE], b = m[2:3,,drop = FALSE]))
  expect_error(run(obj), "overlap")
})

test_that("Propeller associates model coefficients with their formula term", {
  meta <- design_fixture()
  meta$conditioncase <- rep(1:8, each = 12)
  # A numeric nuisance coefficient has exactly the same name as a condition coefficient.
  out <- sn_check_sample_design(meta, "sample", "condition", c("case", "control"),
    workflow = "abundance", subset_by = "type", design = ~0 + conditioncase + condition)
  m <- out$matrices[[1]]
  expect_true(out$summary$estimable[1])
  expect_equal(unname(out$contrasts[[1]][attr(m, "assign") == 1L]), 0)
  expect_equal(unname(out$contrasts[[1]][attr(m, "assign") == 2L]), c(-1, 1))
})
