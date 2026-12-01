test_that("cumulative hazard and both limits use the original Kaplan-Meier columns", {
  skip_if_not_installed("survival")
  lung <- survival::lung
  meta <- data.frame(age = lung$age, time = lung$time, event = lung$status == 2L,
                     row.names = paste0("s", seq_len(nrow(lung))))
  counts <- matrix(1L, 1L, nrow(meta), dimnames = list("g", rownames(meta)))
  result <- sn_run_survival(counts, "time", "event", "age", metadata = meta)
  curves <- result$tables$curves
  hazard <- result$tables$cumulative_hazard
  neg_log <- function(p) ifelse(p > 0, -log(p), NA_real_)
  expect_equal(hazard[c("group", "time")], curves[c("group", "time")])
  expect_equal(hazard$cumulative_hazard, neg_log(curves$survival))
  expect_equal(hazard$conf_low, neg_log(curves$conf_high))
  expect_equal(hazard$conf_high, neg_log(curves$conf_low))
  expect_true(all(hazard$conf_high[hazard$time == 0] == 0))
  meta$event <- TRUE
  uncensored <- sn_run_survival(counts, "time", "event", "age", metadata = meta)
  exhausted <- uncensored$tables$curves$survival == 0
  expect_true(any(exhausted))
  expect_true(all(is.na(uncensored$tables$cumulative_hazard$cumulative_hazard[exhausted])))
})

clinical_contrast_fixture <- function() {
  ids <- paste0("s", 1:8)
  list(counts = matrix(seq_len(24), 3L, dimnames = list(letters[1:3], ids)),
       meta = data.frame(group = factor(rep(c("control", "treated"), each = 4)),
                         score = c(1, 3, 2, 4, 10, 12, 11, 13),
                         "age years" = c(52, 47, 59, 53, 50, 68, 48, 62),
                         "batch+site" = c(4, 3, 1, 5, 7, 8, 4, 9),
                         row.names = ids, check.names = FALSE))
}

test_that("Welch estimates and t statistics share the labeled contrast", {
  input <- clinical_contrast_fixture()
  for (ref in levels(input$meta$group)) {
    input$meta$group <- stats::relevel(input$meta$group, ref)
    groups <- levels(input$meta$group)
    score <- input$meta$score
    direct <- t.test(score[input$meta$group == groups[2]], score[input$meta$group == groups[1]])
    x <- sn_run_clinical_association(input$counts, "score", "group", metadata = input$meta)$tables$primary
    expect_equal(c(x$numerator, x$reference), rev(groups))
    expect_equal(x$estimate, unname(direct$estimate[1] - direct$estimate[2]))
    expect_equal(x$statistic, unname(direct$statistic))
    expect_equal(x$p_value, direct$p.value)
  }
})

test_that("adjusted clinical models allow literal non-syntactic covariate names", {
  input <- clinical_contrast_fixture()
  cat_result <- sn_run_clinical_association(input$counts, "score", "group", c("age years", "batch+site"),
    metadata = input$meta)$tables$primary
  fit <- lm(score ~ group + `age years` + `batch+site`, input$meta)
  expect_equal(cat_result$estimate, unname(coef(fit)[2]))
  expect_equal(cat_result$p_value, drop1(fit, scope = ~group, test = "F")["group", "Pr(>F)"])
  numeric_result <- sn_run_clinical_association(input$counts, "score", "age years", "batch+site",
    metadata = input$meta)$tables$primary
  direct <- summary(lm(score ~ `age years` + `batch+site`, input$meta))$coefficients
  expect_equal(numeric_result$estimate, unname(direct[2, 1]))
  expect_equal(numeric_result$p_value, unname(direct[2, 4]))
})

test_that("an empty count library is flagged and preserves valid peer correlations", {
  set.seed(125)
  counts <- cbind(replicate(8, sample(1:40)), 0L)
  dimnames(counts) <- list(paste0("g", 1:40), c(paste0("s", 1:8), "blank"))
  result <- sn_assess_bulk_qc(counts)
  samples <- result$tables$samples
  peer <- cor(result$tables$expression[, 1:8])
  diag(peer) <- NA_real_
  expect_equal(unname(samples$mean_correlation[1:8]), unname(colMeans(peer, na.rm = TRUE)))
  expect_true(is.na(samples$mean_correlation[9]))
  expect_true(samples$outlier[9])
})

test_that("program comparison fits limma jointly within independent and paired strata", {
  skip_if_not_installed("limma")
  skip_if_not_installed("SeuratObject")
  set.seed(15432)
  n <- 24L
  groups <- rep(c("case", "control"), each = n / 2)
  genes <- paste0("g", 1:8)
  counts <- matrix(rpois(8 * n, rep(c(1, 10, 30, 100, 5, 7, 90, 230), n)) + 1,
                   nrow = 8, dimnames = list(genes, paste0("s", 1:n)))
  counts[1:3, groups == "case"] <- counts[1:3, groups == "case"] + c(2, 1, 4)
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  object$condition <- groups
  object$stratum <- rep(c("B", "T"), length.out = n)
  object <- sn_score_programs(object, setNames(as.list(genes), genes), method = "mean",
                              layer = "counts", result_id = "scores")
  for (paired in c(FALSE, TRUE)) {
    object$unit <- if (paired) rep(paste0("p", 1:12), 2) else colnames(object)
    result <- sn_test_programs(object, "scores", "condition", sample_by = "unit",
                               group_by = "stratum", method = "limma",
                               contrast = c("case", "control"), return_object = FALSE)
    for (stratum in c("B", "T")) {
      keep <- object$stratum == stratum
      condition <- factor(groups[keep], levels = c("case", "control"))
      donor <- factor(object$unit[keep])
      design <- model.matrix(if (paired) ~ 0 + condition + donor else ~ 0 + condition)
      contrast <- matrix(c(1, -1, rep(0, ncol(design) - 2)), ncol = 1L)
      fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(counts[, keep], design), contrast))
      tab <- result$tables$primary[result$tables$primary$group == stratum, ]
      expect_equal(tab$p_value, unname(fit$p.value[tab$program, 1L]), tolerance = 1e-10)
      expect_equal(tab$estimate, unname(fit$coefficients[tab$program, 1L]))
      expect_true(all(tab$paired == paired))
    }
  }
})

test_that("program variance sharing follows each program's effective sample set", {
  skip_if_not_installed("limma")
  set.seed(31)
  values <- matrix(rnorm(5 * 10), 5, dimnames = list(letters[1:5], paste0("s", 1:10)))
  values[3:4, 1:2] <- NA_real_
  values[5, -c(1, 6)] <- NA_real_
  groups <- rep(c("case", "control"), each = 5)
  tab <- data.frame(program = rep(rownames(values), ncol(values)),
                    sample = rep(colnames(values), each = nrow(values)),
                    condition = rep(groups, each = nrow(values)), score = c(values), group = "all")
  result <- Shennong:::.sn_compare_program_stratum(tab, c("case", "control"), "limma")
  for (rows in list(1:2, 3:4)) {
    keep <- is.finite(values[rows[1], ])
    condition <- factor(groups[keep], levels = c("case", "control"))
    fit <- limma::lmFit(values[rows, keep], model.matrix(~ 0 + condition))
    direct <- limma::eBayes(limma::contrasts.fit(fit, matrix(c(1, -1), 2)))
    idx <- match(rownames(values)[rows], result$program)
    expect_equal(result$p_value[idx], unname(direct$p.value[, 1L]))
  }
  insufficient <- result[result$program == "e", ]
  expect_equal(c(insufficient$n_1, insufficient$n_2), c(1L, 1L))
  expect_true(is.na(insufficient$p_value))
})
