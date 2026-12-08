test_that("a custom reference count matrix can be dense or sparse", {
  sparse <- synthetic_realcount()
  fetch <- function(realcount) {
    dyngen:::.generate_experiment_fetch_realcount(list(experiment_params = list(realcount = realcount)))
  }

  for (realcount in list(
    sparse,
    as.matrix(sparse),
    as(sparse, "TsparseMatrix"),
    as(sparse, "RsparseMatrix"),
    matrix(as.integer(as.matrix(sparse)), nrow = nrow(sparse), dimnames = dimnames(sparse))
  )) {
    out <- fetch(realcount)
    expect_s4_class(out, "dgCMatrix")
    expect_equal(as.matrix(out), as.matrix(sparse))
  }

  expect_error(fetch(data.frame(a = 1)), "realcount should be")
})

test_that("generate_experiment() works with a dense reference count matrix", {
  data("example_model", package = "dyngen", envir = environment())

  model <- example_model
  model$experiment_params$realcount <- as.matrix(synthetic_realcount())

  set.seed(1)
  model <- suppressWarnings(generate_experiment(model))

  counts <- model$experiment$counts_mrna
  expect_s4_class(counts, "dgCMatrix")
  expect_equal(colnames(counts), model$feature_info$feature_id)
  expect_equal(rownames(counts), model$experiment$cell_info$cell_id)
  expect_gt(sum(counts), 0)
})
