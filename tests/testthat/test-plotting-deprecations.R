# The plotting functions should not call anything that is deprecated in the packages they use.
# With `lifecycle_verbosity = "error"`, a call to a deprecated function or argument is an error
# instead of a warning that only shows up now and then.
#
# These tests are not run on CRAN: a new deprecation in one of those packages should not fail
# a CRAN check.
expect_no_deprecated_calls <- function(plot) {
  old <- options(lifecycle_verbosity = "error")
  grDevices::pdf(NULL)
  on.exit({
    grDevices::dev.off()
    options(old)
  })
  # `plot` is created and drawn here, while the option is set
  expect_error(print(plot), NA)
}

model <- initialise_model(backbone = backbone_bifurcating())

test_that("plot_backbone_statenet() does not use deprecated features", {
  skip_on_cran()

  expect_no_deprecated_calls(plot_backbone_statenet(model))
  expect_no_deprecated_calls(plot_backbone_statenet(model, detailed = TRUE))
})

test_that("the detailed state network has a node for every intermediate state", {
  pl <- plot_backbone_statenet(model, detailed = TRUE)

  mod_changes <- dyngen:::.generate_gold_standard_mod_changes(model$backbone$expression_patterns)
  expect_setequal(pl$data$name, c(mod_changes$from_, mod_changes$to_))
  expect_setequal(pl$data$name[pl$data$main], c(mod_changes$from, mod_changes$to))
})
