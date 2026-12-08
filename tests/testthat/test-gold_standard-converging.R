test_that("edges converging on a state hand the average of their end states to the next edge", {
  set.seed(1)
  backbone <- backbone_converging()
  model <- initialise_model(
    backbone = backbone,
    num_tfs = nrow(backbone$module_info),
    num_targets = 0,
    num_hks = 0,
    feature_network_params = feature_network_default(realnet = synthetic_realnet()),
    gold_standard_params = gold_standard_default(census_interval = 1, tau = 0.1),
    verbose = FALSE
  ) |>
    generate_tf_network() |>
    generate_feature_network() |>
    generate_kinetics() |>
    generate_gold_standard()

  meta <- model$gold_standard$meta
  counts <- as.matrix(model$gold_standard$counts)
  first_row <- function(from, to) counts[min(which(meta$from_ == from & meta$to_ == to)), ]
  last_row <- function(from, to) counts[max(which(meta$from_ == from & meta$to_ == to)), ]

  # sB -> sD and sC -> sD both end in sD
  end_via_b <- last_row("sB", "sD")
  end_via_c <- last_row("sC", "sD")

  # the two routes arrive with different expression levels,
  # otherwise the next expectation would not show anything
  expect_gt(max(abs(end_via_b - end_via_c)), 1)

  expect_equal(first_row("sD", "sE"), (end_via_b + end_via_c) / 2)
})
