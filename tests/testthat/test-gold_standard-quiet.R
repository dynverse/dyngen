# With `verbose = FALSE`, nothing should be printed.

test_that("generate_gold_standard() prints nothing when verbose is off", {
  set.seed(1)
  backbone <- backbone_linear_simple()
  model <-
    initialise_model(
      backbone = backbone,
      num_cells = 10,
      num_tfs = nrow(backbone$module_info),
      num_targets = 5,
      num_hks = 5,
      feature_network_params = feature_network_default(realnet = synthetic_realnet()),
      gold_standard_params = gold_standard_default(tau = .05, census_interval = 1),
      simulation_params = simulation_default(
        census_interval = 1,
        experiment_params = simulation_type_wild_type(num_simulations = 2)
      ),
      verbose = FALSE
    ) |>
    generate_tf_network() |>
    generate_feature_network() |>
    generate_kinetics()

  # expect_output(..., NA) does not notice an empty line
  printed <- utils::capture.output(out <- generate_gold_standard(model))
  expect_equal(printed, character(0))
  expect_gt(nrow(out$gold_standard$counts), 0)

  # with verbose on, the progress is still shown
  model$verbose <- TRUE
  printed <- utils::capture.output(out <- generate_gold_standard(model))
  expect_true(any(grepl("Running gold simulations", printed)))
})
