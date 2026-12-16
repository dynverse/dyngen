test_that("genes that are not TFs get their kinetics from sampler_nontfs", {
  default_sampler <- kinetics_default()$sampler_nontfs
  kinetics_params <- kinetics_default()
  kinetics_params$sampler_nontfs <- function(feature_info, feature_network, cache_dir = NULL, verbose = FALSE) {
    out <- default_sampler(feature_info, feature_network, cache_dir = cache_dir, verbose = verbose)
    out$transcription_rate <- 1234
    out
  }

  set.seed(1)
  backbone <- backbone_linear()
  model <- initialise_model(
    backbone = backbone,
    num_tfs = nrow(backbone$module_info),
    num_targets = 10,
    num_hks = 5,
    feature_network_params = feature_network_default(realnet = synthetic_realnet()),
    kinetics_params = kinetics_params,
    verbose = FALSE
  ) |>
    generate_tf_network() |>
    generate_feature_network() |>
    generate_kinetics()

  feature_info <- model$feature_info
  expect_equal(sum(!feature_info$is_tf), 15)
  expect_true(all(feature_info$transcription_rate[!feature_info$is_tf] == 1234))
  expect_true(all(feature_info$transcription_rate[feature_info$is_tf] != 1234))
})

test_that("TFs get their kinetics from sampler_tfs", {
  default_sampler <- kinetics_default()$sampler_tfs
  kinetics_params <- kinetics_default()
  kinetics_params$sampler_tfs <- function(feature_info, feature_network, cache_dir = NULL, verbose = FALSE) {
    out <- default_sampler(feature_info, feature_network, cache_dir = cache_dir, verbose = verbose)
    out$translation_rate <- 4321
    out
  }

  set.seed(1)
  backbone <- backbone_linear()
  model <- initialise_model(
    backbone = backbone,
    num_tfs = nrow(backbone$module_info),
    num_targets = 10,
    num_hks = 5,
    feature_network_params = feature_network_default(realnet = synthetic_realnet()),
    kinetics_params = kinetics_params,
    verbose = FALSE
  ) |>
    generate_tf_network() |>
    generate_feature_network() |>
    generate_kinetics()

  feature_info <- model$feature_info
  expect_true(all(feature_info$translation_rate[feature_info$is_tf] == 4321))
  expect_true(all(feature_info$translation_rate[!feature_info$is_tf] != 4321))
})
