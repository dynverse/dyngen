test_that("a vector of candidate genes is used for every simulation", {
  candidates <- c("A1_TF1", "B1_TF1")

  kd <- simulation_type_knockdown(
    num_simulations = 3,
    genes = candidates,
    num_genes = 1
  )

  expect_equal(nrow(kd), 3)
  expect_equal(kd$genes, rep(list(candidates), 3))
})

test_that("a single gene, the wildcard and a per-simulation list still work", {
  kd <- simulation_type_knockdown(num_simulations = 2, genes = "A1_TF1")
  expect_equal(kd$genes, list("A1_TF1", "A1_TF1"))

  kd <- simulation_type_knockdown(num_simulations = 2)
  expect_equal(kd$genes, list("*", "*"))

  per_simulation <- list("A1_TF1", c("A1_TF1", "B1_TF1"), "B1_TF1")
  kd <- simulation_type_knockdown(num_simulations = 3, genes = per_simulation)
  expect_equal(kd$genes, per_simulation)

  expect_error(simulation_type_knockdown(num_simulations = 2, genes = per_simulation))
})

test_that("knocking out all genes of a module reaches generate_cells()", {
  skip_on_cran()
  skip_if_offline()

  set.seed(1)
  backbone <- backbone_bifurcating()
  model <- initialise_model(
    backbone = backbone,
    num_cells = 10,
    num_tfs = nrow(backbone$module_info) * 2,
    num_targets = 5,
    num_hks = 5,
    gold_standard_params = gold_standard_default(census_interval = 10, tau = .5),
    simulation_params = simulation_default(
      ssa_algorithm = ssa_etl(tau = .5),
      census_interval = 20
    ),
    verbose = FALSE
  ) |>
    generate_tf_network() |>
    generate_feature_network() |>
    generate_kinetics() |>
    generate_gold_standard()

  b3_genes <- model$feature_info$feature_id[model$feature_info$module_id %in% "B3"]
  expect_gt(length(b3_genes), 1)

  model$simulation_params$experiment_params <- simulation_type_knockdown(
    num_simulations = 3,
    timepoint = 0,
    genes = b3_genes,
    num_genes = length(b3_genes),
    multiplier = 0
  )
  model <- suppressWarnings(generate_cells(model))

  kd <- model$simulations$kd_multiplier
  expect_equal(nrow(kd), 3 * length(b3_genes))
  expect_setequal(kd$gene, b3_genes)
  expect_true(all(table(kd$simulation_i) == length(b3_genes)))
})
