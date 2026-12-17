backbone <- backbone_linear()

simulate_with_velocity <- function() {
  set.seed(1)
  initialise_model(
    backbone = backbone,
    num_cells = 10,
    num_tfs = nrow(backbone$module_info),
    num_targets = 5,
    num_hks = 5,
    feature_network_params = feature_network_default(realnet = synthetic_realnet()),
    gold_standard_params = gold_standard_default(census_interval = 10, tau = .5),
    simulation_params = simulation_default(
      ssa_algorithm = ssa_etl(tau = .5),
      experiment_params = simulation_type_wild_type(num_simulations = 2),
      census_interval = 20,
      store_reaction_propensities = TRUE,
      compute_rna_velocity = TRUE
    ),
    experiment_params = experiment_snapshot(realcount = synthetic_realcount()),
    verbose = FALSE
  ) |>
    generate_tf_network() |>
    generate_feature_network() |>
    generate_kinetics() |>
    generate_gold_standard() |>
    generate_cells()
}

test_that("the total, spliced and unspliced RNA velocities follow from the propensities", {
  skip_on_cran()

  model <- simulate_with_velocity()

  propensities <- as.matrix(model$simulations$reaction_propensities)
  colnames(propensities) <- vapply(model$simulation_system$reactions, function(r) r$name, character(1))
  genes <- model$feature_info$feature_id
  prop <- function(reaction) {
    out <- propensities[, paste0(reaction, "_", genes), drop = FALSE]
    colnames(out) <- genes
    out
  }

  spliced <- prop("splicing") - prop("mrna_degradation")
  unspliced <- prop("transcription") - prop("splicing") - prop("premrna_degradation")
  total <- prop("transcription") - prop("premrna_degradation") - prop("mrna_degradation")

  sims <- model$simulations
  for (name in c("rna_velocity", "rna_velocity_spliced", "rna_velocity_unspliced")) {
    expect_equal(dim(sims[[name]]), c(nrow(propensities), length(genes)), info = name)
  }
  expect_equal(as.matrix(sims$rna_velocity_spliced)[, genes], spliced)
  expect_equal(as.matrix(sims$rna_velocity_unspliced)[, genes], unspliced)
  expect_equal(as.matrix(sims$rna_velocity)[, genes], total)
})

test_that("the spliced and unspliced RNA velocities end up in the experiment and the datasets", {
  skip_on_cran()

  model <- simulate_with_velocity() |> generate_experiment()
  exp <- model$experiment
  cell_ids <- exp$cell_info$cell_id

  for (name in c("rna_velocity", "rna_velocity_spliced", "rna_velocity_unspliced")) {
    expect_s4_class(exp[[name]], "Matrix")
    expect_equal(rownames(exp[[name]]), cell_ids, info = name)
  }
  expect_equal(
    as.matrix(exp$rna_velocity),
    as.matrix(exp$rna_velocity_spliced + exp$rna_velocity_unspliced)
  )

  dataset <- as_list(model)
  expect_equal(dataset$rna_velocity_spliced, exp$rna_velocity_spliced)
  expect_equal(dataset$rna_velocity_unspliced, exp$rna_velocity_unspliced)

  # the velocities of both halves are kept when models are combined
  combined <- combine_models(list(left = model, right = model))
  expect_equal(nrow(combined$experiment$rna_velocity_spliced), 2 * length(cell_ids))
  expect_equal(nrow(combined$simulations$rna_velocity_unspliced), 2 * nrow(model$simulations$rna_velocity_unspliced))

  skip_if_not_installed("SingleCellExperiment")
  skip_if_not_installed("SummarizedExperiment")
  sce <- as_sce(model)
  expect_true(all(c("rna_velocity", "rna_velocity_spliced", "rna_velocity_unspliced") %in% SummarizedExperiment::assayNames(sce)))
})
