backbone <- backbone_linear()
init <- initialise_model(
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
    census_interval = 20
  ),
  experiment_params = experiment_snapshot(realcount = synthetic_realcount()),
  verbose = FALSE
)

test_that("generate_dataset() writes its files inside output_dir", {
  base_dir <- tempfile("dyngen_output_")
  on.exit(unlink(base_dir, recursive = TRUE), add = TRUE)

  # neither the directory nor its parent exists yet
  output_dir <- file.path(base_dir, "nested", "run1")
  set.seed(1)
  out <- generate_dataset(init, output_dir = output_dir, make_plots = TRUE)

  expect_null(out)
  expect_setequal(list.files(output_dir), c("dataset.rds", "model.rds", "plot.pdf"))
  expect_equal(list.files(file.path(base_dir, "nested")), "run1")

  model <- readRDS(file.path(output_dir, "model.rds"))
  dataset <- readRDS(file.path(output_dir, "dataset.rds"))
  expect_equal(nrow(dataset$counts), 10)
  expect_equal(dataset$cell_ids, model$experiment$cell_info$cell_id)
})

test_that("a trailing slash in output_dir makes no difference", {
  base_dir <- tempfile("dyngen_output_")
  on.exit(unlink(base_dir, recursive = TRUE), add = TRUE)

  set.seed(1)
  generate_dataset(init, format = "none", output_dir = paste0(file.path(base_dir, "run2"), "/"))

  expect_equal(list.files(base_dir), "run2")
  expect_equal(list.files(file.path(base_dir, "run2")), "model.rds")
})

test_that("an unusable output_dir is reported before simulating", {
  not_a_dir <- tempfile("dyngen_file_")
  writeLines("occupied", not_a_dir)
  on.exit(unlink(not_a_dir), add = TRUE)

  expect_error(
    generate_dataset(init, output_dir = file.path(not_a_dir, "run3")),
    "Could not create output directory"
  )
  expect_error(generate_dataset(init, output_dir = c("a", "b")))
})
