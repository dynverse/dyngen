test_that("nothing happens when the packages are installed", {
  expect_silent(.require_packages(c("stats", "utils"), "to run this test"))
  expect_silent(.require_packages(character(0), "to run this test"))
})

test_that("a missing package gives installation instructions", {
  expect_error(
    .require_packages("dyngenMissingPackage", "to run this test"),
    "Package 'dyngenMissingPackage' is needed to run this test.\nInstall with: install.packages(\"dyngenMissingPackage\")",
    fixed = TRUE
  )
  expect_error(
    .require_packages("dyngenMissingPackage", "to run this test", bioconductor = TRUE),
    "Install with: BiocManager::install(\"dyngenMissingPackage\")",
    fixed = TRUE
  )
  # only the missing packages are listed
  expect_error(
    .require_packages(c("stats", "dyngenMissingA", "dyngenMissingB"), "to run this test"),
    "Packages 'dyngenMissingA' and 'dyngenMissingB' are needed to run this test.\nInstall with: install.packages(c(\"dyngenMissingA\", \"dyngenMissingB\"))",
    fixed = TRUE
  )
})

test_that("converters say which package to install when it is missing", {
  data("example_model", package = "dyngen", envir = environment())
  local_mocked_bindings(.is_installed = function(package) FALSE)

  expect_error(as_dyno(example_model), "install.packages(\"dynwrap\")", fixed = TRUE)
  expect_error(as_seurat(example_model), "install.packages(\"Seurat\")", fixed = TRUE)
  expect_error(as_anndata(example_model), "BiocManager::install(\"anndataR\")", fixed = TRUE)
  expect_error(
    as_sce(example_model),
    "BiocManager::install(c(\"SingleCellExperiment\", \"SummarizedExperiment\"))",
    fixed = TRUE
  )
  expect_error(wrap_dataset(example_model, format = "dyno"), "Package 'dynwrap' is needed", fixed = TRUE)

  # formats that need no other package still work
  expect_type(as_list(example_model), "list")
  expect_null(wrap_dataset(example_model, format = "none"))
})

test_that("generate_dataset() asks for the package before it starts simulating", {
  init <- initialise_model(backbone = backbone_bifurcating(), verbose = FALSE)

  local_mocked_bindings(
    .is_installed = function(package) FALSE,
    generate_tf_network = function(...) stop("the simulation was started")
  )

  expect_error(generate_dataset(init, format = "dyno"), "install.packages(\"dynwrap\")", fixed = TRUE)
  expect_error(generate_dataset(init, format = "seurat"), "install.packages(\"Seurat\")", fixed = TRUE)
  expect_error(generate_dataset(init, format = "anndata"), "BiocManager::install(\"anndataR\")", fixed = TRUE)
  expect_error(generate_dataset(init, format = "sce"), "BiocManager::install(c(", fixed = TRUE)

  # formats that need no other package go on to the simulation
  expect_error(generate_dataset(init, format = "list"), "the simulation was started")
  expect_error(generate_dataset(init, format = "none"), "the simulation was started")
})
