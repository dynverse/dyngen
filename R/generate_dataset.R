#' Generate a dataset
#'
#' This function contains the complete pipeline for generating a dataset
#' with \pkg{dyngen}. In order to have more control over how the dataset
#' is generated, run each of the steps in this function separately.
#'
#' @param model A dyngen initial model created with [initialise_model()].
#' @param output_dir If not `NULL`, the generated model (`model.rds`), the dataset
#'   (`dataset.rds`, or `dataset.h5ad` for the anndata format) and the overview plot
#'   (`plot.pdf`, if `make_plots` is `TRUE`) are written to this directory.
#'   The directory is created if it does not exist yet.
#' @param make_plots Whether or not to generate an overview of the dataset.
#'
#' @inheritParams wrap_dataset
#'
#' @importFrom patchwork wrap_plots plot_annotation plot_layout
#' @importFrom ggplot2 ggsave
#' @importFrom methods is
#'
#' @export
#'
#' @return A list containing a dyngen model (`li$model`) and a dynwrap dataset (`li$dataset`).
#'
#' @examples
#' model <-
#'   initialise_model(
#'     backbone = backbone_bifurcating()
#'   )
#' \dontshow{
#' # actually use a smaller example
#' # to reduce execution time during
#' # testing of the examples
#' model <- initialise_model(
#'   backbone = model$backbone,
#'   num_cells = 5,
#'   num_targets = 0,
#'   num_hks = 0,
#'   gold_standard_params = gold_standard_default(census_interval = 1, tau = 0.1),
#'   simulation_params = simulation_default(
#'     burn_time = 10,
#'     total_time = 10,
#'     census_interval = 1,
#'     ssa_algorithm = ssa_etl(tau = 0.1),
#'     experiment_params = simulation_type_wild_type(num_simulations = 1)
#'   )
#' )
#' }
#' \donttest{
#' # generate dataset and output as a list format
#' # please note other output formats exist: "dyno", "sce", "seurat", "anndata"
#' out <- generate_dataset(model, format = "list")
#'
#' model <- out$model
#' dataset <- out$dataset
#' }
generate_dataset <- function(
  model,
  format = c("list", "dyno", "sce", "seurat", "anndata", "none"),
  output_dir = NULL,
  make_plots = FALSE,
  store_dimred = model$simulation_params$compute_dimred,
  store_cellwise_grn = model$simulation_params$compute_cellwise_grn,
  store_rna_velocity = model$simulation_params$compute_rna_velocity
) {
  assert_that(is(model, "dyngen::init"))
  format <- match.arg(format)

  # check for the packages that this format needs before simulating,
  # and not after the long computation
  .require_format_packages(format)

  if (!is.null(output_dir)) {
    assert_that(is.character(output_dir), length(output_dir) == 1)

    # create the directory before simulating, so that a path which
    # cannot be written to is noticed before the long computation starts
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    assert_that(
      dir.exists(output_dir),
      msg = paste0("Could not create output directory '", output_dir, "'")
    )
  }

  model <- model |>
    generate_tf_network() |>
    generate_feature_network() |>
    generate_kinetics() |>
    generate_gold_standard() |>
    generate_cells() |>
    generate_experiment()

  if (model$verbose && format != "none") cat("Wrapping dataset as ", format, "\n", sep = "")
  dataset <- wrap_dataset(
    model,
    store_dimred = store_dimred,
    store_cellwise_grn = store_cellwise_grn,
    store_rna_velocity = store_rna_velocity,
    format = format
  )

  # write to file
  if (!is.null(output_dir)) {
    if (model$verbose) cat("Writing model to file\n")

    if (format == "anndata") {
      dataset$write_h5ad(file.path(output_dir, "dataset.h5ad"))
    } else if (format != "none") {
      saveRDS(dataset, file.path(output_dir, "dataset.rds"))
    }

    saveRDS(model, file.path(output_dir, "model.rds"))
  }

  if (make_plots) {
    if (model$verbose) cat("Making plots\n")
    g <- plot_summary(model)

    if (!is.null(output_dir)) {
      ggsave(file.path(output_dir, "plot.pdf"), g, width = 30, height = 25)
    }
  }

  if (is.null(output_dir)) {
    out <- list(model = model, dataset = dataset)
    if (make_plots) {
      out$plot <- g
    }
    out
  } else {
    invisible()
  }
}
