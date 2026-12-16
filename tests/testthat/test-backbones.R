# Every backbone that comes with dyngen should describe a consistent system and should make it
# through the whole pipeline. A small synthetic network and count matrix replace the reference
# datasets, so nothing is downloaded.

backbone_names <- names(list_backbones())

test_that("all backbones are listed", {
  exported <- grep("^backbone_", getNamespaceExports("dyngen"), value = TRUE)
  expect_setequal(paste0("backbone_", backbone_names), exported)
})

for (name in backbone_names) {
  test_that(paste0("backbone_", name, "() is consistent"), {
    set.seed(1)
    backbone <- list_backbones()[[name]]()

    expect_s3_class(backbone, "dyngen::backbone")
    expect_named(backbone, c("module_info", "module_network", "expression_patterns"))

    module_ids <- backbone$module_info$module_id
    expect_false(any(duplicated(module_ids)))

    # the regulatory network is between known modules
    expect_true(all(backbone$module_network$from %in% module_ids))
    expect_true(all(backbone$module_network$to %in% module_ids))
    expect_true(all(abs(backbone$module_network$effect) == 1))
    expect_true(all(backbone$module_network$strength > 0))

    # the expression patterns switch known modules on and off
    progressions <- unlist(strsplit(backbone$expression_patterns$module_progression, "[,|]"))
    expect_true(all(grepl("^[+-]", progressions)))
    expect_true(all(sub("^[+-]", "", progressions) %in% module_ids))

    # there is one place to start, and every state can be reached from it
    patterns <- backbone$expression_patterns
    expect_equal(sum(patterns$start), 1)
    expect_true(all(patterns$time > 0))
    reached <- patterns$from[patterns$start]
    repeat {
      new <- setdiff(patterns$to[patterns$from %in% reached], reached)
      if (length(new) == 0) break
      reached <- c(reached, new)
    }
    expect_setequal(reached, c(patterns$from, patterns$to))

    # the simulation times derived from it make sense
    expect_gt(simtime_from_backbone(backbone, burn = TRUE), 0)
    expect_gt(simtime_from_backbone(backbone, burn = FALSE), 0)
  })
}

for (name in backbone_names) {
  test_that(paste0("backbone_", name, "() can be simulated"), {
    skip_on_cran()

    set.seed(1)
    backbone <- list_backbones()[[name]]()

    model <- initialise_model(
      backbone = backbone,
      num_cells = 20,
      num_tfs = nrow(backbone$module_info),
      num_targets = 5,
      num_hks = 5,
      # the largest backbone has 83 modules, and each of them needs a regulator in the network
      feature_network_params = feature_network_default(
        realnet = synthetic_realnet(num_genes = 600, num_regulators = 100)
      ),
      gold_standard_params = gold_standard_default(tau = .5, census_interval = 5),
      simulation_params = simulation_default(
        ssa_algorithm = ssa_etl(tau = .5),
        census_interval = 5,
        experiment_params = simulation_type_wild_type(num_simulations = 4),
        compute_dimred = FALSE
      ),
      experiment_params = experiment_snapshot(realcount = synthetic_realcount()),
      verbose = FALSE
    )

    # short simulations of a large backbone do not visit all of its branches,
    # which dyngen warns about
    out <- suppressWarnings(generate_dataset(model, format = "list"))
    dataset <- out$dataset

    # such short simulations can leave an edge with too few steps to sample cells from,
    # so there can be fewer cells than asked for
    expect_equal(ncol(dataset$counts), nrow(backbone$module_info) + 10)
    expect_gt(nrow(dataset$counts), 0)
    expect_lte(nrow(dataset$counts), 20)
    expect_equal(nrow(dataset$cell_info), nrow(dataset$counts))
    expect_true(all(is.finite(dataset$counts@x)))
    expect_gt(sum(dataset$counts), 0)

    # the gold standard covers every edge of the backbone that is not part of the burn in
    edges <- backbone$expression_patterns[!backbone$expression_patterns$burn, ]
    gold <- out$model$gold_standard$meta
    expect_setequal(
      unique(paste(gold$from, gold$to)[!gold$burn]),
      paste(edges$from, edges$to)
    )

    # cells are placed on edges of the backbone
    expect_true(all(
      paste(dataset$progressions$from, dataset$progressions$to) %in% paste(edges$from, edges$to)
    ))
    expect_true(all(dataset$progressions$percentage >= 0 & dataset$progressions$percentage <= 1))
  })
}
