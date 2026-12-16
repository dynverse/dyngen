targets_without_tf <- function(network, tf_names, targets) {
  gr <- igraph::graph_from_data_frame(network[, c("from", "to")], vertices = c(tf_names, targets))
  dist <- igraph::distances(gr, v = tf_names, to = targets, mode = "out")
  targets[colSums(is.finite(dist)) == 0]
}

test_that("targets without a path from a TF get a regulator that has one", {
  target_regnet <- tibble::tribble(
    ~from, ~to,
    "tf1", "a",
    "a", "b",
    "c", "c", # c regulates itself, and d and e depend on it
    "c", "d",
    "d", "e",
    "f", "g", # f and g regulate each other
    "g", "f"
  )
  tf_names <- c("tf1", "tf2")
  targets <- letters[1:7]
  expect_setequal(targets_without_tf(target_regnet, tf_names, targets), c("c", "d", "e", "f", "g"))

  set.seed(1)
  out <- dyngen:::.feature_network_connect_to_tfs(target_regnet, tf_names)

  expect_length(targets_without_tf(out, tf_names, targets), 0)

  # one regulator of c and one regulator of either f or g was replaced; nothing was added
  expect_equal(out$to, target_regnet$to)
  changed <- which(out$from != target_regnet$from)
  expect_length(changed, 2)
  expect_true(3 %in% changed)
  expect_true(any(6:7 %in% changed))
})

test_that("a network in which every target is downstream of a TF is left untouched", {
  target_regnet <- tibble::tribble(
    ~from, ~to,
    "tf1", "a",
    "a", "b",
    "b", "a",
    "tf2", "c",
    "c", "c"
  )

  set.seed(1)
  seed_before <- .Random.seed
  out <- dyngen:::.feature_network_connect_to_tfs(target_regnet, c("tf1", "tf2"))

  expect_identical(out, target_regnet)
  expect_identical(.Random.seed, seed_before)
})

test_that("generate_feature_network() puts every target downstream of a TF", {
  # few TFs and a single regulator per target make targets without a TF likely;
  # with these seeds dyngen 1.1.1 generated between 9 and 46 of them
  backbone <- backbone_cycle_simple()

  for (seed in c(2, 41, 44, 47, 51, 52, 54)) {
    set.seed(seed)
    model <- initialise_model(
      backbone = backbone,
      num_tfs = nrow(backbone$module_info),
      num_targets = 200,
      num_hks = 0,
      feature_network_params = feature_network_default(realnet = synthetic_realnet(), max_in_degree = 1),
      verbose = FALSE
    ) |>
      generate_tf_network() |>
      generate_feature_network()

    feature_info <- model$feature_info
    tf_names <- feature_info$feature_id[feature_info$is_tf]
    targets <- feature_info$feature_id[!feature_info$is_tf]
    network <- model$feature_network

    expect_length(targets, 200)
    expect_length(targets_without_tf(network, tf_names, targets), 0)

    # every target still has exactly one regulator
    expect_true(all(table(factor(network$to, levels = targets)) == 1))
  }
})
