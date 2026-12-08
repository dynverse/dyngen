# The two ways of sampling cells from the simulations, on a hand-made set of simulation steps.

network <- tribble(
  ~from, ~to, ~length, ~directed,
  "a", "b", 1, TRUE,
  "b", "c", 2, TRUE,
  "c", "d", 1, TRUE
)
sim_meta <- tribble(
  ~simulation_i, ~sim_time, ~from, ~to, ~time, ~orig_ix,
  1, 0, "a", "b", 0, 1,
  1, .1, "a", "b", .25, 2,
  1, .2, "a", "b", .5, 3,
  1, .3, "a", "b", .75, 4,
  1, .4, "a", "b", 1, 5,
  1, .5, "b", "c", 0, 6,
  1, .6, "b", "c", 0.25, 7,
  1, .7, "b", "c", 0.5, 8,
  1, .8, "b", "c", 0.75, 9,
  1, .9, "b", "c", 1, 10
)
num_cells <- 5

test_that("experiment_synchronised divides cells up correctly", {
  set.seed(1)
  params <- experiment_synchronised()

  ix <- .generate_experiment_synchronised(
    network = network,
    sim_meta = sim_meta,
    params = params,
    num_cells = num_cells
  )

  expect_named(ix, c("step_ix", "timepoint_group"))
  expect_equal(nrow(ix), num_cells)
  expect_true(all(ix$step_ix %in% sim_meta$orig_ix))

  # cells come from more than one time point
  expect_gt(length(unique(ix$timepoint_group)), 1)
})


test_that("experiment_snapshot divides cells up correctly", {
  set.seed(1)
  params <- experiment_snapshot()

  # the edge from c to d is not covered by any simulation step
  expect_warning(
    ix <- .generate_experiment_snapshot(
      network = network,
      sim_meta = sim_meta,
      params = params,
      num_cells = num_cells
    ),
    "Certain backbone segments are not covered by any of the simulations"
  )

  expect_named(ix, "step_ix")
  expect_equal(nrow(ix), num_cells)
  expect_true(all(ix$step_ix %in% sim_meta$orig_ix))

  # the number of cells per edge follows the lengths of the edges: 1/3 and 2/3
  edge <- ifelse(ix$step_ix <= 5, "a->b", "b->c")
  expect_equal(as.vector(table(edge)[c("a->b", "b->c")]), c(2, 3))
})

test_that("experiment_snapshot fails when more cells are asked for than there are steps", {
  expect_error(
    .generate_experiment_snapshot(
      network = network,
      sim_meta = sim_meta,
      params = experiment_snapshot(),
      num_cells = 11
    ),
    "Simulations only generated 10 different datapoints, whereas 11 cells were requested"
  )
})
