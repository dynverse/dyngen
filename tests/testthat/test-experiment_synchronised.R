test_that("a time point with a single candidate step only yields that step", {
  # with two time points and half of the time unused, steps 1 to 5 are the candidates
  # of the first time point and step 7 is the only candidate of the second one
  sim_meta <- tibble::tibble(
    sim_time = c(0, 1, 2, 3, 4, 9, 10, 19),
    orig_ix = seq_along(sim_time)
  )
  params <- experiment_synchronised(realcount = "unused", num_timepoints = 2, pct_between = 0.5)

  set.seed(1)
  out <- dyngen:::.generate_experiment_synchronised(
    network = NULL,
    sim_meta = sim_meta,
    params = params,
    num_cells = 60
  )

  expect_equal(nrow(out), 60)
  expect_equal(sum(out$timepoint_group == 0), 50)
  expect_equal(sum(out$timepoint_group == 1), 10)
  expect_true(all(out$step_ix[out$timepoint_group == 0] %in% 1:5))
  expect_true(all(out$step_ix[out$timepoint_group == 1] == 7))
})
