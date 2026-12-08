test_that("backbone_disconnected() adds the requested number of common modules", {
  set.seed(1)
  bb <- backbone_disconnected(backbone_linear(), backbone_bifurcating(), num_common_modules = 3)

  common <- c("B1", "B2", "B3")
  expect_true(all(common %in% bb$module_info$module_id))

  # every common module is regulated by one module of each backbone
  regulators <- bb$module_network[bb$module_network$to %in% common, ]
  expect_equal(nrow(regulators), 6)
  expect_equal(sum(grepl("^left_", regulators$from)), 3)
  expect_equal(sum(grepl("^right_", regulators$from)), 3)
})

test_that("backbone_disconnected() can be built without common modules", {
  set.seed(1)
  bb <- backbone_disconnected(backbone_linear(), backbone_bifurcating(), num_common_modules = 0)

  expect_s3_class(bb, "dyngen::backbone")
  expect_true(all(grepl("^(A[1-7]|left_.*|right_.*)$", bb$module_info$module_id)))
  expect_true(all(c(bb$module_network$from, bb$module_network$to) %in% bb$module_info$module_id))

  burn_modules <- strsplit(bb$expression_patterns$module_progression[[1]], ",")[[1]]
  expect_equal(burn_modules, c("+A1", "+A2", "+A3"))
})
