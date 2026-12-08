test_that("both routes of backbone_bifurcating_converging() switch on the same modules", {
  patterns <- backbone_bifurcating_converging()$expression_patterns

  modules_on <- function(from, to) {
    progression <- patterns$module_progression[patterns$from == from & patterns$to == to]
    changes <- strsplit(progression, "[,|]")[[1]]
    sub("^\\+", "", grep("^\\+", changes, value = TRUE))
  }

  # sB -> sC -> sE and sB -> sD -> sE end in the same state
  via_c <- c(modules_on("sB", "sC"), modules_on("sC", "sE"))
  via_d <- c(modules_on("sB", "sD"), modules_on("sD", "sE"))

  expect_false(any(duplicated(via_c)))
  expect_false(any(duplicated(via_d)))
  expect_setequal(via_c, via_d)
})
