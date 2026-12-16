# ggraph 2.2.2 writes one element past the end of an edge's coordinates when
# the edge has a start and an end cap and is shorter than its start cap (the
# end cap then starts from a removed point). That corrupts memory and crashes
# R on Windows, for example in the plot_summary() example, whose panels are
# small. The network plots therefore only use end caps.

has_start_cap <- function(layer) {
  "start_cap" %in% names(layer$mapping) ||
    !is.null(layer$aes_params$start_cap) ||
    !is.null(layer$geom_params$start_cap)
}

draw_small <- function(g) {
  file <- tempfile(fileext = ".pdf")
  on.exit(unlink(file))
  grDevices::pdf(file, width = 2, height = 2)
  on.exit(grDevices::dev.off(), add = TRUE, after = FALSE)
  print(g)
  invisible(TRUE)
}

test_that("network plots do not give edges a start cap", {
  data("example_model", package = "dyngen", envir = environment())

  plots <- list(
    statenet = plot_backbone_statenet(example_model),
    statenet_detailed = plot_backbone_statenet(example_model, detailed = TRUE),
    modulenet = plot_backbone_modulenet(example_model),
    feature_network = plot_feature_network(example_model)
  )

  for (name in names(plots)) {
    layers <- plots[[name]]$layers
    edge_layers <- Filter(function(l) inherits(l$geom, "GeomEdgePath"), layers)
    expect_true(length(edge_layers) > 0, info = name)
    start_caps <- vapply(edge_layers, has_start_cap, logical(1))
    expect_equal(sum(start_caps), 0, info = name)

    # small panels are where edges become shorter than their caps
    expect_true(draw_small(plots[[name]]), info = name)
  }
})
