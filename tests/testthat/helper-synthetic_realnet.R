# A small regulatory network with the same layout as the networks listed in `realnets`
# (regulators in the rows, all genes in the columns, every regulator is also a gene), so
# that generate_feature_network() can be tested without downloading anything.
# It is built without random numbers, so calling it does not touch the RNG state.
synthetic_realnet <- function(num_genes = 400, num_regulators = 40) {
  genes <- paste0("gene", seq_len(num_genes))
  in_degree <- rep_len(1:4, num_genes)
  target <- rep(seq_len(num_genes), in_degree)
  nth_regulator <- sequence(in_degree) - 1
  regulator <- (target * 3 + nth_regulator * 7) %% num_regulators + 1

  Matrix::sparseMatrix(
    i = regulator,
    j = target,
    x = 0.05 + ((regulator * 31 + target * 17) %% 100) / 100,
    dims = c(num_regulators, num_genes),
    dimnames = list(genes[seq_len(num_regulators)], genes)
  )
}
