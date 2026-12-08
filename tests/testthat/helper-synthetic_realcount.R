# A small count matrix (cells in the rows, genes in the columns) that can stand in for a
# reference dataset from `realcounts`, so that generate_experiment() can be tested without
# downloading anything. It is built without random numbers.
synthetic_realcount <- function(num_cells = 100, num_genes = 200) {
  cell <- rep(seq_len(num_cells), each = num_genes)
  gene <- rep(seq_len(num_genes), times = num_cells)
  count <- (cell * 7 + gene * 13) %% 11
  expressed <- (cell + gene) %% 3 == 0 & count > 0

  Matrix::sparseMatrix(
    i = cell[expressed],
    j = gene[expressed],
    x = count[expressed],
    dims = c(num_cells, num_genes),
    dimnames = list(paste0("cell", seq_len(num_cells)), paste0("gene", seq_len(num_genes)))
  )
}
