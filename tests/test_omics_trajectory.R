source("scripts/omics_trajectory.R")
suppressPackageStartupMessages(library(monocle3))
set.seed(31)
n <- 240L
cells <- sprintf("cell%03d", seq_len(n))
genes <- paste0("gene", 1:30)
x <- matrix(rpois(30 * n, 2), 30, n, dimnames = list(genes, cells))
cds <- new_cell_data_set(Matrix::Matrix(x, sparse = TRUE),
                         cell_metadata = data.frame(row.names = cells),
                         gene_metadata = data.frame(gene_short_name = genes, row.names = genes))
# Two disjoint, precomputed tracks test reachability, not inferred biology.
coords <- cbind(rep(seq(0, 1, length.out = n / 2), 2),
                rep(c(0, 10), each = n / 2) + rnorm(n, sd = 0.02))
rownames(coords) <- cells
SingleCellExperiment::reducedDims(cds)$UMAP <- coords
cds <- monocle3::cluster_cells(cds, random_seed = 31)
cds <- monocle3::learn_graph(cds, close_loop = FALSE)
a <- monocle_cells(cds, cells[1])
b <- monocle_cells(cds, cells[n])
stopifnot(identical(a$cell_id, cells), all(a$root_id == cells[1]),
          is.finite(a$pseudotime[1]), is.na(a$pseudotime[n]),
          is.finite(b$pseudotime[n]), is.na(b$pseudotime[1]),
          inherits(try(monocle_cells(cds, "absent"), silent = TRUE), "try-error"))
cat("Monocle 3 root and partition checks passed.\n")

a <- data.frame(cell_id = letters[1:7], pseudotime = c(0, 2, 1, 3, 4, 5, 6))
b <- data.frame(cell_id = c("g", "c", "e", "d", "b", "a"), pseudotime = c(0, 7, NA, Inf, 6, 8))
ids <- letters[6:1]
res <- compare_orders(a, b, ids)
stopifnot(identical(res$check$cell_id, ids),
          identical(res$check$right_status, c("absent", "nonfinite", "nonfinite", rep("finite", 3))),
          isTRUE(all.equal(res$check$left_rank[4], 2/3)),
          isTRUE(all.equal(res$rho, -1)),
          is.na(compare_orders(a, b, ids[1:3])$rho),
          inherits(try(compare_orders(rbind(a, a), b, ids), silent = TRUE), "try-error"))
b$pseudotime[b$cell_id == "a"] <- 7
stopifnot(isTRUE(all.equal(compare_orders(a, b, ids)$check$right_rank[6], 2.5 / 3)))
cat("Branch rank and missingness checks passed.\n")
