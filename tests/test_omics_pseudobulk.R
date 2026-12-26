source("scripts/omics_pseudobulk.R")

# The two groups collide if donor and type are simply pasted with "_".
m <- matrix(c(2, 4, 3, 1, 0, 5), nrow = 2,
            dimnames = list(c("G1", "G2"), c("c1", "c2", "c3")))
meta <- data.frame(donor = c("A", "A", "A_B"), cell_type = c("B_C", "B_C", "C"),
                   condition = c("old", "old", "young"), row.names = c("c3", "c1", "c2"))
out <- tempfile()
s <- pseudobulk_counts(Matrix::Matrix(m, sparse = TRUE), meta, out)
tab <- read.csv(file.path(out, "counts.csv"), row.names = 1)
stopifnot(identical(names(tab), s$pseudobulk_id), all(s$n_cells == c(2, 1)),
          all(s$donor == c("A", "A_B")), all(tab[[1]] == c(2, 9)), all(tab[[2]] == c(3, 1)))

filtered <- tempfile()
single <- pseudobulk_counts(m, meta, filtered, min_cells = 2L)
tab <- read.csv(file.path(filtered, "counts.csv"), row.names = 1)
stopifnot(identical(names(tab), single$pseudobulk_id), single$n_cells == 2L,
          ncol(tab) == 1L, all(tab[[1]] == c(2, 9)),
          inherits(try(pseudobulk_counts(m, meta, tempfile(), min_cells = 3), silent = TRUE), "try-error"))
meta["c3", "condition"] <- "young"
stopifnot(inherits(try(pseudobulk_counts(m, meta, tempfile()), silent = TRUE), "try-error"))
paired <- pseudobulk_counts(m, meta, tempfile(), by = c("donor", "cell_type", "condition"))
stopifnot(nrow(paired) == 3)
colnames(m)[1] <- "c2"
stopifnot(inherits(try(pseudobulk_counts(m, meta, tempfile()), silent = TRUE), "try-error"))
