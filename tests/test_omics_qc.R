source("scripts/omics_qc.R")

# 001 occurs in two captures. The zero library was not assessed for mitochondrial fraction.
m <- matrix(c(4,1, 0,0, 2,0, 6,2, 2,3), nrow = 2,
            dimnames = list(c("A","mt-X"), c("001","002","003","001","004")))
d <- qc_metrics(Matrix::Matrix(m, sparse = TRUE), c("01-A","01-A","01-A","02-B","02-B"))
stopifnot(identical(d$cell_id, colnames(m)),
          isTRUE(all.equal(d$pct_mt, c(20,NA,0,25,60))),
          all(is.na(qc_metrics(m, d$unit, c("A","B"))$pct_mt)))
d$keep <- c(TRUE, FALSE, NA, TRUE, TRUE)
d$flag <- c(FALSE, TRUE, TRUE, TRUE, NA)
d$droplet_pass <- c(TRUE, FALSE, NA, NA, NA)
out <- tempfile()
g <- qc_report(d, out)
stopifnot(identical(g$unit, c("01-A","02-B")),
          all(g$flagged_kept == c(0,1)), all(g$flag_assessed == 1),
          all(g$undecided == c(1,0)), g$droplet_assessed[2] == 0,
          g$droplet_failed[1] == 1, is.na(g$droplet_failed[2]))
r <- read_qc(file.path(out, "cells.tsv"))
stopifnot(identical(r$cell_id, d$cell_id), identical(r$unit, d$unit))
r$keep <- c("True","False",NA,"1","1")
stopifnot(isTRUE(all.equal(qc_report(r, tempfile()), g)))
r$unit[4] <- "01-A"
stopifnot(inherits(try(qc_report(r, tempfile()), silent = TRUE), "try-error"))
