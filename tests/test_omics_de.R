# Run from the repository root with Rscript --vanilla tests/test_omics_de.R
source("scripts/omics_de.R")

reject <- function(expr, expected) {
    err <- tryCatch({force(expr); NULL}, error = identity)
    stopifnot(inherits(err, "error"), grepl(expected, conditionMessage(err), fixed = TRUE))
}

set.seed(99)
path <- tempfile()
dir.create(path)
matrix_file <- file.path(path, "matrix.csv")
sample_file <- file.path(path, "samples.csv")
groups <- rep(c("vehicle", "drug"), 4)
donors <- sprintf("%02d", 1:8)
ids <- paste(donors, groups, sep = "-")
meta <- data.frame(sample_id = ids, donor = donors, condition = groups)
write.csv(meta, sample_file, row.names = FALSE)
x <- data.frame(gene_id = sprintf("%04d", 1:300), matrix(rnbinom(2400, mu = 100, size = 20), 300))
names(x)[-1] <- ids
x[1:10, ids[groups == "drug"]] <- x[1:10, ids[groups == "drug"]] * 5
write.csv(x, matrix_file, row.names = FALSE)

run <- function(assay, dest, ref = "vehicle", test = "drug") {
    out <- file.path(path, dest)
    main(c(assay, matrix_file, sample_file, "--test", test, "--reference", ref, "--outdir", out))
    stopifnot(file.size(file.path(out, "diagnostics.pdf")) > 0)
    read.csv(file.path(out, "results.csv"), colClasses = c(gene_id = "character"))
}

a <- run("counts", "ab")
b <- run("counts", "ba", "drug", "vehicle")
stopifnot(identical(a$gene_id, x$gene_id), all(a$logFC[1:10] > 0),
          max(abs(a$logFC + b$logFC)) < 1e-8)
reject(run("counts", "ab"), "new output")
write.csv(meta[8:1, ], sample_file, row.names = FALSE)
reject(run("counts", "misaligned"), "same order")
paired <- meta
paired$donor[2] <- paired$donor[1]
write.csv(paired, sample_file, row.names = FALSE)
reject(run("counts", "paired"), "repeated donor")

meta$cell_type <- "pDC"
write.csv(meta, sample_file, row.names = FALSE)
reject(run("counts", "mixed"), "--cell-type")
one <- read_contrast(matrix_file, sample_file, "vehicle", "drug", "pDC")
stopifnot(identical(colnames(one$x), ids), identical(one$meta$donor, donors))
write.csv(meta[1:3], sample_file, row.names = FALSE)
x[ids] <- log2(x[ids] + 1)
write.csv(x, matrix_file, row.names = FALSE)
reject(run("counts", "log-input"), "integer counts")
# Mimic a UTF-8 donor label written by Python, even when R starts in C locale.
rows <- readLines(sample_file)
rows[2] <- sub('"01"', '"01-\u6837\u672c"', rows[2], fixed = TRUE)
writeLines(rows, sample_file, useBytes = TRUE)
protein <- run("log2-protein", "protein")
saved <- readLines(file.path(path, "protein", "samples.csv"), encoding = "UTF-8")
stopifnot(grepl("01-\u6837\u672c", saved[2], fixed = TRUE))
delta <- rowMeans(x[ids[groups == "drug"]]) - rowMeans(x[ids[groups == "vehicle"]])
stopifnot(max(abs(protein$logFC - delta)) < 1e-10)
x[1, 2] <- NA_real_
write.csv(x, matrix_file, row.names = FALSE)
reject(run("log2-protein", "missing"), "Incomplete")
cat("R count and protein contrasts passed.\n")
