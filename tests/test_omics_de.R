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

run <- function(assay, dest, ref = "vehicle", test = "drug", paired = FALSE) {
    out <- file.path(path, dest)
    main(c(assay, matrix_file, sample_file, "--test", test, "--reference", ref,
           "--outdir", out, if (paired) "--paired"))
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
reject(run("counts", "incomplete", paired = TRUE), "exactly one")

# Donor IDs are shuffled across the test samples, not paired by row order.
paired$donor <- donors[c(1, 3, 2, 1, 3, 4, 4, 2)]
write.csv(paired, sample_file, row.names = FALSE)
p <- run("counts", "pairs", paired = TRUE)
saved <- read.csv(file.path(path, "pairs", "samples.csv"), colClasses = "character")
stopifnot(all(p$logFC[1:10] > 0), identical(saved$donor, paired$donor),
          all(saved$contrast_design == "paired"), all(saved$design_df_residual == "3"))
missing_pair <- paired
missing_pair$donor[missing_pair$donor == "01"] <- NA_character_
write.csv(missing_pair, sample_file, row.names = FALSE)
reject(run("counts", "unknown-pair", paired = TRUE), "Missing donor ID")
duplicated_pair <- paired
duplicated_pair$donor[2] <- duplicated_pair$donor[4]
write.csv(duplicated_pair, sample_file, row.names = FALSE)
reject(run("counts", "duplicates", paired = TRUE), "exactly one")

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
write.csv(paired, sample_file, row.names = FALSE)
protein_pair <- run("log2-protein", "protein_pair", paired = TRUE)
within <- sapply(unique(paired$donor), function(id) {
    j <- paired$donor == id
    x[[ids[j & groups == "drug"]]] - x[[ids[j & groups == "vehicle"]]]
})
stopifnot(max(abs(protein_pair$logFC - rowMeans(within))) < 1e-10,
          max(abs(protein_pair$residual_sd - apply(within, 1, sd) / sqrt(2))) < 1e-10)
write.csv(meta[1:3], sample_file, row.names = FALSE)
x[1, 2] <- NA_real_
write.csv(x, matrix_file, row.names = FALSE)
reject(run("log2-protein", "missing"), "Incomplete")
m <- data.frame(id = letters[1:4], donor = c("1","2","2","1"),
                contrast_role = rep(c("reference","test"), each = 2))
v <- rbind(c(0,NA,2,NA), c(0,NA,NA,3))
colnames(v) <- m$id
rownames(v) <- c("one","two")
q <- protein_coverage(list(x=v, meta=m), paired=TRUE)
stopifnot(all(q$coverage$complete_pairs == c(0,1)), all(q$coverage$reference_observed == 1),
          all(q$samples$missing_fraction == c(0,1,.5,.5)))
cat("R count and protein contrasts passed.\n")
