source("scripts/omics_markers.R")

counts <- matrix(c(0,1, NA,0, 2,0, 0,3, 0,1, 0,1), nrow = 2,
                 dimnames = list(c("MPO", "GATA1"), letters[1:6]))
meta <- data.frame(donor = c("A","A","A","B","B","C"),
                   group = factor(c("x","x","y","x","y","x")), row.names = letters[1:6])
meta <- meta[6:1, ]
for (m in list(counts, Matrix::Matrix(counts, sparse = TRUE))) {
    rows <- marker_detection(m, meta, "donor", "group", c("GATA1", "absent"), "MPO")
    stopifnot(nrow(rows) == 15, identical(rows$gene[1:3], c("GATA1", "absent", "MPO")),
              rows$unit[1] == "A", rows$cluster[1] == "x", rows$measured_in[3] == 1,
              rows$fraction_in[1] == 0.5, rows$fraction_out[1] == 0,
              all(is.na(rows$fraction_in[rows$gene == "absent"])),
              all(is.na(rows$fraction_out[rows$unit == "C"])))
    missing <- marker_detection(m, meta, "donor", "group", pair = c("absent1", "absent2"))
    stopifnot(all(missing$measured_both == 0), all(is.na(missing$fraction_both)))
    m[,] <- matrix(c(1,1, 0,0, NA,1, 0,1, 2,0, 1,NA), nrow = 2)
    flat <- meta
    flat$group <- "x"
    joint <- marker_detection(m, flat, "donor", "group", pair = c("GATA1", "MPO"))
    stopifnot(all(joint$measured_both == c(2,2,0)), joint$fraction_both[1] == 0.5,
              joint$neither[1] == 1, joint$both[1] == 1, joint$a_only[2] == 1,
              joint$b_only[2] == 1, is.na(joint$fraction_both[3]))
}

m <- counts[, 1:3]
m[1,2] <- 1
m <- rbind(m, other = c(9, 9, 18))
m <- Matrix::Matrix(m, sparse = TRUE)
d <- meta[colnames(m), ]
dots <- marker_detection(m, d, "donor", "group", c("MPO","GATA1","missing"), dot_values = TRUE)
stopifnot(isTRUE(all.equal(dots$mean_log1p_10k, c(log1p(1000)/2, log1p(1000)/2, NA,
                                                  log1p(1000), 0, NA))))
pdf(NULL)
marker_dotplot(dots)
invisible(dev.off())
m["other", 1] <- NA_real_
stopifnot(inherits(try(marker_detection(m, d, "donor", "group", "MPO", dot_values = TRUE),
                       silent = TRUE), "try-error"))
m[, 1] <- 0
stopifnot(inherits(try(marker_detection(m, d, "donor", "group", "MPO", dot_values = TRUE),
                       silent = TRUE), "try-error"))
