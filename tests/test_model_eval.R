source("scripts/model_eval.R")
reject <- function(expr) stopifnot(inherits(try(expr, silent = TRUE), "try-error"))
d <- data.frame(sample_id = sprintf("%03d", 0:7), donor = rep(sprintf("%02d", 1:4), 2))
set.seed(42)
f <- donor_folds(d, n_splits = 2)
stopifnot(identical(f, donor_folds(d, f[8:1, ])), length(unique(f$fold)) == 2L)
for (idx in split(seq_len(nrow(d)), f$fold)) {
    stopifnot(!length(intersect(d$donor[idx], d$donor[-idx])))
}
reject(donor_folds(d[-1, ], f))
reject(donor_folds(d, transform(f, donor = rev(donor))))
for (invalid in c(-1, NA, 1L - f$fold[1])) {
    bad <- f
    bad$fold[1] <- invalid
    reject(donor_folds(d, bad))
}

a <- c(A = 9, B = 8, C = 8, D = 8, E = 3, F = 2)
b <- c(F = 1, E = 3, D = 2, C = 7, B = 8, A = 9)
known <- c("B", "C", "X")
tab <- compare_topk(a, b, known, 3)
stopifnot(all(tab$covered == 2), all(tab$known == 3), all(tab$hits_min == c(1, 2)),
          all(tab$hits_max == 2), all(tab$recall_min == c(1/3, 2/3)))
reject(compare_topk(a, b[-1], known, 3))
reject(compare_topk(a, replace(b, 1, NA), known, 3))
cat("Grouped folds and top-k ranking checks passed.\n")
