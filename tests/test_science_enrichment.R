source("scripts/science_enrichment.R")

data_dir <- tempfile()
dir.create(data_dir)
hits <- file.path(data_dir, "hits.txt")
bg <- file.path(data_dir, "eligible.txt")
gmt <- file.path(data_dir, "sets.gmt")
writeLines(c("\ufeffB", "A", "B", ""), hits, useBytes = TRUE)
writeLines(c("A", "B", "C", "D", "E", "E"), bg)
writeLines(c("# comment", "", "one\tna\tB\tA\tA\tX", "two\tna\tA\tB\tC",
             "zero\tna\tC\tD", "outside\tna\tX"), gmt)

out <- local_enrichment(hits, bg, gmt, "human", limit = 1)
stopifnot(out$background == 5, out$hits == 2, out$annotated_background == 4,
          out$annotated_hits == 2, out$tests == 3, nrow(out$terms) == 1,
          out$terms$genes == "A,B", identical(out$all_terms$term, c("one", "two", "zero")),
          isTRUE(all.equal(out$all_terms$p, c(.1, .3, 1))),
          isTRUE(all.equal(out$all_terms$p_bh, c(.3, .45, 1))))

writeLines("E", hits)
none <- local_enrichment(hits, bg, gmt, "human")
stopifnot(none$tests == 3, none$annotated_hits == 0, !nrow(none$terms),
          all(none$all_terms$p_bh == 1))
writeLines(c("A", "X"), hits)
stopifnot(inherits(try(local_enrichment(hits, bg, gmt, "human"), silent = TRUE), "try-error"))
writeLines("A", hits)
writeLines(c("one\tna\tA", "one\tna\tC"), gmt)
stopifnot(inherits(try(local_enrichment(hits, bg, gmt, "human"), silent = TRUE), "try-error"))
