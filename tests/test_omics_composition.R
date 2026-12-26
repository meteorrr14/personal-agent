source("scripts/omics_composition.R")

# Two captures of D1 at V1, a later visit, and an unobserved D2/V2.
d <- data.frame(cell_id = 1:5, donor = c(rep("D1", 4), "D2"),
                visit = c("V1", "V1", "V1", "V2", "V1"),
                library = c("L1", "L2", "L2", "L3", "L4"),
                label = factor(c("A", "A", "Unknown", "B", "A")))
by <- c("donor", "visit")
p <- cell_composition(d, by, "label")
stopifnot(identical(p$target, rep(c("A", "Unknown", "B"), 3)),
          identical(p$donor, rep(c("D1", "D1", "D2"), each = 3)),
          identical(p$visit, rep(c("V1", "V2", "V1"), each = 3)),
          all(p$n_target == c(2, 1, 0, 0, 0, 1, 1, 0, 0)),
          all(p$n_parent == rep(c(3, 1, 1), each = 3)))
a <- cell_composition(d, by, "label", "A")
stopifnot(all(a$fraction == c(2/3, 0, 1)), all(a$n_target == p$n_target[p$target == "A"]))

fails <- function(x, target = "A")
    inherits(try(cell_composition(x, by, "label", target), silent = TRUE), "try-error")
stopifnot(fails(d, "typo"), fails(rbind(d, d[1, ])),
          fails(transform(d, label = c("A", "A", NA, "B", "A"))),
          fails(transform(d, visit = " ")))
