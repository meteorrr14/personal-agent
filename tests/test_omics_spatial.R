source("scripts/omics_spatial.R")
pair <- c("H", "E")
tab <- function(d) {
    path <- tempfile()
    write.table(d, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}
ring <- data.frame(donor = "01", section = "A", cell_id = 1:6,
                   x_um = c(0, 8, 12, 8, 0, -4), y_um = c(0, 0, 7, 14, 14, 7),
                   cell_type = rep(pair, 3), region = rep(pair, 3))
p <- tab(ring)
out <- tempfile()
r <- spatial_pairs(p, pair, 10, 3999, out = out)
# Six unordered edges, two alternating patterns out of twenty possible assignments.
stopifnot(r$donor == "01", r$n_edges == 6L, r$observed == 6L, r$status == "ok",
          abs(r$null_mean - 3.6) < 0.1, abs(r$p_upper - 0.1) < 0.02,
          r$n_draws == 3999, r$p_upper == (1 + r$n_ge) / 4000,
          read.delim(out, colClasses = "character")$donor == "01")
fixed <- spatial_pairs(p, pair, 10, mode = "within_region")
stopifnot(fixed$status == "no_variation", is.na(fixed$p_upper),
          fixed$n_draws == 0L, fixed$null_mean == 6)
parts <- spatial_pairs(p, pair, 10, mode = "by_region")
stopifnot(identical(parts$region, pair), all(parts$n_edges == 0L))

# A single E stays in its block. H and T can swap in the other block.
d <- ring[1:3, ]
d$x_um <- 0:2
d$y_um <- 0
d$cell_type <- c("H", "T", "E")
d$region <- c("a", "a", "b")
f <- spatial_pairs(tab(d), pair, 1, mode = "within_region")
stopifnot(f$n_edges == 2, f$observed == 0, f$p_upper == 1, abs(f$null_mean - 0.5) < .06)
bad <- rbind(d, transform(d, section = "B", x_um = x_um * 2),
             transform(d, donor = "02", cell_type = "H"),
             transform(d, donor = "03", cell_type = "Unknown"),
             transform(d, donor = "04", x_um = NA),
             transform(d, donor = "05", cell_type = c("H", "E", "N/A")),
             transform(d[1:2, ], section = "C", cell_type = pair))
z <- spatial_pairs(tab(bad), pair, 1, 99)
stopifnot(identical(z$status, c("ok", "no_edges", "missing_type", "missing_input",
                                "missing_input", "missing_input", "no_variation")),
          all(is.na(z$p_upper[-1])), z$n_draws[7] == 99)
duplicate <- rbind(d, transform(d[1, ], region = "b"))
z <- spatial_pairs(tab(duplicate), pair, 1, mode = "by_region")
stopifnot(all(z$status == "duplicate_cell_id"))

pts <- data.frame(donor="d",section="s",cell_id=letters[1:5],x=c(0,1,2,3,10),y=0,value=c(-1,-1,1,1,99))
z <- moran_section(pts,1,39)
stopifnot(z$n==4,z$isolated==1,z$edges==3,z$components==1,abs(z$moran_i-.5)<1e-10,
          inherits(try(moran_section(transform(pts,value=1),1),silent=TRUE),"try-error"),
          inherits(try(moran_section(transform(pts,section=c("s","s","s","s","t")),1),silent=TRUE),"try-error"))
