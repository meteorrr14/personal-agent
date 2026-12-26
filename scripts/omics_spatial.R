# Source in R. The same cell TSV and undirected edge definition as omics_spatial.py.
spatial_pairs <- function(path, pair, radius_um, permutations = 999L, seed = 42L,
                          mode = c("section", "within_region", "by_region"),
                          out = NULL, diagnostic = FALSE) {
    mode <- match.arg(mode)
    stopifnot(length(pair) == 2L, !anyNA(pair), all(nzchar(trimws(pair))),
              pair[1] != pair[2], is.finite(radius_um), radius_um > 0,
              permutations >= 1, permutations == as.integer(permutations))
    if (!is.null(out) && file.exists(out)) stop("Choose a new TSV path")
    # Rscript can start in the C locale and escape Chinese region names on export.
    if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
        old <- Sys.getlocale("LC_CTYPE")
        Sys.setlocale("LC_CTYPE", ".UTF-8")
        on.exit(Sys.setlocale("LC_CTYPE", old))
    }
    keys <- c("donor", "section", "cell_id")
    fields <- c(keys, "x_um", "y_um", "cell_type", if (mode != "section") "region")
    d <- read.delim(path, colClasses = "character",
                    na.strings = c("", "NA", "N/A", "n/a", "NaN", "nan", "None", "NULL", "null", "<NA>"),
                    encoding = "UTF-8", check.names = FALSE)[fields]
    if (!nrow(d)) stop("No cells")
    d[] <- lapply(d, trimws)
    d[d == ""] <- NA_character_
    d$duplicate <- duplicated(d[keys]) | duplicated(d[keys], fromLast = TRUE)
    groups <- c("donor", "section", if (mode == "by_region") "region")
    id <- do.call(paste, c(d[groups], sep = "\t"))
    set.seed(seed)
    analyze <- function(idx) {
        g <- d[idx, ]
        row <- data.frame(g[1, groups, drop = FALSE], n_cells = nrow(g), n_edges = NA_integer_,
                          observed = NA_integer_, null_mean = NA_real_, p_upper = NA_real_,
                          status = "ok", type_a = pair[1], type_b = pair[2], radius_um,
                          mode, seed, n_draws = 0L, n_ge = NA_integer_)
        x <- suppressWarnings(as.numeric(g$x_um))
        y <- suppressWarnings(as.numeric(g$y_um))
        unknown <- c("unknown", "unassigned", "\u672a\u77e5", "\u672a\u6ce8\u91ca")
        if (anyNA(g) || any(!is.finite(x) | !is.finite(y)) ||
            any(tolower(g$cell_type) %in% unknown))
            return(transform(row, status = "missing_input"))
        if (any(g$duplicate)) return(transform(row, status = "duplicate_cell_id"))

        # Pad the bounding box for collinear and one-cell regions. No edge correction.
        pad <- c(-radius_um, radius_um)
        points <- spatstat.geom::ppp(x, y, xrange = range(x) + pad,
                                     yrange = range(y) + pad, checkdup = FALSE)
        edges <- spatstat.geom::closepairs(points, radius_um, twice = FALSE, what = "indices")
        row$n_edges <- length(edges$i)
        labels <- match(g$cell_type, pair, nomatch = 0L)
        cross <- function(z) sum(z[edges$i] * z[edges$j] == 2L)
        row$observed <- cross(labels)
        if (!all(pair %in% g$cell_type)) return(transform(row, status = "missing_type"))
        if (!row$n_edges) return(transform(row, status = "no_edges"))

        blocks <- list(seq_along(labels))
        if (mode == "within_region") blocks <- split(blocks[[1]], g$region)
        blocks <- Filter(function(b) any(labels[b] != labels[b[1]]), blocks)
        if (!length(blocks))
            return(transform(row, null_mean = observed, status = "no_variation"))
        z <- labels
        null <- integer(permutations)
        for (i in seq_len(permutations)) {
            for (b in blocks) z[b] <- labels[b[sample.int(length(b))]]
            null[i] <- cross(z)
        }
        row$n_draws <- length(null)
        row$n_ge <- sum(null >= row$observed)
        row$null_mean <- mean(null)
        if (all(null == row$observed)) return(transform(row, status = "no_variation"))
        row$p_upper <- (1 + row$n_ge) / (1 + row$n_draws)
        if (diagnostic) {
            hist(null, xlim = range(null, row$observed) + c(-0.5, 0.5),
                 xlab = paste(pair[1], pair[2], "edges"), main = paste(g[1, groups], collapse = " / "))
            abline(v = row$observed, col = "red", lwd = 2)
        }
        row
    }
    indices <- split(seq_len(nrow(d)), factor(id, levels = unique(id)))
    result <- do.call(rbind, lapply(unname(indices), analyze))
    rownames(result) <- NULL
    if (!is.null(out)) write.table(result, out, sep = "\t", quote = FALSE, na = "",
                                   row.names = FALSE, fileEncoding = "UTF-8")
    result
}

# One section, one continuous feature. Coordinates and radius must use the same units.
moran_section <- function(points, radius, permutations = 999L, seed = 42L) {
    fields <- c("donor", "section", "cell_id", "x", "y", "value")
    d <- as.data.frame(points)[fields]
    if (!nrow(d) || anyNA(d) || anyDuplicated(d$cell_id) || nrow(unique(d[c("donor","section")])) != 1)
        stop("Supply complete data with unique IDs for one donor and one section")
    xy <- as.matrix(d[c("x","y")])
    if (any(!is.finite(xy)) || any(!is.finite(d$value)) ||
        !is.finite(radius) || radius <= 0 || permutations < 1)
        stop("Need finite data, a positive radius and permutations")
    graph <- spdep::dnearneigh(xy, 0, radius, longlat = FALSE)
    degree <- spdep::card(graph)
    keep <- degree > 0
    n <- sum(keep)
    if (n < 3 || all(degree[keep] == n - 1))
        stop("Radius gives too few connected points or a complete graph")
    if (!all(keep)) graph <- subset(graph, keep)
    w <- spdep::nb2listw(graph, style = "W")
    z <- d$value[keep]
    if (stats::sd(z) == 0) stop("No variation on the connected points")
    z <- z - mean(z)
    ss <- sum(z^2)
    # With row-standardized weights and no isolates, n / sum(W) is one.
    statistic <- function(v) sum(v * spdep::lag.listw(w, v)) / ss
    stat <- statistic(z)
    set.seed(seed)
    ge <- sum(replicate(permutations, statistic(sample(z)) >= stat))
    data.frame(n = n, isolated = sum(!keep), edges = sum(degree)/2,
               components = spdep::n.comp.nb(graph)$nc, moran_i = stat,
               p_upper = (1+ge)/(1+permutations), radius, permutations, seed)
}
