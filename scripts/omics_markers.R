# Raw counts are genes x cells. Only the requested marker panel becomes dense.
marker_detection <- function(counts, meta, unit, cluster, positive = character(),
                             competing = character(), pair = NULL, dot_values = FALSE) {
    for (ids in list(rownames(counts), colnames(counts), rownames(meta))) {
        if (!length(ids) || anyNA(ids) || any(ids == "") || anyDuplicated(ids))
            stop("Gene and cell IDs must be present and unique")
    }
    if (!setequal(colnames(counts), rownames(meta))) stop("Cell IDs do not match")
    if (unit == cluster || !all(c(unit, cluster) %in% colnames(meta)))
        stop("Choose distinct unit and cluster columns")
    labels <- as.data.frame(meta)[colnames(counts), c(unit, cluster), drop = FALSE]
    names(labels) <- c("unit", "cluster")
    if (anyNA(labels) || any(labels == "")) stop("Missing unit or cluster")
    keys <- paste(match(labels$unit, unique(labels$unit)),
                  match(labels$cluster, unique(labels$cluster)))
    group <- match(keys, unique(keys))
    groups <- labels[!duplicated(group), , drop = FALSE]
    n <- tabulate(group)

    genes <- c(positive, competing, pair)
    if (length(pair)) {
        if (length(pair) != 2L || length(genes) != 2L || dot_values)
            stop("Use pair alone with two distinct genes")
    } else if (!length(positive)) stop("Specify positive markers or a pair")
    if (anyNA(genes) || any(genes == "") || anyDuplicated(genes))
        stop("Markers must be unique and nonempty")
    present <- intersect(genes, rownames(counts))
    panel <- as.matrix(counts[present, , drop = FALSE])
    x <- t(panel[match(genes, present), , drop = FALSE])
    observed <- x[!is.na(x)]
    if (any(!is.finite(observed)) || any(observed < 0) || any(observed != floor(observed)))
        stop("Use raw non-negative integer counts or NA")

    if (length(pair)) {
        ok <- complete.cases(x)
        state <- (x[ok, 1] > 0) + 2L * (x[ok, 2] > 0)
        joint <- matrix(tabulate(group[ok] + state * length(n), nbins = 4L * length(n)),
                        ncol = 4L)
        measured <- rowSums(joint)
        return(data.frame(groups, gene_a = pair[1], gene_b = pair[2],
                          cells = n, measured_both = measured, neither = joint[, 1],
                          a_only = joint[, 2], b_only = joint[, 3], both = joint[, 4],
                          fraction_both = ifelse(measured > 0, joint[, 4] / measured, NA_real_),
                          row.names = NULL))
    }

    # Match the Python order: unit/cluster by first appearance, then requested gene.
    totals <- function(m) rowsum(m, group, reorder = FALSE)
    sample_id <- match(groups$unit, unique(groups$unit))
    outside <- function(m) rowsum(m, sample_id, reorder = FALSE)[sample_id, , drop = FALSE] - m
    flatten <- function(m) as.vector(t(m))
    fraction <- function(hits, measured) {
        hits[measured == 0] <- NA_real_
        flatten(hits / measured)
    }
    seen <- totals(1L * !is.na(x))
    hits <- totals(1L * (!is.na(x) & x > 0))
    i <- rep(seq_along(n), each = length(genes))
    result <- data.frame(groups[i, ], gene = rep(genes, times = length(n)),
                         role = ifelse(genes %in% positive, "positive", "competing"),
                         cells_in = n[i], measured_in = flatten(seen),
                         fraction_in = fraction(hits, seen),
                         cells_out = outside(matrix(n))[i], measured_out = flatten(outside(seen)),
                         fraction_out = fraction(outside(hits), outside(seen)), row.names = NULL)
    if (dot_values) {
        values <- if (inherits(counts, "sparseMatrix")) counts@x else counts
        if (any(!is.finite(values)) || any(values < 0) || any(values != floor(values)))
            stop("Point colors require complete raw counts for the full library")
        lib <- Matrix::colSums(counts)
        if (any(lib == 0)) stop("Remove zero libraries before normalization")
        result$mean_log1p_10k <- flatten(totals(log1p(x * 1e4 / lib)) / n)
    }
    result
}

# Draw either language's summary on the current graphics device.
marker_dotplot <- function(dots) {
    if (!"mean_log1p_10k" %in% names(dots)) stop("Generate the table with dot_values = TRUE")
    genes <- unique(as.character(dots$gene))
    labels <- paste(dots$unit, dots$cluster, sep = " / ")
    rows <- rev(unique(labels))
    x <- match(dots$gene, genes)
    y <- match(labels, rows)
    z <- dots$mean_log1p_10k
    top <- max(0, z, na.rm = TRUE)
    pal <- hcl.colors(101, "viridis")
    size <- 2.3
    height <- max(strwidth(genes, units = "inches")) + .45
    width <- max(strwidth(rows, units = "inches", cex = .8)) + .45
    old <- par(mai = c(height, width, .2, 1.7))
    on.exit(par(old))
    plot.new()
    plot.window(c(0.5, length(genes) + 0.5), c(0.5, length(rows) + 0.5))
    axis(1, seq_along(genes), genes, tick = FALSE, las = 2)
    axis(2, seq_along(rows), rows, tick = FALSE, las = 1, cex.axis = 0.8)
    abline(h = seq_along(rows), col = "grey93")
    colors <- pal[1L + round(100 * z / max(top, .Machine$double.eps))]
    points(x, y, pch = 16, cex = size * sqrt(dots$fraction_in), col = colors)
    missing <- dots$measured_in == 0
    points(x[missing], y[missing], pch = 4, col = "grey50")
    legend("topright", inset = c(-1.6 / par("pin")[1], 0), xpd = NA, bty = "n", cex = 0.85,
           legend = c("Detected", "25%", "50%", "100%", "Unmeasured", "",
                      "Mean log1p", "per 10,000", format(signif(top * c(1,.5,0), 3))),
           pch = c(NA, 16, 16, 16, 4, NA, NA, NA, 16, 16, 16),
           pt.cex = size * c(1, sqrt(c(.25,.5,1)), .5, 1, 1, 1, 1, 1, 1),
           col = c(rep("grey40", 8), pal[c(101,51,1)]))
}
