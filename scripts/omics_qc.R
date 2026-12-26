# Source this file in R. All matrices are genes x cells, no automatic filtering.
qc_metrics <- function(counts, capture, symbols = rownames(counts)) {
    stopifnot(length(capture) == ncol(counts), length(symbols) == nrow(counts),
              !is.null(colnames(counts)), !is.null(rownames(counts)),
              !anyDuplicated(rownames(counts)))
    v <- if (inherits(counts, "sparseMatrix")) counts@x else counts
    if (any(!is.finite(v)) || any(v < 0) || any(v != floor(v)))
        stop("Use non-negative integer counts")
    mt <- !is.na(symbols) & grepl("^MT-", symbols, ignore.case = TRUE)
    q <- scuttle::perCellQCMetrics(counts, subsets = list(mt = mt))
    pct <- if (any(mt)) q$subsets_mt_percent else rep(NA_real_, ncol(counts))
    pct[q$sum == 0] <- NA_real_
    # Some Bioconductor conversions repair duplicate row names across captures.
    data.frame(unit = as.character(capture), cell_id = colnames(counts),
               n_counts = q$sum, n_genes = q$detected, pct_mt = pct, row.names = NULL)
}

read_qc <- function(path) {
    read.delim(path, colClasses = "character", check.names = FALSE,
               na.strings = c("", "NA"), encoding = "UTF-8")
}

qc_report <- function(cells, outdir) {
    if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
        old <- Sys.getlocale("LC_CTYPE")
        Sys.setlocale("LC_CTYPE", ".UTF-8")
        on.exit(Sys.setlocale("LC_CTYPE", old))
    }
    metrics <- c("n_counts", "n_genes", "pct_mt")
    keys <- cells[c("unit", "cell_id")]
    if (!nrow(keys) || anyNA(keys) || any(keys == "") || anyDuplicated(keys))
        stop("Need unique non-empty (unit, cell_id) pairs")
    for (k in metrics) {
        value <- as.numeric(cells[[k]])
        if (any(!is.na(cells[[k]]) & !is.finite(value))) stop("Invalid ", k)
        cells[[k]] <- value
    }
    n <- cells$n_counts
    g <- cells$n_genes
    if (anyNA(n) || anyNA(g) || any(n < g | g < 0 | n != floor(n) | g != floor(g)))
        stop("Invalid counts or detected genes")
    if (any(cells$pct_mt < 0 | cells$pct_mt > 100, na.rm = TRUE))
        stop("pct_mt must be a percentage in [0,100]")
    cells$pct_mt[n == 0] <- NA_real_
    flags <- c("true" = TRUE, "1" = TRUE, "false" = FALSE, "0" = FALSE)
    for (k in intersect(c("keep", "flag", "droplet_pass"), names(cells))) {
        raw <- tolower(trimws(as.character(cells[[k]])))
        if (any(!is.na(raw) & !raw %in% c(names(flags), "", "na"))) stop("Invalid ", k)
        cells[[k]] <- unname(flags[raw])
    }
    tally <- function(x) if (all(is.na(x))) NA_integer_ else sum(x, na.rm = TRUE)
    by_unit <- function(d) {
        out <- data.frame(unit = d$unit[1], cells = nrow(d), mt_measured = sum(!is.na(d$pct_mt)))
        for (k in metrics) {
            vals <- quantile(d[[k]], c(.1, .5, .9), na.rm = TRUE, names = FALSE)
            out[paste0(k, c("_p10", "_median", "_p90"))] <- as.list(vals)
        }
        if ("keep" %in% names(d)) {
            out$decided <- sum(!is.na(d$keep))
            out$kept <- tally(d$keep)
            out$excluded <- tally(!d$keep)
            out$undecided <- nrow(d) - out$decided
        }
        if ("flag" %in% names(d)) {
            flagged <- d$flag
            if ("keep" %in% names(d)) {
                flagged <- flagged[d$keep %in% TRUE]
                out$flagged_kept <- tally(flagged)
            } else out$flagged <- tally(flagged)
            out$flag_assessed <- sum(!is.na(flagged))
        }
        if ("droplet_pass" %in% names(d)) {
            out$droplet_assessed <- sum(!is.na(d$droplet_pass))
            out$droplet_failed <- tally(!d$droplet_pass)
        }
        out
    }
    units <- factor(cells$unit, levels = unique(cells$unit))
    groups <- do.call(rbind, lapply(split(cells, units), by_unit))
    if (!dir.create(outdir, recursive = TRUE, showWarnings = FALSE)) stop("Choose a new output directory")
    save_tsv <- function(x, filename) {
        write.table(x, file.path(outdir, filename), sep = "\t", row.names = FALSE,
                    quote = FALSE, na = "NA", fileEncoding = "UTF-8")
    }
    save_tsv(cells, "cells.tsv")
    save_tsv(groups, "groups.tsv")
    grDevices::cairo_pdf(file.path(outdir, "qc.pdf"), width = 10, height = 6)
    on.exit(dev.off(), add = TRUE, after = FALSE)
    for (idx in split(seq_len(nrow(groups)), ceiling(seq_len(nrow(groups))/18))) {
        par(mfrow = c(1, 3), mar = c(3, 7, 3, 1))
        for (k in metrics) {
            q <- groups[idx, paste0(k, c("_p10", "_median", "_p90"))]
            y <- rev(seq_along(idx))
            plot(q[[2]], y, xlim = c(0, max(1, q[[3]], na.rm = TRUE)), ylim = c(.5, length(y)+.5),
                 yaxt = "n", ylab = "", xlab = "", main = k, type = "n")
            axis(2, at = y, labels = groups$unit[idx], las = 1, cex.axis = .72)
            segments(q[[1]], y, q[[3]], y, col = "#58a6ae", lwd = 2)
            points(q[[2]], y, pch = 19, col = "#195c74")
            missing <- is.na(q[[2]])
            if (any(missing)) text(0, y[missing], "NA", pos = 4)
        }
    }
    invisible(groups)
}
