# Sum genes x cells into genes x samples. Keep only observed groups.
pseudobulk_counts <- function(counts, meta, outdir, by = c("donor", "cell_type"), min_cells = 1L) {
    if (length(min_cells) != 1L || !is.finite(min_cells) || min_cells < 1 || min_cells != floor(min_cells))
        stop("min_cells must be a positive integer")
    if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
        old <- Sys.getlocale("LC_CTYPE")
        Sys.setlocale("LC_CTYPE", ".UTF-8")
        on.exit(Sys.setlocale("LC_CTYPE", old))
    }
    paths <- file.path(outdir, c("counts.csv", "samples.csv"))
    if (any(file.exists(paths))) stop("Choose a fresh output directory")
    cells <- colnames(counts)
    genes <- rownames(counts)
    for (key in list(cells, genes, rownames(meta))) {
        if (!length(key) || anyNA(key) || any(key == "") || anyDuplicated(key))
            stop("Gene and cell IDs must be present and unique")
    }
    if (!setequal(cells, rownames(meta))) stop("Cell IDs differ between counts and metadata")
    if (!all(c("donor", "cell_type") %in% by) || anyDuplicated(by) ||
        any(by %in% c("pseudobulk_id", "n_cells")))
        stop("Group by donor and cell_type, with optional additional strata")
    cols <- unique(c(by, "condition"))
    if (!all(cols %in% colnames(meta))) stop("Missing group or condition column")
    m <- as.data.frame(meta)[cells, cols, drop = FALSE]
    if (anyNA(m) || any(m == "")) stop("Missing group or condition value")
    values <- if (inherits(counts, "sparseMatrix")) counts@x else counts
    if (!is.numeric(values) || any(!is.finite(values)) ||
        any(values < 0) || any(values != floor(values)))
        stop("Use raw non-negative integer counts")

    # Encode each column first so delimiters in labels cannot merge groups.
    keys <- do.call(paste, unname(lapply(m[by], function(z) match(z, unique(z)))))
    id <- match(keys, unique(keys))
    groups <- m[!duplicated(id), , drop = FALSE]
    if (any(m$condition != groups$condition[id]))
        stop("Conditions vary within group. Include condition in by for repeated donors")
    ids <- sprintf("pb%06d", seq_len(nrow(groups)) - 1L)
    design <- Matrix::sparseMatrix(i = seq_along(id), j = id, x = 1,
                                   dimnames = list(cells, ids))
    n <- tabulate(id)
    keep <- n >= min_cells
    if (!any(keep)) stop("No group reaches min_cells")
    totals <- as.matrix(counts %*% design[, keep, drop = FALSE])
    samples <- data.frame(pseudobulk_id = ids[keep], groups[keep, , drop = FALSE],
                          n_cells = n[keep], row.names = NULL)

    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    write.csv(data.frame(gene_id = genes, totals), paths[1], row.names = FALSE,
              fileEncoding = "UTF-8")
    write.csv(samples, paths[2], row.names = FALSE, fileEncoding = "UTF-8")
    invisible(samples)
}
