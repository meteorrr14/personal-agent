# One row per cell of the comparable parent population, including unknown labels.
# Source in R. Omit target to return all observed types for every observed unit.
cell_composition <- function(cells, by, label, target = NULL) {
    cols <- c("cell_id", by, label)
    if (!length(by) || length(label) != 1L || anyDuplicated(cols) ||
        any(by %in% c("target", "n_target", "n_parent", "fraction")))
        stop("Use distinct group and label columns, separate from cell_id and result fields")
    if (!nrow(cells) || anyDuplicated(names(cells)[names(cells) %in% cols]) ||
        !all(cols %in% names(cells))) stop("Missing cells or ambiguous column names")
    d <- as.data.frame(cells)[cols]
    d[] <- lapply(d, as.character)
    if (anyNA(d) || any(vapply(d, function(x) any(!nzchar(trimws(x))), logical(1))))
        stop("Missing cell ID, group or type. Explicitly label unassigned cells")
    if (anyDuplicated(d$cell_id)) stop("Duplicate cell ID. Check capture and barcode")

    # Construct IDs from column indices to preserve actual combinations and order.
    key <- do.call(paste, unname(lapply(d[by], function(x) match(x, unique(x)))))
    unit <- match(key, unique(key))
    groups <- d[!duplicated(unit), by, drop = FALSE]
    types <- unique(d[[label]])
    if (!is.null(target)) {
        if (length(target) != 1L || !target %in% types)
            stop("Target not found. Check label and input population")
        types <- as.character(target)
    }
    # tabulate skips non-target cells (NA indices) only in the numerator.
    k <- length(types)
    counts <- tabulate((unit - 1L) * k + match(d[[label]], types), nbins = nrow(groups) * k)
    totals <- rep(tabulate(unit), each = k)
    data.frame(groups[rep(seq_len(nrow(groups)), each = k), , drop = FALSE],
               target = rep(types, nrow(groups)), n_target = counts, n_parent = totals,
               fraction = counts / totals, row.names = NULL, check.names = FALSE)
}
