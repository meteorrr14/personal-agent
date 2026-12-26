# Input is a Monocle 3 cell_data_set with a fitted UMAP principal graph.
# Reuse the same graph for sensitivity to different candidate root cells.
monocle_cells <- function(cds, root_id) {
    ids <- colnames(cds)
    if (anyDuplicated(ids) || !is.character(root_id) || length(root_id) != 1L ||
        is.na(root_id) || !root_id %in% ids)
        stop("Supply a unique cell ID from this object as root_id")
    ordered <- monocle3::order_cells(cds, root_cells = root_id)
    pt <- monocle3::pseudotime(ordered)[ids]
    if (!is.finite(pt[root_id])) stop("Root not reachable on the principal graph")
    pt[!is.finite(pt)] <- NA_real_
    data.frame(cell_id = ids, method = "Monocle3", root_id = root_id,
               partition = as.character(monocle3::partitions(ordered)[ids]),
               pseudotime = unname(pt), row.names = NULL)
}

# Rank only cells with a finite value in both tables, in the requested branch order.
compare_orders <- function(left, right, branch_ids) {
    if (!length(branch_ids) || anyNA(branch_ids) || anyDuplicated(branch_ids))
        stop("Choose one branch using unique non-missing cell IDs")
    out <- data.frame(cell_id = branch_ids)
    for (tag in c("left", "right")) {
        tab <- if (tag == "left") left else right
        if (!all(c("cell_id", "pseudotime") %in% names(tab)) || anyDuplicated(tab$cell_id))
            stop("Need unique cell IDs and pseudotime")
        i <- match(branch_ids, tab$cell_id)
        out[[tag]] <- tab$pseudotime[i]
        out[[paste0(tag, "_status")]] <- ifelse(is.na(i), "absent",
            ifelse(is.finite(out[[tag]]), "finite", "nonfinite"))
    }
    both <- is.finite(out$left) & is.finite(out$right)
    for (tag in c("left", "right")) {
        pct <- rep(NA_real_, nrow(out))
        pct[both] <- rank(out[[tag]][both], ties.method = "average") / sum(both)
        out[[paste0(tag, "_rank")]] <- pct
    }
    rho <- NA_real_
    if (length(unique(out$left[both])) > 1 && length(unique(out$right[both])) > 1)
        rho <- stats::cor(out$left_rank[both], out$right_rank[both])
    list(check = out, rho = rho)
}
