# Sample/contrast rows, measured genes in columns. Positive and negative edges retain their sign.
signed_activity <- function(x, net, min_targets = 5L) {
    x <- as.matrix(x)
    if (is.null(rownames(x)) || is.null(colnames(x)) || anyDuplicated(rownames(x)) ||
        anyDuplicated(colnames(x)) || ncol(x) < 3 || any(!is.finite(x)) ||
        any(apply(x, 1, stats::sd) == 0))
        stop("Expected distinct IDs and complete, variable gene profiles")
    net <- as.data.frame(net)[c("source", "target", "weight")]
    if (anyNA(net) || anyDuplicated(net[c("source", "target")]) ||
        any(!is.finite(net$weight) | net$weight == 0))
        stop("Resolve duplicate edges and missing or zero weights first")
    edge <- split(net, as.character(net$source))
    coverage <- data.frame(targets = vapply(edge, nrow, integer(1)),
        measured = vapply(edge, function(z) sum(z$target %in% colnames(x)), integer(1)))
    ids <- rownames(coverage)[coverage$measured >= min_targets]
    scores <- matrix(NA_real_, nrow(x), length(ids), dimnames = list(rownames(x), ids))
    for (id in ids) {
        e <- edge[[id]]
        w <- e$weight[match(colnames(x), e$target)]
        w[is.na(w)] <- 0
        if (stats::sd(w) == 0) stop("Constant network weights")
        scores[, id] <- apply(x, 1, function(y) summary(stats::lm(y ~ w))$coefficients[2, 3])
    }
    if (any(!is.finite(scores))) stop("Inspect constant weights or perfect fits")
    list(scores = scores, coverage = coverage)
}

# One result table per completed sample. Keep missing groups and filtered pairs distinct.
interaction_support <- function(cells, tables, source, target, ligand, receptor, score, min_cells) {
    if (anyNA(cells[c("sample", "cell_type")]) || min_cells < 1)
        stop("Need complete labels and a positive cell minimum")
    do.call(rbind, lapply(unique(as.character(cells$sample)), function(id) {
        types <- cells$cell_type[cells$sample == id]
        ns <- sum(types == source)
        nt <- sum(types == target)
        value <- NA_real_
        if (min(ns, nt) < min_cells) {
            status <- "too_few_cells"
        } else if (!id %in% names(tables)) {
            status <- "no_result"
        } else {
            tab <- as.data.frame(tables[[id]])
            if (!all(c("source","target","ligand_complex","receptor_complex",score) %in% names(tab)))
                stop("Check column names and selected metric")
            i <- which(tab$source == source & tab$target == target &
                       tab$ligand_complex == ligand & tab$receptor_complex == receptor)
            if (length(i) > 1) stop("Choose one resource and one method per table")
            status <- "not_returned"
            if (length(i)) {
                value <- tab[[score]][i]
                status <- if (is.finite(value)) "returned" else "unscored"
            }
        }
        data.frame(sample = id, n_source = ns, n_target = nt, status = status,
                   source = source, target = target, ligand_complex = ligand,
                   receptor_complex = receptor, metric = score, value = value)
    }))
}
