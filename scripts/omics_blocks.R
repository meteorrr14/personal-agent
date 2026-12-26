# Source scripts/model_eval.R first. Only the training portion of each fold is scaled and fitted.
block_predictions <- function(x, y, samples, folds, ncomp = 2L) {
    f <- donor_folds(samples, folds)
    x <- as.matrix(x)
    y <- as.matrix(y)
    for (block in list(x, y)) {
        if (anyDuplicated(rownames(block)) || !setequal(rownames(block), f$sample_id) ||
            is.null(colnames(block)) || anyDuplicated(colnames(block)) || any(!is.finite(block)))
            stop("Use complete blocks, unique features and the exact same sample IDs")
    }
    x <- x[as.character(f$sample_id), , drop = FALSE]
    y <- y[as.character(f$sample_id), , drop = FALSE]
    rows <- lapply(sort(unique(f$fold)), function(id) {
        held <- f$fold == id
        tx <- x[!held, , drop = FALSE]
        ty <- y[!held, , drop = FALSE]
        keep <- apply(tx, 2, stats::sd) > 0
        if (any(apply(ty, 2, stats::sd) == 0) || ncomp < 1 || ncomp > min(sum(keep), nrow(tx)-1))
            stop("Check training-fold target variation and requested component count")
        fit <- mixOmics::pls(tx[, keep, drop = FALSE], ty, ncomp = ncomp,
                            scale = TRUE, mode = "regression")
        pred <- predict(fit, newdata = x[held, keep, drop = FALSE])$predict
        do.call(rbind, lapply(seq_len(ncol(y)), function(j) {
            data.frame(f[held, ], target = colnames(y)[j], observed = y[held, j],
                       predicted = pred[, j, ncomp], baseline = mean(ty[, j]), row.names = NULL)
        }))
    })
    do.call(rbind, rows)
}

block_errors <- function(rows) {
    sse <- data.frame(rmse = (rows$predicted - rows$observed)^2,
                      baseline_rmse = (rows$baseline - rows$observed)^2)
    aggregate(sse, list(target = rows$target), function(z) sqrt(mean(z)))
}
