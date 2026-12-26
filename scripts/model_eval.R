# One complete round of donor-held-out test folds. Incoming tables use the
# original sample IDs, and one nonnegative fold number per held-out sample.
donor_folds <- function(samples, folds = NULL, n_splits = 3L) {
    keys <- c("sample_id", "donor")
    d <- as.data.frame(samples)[keys]
    for (frame in list(d, folds)) {
        if (is.null(frame)) next
        if (!all(keys %in% names(frame))) stop("Need sample_id and donor")
        for (key in keys) {
            ids <- toupper(as.character(frame[[key]]))
            if (any(ids != trimws(ids), na.rm = TRUE)) stop("Remove surrounding whitespace in ", key)
            if (anyNA(ids) || any(ids %in% c("", "NA", "NAN", "N/A"))) stop("Missing ", key)
        }
        if (anyDuplicated(frame$sample_id)) stop("Duplicate sample_id")
    }
    if (is.null(folds)) {
        if (n_splits < 2 || n_splits > length(unique(d$donor))) stop("Invalid number of donor folds")
        cv <- rsample::group_vfold_cv(d, group = donor, v = n_splits)
        d$fold <- NA_integer_
        for (i in seq_along(cv$splits)) {
            test <- rsample::assessment(cv$splits[[i]])
            d$fold[match(test$sample_id, d$sample_id)] <- i - 1L
        }
    } else {
        if (!setequal(d$sample_id, folds$sample_id)) stop("Sample IDs differ from the fold table")
        f <- as.data.frame(folds)[match(d$sample_id, folds$sample_id), , drop = FALSE]
        if (any(as.character(f$donor) != as.character(d$donor))) stop("Donor assignments differ")
        if (!"fold" %in% names(f) || any(!grepl("^[0-9]+$", f$fold)))
            stop("Use non-negative integer fold IDs; -1 is not a test fold")
        d$fold <- as.integer(as.character(f$fold))
    }
    if (anyNA(d$fold) || length(unique(d$fold)) < 2 || anyDuplicated(unique(d[c("donor", "fold")])$donor))
        stop("Need at least two folds, with each donor in only one fold")
    d
}

# Use named numeric vectors for a single scope and seed. Higher scores win.
compare_topk <- function(baseline, trial, positives, k) {
    if (length(k) != 1L || !is.finite(k) || k != floor(k) || k < 1 || k > length(baseline))
        stop("k must be an integer within the candidate pool")
    truth <- unique(as.character(positives))
    for (ids in list(names(baseline), names(trial), truth)) {
        if (!length(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
            stop("Use nonempty, unique candidate IDs and a nonempty reference set")
    }
    if (!setequal(names(baseline), names(trial)))
        stop("Candidate pools differ; do not silently intersect them")
    evaluate <- function(scores) {
        if (!is.numeric(scores) || any(!is.finite(scores))) stop("All candidate scores must be finite numbers")
        cutoff <- sort(scores, decreasing = TRUE)[[k]]
        hits <- names(scores) %in% truth
        above <- scores > cutoff
        tied <- scores == cutoff
        slots <- k - sum(above)
        fixed <- sum(above & hits)
        low <- fixed + max(0, slots - sum(tied & !hits))
        high <- fixed + min(slots, sum(tied & hits))
        data.frame(pool = length(scores), known = length(truth), covered = sum(hits), k = k,
                   at_cutoff = sum(tied), slots = slots, hits_min = low, hits_max = high,
                   recall_min = low / length(truth), recall_max = high / length(truth))
    }
    rbind(baseline = evaluate(baseline), trial = evaluate(trial))
}
