# Two independent groups or complete donor pairs. Same direction as omics_de.py.
read_contrast <- function(matrix_file, sample_file, reference, test, cell_type = NULL,
                          paired = FALSE) {
    read_table <- function(path) {
        d <- read.csv(path, colClasses = "character", check.names = FALSE,
                      na.strings = NULL, encoding = "UTF-8", row.names = NULL)
        if (any(!nzchar(trimws(d[[1]]))) || anyDuplicated(d[[1]]))
            stop("Sample and feature IDs must be nonempty and unique")
        d
    }
    meta <- read_table(sample_file)
    x <- read_table(matrix_file)
    if (!all(c("condition", "donor") %in% names(meta)[-1]))
        stop("Need a sample ID column followed by donor and condition columns")
    if (!identical(names(x)[-1], meta[[1]]))
        stop("Matrix and sample IDs must match in the same order")
    if (reference == test || !all(nzchar(trimws(c(reference, test)))))
        stop("Choose distinct reference and test conditions")
    if (!is.null(cell_type)) {
        if (!"cell_type" %in% names(meta)) stop("Missing cell_type column")
        meta <- meta[meta$cell_type == cell_type, , drop = FALSE]
    } else if ("cell_type" %in% names(meta) || names(meta)[1] == "pseudobulk_id") {
        stop("Select a single cell_type with --cell-type")
    }
    selected <- meta$condition %in% c(reference, test)
    if (any(!selected)) message(sum(!selected), " observations outside the two conditions excluded")
    meta <- meta[selected, , drop = FALSE]
    if (min(sum(meta$condition == reference), sum(meta$condition == test)) < 2)
        stop("Need at least two independent donors per group")
    if (any(toupper(trimws(meta$donor)) %in% c("", "NA", "N/A", "NAN")))
        stop("Missing donor ID")
    if (paired) {
        if (any(table(meta$donor, meta$condition) != 1L))
            stop("Paired analysis needs exactly one observation per donor per condition")
    } else if (anyDuplicated(meta$donor)) {
        stop("Found a repeated donor. Use --paired only for complete pairs")
    }
    meta$contrast_role <- ifelse(meta$condition == test, "test", "reference")
    mat <- as.matrix(x[meta[[1]]])
    rownames(mat) <- x[[1]]
    mat[mat %in% c("", "NA", "NaN")] <- NA_character_
    missing <- is.na(mat)
    storage.mode(mat) <- "double"
    if (any(is.na(mat) & !missing)) stop("Found nonnumeric measurements; resolve these before counting missing values")
    list(x = mat, meta = meta, feature_id = names(x)[1])
}

# For read_contrast output. Count observed log2 intensities before any imputation.
protein_coverage <- function(input, paired = FALSE) {
    x <- input$x
    meta <- input$meta
    if (!identical(colnames(x), meta[[1]]) || any(is.infinite(x)))
        stop("Align samples and resolve infinite intensities first")
    meta$missing_fraction <- colMeans(is.na(x))
    meta$median_log2 <- apply(x, 2, median, na.rm = TRUE)
    observed <- function(role) {
        i <- which(meta$contrast_role == role)
        i <- i[order(meta$donor[i])]
        v <- !is.na(x[, i, drop = FALSE])
        colnames(v) <- meta$donor[i]
        v
    }
    a <- observed("reference")
    b <- observed("test")
    coverage <- data.frame(reference_total = ncol(a), reference_observed = rowSums(a),
                           test_total = ncol(b), test_observed = rowSums(b), row.names = rownames(x))
    if (paired) {
        if (anyDuplicated(colnames(a)) || !identical(colnames(a), colnames(b)))
            stop("Expected one matched sample per donor and condition")
        coverage$complete_pairs <- rowSums(a & b)
    }
    list(samples = meta, coverage = coverage)
}

compare_groups <- function(assay, matrix_file, sample_file, reference, test, outdir,
                           cell_type = NULL, paired = FALSE) {
    # Rscript on Windows can start in C locale and rewrite UTF-8 IDs as <U+...>.
    if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
        old <- Sys.getlocale("LC_CTYPE")
        Sys.setlocale("LC_CTYPE", ".UTF-8")
        on.exit(Sys.setlocale("LC_CTYPE", old))
    }
    files <- file.path(outdir, c("results.csv", "samples.csv", "diagnostics.pdf"))
    if (any(file.exists(files))) stop("Choose a new output directory to keep existing results")
    input <- read_contrast(matrix_file, sample_file, reference, test, cell_type, paired)
    x <- input$x
    meta <- input$meta
    active <- as.numeric(meta$contrast_role == "test")
    design <- if (paired) model.matrix(~ factor(meta$donor) + active) else
        cbind(intercept = 1, active = active)
    rownames(design) <- colnames(x)
    meta$contrast_design <- if (paired) "paired" else "independent"
    meta$design_df_residual <- nrow(design) - ncol(design)
    if (assay == "counts") {
        if (any(!is.finite(x)) || any(x < 0 | x != floor(x)) || any(colSums(x) == 0))
            stop("Require nonnegative integer counts and nonempty libraries")
        y <- edgeR::DGEList(x)
        # Filter on the tested condition, not the nuisance donor indicators.
        keep <- edgeR::filterByExpr(y, group = meta$condition)
        if (sum(keep) < 2) stop("Too few genes after expression filtering")
        y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
        meta$library_size <- y$samples$lib.size
        meta$tmm_factor <- y$samples$norm.factors
        mds <- limma::plotMDS(y, plot = FALSE)
        meta$MDS1 <- mds$x
        meta$MDS2 <- mds$y
        fit <- edgeR::glmQLFit(edgeR::estimateDisp(y, design), design)
        qlf <- edgeR::glmQLFTest(fit, coef = ncol(design))
        results <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
    } else if (assay == "log2-protein") {
        if (any(!is.finite(x))) stop("Incomplete log2 intensities. Check missingness first")
        fit <- limma::eBayes(limma::lmFit(x, design))
        results <- limma::topTable(fit, coef = ncol(design), number = Inf, sort.by = "none")
        results$residual_sd <- fit$sigma
    } else stop("Choose counts or log2-protein")

    out <- data.frame(id = rownames(results), results, check.names = FALSE)
    names(out)[1] <- input$feature_id
    if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
    write.csv(out, files[1], row.names = FALSE, fileEncoding = "UTF-8")
    write.csv(meta, files[2], row.names = FALSE, fileEncoding = "UTF-8")

    grDevices::cairo_pdf(files[3], width = 11, height = 5)
    on.exit(dev.off(), add = TRUE, after = FALSE)
    par(mfrow = c(1, 2), oma = c(0, 0, 2, 0))
    colours <- c("#276a90", "#bb532c")[active + 1L]
    if (assay == "counts") {
        limma::plotMDS(mds, pch = 19, col = colours, main = "Sample MDS")
        if (paired) {
            for (idx in split(seq_along(active), meta$donor))
                lines(mds$x[idx], mds$y[idx], col = "#a6b1ba", lwd = 0.7)
            points(mds$x, mds$y, pch = 19, col = colours)
        }
        limma::plotMD(qlf, main = "Expression and effect", legend = FALSE)
        mtext("BH < 0.05: up (red), down (blue)", cex = 0.8)
    } else {
        idx <- if (paired) order(meta$donor, active) else seq_along(active)
        boxplot(x[, idx], names = meta$donor[idx], col = colours[idx], las = 2,
                ylab = "log2 intensity")
        limma::plotSA(fit)
    }
    mtext(paste(meta$contrast_design[1], "-", test, "(orange) vs", reference, "(blue)"), outer = TRUE)
    message(test, " vs ", reference, ": ", length(unique(meta$donor)), " donors, ",
            nrow(meta), " samples, design residual df = ", meta$design_df_residual[1], ", ",
            nrow(results), "/", nrow(x), " features")
}

main <- function(args) {
    usage <- paste("Rscript scripts/omics_de.R counts|log2-protein matrix.csv samples.csv",
                   "--reference A --test B --outdir DIR [--cell-type TYPE] [--paired]")
    if (identical(args, "--help")) return(cat(usage, "\n"))
    paired <- "--paired" %in% args
    args <- args[args != "--paired"]
    if (!length(args) %in% c(9, 11)) stop(usage)
    opts <- args[seq(4, length(args), 2)]
    required <- c("--reference", "--test", "--outdir")
    if (!all(required %in% opts) || anyDuplicated(opts) ||
        !all(opts %in% c(required, "--cell-type"))) stop(usage)
    vals <- setNames(as.list(args[seq(5, length(args), 2)]), opts)
    compare_groups(args[1], args[2], args[3], vals[["--reference"]], vals[["--test"]],
                   vals[["--outdir"]], vals[["--cell-type"]], paired)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
