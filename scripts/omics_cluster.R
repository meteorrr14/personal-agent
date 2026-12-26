# Seurat v5. Counts are genes x retained cells. No filtering or integration.
cluster_cells <- function(counts, meta, n_features = 2000L, n_pcs = 20L,
                          k = 15L, resolutions = 0.6, seed = 0L, umap = TRUE) {
    cells <- colnames(counts)
    for (ids in list(cells, rownames(counts), rownames(meta))) {
        if (is.null(ids) || anyNA(ids) || any(ids == "") || anyDuplicated(ids))
            stop("Use unique cell and feature IDs")
    }
    if (!setequal(cells, rownames(meta))) stop("Metadata does not match cell IDs")
    values <- if (inherits(counts, "sparseMatrix")) counts@x else counts
    if (any(!is.finite(values)) || any(values < 0 | values != floor(values)))
        stop("Expected raw non-negative integer counts")
    if (any(Matrix::colSums(counts) == 0)) stop("Zero-count cells need review before clustering")
    labels <- paste0("cluster_", resolutions)
    if (!length(resolutions) || any(!is.finite(resolutions) | resolutions <= 0) || anyDuplicated(labels))
        stop("Use distinct positive resolutions")
    if (any(labels %in% names(meta))) stop("Rename existing cluster columns before refitting")
    if (k < 2 || k >= length(cells) || n_pcs < 1 || n_pcs >= min(dim(counts), n_features))
        stop("Reduce k or n_pcs for this data set")

    r <- Seurat::CreateSeuratObject(counts = counts, meta.data = as.data.frame(meta)[cells, , drop = FALSE])
    if (!identical(rownames(r), rownames(counts)))
        stop("Seurat changed feature IDs. Supply unique Seurat-compatible IDs with a mapping first")
    r <- Seurat::NormalizeData(r, scale.factor = 1e4, verbose = FALSE)
    r <- Seurat::FindVariableFeatures(r, selection.method = "vst", nfeatures = n_features, verbose = FALSE)
    r <- Seurat::ScaleData(r, verbose = FALSE)
    r <- Seurat::RunPCA(r, npcs = n_pcs, seed.use = seed, verbose = FALSE)
    if (ncol(Seurat::Embeddings(r, "pca")) < n_pcs) stop("Too few variable genes for n_pcs")
    r <- Seurat::FindNeighbors(r, dims = seq_len(n_pcs), k.param = k, verbose = FALSE)
    # Use the graph method so existing identities and seurat_clusters are not overwritten.
    for (i in seq_along(resolutions)) {
        part <- Seurat::FindClusters(r[["RNA_snn"]], resolution = resolutions[i],
                                     algorithm = 1, random.seed = seed, verbose = FALSE)
        r[[labels[i]]] <- as.character(part[cells, 1])
    }
    if (umap)
        r <- Seurat::RunUMAP(r, dims = seq_len(n_pcs), n.neighbors = k, seed.use = seed, verbose = FALSE)
    r
}
