source("scripts/omics_cluster.R")
set.seed(7)
x <- matrix(rpois(80 * 160, 2), nrow = 160,
            dimnames = list(paste0("g", 1:160), paste0("c", 1:80)))
x <- Matrix::Matrix(x, sparse = TRUE)
meta <- data.frame(batch = rep(c("one", "two"), 40),
                   seurat_clusters = rep("original", 80), row.names = colnames(x))
r <- cluster_cells(x, meta[80:1, ], n_features = 80, n_pcs = 8, k = 8,
                   resolutions = c(.4, 1), umap = FALSE)
stopifnot(identical(colnames(r), colnames(x)), identical(rownames(r), rownames(x)),
          identical(unname(r$batch), meta$batch), all(r$seurat_clusters == "original"),
          Matrix::nnzero(SeuratObject::LayerData(r, layer = "counts") - x) == 0,
          ncol(Seurat::Embeddings(r, "pca")) == 8, nrow(r[["RNA_snn"]]) == ncol(x),
          !anyNA(r[[]][c("cluster_0.4", "cluster_1")]))
stopifnot(inherits(try(cluster_cells(x, meta[-1, ]), silent = TRUE), "try-error"),
          inherits(try(cluster_cells(log1p(x), meta), silent = TRUE), "try-error"))
cat("R clustering and cell alignment passed.\n")
