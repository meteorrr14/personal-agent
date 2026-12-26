# One local GMT forms one family. Use the same three files as science.py enrich.
local_enrichment <- function(hits, background, gmt, species, limit = 10L) {
    if (!species %in% c("human", "mouse")) stop("Specify human or mouse")
    if (!is.finite(limit) || limit < 1 || limit != floor(limit)) stop("Use a positive integer limit")
    read_lines <- function(path) {
        lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
        if (length(lines)) lines[1] <- sub("^\ufeff", "", lines[1])
        lines
    }
    read_ids <- function(path) {
        ids <- unique(trimws(read_lines(path)))
        ids <- ids[nzchar(ids)]
        if (!length(ids) || any(!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", ids)))
            stop("Use one gene ID per line, without a header")
        ids
    }
    hits <- read_ids(hits)
    bg <- read_ids(background)
    if (length(hits) >= length(bg) || !all(hits %in% bg))
        stop("Hits must be a nonempty proper subset of the background")

    lines <- read_lines(gmt)
    rows <- strsplit(lines[nzchar(trimws(lines)) & !startsWith(lines, "#")], "\t", fixed = TRUE)
    if (any(lengths(rows) < 3L)) stop("GMT needs a name, description and genes")
    term <- vapply(rows, `[[`, "", 1L)
    if (any(!nzchar(trimws(term))) || anyDuplicated(term)) stop("Use unique, nonempty GMT names")
    sets <- lapply(rows, function(row) {
        genes <- row[-c(1, 2)]
        if (!any(nzchar(genes))) stop("GMT gene columns are empty")
        intersect(genes, bg)
    })
    keep <- lengths(sets) > 0L
    if (!any(keep)) stop("No GMT genes in background")
    sets <- sets[keep]
    covered <- unique(unlist(sets, use.names = FALSE))
    overlap <- lapply(sets, function(s) sort(intersect(hits, s), method = "radix"))
    k <- lengths(overlap)
    m <- lengths(sets)
    p <- stats::phyper(k - 1L, m, length(bg) - m, length(hits), lower.tail = FALSE)
    tab <- data.frame(term = term[keep], members = m, hits = k,
                      genes = vapply(overlap, paste, "", collapse = ","),
                      p = p, p_bh = stats::p.adjust(p, "BH"))
    tab <- tab[order(p), ]
    list(species_declared = species, gmt = basename(gmt), background = length(bg),
         hits = length(hits), annotated_background = length(covered),
         annotated_hits = length(intersect(hits, covered)), tests = nrow(tab),
         terms = head(tab[tab$hits > 0L, ], limit), all_terms = tab)
}
