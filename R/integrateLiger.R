# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# rliger groups the cells by batch, renames them and resets the session's random numbers. Here the cells carry their
# position as a name, so that they can go back in order, and the random numbers continue as if nothing had happened.
.liger <- function(counts, batch, components, lambda, seed, align) {
    .need("rliger")
    ids <- colnames(counts)
    parts <- split(seq_along(batch), batch)
    names(parts) <- paste0("b", seq_along(parts))
    dimnames(counts) <- list(paste0("f", seq_len(nrow(counts))), paste0("b", as.integer(batch), "_", seq_along(batch)))
    counts <- methods::as(methods::as(counts, "CsparseMatrix"), "dMatrix")
    l <- .keepRandom(suppressMessages({
        l <- rliger::createLiger(lapply(parts, function(i) counts[, i, drop = FALSE]), verbose = FALSE)
        if (ncol(l) < ncol(counts)) stop("Some cells have no counts; remove them first.", call. = FALSE)
        l <- rliger::selectGenes(rliger::normalize(l, verbose = FALSE), verbose = FALSE)
        genes <- length(rliger::varFeatures(l))
        if (!genes) stop("'liger' found no gene that varies more than chance between cells.", call. = FALSE)
        l <- rliger::runIntegration(rliger::scaleNotCenter(l, verbose = FALSE), lambda = lambda, seed = seed,
            k = min(components, genes, lengths(parts)), verbose = FALSE)
        rliger::alignFactors(l, method = align)
    }))
    out <- rliger::getMatrix(l, "H.norm")[colnames(counts), , drop = FALSE]
    before <- t(do.call(cbind, unname(rliger::getMatrix(l, "H"))))[colnames(counts), , drop = FALSE]
    if (align == "quantileNorm") .ligerWarn(out, before, parts, sQuote(levels(batch), FALSE))
    rownames(out) <- ids
    out
}

# Quantile alignment moves each batch towards the largest one. The 20 nearest cells vote on the group of a cell, which
# blends rare cell types, and groups of fewer than 20 cells stay as they were. rliger reports neither.
.ligerWarn <- function(aligned, before, parts, batches) {
    size <- lengths(parts)
    if (any(size < 200L)) warning("Fewer than 200 cells in batch ", toString(batches[size < 200L]), ". LIGER may mix up ",
        "cell types there, because it needs about 20 cells of each type in every batch. align = \"centroidAlign\" is ",
        "safer.", call. = FALSE)
    same <- vapply(parts, function(i) all(aligned[i, ] == before[i, ]), NA)
    same[which.max(size)] <- FALSE
    if (any(same)) warning("LIGER could not align batch ", toString(batches[same]), " with the largest one: no group of ",
        "similar cells has 20 cells in both. Use fewer 'components', or align = \"centroidAlign\".", call. = FALSE)
}

.integrations$liger <- .method("Integrative nonnegative matrix factorisation of raw counts (LIGER, rliger)",
    function(s, lambda = 5, seed = 1L, align = c("quantileNorm", "centroidAlign")) {
        align <- match.arg(align)
        m <- if (s$se) SummarizedExperiment::assay(s$x, 1L) else s$x
        if (is.data.frame(m)) m <- as.matrix(m)
        if (!isFALSE(any(m < 0) || any(m %% 1 != 0))) stop("'liger' needs raw counts, with genes in rows and cells ",
            "in columns. prepareOmics() returns log-normalised values; pass the counts you gave to it.")
        if (ncol(m) != length(s$batch)) stop("'x' needs one column per cell.")
        # The alignment looks for 20 neighbours inside each batch, and a batch with a single cell crashes R.
        if (min(table(s$batch)) < 20L) stop("'liger' needs at least 20 cells in every batch.")
        .liger(m, s$batch, s$components, lambda, seed, align)
    })
