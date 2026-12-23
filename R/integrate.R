# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

.signac <- function(counts, batch, components) {
    .need("Signac")
    .need("Seurat")
    # Seurat passes the data on through the future package, which stops at 500 MB unless told otherwise.
    old <- options(future.globals.maxSize = Inf)
    on.exit(options(old))
    ids <- colnames(counts)
    dimnames(counts) <- list(paste0("f", seq_len(nrow(counts))), paste0("c", seq_len(ncol(counts))))
    m <- methods::as(counts, "CsparseMatrix")
    b <- as.character(batch)
    npc <- min(components, nrow(m) - 1L, min(table(b)) - 1L)
    lsi <- function(i) {
        s <- Seurat::CreateSeuratObject(m[, i], assay = "peaks")
        s <- Signac::FindTopFeatures(Signac::RunTFIDF(s, verbose = FALSE), min.cutoff = "q0")
        Signac::RunSVD(s, n = npc, verbose = FALSE)
    }
    parts <- lapply(unique(b), function(l) lsi(which(b == l)))
    smallest <- min(table(b))
    # The first component follows sequencing depth, so the original workflow leaves it out.
    anchors <- Seurat::FindIntegrationAnchors(parts, anchor.features = rownames(m), reduction = "rlsi",
        dims = 2:npc, k.filter = min(200L, smallest), k.score = min(30L, smallest - 1L), verbose = FALSE)
    a <- methods::slot(anchors, "anchors")
    found <- min(vapply(split(a$cell2, paste(a$dataset1, a$dataset2)), function(v) length(unique(v)), 1L))
    if (found < 6L) stop("Too few matching cells between batches for 'signac'; use \"harmony\" instead.")
    out <- Seurat::IntegrateEmbeddings(anchors, reductions = lsi(seq_along(b))[["lsi"]], verbose = FALSE,
        new.reduction.name = "corrected", dims.to.integrate = seq_len(npc), k.weight = min(100L, found - 1L))
    out <- Seurat::Embeddings(out, "corrected")[colnames(m), 2:npc, drop = FALSE]
    rownames(out) <- ids
    out
}

.seurat <- function(x, batch, components, reduction) {
    .need("Seurat")
    # Seurat passes the data on through the future package, which stops at 500 MB unless told otherwise.
    old <- options(future.globals.maxSize = Inf)
    on.exit(options(old))
    m <- SummarizedExperiment::assay(x, 1L)
    ids <- colnames(m)
    # Seurat rejects underscores in feature names, which would otherwise be renamed with a warning.
    dimnames(m) <- list(paste0("f", seq_len(nrow(m))), paste0("c", seq_len(ncol(m))))
    m <- methods::as(m, "CsparseMatrix")
    npc <- min(components, dim(m) - 1L)
    s <- Seurat::CreateSeuratObject(m)
    s <- Seurat::SetAssayData(s, layer = "data", new.data = m)
    s[["RNA"]] <- split(s[["RNA"]], f = as.character(batch))
    Seurat::VariableFeatures(s) <- rownames(m)
    s <- Seurat::RunPCA(Seurat::ScaleData(s, verbose = FALSE), npcs = npc, verbose = FALSE, approx = npc < min(dim(m)) / 2)
    f <- if (reduction == "rpca") Seurat::RPCAIntegration else Seurat::CCAIntegration
    weight <- min(100L, min(table(batch)) - 1L)
    # Seurat needs more matching cells than 'k.weight', and says how many it found only when it stops.
    repeat {
        fit <- tryCatch(Seurat::IntegrateLayers(s, method = f, orig.reduction = "pca", new.reduction = "corrected",
            dims = seq_len(npc), k.weight = weight, verbose = FALSE), error = identity)
        if (!inherits(fit, "error")) break
        found <- suppressWarnings(as.integer(sub(".*k\\.weight to less than ([0-9]+).*", "\\1", conditionMessage(fit))))
        if (is.na(found) || found > weight) stop(conditionMessage(fit), call. = FALSE)
        if (found < 6L) stop("Too few matching cells between batches for 'seurat'; use \"harmony\" instead.", call. = FALSE)
        weight <- found - 1L
    }
    out <- Seurat::Embeddings(fit, "corrected")[colnames(m), , drop = FALSE]
    rownames(out) <- ids
    out
}

# Integration methods by name; see .corrections. 's' holds the input x, the batch factor, whether x is a
# SummarizedExperiment (se) and the number of components. Each returns cells by components.
.integrations <- list()

.integrations$harmony <- .method("Harmony on an embedding", function(s, theta = NULL) {
    .need("harmony")
    z <- if (s$se) S4Vectors::metadata(s$x)$embedding else s$x
    if (is.null(z)) stop("No embedding found; run prepareOmics() with \"scrna\" or \"scatac\" first.")
    if (nrow(z) != length(s$batch)) stop("'x' needs one row per cell.")
    harmony::RunHarmony(z, data.frame(batch = as.character(s$batch)), "batch", theta = theta, verbose = FALSE)
})

.integrations$mnn <- .method("Mutual nearest neighbours (batchelor fastMNN)", function(s) {
    .need("batchelor")
    .need("SingleCellExperiment")
    if (!s$se) stop("'mnn' needs the output of prepareOmics().")
    m <- SummarizedExperiment::assay(s$x, 1L)
    out <- batchelor::fastMNN(m, batch = s$batch, d = min(s$components, dim(m) - 1L))
    SingleCellExperiment::reducedDim(out, "corrected")
})

.integrations$seurat <- .method("Anchors between batches (Seurat RPCA or CCA)", function(s, reduction = c("rpca", "cca")) {
    if (!s$se) stop("'seurat' needs the output of prepareOmics().")
    .seurat(s$x, s$batch, s$components, match.arg(reduction))
})

.integrations$signac <- .method("Reciprocal LSI for raw scATAC peak counts (Signac)", function(s) {
    m <- if (s$se) SummarizedExperiment::assay(s$x, 1L) else s$x
    if (any(m < 0) || any(m != floor(m))) stop("'signac' needs raw peak counts, with cells in columns.")
    if (ncol(m) != length(s$batch)) stop("'x' needs one column per cell.")
    .signac(as.matrix(m), s$batch, s$components)
})

#' Integrate single cells across batches
#'
#' Returns a corrected embedding for clustering and visualisation, not corrected
#' expression. A warning is raised when batches still do not mix. That happens
#' when every cluster holds one batch only, and can mean a failed integration or
#' a real absence of shared cell types.
#'
#' @param x Output of [prepareOmics()] for `scrna` or `scatac`. For
#'   `method = "harmony"`, a cells-by-components matrix also works.
#' @param colData Cell metadata when `x` is a matrix.
#' @param method "harmony" (harmony package), "mnn" (`batchelor::fastMNN()`),
#'   "seurat" (`Seurat::IntegrateLayers()`), "signac" (reciprocal LSI for raw
#'   scATAC peak counts, with cells in columns) or "liger" (rliger, for raw
#'   counts with cells in columns).
#' @param batch Name of the batch column.
#' @param components Number of components for all methods but "harmony".
#' @param ... Settings of the method: `theta` (mixing strength) for "harmony",
#'   where NULL keeps its default, and `reduction` ("rpca" or "cca") for "seurat".
#'   "liger" takes `lambda` (higher values penalise what is specific to one batch
#'   more), `seed`, and `align`: "quantileNorm", the default of rliger, or
#'   "centroidAlign", which is safer when a batch has fewer than 200 cells.
#' @return A matrix with cells in rows and components in columns.
#' @examples
#' if (requireNamespace("harmony", quietly = TRUE)) {
#'     set.seed(1)
#'     z <- matrix(rnorm(600), 100, dimnames = list(paste0("c", 1:100), NULL))
#'     dim(integrateCells(z, data.frame(batch = rep(c("A", "B"), 50))))
#' }
#' @export
integrateCells <- function(x, colData = NULL, method = "harmony", batch = "batch", components = 30L, ...) {
    method <- match.arg(method, names(.integrations))
    se <- methods::is(x, "SummarizedExperiment")
    if (se) colData <- SummarizedExperiment::colData(x)
    b <- .columns(as.data.frame(colData, optional = TRUE), batch, character())$batch
    out <- .run(.integrations, method, list(x = x, se = se, batch = b, components = components), ...)
    if (nrow(out) >= 30L) {
        best <- 1 / sum((table(b) / length(b))^2)
        mixed <- stats::median(.lisi(out, b))
        if (mixed < 1 + 0.1 * (best - 1)) warning("Batches remain separated after ", method, " (median LISI ",
            round(mixed, 2), ", best possible ", round(best, 2), "). Check for shared cell types, or raise 'theta' ",
            "for Harmony.", call. = FALSE)
    }
    out
}
