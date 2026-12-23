# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Batches whose cells still have almost no neighbours from other batches. Large data are judged on part of the cells.
.apart <- function(y, batch) {
    i <- order(batch)[unique(round(seq(1, nrow(y), length.out = min(nrow(y), 1500L))))]
    b <- droplevels(batch[i])
    y <- .center(y[i, , drop = FALSE])
    y <- y[, order(-colSums(y^2))[seq_len(min(ncol(y), 1000L))], drop = FALSE]
    # Neighbourhoods of half the smallest batch; larger ones reach other batches even when nothing mixes.
    reach <- max(2, min(30, min(table(b)) / 6))
    mixed <- tapply(.lisi(.pca(y, 20L)$scores, b, reach), b, stats::median)
    names(mixed)[mixed < 1 + 0.1 * (1 / sum(prop.table(table(b))^2) - 1)]
}

# Cell types that could be taken for each other, because two batches each hold one that the other lacks.
.unshared <- function(types, batch) {
    have <- unclass(table(types, batch)) > 0
    lacks <- crossprod(have, !have) > 0
    p <- which(lacks & t(lacks), arr.ind = TRUE)
    rownames(have)[rowSums(have[, p[, 1L], drop = FALSE] & !have[, p[, 2L], drop = FALSE]) > 0]
}

.scmerge <- function(x, batch, controls, types, group, k, neighbors, seed) {
    # In small batches it asks for more components than there are, which does no harm.
    harmless <- "singular values|available rank|collapsing to unique"
    fit <- .keepRandom(withCallingHandlers(scMerge::scMerge2(x, as.character(batch), cellTypes = types,
        condition = group, ctl = controls, ruvK = k, k_celltype = neighbors, verbose = FALSE, seed = seed),
        warning = function(w) if (grepl(harmless, conditionMessage(w))) invokeRestart("muffleWarning")))
    # It returns cells of length one. The average length of the input cells brings back the scale of the input.
    list(y = t(as.matrix(fit$newY)) * mean(sqrt(colSums(x^2))), k = min(k, nrow(fit$fullalpha)))
}

.corrections$scmerge <- .method("Remove factors estimated from stable genes and matched cell groups (scMerge2)",
    function(s, controls = NULL, cellTypes = NULL, k = 20L, neighbors = 10L, seed = 1L) {
        .need("scMerge")
        if (all(s$x == floor(s$x))) stop("'scmerge' needs log-expression, not raw counts. Use prepareOmics() first.")
        if (any(colSums(s$x) == 0)) stop("Some cells have no expression; remove them first.")
        controls <- intersect(controls, rownames(s$x))
        if (!length(controls)) stop("'scmerge' needs 'controls': names of genes in the data whose expression is ",
            "stable. data(\"segList\", package = \"scMerge\") loads lists for human and mouse.")
        if (k < 1) stop("'k' must be at least 1.")
        if (length(controls) < 5 * k) stop("Only ", length(controls), " control genes are in the data, and 'scmerge' ",
            "needs five for each of its ", k, " factors, or cell types blend together. Keep more genes, for example ",
            "with prepareOmics(variableFeatures = Inf), or lower 'k'.")
        if (s$design$status == "confounded") stop("Batch and the protected covariates are fully confounded.")
        types <- if (!is.null(cellTypes)) as.character(.label(s$meta, cellTypes))
        if (anyNA(types)) stop("Column '", cellTypes, "' has missing values.")
        cov <- s$cov[setdiff(s$protected, cellTypes)]
        if (!all(vapply(cov, is.factor, logical(1)))) stop("'scmerge' can protect categorical covariates only.")
        group <- if (length(cov)) as.character(interaction(cov, drop = TRUE))
        lone <- if (length(cov)) names(which(rowSums(table(group, s$batch) > 0) < 2L))
        if (length(lone)) stop("'scmerge' compares batches within each protected group, so every group must be in two ",
            "batches or more. In one batch only: ", toString(lone), ".")
        place <- paste(s$batch, group)
        if (min(table(s$batch)) < 10L || min(table(place)) < 2L) stop("'scmerge' needs at least ten cells in every ",
            "batch, and two of every protected group that a batch holds.")
        if (!is.null(types) && max(rowSums(table(place, types) > 0)) < 2L) stop("'scmerge' cannot match batches that ",
            "hold one cell type each. Leave out 'cellTypes', and it will group similar cells itself.")

        fit <- .scmerge(s$x, s$batch, controls, types, group, k, neighbors, seed)
        notes <- sprintf("Removed %d factors, estimated with %d control genes.", fit$k, length(controls))
        if (length(controls) < 10 * k) notes <- c(notes, paste("With fewer than ten control genes per factor, cell",
            "types can move closer together. Compare the result with a smaller 'k'."))
        apart <- .apart(fit$y, s$batch)
        if (length(apart)) notes <- c(notes, paste0("Cells of batch ", toString(apart), " still have almost no ",
            "neighbours from other batches, so the batch effect may remain. Check that batches share cell types. Name ",
            "the types in 'cellTypes', not in 'protected', or lower 'neighbors' if batches are small."))
        alike <- if (!is.null(types)) .unshared(types, s$batch)
        if (length(alike)) notes <- c(notes, paste0("Some batches each hold a cell type that another one lacks (",
            toString(alike), "). scMerge2 matches cell groups by similarity, not by name, so it may have made such ",
            "types alike."))
        .noted(fit$y, notes)
    })

#' @section Single cells with "scmerge":
#' `method = "scmerge"` runs `scMerge::scMerge2()` on log-expression, with
#' cells in columns, and returns corrected log-expression. It matches similar
#' groups of cells between batches. From these groups, and from genes whose
#' expression is stable, it learns which variation is technical. Its settings:
#' * `controls`: names of the stable genes. They must be given; names that are
#'   not in the data are left out. scMerge has lists for human and mouse:
#'   `data("segList", package = "scMerge")` loads gene symbols, such as
#'   `segList$human$human_scSEG`, and
#'   `data("segList_ensemblGeneID", package = "scMerge")` loads Ensembl ids. For
#'   other species, `scMerge::scSEGIndex()` scores the genes of your own data. A
#'   higher `segIdx` means a more stable gene.
#' * `cellTypes`: name of a column with the type of every cell. Without it,
#'   similar cells are grouped within each batch, which works best with 40 or
#'   more cells per batch.
#' * `k`: number of factors to remove. Give at least ten control genes per
#'   factor. Fewer than five are refused, because cell types then blend together
#'   while the batches look well mixed.
#' * `neighbors`: neighbours used to group cells when `cellTypes` is not given.
#'   A lower number, such as 5, suits small batches.
#' * `seed`: the result depends on a random split of the cells. The same seed
#'   gives the same result.
#'
#' Keep all genes when you prepare the data. The usual filter for variable genes
#' removes most of the stable ones:
#'
#' ```
#' cells <- prepareOmics(counts, meta, "scrna", variableFeatures = Inf)
#' data("segList", package = "scMerge")
#' cells <- correctBatch(cells, method = "scmerge", protected = "disease",
#'     controls = segList$human$human_scSEG, cellTypes = "type")
#' ```
#'
#' Name groups such as disease in `protected`. Otherwise part of their
#' difference is removed when they are spread unevenly over batches. A cell type
#' that some batches lack is kept, but if two batches each hold a type that the
#' other lacks, these two types can be made alike. scMerge2 scales all cells to
#' the same length, and the result is multiplied by the average length of the
#' input cells to return to its scale.
#' @references For "scmerge": Lin et al. (2019), PNAS 116:9775,
#'   \doi{10.1073/pnas.1820006116}, and Lin et al. (2023), Nature Communications
#'   14:4272, \doi{10.1038/s41467-023-39923-2}.
#' @rdname correctBatch
#' @name correctBatch
NULL
