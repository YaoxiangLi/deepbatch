# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Corrections of raw counts by name; see .corrections. Each returns features by samples.
.countCorrections <- list()

.countCorrections$combat_seq <- .method("Negative-binomial ComBat for raw counts (ComBat-seq, sva)", function(s) {
    mod <- if (is.null(s$cov)) NULL else .covDesign(s$cov, ncol(s$x))[, -1L, drop = FALSE]
    storage.mode(s$x) <- "integer"
    utils::capture.output(out <- sva::ComBat_seq(s$x, s$batch, covar_mod = mod))
    out
})

.countCorrections$ruvseq <- .method("Factors estimated from control genes or replicates (RUVSeq)",
    function(s, controls = NULL, replicates = NULL, k = 1L) {
        .need("RUVSeq")
        if (!length(controls) || !all(controls %in% rownames(s$x)))
            stop("'ruvseq' needs 'controls': names of features that should not differ between groups.")
        if (is.null(replicates)) return(RUVSeq::RUVg(s$x, controls, k = k)$normalizedCounts)
        RUVSeq::RUVs(s$x, controls, k = k, RUVSeq::makeGroups(.label(s$meta, replicates)))$normalizedCounts
    })

.countCorrections$mmuphin <- .method("Zero-inflated empirical Bayes for microbiome counts (MMUPHin)", function(s) {
    .need("MMUPHin")
    info <- data.frame(batch = s$batch, row.names = colnames(s$x))
    if (!is.null(s$cov)) info <- cbind(info, s$cov)
    MMUPHin::adjust_batch(s$x, "batch", if (length(s$protected)) s$protected, info,
        control = list(verbose = FALSE, diagnostic_plot = NULL))$feature_abd_adj
})

#' Correct raw counts
#'
#' `combat_seq` uses `sva::ComBat_seq()`. `ruvseq` uses `RUVSeq::RUVs()` when
#' `replicates` is given and `RUVSeq::RUVg()` otherwise; both need control genes.
#' `mmuphin` uses `MMUPHin::adjust_batch()`, which allows for the many zeros in
#' microbiome counts.
#'
#' `conqur` (conditional quantile regression, Ling et al. 2022,
#' \doi{10.1038/s41467-022-33071-9}) is also for microbiome counts with many
#' zeros. It moves the whole distribution of each taxon, zeros included, to that
#' of one batch, so library sizes change too and zeros can become counts. With
#' protected covariates it needs the quantreg package and can take minutes.
#'
#' For differential expression, prefer the original counts with batch or the RUV
#' factors in the model.
#'
#' @inheritParams correctBatch
#' @param x Matrix of raw counts with features in rows, or a
#'   `SummarizedExperiment`.
#' @param method "combat_seq", "ruvseq", "mmuphin" or "conqur".
#' @param ... Settings of the method. "ruvseq" takes `controls` (names of
#'   features that should not differ between groups), `replicates` (name of a
#'   column whose equal values mark replicate samples) and `k` (number of factors).
#'   "conqur" takes `referenceBatch` (the batch that the others are moved to, by
#'   default the largest) and `quantiles` (number of levels fitted; fewer run
#'   faster).
#' @return A matrix of adjusted counts.
#' @examples
#' set.seed(1)
#' counts <- matrix(rnbinom(1200, mu = 50, size = 5), 100)
#' meta <- data.frame(batch = rep(c("A", "B"), each = 6))
#' dim(correctCounts(counts, meta))
#' dim(correctCounts(counts, meta, "conqur", referenceBatch = "A"))
#' @export
correctCounts <- function(x, colData = NULL, method = "combat_seq", batch = "batch", protected = character(), ...,
                          assay = 1L) {
    method <- match.arg(method, names(.countCorrections))
    d <- .input(x, colData, assay)
    .needCounts(t(d$x))
    s <- .study(d, batch, protected)
    if (s$design$status == "confounded") stop("Batch and the protected covariates are fully confounded.")
    out <- .run(.countCorrections, method, s, ...)
    for (note in attr(out, "note")) warning(note, call. = FALSE)
    structure(out, note = NULL)
}
