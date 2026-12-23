# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

.plsda <- function(y, batch, cov) {
    .need("PLSDAbatch")
    trt <- NULL
    if (!is.null(cov)) {
        if (!all(vapply(cov, is.factor, logical(1)))) stop("'plsda_batch' can protect categorical covariates only.")
        trt <- droplevels(interaction(cov, drop = TRUE))
        if (nlevels(trt) < 2L) trt <- NULL
    }
    # The package's default is balanced weighting; unequal group shares need its weighted version.
    even <- is.null(trt) || length(unique(as.vector(table(trt, batch)))) == 1L
    args <- list(X = y, Y.bat = batch, ncomp.bat = nlevels(batch) - 1L, balance = even)
    if (!is.null(trt)) args <- c(args, list(Y.trt = trt, ncomp.trt = nlevels(trt) - 1L))
    utils::capture.output(out <- suppressMessages(do.call(PLSDAbatch::PLSDA_batch, args)))
    out <- out$X.nobatch
    # Features that hardly vary are dropped by the original and are returned as they were.
    y[, colnames(out)] <- out
    y
}

.beclear <- function(x, batch) {
    .need("BEclear")
    if (min(x) < 0 || max(x) > 1) stop("'beclear' needs beta values between 0 and 1.")
    s <- data.frame(sample_id = colnames(x), batch_id = as.character(batch))
    x0 <- x
    utils::capture.output(suppressMessages({
        e <- BEclear::calcBatchEffects(data = x, samples = s, adjusted = TRUE, method = "fdr")
        m <- BEclear::calcSummary(e$med, e$pval)
        if (nrow(m)) {
            cleared <- BEclear::clearBEgenes(x, s, m)
            x0 <- BEclear::replaceOutsideValues(BEclear::imputeMissingData(cleared, outputFormat = "", dir = tempdir()))
        }
    }))
    x0[rownames(x), colnames(x), drop = FALSE]
}

.corrections$plsda_batch <- .method("Remove batch components from CLR-scale data, after setting biology aside (PLSDA-batch)",
    function(s) .plsda(s$y, s$batch, s$cov))
.corrections$beclear <- .method("Replace only methylation values whose gene differs in one batch (BEclear)", function(s) {
    out <- t(.beclear(s$x, s$batch))
    if (!length(s$protected)) return(out)
    .noted(out, "'beclear' cannot protect covariates; check that groups are spread evenly over batches.")
})
