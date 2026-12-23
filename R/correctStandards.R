# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Normalisation with internal standards. Values are on a log2 scale, and the standards stay as measured.

.standards <- function(s, id, standards, least = 1L) {
    if (!length(standards)) stop("'", id, "' needs 'standards': the names of the internal standards.")
    found <- unique(match(standards, colnames(s$y)))
    if (anyNA(found)) stop("Some internal standards are not in the data.")
    if (length(found) < least) stop("'", id, "' needs at least ", least, " internal standards.")
    if (length(found) == ncol(s$y)) stop("All features are internal standards, so nothing is left to correct.")
    list(z = s$y[, found, drop = FALSE], rest = setdiff(seq_len(ncol(s$y)), found),
        note = "The internal standards themselves are unchanged. Batch labels were not used.")
}

# Puts the corrected features back beside the standards.
.beside <- function(s, k, out, note = character()) {
    y <- s$y
    y[, k$rest] <- out
    structure(y, note = c(k$note, note))
}

.corrections$standard_mean <- .method("Subtract the mean of the internal standards", function(s, standards = NULL) {
    k <- .standards(s, "standard_mean", standards)
    level <- rowMeans(k$z)
    .beside(s, k, s$y[, k$rest] - (level - mean(level)))
})

.corrections$nomis <- .method("Best combination of all internal standards for each feature (NOMIS)",
    function(s, standards = NULL) {
        k <- .standards(s, "nomis", standards)
        if (nrow(s$y) < ncol(k$z) + 3L) stop("'nomis' needs at least three more samples than internal standards.")
        y <- s$y[, k$rest, drop = FALSE]
        .beside(s, k, y - qr.fitted(qr(.center(k$z)), .center(y)))
    })

.corrections$ccmn <- .method("Internal standards without the biology that leaks into them (CCMN)",
    function(s, standards = NULL, components = 1L) {
        k <- .standards(s, "ccmn", standards, 2L)
        if (is.null(s$cov)) stop("'ccmn' needs protected covariates, so that biology is not mistaken for variation of ",
            "the standards.")
        model <- qr(.covDesign(s$cov, nrow(s$y)))
        spread <- apply(k$z, 2L, stats::sd)
        if (any(spread == 0)) stop("An internal standard has the same value in all samples. Remove it from 'standards'.")
        z <- svd(qr.resid(model, sweep(.center(k$z), 2L, spread, "/")), nv = 0L)
        most <- min(nrow(s$y) - model$rank - 1L, sum(z$d > 1e-8 * sqrt(length(k$z))))
        if (components != round(components) || components < 1 || components > most)
            stop("'components' must be a whole number between 1 and ", most, " for this study.")
        u <- z$u[, seq_len(components), drop = FALSE]
        y <- s$y[, k$rest, drop = FALSE]
        .beside(s, k, y - u %*% crossprod(u, .center(y)))
    })

.corrections$bmis <- .method("Best-matched internal standard for each feature (B-MIS)",
    function(s, standards = NULL, minGain = 0.4, minRsd = 0.1) {
        k <- .standards(s, "bmis", standards)
        qc <- .refs(s, "bmis")
        if (sum(qc) < 3L) stop("'bmis' needs at least three pooled QC samples, marked in the reference column.")
        y <- s$y[, k$rest, drop = FALSE]
        rsd <- function(v) {
            v <- 2^.center(v)
            apply(v, 2L, stats::sd) / colMeans(v)
        }
        before <- rsd(y[qc, , drop = FALSE])
        after <- vapply(seq_len(ncol(k$z)), function(j) rsd(y[qc, , drop = FALSE] - k$z[qc, j]), numeric(ncol(y)))
        after <- matrix(after, ncol(y))
        best <- max.col(-after, "first")
        good <- before > minRsd & before - after[cbind(seq_along(best), best)] > minGain * before
        level <- sweep(k$z, 2L, log2(colMeans(2^k$z)))
        y[, good] <- y[, good] - level[, best[good]]
        .beside(s, k, y, sprintf("%d of %d features were matched to a standard. The others keep their values.", sum(good),
            length(good)))
    })
