# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Corrections by name. 'run' takes a study (see .study) and its own options, and returns corrected values with
# samples in rows. A 'note' attribute on the result reaches the user as a warning. The files correct*.R add to it.
.corrections <- list()
.method <- function(title, run) list(title = title, run = run)

# Runs one entry of a method table after checking the options given for it.
.run <- function(table, id, s, ...) {
    f <- table[[id]]$run
    known <- names(formals(f))[-1L]
    given <- list(...)
    bad <- setdiff(if (length(given)) names(given) %||% "", known)
    if (length(bad)) stop("'", id, "' has no option ", toString(sQuote(bad, FALSE)), ". Its options: ",
        if (length(known)) toString(known) else "none", ".")
    f(s, ...)
}

.need <- function(pkg) if (!requireNamespace(pkg, quietly = TRUE))
    stop("This method needs the '", pkg, "' package: BiocManager::install(\"", pkg, "\").")

# What every method is given: x (features by samples), y (its transpose), and the sample information.
.study <- function(d, batch, protected, reference = "reference", order = "order") {
    cols <- .columns(d$meta, batch, protected)
    list(x = d$x, y = t(d$x), meta = d$meta, batch = cols$batch, cov = cols$cov, protected = protected,
        design = checkDesign(d$meta, batch, protected), reference = reference, order = order)
}

.refs <- function(s, id) {
    if (!s$reference %in% names(s$meta))
        stop("'", id, "' needs a logical '", s$reference, "' column marking shared reference samples.")
    .flags(s$meta, s$reference)
}

# Numeric run order. whole: the method follows one sequence through all batches.
.times <- function(s, id, whole = FALSE) {
    v <- s$meta[[s$order]]
    if (is.null(v)) stop("'", id, "' needs a numeric run-order column named '", s$order, "'.")
    if (!is.numeric(v) || anyNA(v)) stop("'", id, "' needs a complete numeric run order in the column '", s$order, "'.")
    if (whole && anyDuplicated(v)) stop("'", id, "' follows the whole run, so it needs a run order without repeats. ",
        "If the order restarts in every batch, number the samples through all batches first.")
    v
}

.noted <- function(x, ...) structure(x, note = paste(...))

# Runs code that resets the random numbers of the session, and puts them back afterwards.
.keepRandom <- function(run) {
    old <- get0(".Random.seed", globalenv(), inherits = FALSE)
    on.exit(if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else
        assign(".Random.seed", old, globalenv()))
    run
}

# Batch offsets (batches in rows) centred at the sample-weighted mean.
.offsets <- function(y, batch, cov) {
    base <- .covDesign(cov, nrow(y))
    z <- stats::model.matrix(~batch)[, -1L, drop = FALSE]
    x <- cbind(base, z)
    q <- qr(x)
    if (q$rank < ncol(x)) stop("Design is rank deficient; check confounding and redundant covariates.")
    df <- nrow(y) - ncol(x)
    if (df < 1L) stop("Insufficient residual degrees of freedom: too few samples for this many batches and groups.")
    j <- ncol(base) + seq_len(ncol(z))
    off <- rbind(0, qr.coef(q, y)[j, , drop = FALSE])
    w <- as.vector(table(batch)) / nrow(y)
    cc <- diag(nrow(off)) - outer(rep(1, nrow(off)), w)
    v <- matrix(0, nrow(off), nrow(off))
    v[-1L, -1L] <- chol2inv(qr.R(q))[j, j]
    out <- cc %*% off
    dimnames(out) <- list(levels(batch), colnames(y))
    list(offsets = out, unit = diag(cc %*% v %*% t(cc)), noise = colSums(qr.resid(q, y)^2) / df)
}

.shrink <- function(y, batch, cov) {
    f <- .offsets(y, batch, cov)
    err <- outer(f$unit, f$noise)
    tau <- pmax(0, rowMeans(f$offsets^2 - err))
    k <- ifelse(tau + err > 0, tau / (tau + err), 0)
    f$offsets * k
}

# Remove shrunken offsets, then align spread where batches clearly differ in it.
# A batch average or a spread between features within three standard errors of
# zero is treated as zero. 'at' marks the samples to correct when the values are
# estimated on the others.
.shrinkApply <- function(y, batch, cov, at = NULL) {
    est <- if (is.null(at)) rep(TRUE, nrow(y)) else !at
    if (is.null(at)) at <- est
    off <- .shrink(y[est, , drop = FALSE], batch[est], if (!is.null(cov)) cov[est, , drop = FALSE])
    x <- cbind(.covDesign(cov, nrow(y)), stats::model.matrix(~batch)[, -1L, drop = FALSE])
    q <- qr(x[est, , drop = FALSE])
    r <- y - x %*% qr.coef(q, y[est, , drop = FALSE])
    lev <- rowSums(qr.Q(q)^2)
    noise <- colSums(r[est, , drop = FALSE]^2) / (sum(est) - ncol(x))
    ye <- y[est, , drop = FALSE]
    ok <- noise > .Machine$double.eps * pmax(1, colMeans(.center(ye)^2))
    out <- .apply(y, batch, off)
    for (b in levels(batch)) {
        i <- est & batch == b
        df <- sum(1 - lev[batch[est] == b])
        if (df < 3 || sum(ok) < 2L) next
        v <- log(pmax(colSums(r[i, ok, drop = FALSE]^2) / df / noise[ok], 1e-6)) - (digamma(df / 2) - log(df / 2))
        err <- trigamma(df / 2)
        m <- mean(v)
        s <- mean((v - m)^2)
        tau <- max(0, s - err)
        keep <- if (abs(m) <= 3 * sqrt(s / sum(ok))) 0 else m
        if (tau <= 3 * (tau + err) * sqrt(2 / sum(ok))) tau <- 0
        v <- keep + tau / (tau + err) * (v - m)
        j <- at & batch == b
        out[j, ok] <- out[j, ok] + sweep(r[j, ok, drop = FALSE], 2L, expm1(-v / 2), "*")
    }
    out[at, , drop = FALSE]
}

# Features that vary within every batch. ComBat leaves the others as they are.
.varied <- function(y, batch) {
    v <- vapply(levels(batch), function(l) {
        m <- y[batch == l, , drop = FALSE]
        colSums(m != rep(m[1L, ], each = nrow(m))) > 0
    }, logical(ncol(y)))
    rowSums(matrix(v, ncol(y))) == nlevels(batch)
}

# ComBat estimates spread, so it needs two samples per batch and two such features.
.combatReady <- function(y, batch) min(table(batch)) >= 2L && sum(.varied(y, batch)) >= 2L

.combat <- function(x, batch, cov, referenceBatch = NULL, meanOnly = FALSE, parametric = TRUE) {
    .combatCheck(t(x), batch, cov, referenceBatch, meanOnly)
    # Its iteration stops at a shift of exactly zero, and its nonparametric likelihoods can all be rounded to zero.
    fail <- function(...) stop("sva::ComBat() found no value for some features. 'recombat' does not have this ",
        "problem, and gives the same result as ComBat for this design.")
    utils::capture.output(out <- tryCatch(suppressMessages(sva::ComBat(x, batch, mod = .covDesign(cov, ncol(x)),
        par.prior = parametric, mean.only = meanOnly, ref.batch = referenceBatch)), error = fail))
    if (all(is.finite(out))) out else fail()
}

# ComBat estimated on the samples outside 'at' and applied to those in it, which sva::ComBat() cannot do.
.combatApply <- function(y, batch, cov, at) {
    est <- !at
    z <- outer(as.integer(batch), seq_len(nlevels(batch)), "==") + 0
    x <- cbind(z, .covDesign(cov, nrow(y))[, -1L, drop = FALSE])
    own <- seq_len(ncol(z))
    q <- qr(x[est, , drop = FALSE])
    if (q$rank < ncol(x) || !.combatReady(y[est, , drop = FALSE], batch[est]))
        stop("ComBat needs two samples and varying features in every batch, and an identifiable design.")
    coef <- qr.coef(q, y[est, , drop = FALSE])
    sd <- sqrt(colMeans(qr.resid(q, y[est, , drop = FALSE])^2))
    keep <- sd > 0 & .varied(y[est, , drop = FALSE], batch[est])
    base <- rep(colSums(coef[own, , drop = FALSE] * colSums(z[est, ])) / sum(est), each = nrow(y)) +
        x[, -own, drop = FALSE] %*% coef[-own, , drop = FALSE]
    .adjust(y, batch, base, sd, keep, est)[at, , drop = FALSE]
}

.apply <- function(y, batch, offsets) y - offsets[as.character(batch), , drop = FALSE]

.refOffsets <- function(y, batch, ref) {
    if (any(tapply(ref, batch, sum) < 1L)) stop("Common reference required in every batch.")
    m <- t(vapply(levels(batch), function(b) colMeans(y[batch == b & ref, , drop = FALSE]), numeric(ncol(y))))
    if (ncol(y) == 1L) m <- matrix(m, ncol = 1L)
    dimnames(m) <- list(levels(batch), colnames(y))
    .center(m)
}

.zscore <- function(y, b) {
    n <- as.vector(table(b))
    if (min(n) < 2L) stop("Scaling needs at least two samples per batch.")
    m <- rowsum(y, as.integer(b)) / n
    v <- rowsum((y - m[as.integer(b), , drop = FALSE])^2, as.integer(b)) / (n - 1)
    pooled <- sqrt(colSums(v * (n - 1)) / sum(n - 1))
    ratio <- sweep(1 / sqrt(v), 2L, pooled, "*")
    ratio[!is.finite(ratio)] <- 1
    sweep((y - m[as.integer(b), , drop = FALSE]) * ratio[as.integer(b), , drop = FALSE], 2L, colMeans(y), "+")
}

.corrections$none <- .method("No correction", function(s) s$y)
.corrections$limma <- .method("Linear-model batch offsets with protected covariates (limma)", function(s) {
    if (s$design$status == "confounded") stop("Batch is not estimable in this design.")
    t(limma::removeBatchEffect(s$x, batch = s$batch, design = .covDesign(s$cov, nrow(s$y))))
})
.corrections$combat <- .method("Empirical Bayes location and scale (ComBat, sva)",
    function(s, referenceBatch = NULL, meanOnly = FALSE, parametric = TRUE) {
        out <- t(.combat(s$x, s$batch, s$cov, referenceBatch, meanOnly, parametric))
        left <- sum(colSums(out != s$y) == 0 & apply(s$y, 2L, function(v) max(v) > min(v)))
        if (!left) return(out)
        .noted(out, "ComBat left", left, "of", ncol(out), "features as they were, because each has the same value in",
            "all samples of some batch, and their batch effect stays. Leave out features that are rarely detected, or",
            "use 'limma', which corrects them too.")
    })
.corrections$ratio <- .method("Offsets from a shared reference material in every batch", function(s)
    .noted(.apply(s$y, s$batch, .refOffsets(s$y, s$batch, .refs(s, "ratio"))),
        "The offsets come from the reference samples, so their agreement looks better than it is."))

# For methods that do not see the protected covariates.
.blind <- function(s, id, out) {
    if (s$design$status == "confounded") stop("'", id, "' would remove the biology here: batch and protected ",
        "covariates are confounded.")
    if (s$design$status != "partial") return(out)
    .noted(out, paste0("'", id, "'"), "ignores the protected covariates and will remove real biology in this design.")
}

.centre <- function(y, b, f) {
    off <- t(vapply(levels(b), function(l) apply(y[b == l, , drop = FALSE], 2L, f), numeric(ncol(y))))
    .apply(y, b, sweep(matrix(off, nlevels(b), dimnames = list(levels(b), NULL)), 2L, apply(y, 2L, f)))
}
.corrections$center_mean <- .method("Per-batch mean centring", function(s)
    .blind(s, "center_mean", .centre(s$y, s$batch, mean)))
.corrections$center_median <- .method("Per-batch median centring", function(s)
    .blind(s, "center_median", .centre(s$y, s$batch, stats::median)))
.corrections$zscore <- .method("Per-batch mean and variance alignment", function(s)
    .blind(s, "zscore", .zscore(s$y, s$batch)))
.corrections$quantile <- .method("Quantile normalisation across samples", function(s)
    .noted(t(limma::normalizeQuantiles(s$x)),
        "Quantile normalisation aligns whole samples and may leave feature-level batch effects."))
.corrections$shrink <- .method("Experimental: batch shifts and spread, shrunk towards no change", function(s)
    .shrinkApply(s$y, s$batch, s$cov))

#' Shrunken batch offsets (experimental)
#'
#' Each feature's batch offset is multiplied by `tau2 / (tau2 + error variance)`,
#' where `tau2` is the spread of true shifts across features, estimated by the
#' method of moments. Data without a batch effect are left almost unchanged.
#' `correctBatch(method = "shrink")` removes these offsets and also aligns the
#' spread of batches that clearly differ in it.
#'
#' @inheritParams detectBatch
#' @return A matrix of offsets with batches in rows and features in columns.
#' @examples
#' se <- syntheticOmics(features = 60)
#' dim(shrunkenOffsets(se, protected = "group"))
#' @export
shrunkenOffsets <- function(x, colData = NULL, batch = "batch", protected = character(), assay = 1L) {
    d <- .input(x, colData, assay)
    cols <- .columns(d$meta, batch, protected)
    .shrink(t(d$x), cols$batch, cols$cov)
}

.choose <- function(s) {
    ref <- .marked(s$meta, s$reference)
    if (s$design$status == "confounded") {
        if (!is.null(ref) && min(tapply(ref, s$batch, sum)) >= 2L) return(list(method = "ratio",
            reason = "Batch and biology are confounded, but every batch has shared reference samples."))
        stop(.confounded)
    }
    f <- .offsets(s$y, s$batch, s$cov)
    w <- as.vector(table(s$batch)) / length(s$batch)
    ready <- .combatReady(s$y, s$batch)
    list(method = if (ready) "combat" else "limma", reason = if (ready)
        paste("Batch can be separated from the protected covariates, and ComBat had the lowest error of the",
            "established methods in the deepbatch benchmark.") else
        paste("Batch can be separated from the protected covariates. ComBat, the usual choice, needs two samples in",
            "every batch and two features that vary within every batch."),
        # Subtracting offsets helps only if the true squared shift exceeds the error of its estimate.
        warnings = if (sum(w * rowMeans(f$offsets^2)) <= 2 * sum(w * f$unit) * mean(f$noise))
            paste("The estimated batch shifts are no larger than their own error, so correcting may add more noise",
                "than it removes. Compare the result with method = \"none\". If samples differ in known ways, such",
                "as material or tissue, protect those columns too: undeclared differences count as noise and can",
                "hide a batch effect."))
}

# Shared QC samples with enough run orders in every batch to follow drift.
.canFollowDrift <- function(s) {
    v <- s$meta[[s$order]]
    ref <- .marked(s$meta, s$reference)
    !is.null(ref) && is.numeric(v) && min(tapply(ifelse(ref, v, NA), s$batch,
        function(w) length(unique(w[!is.na(w)])))) >= 4L
}

# Runs a user's own correction and checks what it returns.
.supplied <- function(f, s) {
    out <- as.matrix(f(s$x, s$batch, s$cov))
    if (!identical(dim(out), dim(s$x)) || !is.numeric(out) || !all(is.finite(out)))
        stop("The function must return finite values for the same features and samples.")
    t(out)
}

#' Correct batch effects
#'
#' `method = "auto"` uses ComBat when batch can be separated from the protected
#' covariates, or "limma" if a batch has a single sample. When the two are fully
#' confounded it uses shared reference samples, and stops if there are none. It
#' warns when the batch shifts look too small to be worth removing. ComBat had
#' the lowest error of the established methods in the deepbatch benchmark.
#'
#' "cycombine" groups cells with random numbers unless you give `clusters`. Call
#' [set.seed()] first for a repeatable result.
#'
#' Corrected values suit plots, clustering and prediction. For differential
#' testing, keep the original data and include batch in the model.
#'
#' @section The ComBat family:
#' "combat" and "recombat" have these settings:
#' * `referenceBatch`: the other batches are adjusted to this one, which stays
#'   as it is.
#' * `meanOnly = TRUE` corrects shifts but not spread. This also works for
#'   batches with one sample. As in [sva::ComBat()], more of each shift stays
#'   in the data than without this setting.
#' * `parametric = FALSE` uses nonparametric priors. They follow shifts of any
#'   distribution, but do badly for a feature whose shift is unlike that of all
#'   others. In "combat" they are slow: about a minute for 1500 features, and
#'   four times as long for twice as many. "recombat" gives the same result
#'   much faster.
#'
#' "recombat" is for covariates that overlap with each other or with batch,
#' which "combat" refuses. It fits them with a small ridge `penalty`. When batch
#' and biology are confounded, the split between them rests on this penalty and
#' not on the data, so do not draw conclusions about the covariates from the
#' corrected values.
#'
#' "longcombat" is for repeated samples of the same subjects. `subject` names
#' the column that tells which samples belong together. Protect the time of
#' sampling too, or batch may take part of its effect.
#'
#' @section Replicates:
#' "ruv3" (RUV-III, Molania et al. 2019, \doi{10.1093/nar/gkz433}) learns `k`
#' unwanted factors from `replicates`, the name of a column whose equal values
#' mark replicates of one sample, measured in different batches. Without it, the
#' shared reference samples are the replicates. It also uses `controls`, features
#' that should not differ between groups; name them if you can.
#'
#' @section Internal standards:
#' "standard_mean", "nomis", "ccmn" and "bmis" use `standards`, the names of the
#' internal standards that were added to every sample, and expect log2 values.
#' The standards themselves are returned as they were measured.
#' * "standard_mean" subtracts the mean of the standards from each sample.
#' * "nomis" finds the best combination of all standards for each feature.
#' * "ccmn" first takes the protected covariates out of the standards, because
#'   metabolites can leak into them, and then removes the main `components` of
#'   what is left. The original picks their number by cross-validation.
#' * "bmis" gives each feature the standard that lowers its RSD in the reference
#'   samples most, if that is by more than `minGain` and the RSD was above
#'   `minRsd`. Other features keep their values.
#'
#' @inheritParams detectBatch
#' @param method "auto", a correction id from [listMethods()], or your own
#'   function of the matrix, the batch factor and the protected covariates that
#'   returns a corrected matrix.
#' @param reference Name of a logical column marking shared reference samples.
#' @param order Name of the numeric run-order column, used by the QC methods.
#' @param ... Settings of the chosen method, such as `controls` and `k` for
#'   "ruvg" or `trees` for "serrf". [listMethods()] shows them.
#' @return For a `SummarizedExperiment`, the same object with a `corrected`
#'   assay and details in `metadata(x)$deepbatch`. For a matrix, a list with
#'   `corrected`, `method`, `reason`, `design` and `warnings`.
#' @examples
#' se <- correctBatch(syntheticOmics(features = 60), protected = "group")
#' S4Vectors::metadata(se)$deepbatch$method
#' # Adjust the other batches to the first one, which stays as it is.
#' se <- correctBatch(se, method = "combat", protected = "group", referenceBatch = se$batch[1])
#' @export
correctBatch <- function(x, colData = NULL, method = "auto", batch = "batch", protected = character(),
                         reference = "reference", order = "order", ..., assay = 1L) {
    d <- .input(x, colData, assay)
    s <- .study(d, batch, protected, reference, order)
    own <- is.function(method)
    if (!own && !method %in% c("auto", names(.corrections)))
        stop("Unknown method '", method, "'. Choose from: ", toString(c("auto", names(.corrections))), ".")
    pick <- list(method = if (own) "custom" else method, reason = "Chosen by the user.")
    if (pick$method == "auto") {
        pick <- .choose(s)
        if (.canFollowDrift(s)) pick$warnings <- c(pick$warnings, paste("Shared QC samples and run order are available,",
            "so 'qc_drift' may also remove drift within batches; compare the two."))
    }
    out <- if (own) .supplied(method, s) else .run(.corrections, pick$method, s, ...)
    info <- list(method = pick$method, reason = pick$reason, design = s$design,
        warnings = c(s$design$messages, pick$warnings, attr(out, "note")))
    out <- matrix(t(out), nrow(d$x), dimnames = dimnames(d$x))
    if (methods::is(x, "SummarizedExperiment")) {
        SummarizedExperiment::assay(x, "corrected", withDimnames = FALSE) <- out
        S4Vectors::metadata(x)$deepbatch <- info
        return(x)
    }
    c(list(corrected = out), info)
}
