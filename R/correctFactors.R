# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

.sva <- function(x, cov) {
    if (is.null(cov)) stop("'sva' needs protected covariates, so that biology is not mistaken for a hidden factor.")
    mod <- .covDesign(cov, ncol(x))
    n <- sva::num.sv(x, mod)
    if (n < 1L) return(structure(x, note = "No hidden factors were found, so the data are unchanged."))
    utils::capture.output(s <- sva::sva(x, mod, n.sv = n))
    structure(limma::removeBatchEffect(x, covariates = s$sv, design = mod),
        note = sprintf("Removed %d estimated hidden factor%s.", n, if (n > 1L) "s" else ""))
}

.harman <- function(x, batch, cov) {
    .need("Harman")
    if (is.null(cov)) stop("'harman' needs a protected biological group.")
    if (nrow(x) < ncol(x)) stop("'harman' needs at least as many features as samples.")
    Harman::reconstructData(Harman::harman(x, expt = do.call(paste, lapply(cov, as.character)), batch = batch))
}

# EigenMS: remove significant eigen-trends of the residuals after the protected covariates.
.eigenms <- function(y, cov, permutations = 100L) {
    if (is.null(cov)) stop("'eigenms' needs protected covariates, so that biology is not mistaken for a trend.")
    mod <- .covDesign(cov, nrow(y))
    res <- qr.resid(qr(mod), y)
    share <- function(m) {
        s <- svd(.center(m), 0L, 0L)$d^2
        s / sum(s)
    }
    seen <- share(res)
    higher <- numeric(length(seen))
    for (i in seq_len(permutations)) higher <- higher + (share(apply(res, 2L, sample)) > seen)
    k <- sum(cummax(higher / permutations) <= 0.05)
    if (k == 0L) return(structure(y, note = "No significant trends were found, so the data are unchanged."))
    if (k >= nrow(y) - ncol(mod)) stop("'eigenms' found too many trends for this number of samples.")
    u <- svd(res, k, 0L)$u
    structure(y - u %*% crossprod(u, res), note = sprintf(paste("Removed %d trend%s. Tests between groups on these",
        "values will look too significant, because the trends were estimated from the same data."), k,
        if (k > 1L) "s" else ""))
}

.ruvg <- function(y, controls, k) {
    s <- svd(.center(y[, controls, drop = FALSE]), nv = 0L)
    w <- s$u[, seq_len(min(k, sum(s$d > s$d[1L] * 1e-10))), drop = FALSE]
    y - w %*% crossprod(w, .center(y))
}

.corrections$harman <- .method("Constrained principal-component correction (Harman)", function(s)
    t(.harman(s$x, s$batch, s$cov)))
.corrections$eigenms <- .method("Remove residual eigen-trends (EigenMS)", function(s, permutations = 100L)
    .eigenms(s$y, s$cov, permutations))
.corrections$sva <- .method("Remove estimated hidden factors (sva)", function(s) t(.sva(s$x, s$cov)))
.corrections$ruvg <- .method("Remove factors estimated from control features", function(s, controls = NULL, k = 2L) {
    if (!length(controls) || !all(controls %in% colnames(s$y)))
        stop("'ruvg' needs 'controls': names of features that should not differ between groups.")
    .ruvg(s$y, controls, k)
})
