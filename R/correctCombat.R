# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# The ComBat family. Data have samples in rows here.

# Stops where ComBat cannot work, or would silently do something else.
.combatCheck <- function(y, batch, cov, referenceBatch, meanOnly, penalised = FALSE) {
    n <- table(batch)
    if (min(n) < 2L && !meanOnly) stop("ComBat needs two samples in every batch to compare their spread. ",
        "Set meanOnly = TRUE to correct the shifts alone.")
    if (!is.null(referenceBatch)) {
        if (!referenceBatch %in% levels(batch)) stop("The reference batch '", referenceBatch, "' is not in the data. ",
            "The batches are: ", toString(levels(batch)), ".")
        if (n[[as.character(referenceBatch)]] < 2L)
            stop("The reference batch needs at least two samples, because the spread is measured in it.")
    }
    bio <- .covDesign(cov, nrow(y))
    rank <- qr(cbind(bio, stats::model.matrix(~batch)[, -1L, drop = FALSE]))$rank
    if (!penalised && rank < ncol(bio) + nlevels(batch) - 1L) {
        if (rank - qr(bio)$rank == nlevels(batch) - 1L)
            stop("Some protected covariates repeat each other. Keep one of them, or use 'recombat'.")
        stop("ComBat cannot separate batch from the protected covariates in this design. 'recombat' still runs, but ",
            "it then divides the two by a penalty and not by evidence.")
    }
    if (rank == nrow(y)) stop("There are too few samples for this many batches and protected covariates.")
    several <- batch %in% names(n)[n > 1L]
    if (!penalised && sum(.varied(y[several, , drop = FALSE], droplevels(batch[several]))) < 2L)
        stop("Too few variable features for empirical Bayes priors.")
}

# Shift and variance of each batch (rows) in standardised data, pulled towards those of the other features.
# parametric: the shifts of a batch follow a normal and the variances an inverse gamma distribution. Otherwise each
# feature gets the average of the other features' estimates, weighted by how well they explain its values.
.empiricalBayes <- function(z, batch, meanOnly = FALSE, parametric = TRUE, reference = NULL) {
    shift <- matrix(0, nlevels(batch), ncol(z), dimnames = list(levels(batch), NULL))
    spread <- shift + 1
    for (l in setdiff(levels(batch), reference)) {
        rows <- z[batch == l, , drop = FALSE]
        n <- nrow(rows)
        g <- colMeans(rows)
        within <- colSums(.center(rows)^2)
        d <- if (meanOnly) rep(1, ncol(z)) else within / (n - 1)
        if (!parametric) {
            d <- pmax(d, .Machine$double.xmin)
            both <- vapply(seq_along(g), function(j) {
                # Logarithms, because the likelihoods themselves fall below the smallest number in large batches.
                fit <- -(within[j] + n * (g[j] - g)^2) / (2 * d) - n / 2 * log(d)
                fit[j] <- -Inf
                w <- exp(fit - max(fit))
                c(sum(w * g), sum(w * d)) / sum(w)
            }, numeric(2))
            shift[l, ] <- both[1L, ]
            spread[l, ] <- both[2L, ]
            next
        }
        gm <- mean(g)
        gv <- stats::var(g)
        if (meanOnly) {
            shift[l, ] <- (gv * g + gm) / (gv + 1) # As in sva, which counts the batch as a single sample here.
            next
        }
        dm <- mean(d)
        dv <- stats::var(d)
        if (min(gv, dv, dm) <= 0) stop("Degenerate empirical Bayes prior.")
        a <- 2 + dm^2 / dv
        b <- dm * (a - 1)
        gs <- g
        ds <- d
        for (i in seq_len(1000L)) {
            ng <- (gv * n * g + ds * gm) / (gv * n + ds)
            nd <- (0.5 * colSums(sweep(rows, 2L, ng)^2) + b) / (n / 2 + a - 1)
            change <- max(abs(ng - gs) / pmax(abs(gs), 1e-12), abs(nd - ds) / pmax(ds, 1e-12))
            gs <- ng
            ds <- nd
            if (change < 1e-5) break
        }
        if (change >= 1e-5) stop("ComBat posterior iteration failed to converge.")
        shift[l, ] <- gs
        spread[l, ] <- ds
    }
    list(shift = shift, spread = spread)
}

# Removes the batches from the features to keep, given the values expected without them and the residual spread.
# est: the samples to estimate the batches on.
.adjust <- function(y, batch, expected, sd, keep = sd > 1e-12 * apply(abs(y), 2L, max), est = rep(TRUE, nrow(y)), ...) {
    if (sum(keep) < 2L) stop("Too few variable features for empirical Bayes priors.")
    z <- sweep((y - expected)[, keep, drop = FALSE], 2L, sd[keep], "/")
    b <- .empiricalBayes(z[est, , drop = FALSE], batch[est], ...)
    y[, keep] <- sweep((z - b$shift[batch, ]) / sqrt(b$spread[batch, ]), 2L, sd[keep], "*") + expected[, keep]
    y
}

# After reComBat (BSD-3-Clause, copyright 2021 Machine Learning and Computational Biology Lab). The original penalises
# the level of a feature too. When covariates overlap with batch, that moves part of the level into the covariates:
# many units on log2 data. So centre the features, and standardise numeric covariates to be free of their units. The
# result equals the original on data prepared in this way.
.recombat <- function(y, batch, cov, penalty, referenceBatch, meanOnly, parametric) {
    if (penalty < 0) stop("The penalty cannot be negative.")
    .combatCheck(y, batch, cov, referenceBatch, meanOnly, penalised = TRUE)
    bio <- lapply(cov, function(v) {
        # The first level is the baseline. That matters here, so sort them alike in every language.
        if (is.factor(v)) return(outer(as.character(v), sort(levels(v), method = "radix")[-1L], "==") + 0)
        v <- v - mean(v)
        if (any(v != 0)) v / sqrt(mean(v^2)) else v
    })
    x <- do.call(cbind, c(list(outer(as.integer(batch), seq_len(nlevels(batch)), "==") + 0), bio))
    own <- seq_len(nlevels(batch))
    ref <- if (!is.null(referenceBatch)) match(referenceBatch, levels(batch))
    x[, ref] <- 1
    average <- colMeans(y)
    size <- as.vector(table(batch))
    s <- svd(x)
    k <- ifelse(s$d > 1e-10 * s$d[1L], s$d / (s$d^2 + penalty), 0)
    coef <- s$v %*% (k * crossprod(s$u, sweep(y, 2L, average)))
    level <- average + if (is.null(ref)) size %*% coef[own, , drop = FALSE] / nrow(y) else coef[ref, ]
    rows <- if (is.null(ref)) seq_len(nrow(y)) else which(as.integer(batch) == ref)
    left <- (sweep(y, 2L, average) - x %*% coef)[rows, , drop = FALSE]
    out <- .adjust(y, batch, rep(level, each = nrow(y)) + x[, -own, drop = FALSE] %*% coef[-own, , drop = FALSE],
        sqrt(colMeans(left^2)), meanOnly = meanOnly, parametric = parametric, reference = referenceBatch)
    if (!is.null(ref)) out[rows, ] <- y[rows, ]
    out
}

# REML fit of y = x %*% coef + a random intercept per subject, for all features at once. Returns the coefficients,
# the predicted intercept of every sample and the residual standard deviations.
.randomIntercept <- function(y, x, subject) {
    q <- qr(x)
    # Without the part that x explains, subjects differ only along the columns of u. The variance along them is
    # 1 + d^2 * ratio, in units of the residual variance; ratio is the variance between subjects in these units.
    s <- svd(qr.resid(q, outer(as.integer(subject), seq_len(nlevels(subject)), "==") + 0))
    r <- which(s$d > 1e-8)
    df <- nrow(y) - ncol(x)
    if (!length(r) || length(r) >= df)
        stop("'longcombat' needs more repeated samples to tell subjects, batches and noise apart in this design.")
    d <- s$d[r]
    along <- crossprod(s$u[, r, drop = FALSE], y)
    square <- along^2
    rest <- pmax(colSums(qr.resid(q, y)^2) - colSums(square), 0)
    # Derivative of the REML deviance.
    slope <- function(ratio) {
        v <- 1 + outer(d^2, ratio)
        colSums(d^2 / v) - df * colSums(d^2 * square / v^2) / (rest + colSums(square / v))
    }
    grid <- c(0, 10^seq(-4, 8, length.out = 73L))
    deviance <- vapply(grid, function(g) sum(log(1 + d^2 * g)) + df * log(rest + colSums(square / (1 + d^2 * g))),
        numeric(ncol(y)))
    best <- max.col(-matrix(deviance, ncol(y)), "first")
    low <- grid[pmax(best - 1L, 1L)]
    high <- grid[pmin(best + 1L, length(grid))]
    for (i in seq_len(50L)) {
        ratio <- (low + high) / 2
        rising <- pmax(slope(ratio), 0, na.rm = TRUE) > 0
        high[rising] <- ratio[rising]
        low[!rising] <- ratio[!rising]
    }
    v <- 1 + outer(d^2, ratio)
    intercept <- (s$v[, r, drop = FALSE] %*% (d * along / v * rep(ratio, each = length(d))))[as.integer(subject), ]
    list(coef = qr.coef(q, y - intercept), intercept = intercept, sd = sqrt((rest + colSums(square / v)) / df))
}

# After the longCombat package by Joanne Beer (MIT in its DESCRIPTION, Artistic-2.0 in its licence file).
.longcombat <- function(y, batch, cov, subject) {
    if (nlevels(subject) == length(subject))
        stop("'longcombat' needs subjects with more than one sample. Without them, use 'combat'.")
    n <- as.vector(table(batch))
    if (min(n) < 2L) stop("'longcombat' needs at least two samples in every batch.")
    own <- outer(as.integer(batch), seq_along(n), "==") + 0
    bio <- .covDesign(cov, nrow(y))[, -1L, drop = FALSE]
    if (qr(cbind(own, bio))$rank < ncol(own) + ncol(bio))
        stop("In this design 'longcombat' cannot tell batch and the protected covariates apart, or some covariates ",
            "repeat each other.")
    f <- .randomIntercept(y, cbind(own, bio), subject)
    level <- colSums(f$coef[seq_along(n), , drop = FALSE] * n) / sum(n)
    .adjust(y, batch, rep(level, each = nrow(y)) + bio %*% f$coef[-seq_along(n), , drop = FALSE] + f$intercept, f$sd)
}

.corrections$recombat <- .method("ComBat for covariates that overlap with each other or with batch (reComBat)",
    function(s, penalty = 1e-9, referenceBatch = NULL, meanOnly = FALSE, parametric = TRUE) {
        out <- .recombat(s$y, s$batch, s$cov, penalty, referenceBatch, meanOnly, parametric)
        if (s$design$status != "confounded") return(out)
        .noted(out, "In this design the split between batch and biology rests on the penalty of 'recombat', not on the",
            "data. Do not draw conclusions about the protected covariates from the corrected values.")
    })
.corrections$longcombat <- .method("ComBat for repeated samples of the same subjects (longitudinal ComBat)",
    function(s, subject = "subject") {
        who <- s$meta[[subject]]
        if (is.null(who) || anyNA(who)) stop("'longcombat' needs a complete column that names the subject of every ",
            "sample. Set 'subject' to the name of that column.")
        if (subject %in% s$protected)
            stop("Leave '", subject, "' out of 'protected': 'longcombat' keeps subjects apart by itself.")
        .longcombat(s$y, s$batch, s$cov, factor(who))
    })
