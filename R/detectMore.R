# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Ridge regression on batch indicators, with folds that do not depend on the labels.
.classifier <- function(y, batch, permutations, folds = 5L) {
    code <- as.integer(batch)
    n <- nrow(y)
    if (min(table(code)) < 2L || n < 2L * folds)
        stop("The classifier needs two samples per batch and ten samples in total.")
    fold <- integer(n)
    fold[order((seq_len(n) * 0.6180339887) %% 1)] <- (seq_len(n) - 1L) %% folds
    w <- matrix(0, n, n)
    for (v in unique(fold)) {
        tr <- fold != v
        m <- colMeans(y[tr, , drop = FALSE])
        a <- sweep(y[tr, , drop = FALSE], 2L, m)
        g <- tcrossprod(a)
        ridge <- mean(diag(g))
        if (ridge <= 0) stop("The classifier needs variation in the training samples.")
        h <- t(solve(g + diag(ridge, nrow(g)), tcrossprod(a, sweep(y[!tr, , drop = FALSE], 2L, m))))
        w[!tr, tr] <- h - rowMeans(h)
    }
    accuracy <- function(l) {
        hit <- max.col(w %*% .ind(l), "first") == l
        mean(tapply(hit, l, mean))
    }
    seen <- accuracy(code)
    hits <- sum(vapply(seq_len(permutations), function(i) accuracy(sample(code)), numeric(1)) >= seen - 1e-12)
    c(balanced_accuracy = seen, chance = 1 / nlevels(batch), p_value = (1 + hits) / (1 + permutations))
}

# Residual factors stronger than in permuted data (Buja and Eyuboglu).
.hiddenFactors <- function(y, batch, cov, permutations = 20L) {
    q <- qr(.covDesign(cov, nrow(y)))
    r <- qr.resid(q, y)
    size <- min(dim(y)) - q$rank
    if (size < 2L) stop("Too few samples for this many protected covariates.")
    share <- function(m) {
        s <- svd(m, 0L, 0L)$d[seq_len(size)]^2
        s / sum(s)
    }
    seen <- share(r)
    higher <- numeric(size)
    for (i in seq_len(permutations)) higher <- higher + (share(qr.resid(q, apply(r, 2L, sample))) >= seen)
    k <- sum(cummax(higher / permutations) <= 0.1)
    if (!k) return(c(factors = 0, share_of_variation = 0, batch_r2 = NA))
    s <- svd(r, nv = 0L)
    u <- .center(s$u[, seq_len(k), drop = FALSE])
    fit <- apply(u, 2L, function(v) stats::ave(v, batch))
    c(factors = k, share_of_variation = sum(s$d[seq_len(k)]^2) / sum(s$d^2), batch_r2 = sum(fit^2) / sum(u^2))
}

.jumps <- function(y, order, permutations, alpha, components = 5L, shortest = 5L) {
    if (!is.numeric(order) || anyNA(order) || anyDuplicated(order))
        stop("Change points need a numeric run order that is complete and unique across batches.")
    o <- base::order(order)
    z <- .pca(y[o, , drop = FALSE], components)$scores
    if (nrow(z) < 2L * shortest) stop("Change points need at least ", 2L * shortest, " samples.")
    split <- function(m) {
        n <- nrow(m)
        m <- .center(m)
        left <- seq_len(n - 1L)
        gain <- rowSums(apply(m, 2L, cumsum)[left, , drop = FALSE]^2) * n / (left * (n - left))
        at <- seq(shortest, n - shortest)
        at <- at[which.max(gain[at])]
        c(at, gain[at] / max(sum(m^2), 1e-300))
    }
    out <- list()
    todo <- list(c(0L, nrow(z)))
    while (length(todo)) {
        i <- todo[[length(todo)]]
        todo[[length(todo)]] <- NULL
        n <- i[2L] - i[1L]
        if (n < 2L * shortest) next
        part <- z[i[1L] + seq_len(n), , drop = FALSE]
        s <- split(part)
        hits <- sum(vapply(seq_len(permutations), function(k)
            split(part[sample(n), , drop = FALSE])[2L], numeric(1)) >= s[2L] - 1e-12)
        p <- (1 + hits) / (1 + permutations)
        # Short stretches get a smaller share of the error rate.
        if (p > alpha * n / nrow(z)) next
        at <- i[1L] + s[1L]
        out[[length(out) + 1L]] <- data.frame(position = at, after_sample = rownames(y)[o][at],
            after_run = order[o][at], r2 = s[2L], p_value = p)
        todo <- c(todo, list(c(i[1L], at), c(at, i[2L])))
    }
    if (!length(out)) return(data.frame(position = integer(), after_sample = character(), after_run = numeric(),
        r2 = numeric(), p_value = numeric()))
    out <- do.call(rbind, out)
    out <- out[base::order(out$position), ]
    rownames(out) <- NULL
    out
}

.repeats <- function(sample) {
    s <- as.character(sample)
    if (length(unique(s[!is.na(s)])) < 2L || !anyDuplicated(s[!is.na(s)]))
        stop("Replicate scores need at least two samples, one of them measured more than once.")
    s
}

# One-way intraclass correlation of every feature.
.icc <- function(y, sample) {
    s <- .repeats(sample)
    y <- y[!is.na(s), , drop = FALSE]
    s <- s[!is.na(s)]
    size <- as.vector(table(s))
    n <- nrow(y)
    k <- length(size)
    m <- rowsum(y, s) / size
    within <- colSums((y - m[match(s, rownames(m)), , drop = FALSE])^2) / (n - k)
    between <- colSums(size * sweep(m, 2L, colMeans(y))^2) / (k - 1)
    total <- between + ((n - sum(size^2) / n) / (k - 1) - 1) * within
    data.frame(icc = ifelse(total > 0, (between - within) / total, NA_real_), row.names = colnames(y))
}

# Quartet-style signal-to-noise ratio on two components weighted by their variation.
.snr <- function(y, sample) {
    s <- .repeats(sample)
    p <- .pca(y[!is.na(s), , drop = FALSE], 2L)
    s <- s[!is.na(s)]
    d <- as.matrix(stats::dist(sweep(p$scores, 2L, sqrt(p$share), "*")))^2
    up <- upper.tri(d)
    same <- outer(s, s, "==")[up]
    10 * log10(mean(d[up][!same]) / mean(d[up][same]))
}

#' Find jumps along the run
#'
#' Finds places where the main patterns of the data jump along the run order,
#' without using batch labels. The run is split where two means describe the
#' leading principal components best, and each part is split again while a
#' permutation test supports it. Gradual drift can also produce splits.
#'
#' @inheritParams detectBatch
#' @param order Name of the numeric run-order column, unique across batches.
#' @param alpha Error rate for the whole run; each stretch gets a share by its length.
#' @return A data frame with one row per jump: `after_run` is the last run before
#'   it, and `r2` the variation in that stretch that it explains.
#' @examples
#' se <- syntheticOmics(features = 60)
#' se$run <- seq_len(ncol(se))
#' set.seed(1)
#' changePoints(se, order = "run")
#' @export
changePoints <- function(x, colData = NULL, order = "order", permutations = 999L, alpha = 0.05, assay = 1L) {
    d <- .input(x, colData, assay)
    if (!order %in% names(d$meta)) stop("Column not found in the sample data: ", order, ".")
    .jumps(t(d$x), d$meta[[order]], permutations, alpha)
}
