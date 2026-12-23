# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# ANOSIM, MMD, variance components, missing values, unusual samples and raw counts.

.permP <- function(stat, code, permutations) {
    if (permutations < 1) stop("Supply a positive permutation count.")
    v <- stat(code)
    hits <- sum(vapply(seq_len(permutations), function(i) stat(sample(code)), numeric(1)) >= v - 1e-12)
    c(v, (1 + hits) / (1 + permutations))
}

.anosim <- function(y, batch, permutations) {
    code <- as.integer(batch)
    size <- tabulate(code)
    pairs <- nrow(y) * (nrow(y) - 1) / 2
    inside <- sum(size * (size - 1) / 2)
    if (!inside) stop("ANOSIM needs a batch with at least two samples.")
    d <- stats::dist(y)
    d[] <- rank(round(d, 12))
    d <- as.matrix(d)
    stat <- function(b) {
        z <- .ind(b)
        within <- sum(z * (d %*% z)) / 2
        ((pairs * (pairs + 1) / 2 - within) / (pairs - inside) - within / inside) / (pairs / 2)
    }
    stats::setNames(.permP(stat, code, permutations), c("anosim_r", "p_value"))
}

.mmd <- function(y, batch, permutations) {
    code <- as.integer(batch)
    size <- tabulate(code)
    if (min(size) < 2L) stop("Every batch needs at least two samples.")
    d <- as.matrix(stats::dist(y))^2
    width <- stats::median(d[lower.tri(d)])
    if (width <= 0) stop("Most samples are identical, so MMD has no width for its kernel.")
    kernel <- exp(-d / (2 * width))
    diag(kernel) <- 0
    count <- outer(size, size) - diag(size, length(size))
    stat <- function(b) {
        z <- .ind(b)
        m <- crossprod(z, kernel %*% z) / count
        gap <- outer(diag(m), diag(m), "+") - 2 * m
        mean(gap[upper.tri(gap)])
    }
    stats::setNames(.permP(stat, code, permutations), c("mmd2", "p_value"))
}

# REML shares of one random intercept per effect, and the residual last. Fisher scoring; an effect at zero stays
# there only while the slope says so.
.varShares <- function(y, effects) {
    n <- length(y)
    k <- length(effects) + 1L
    z <- cbind(do.call(cbind, effects), diag(n))
    own <- rep(seq_len(k), c(vapply(effects, ncol, 1L), n))
    state <- function(v) {
        inv <- chol2inv(chol(tcrossprod(sweep(z, 2L, sqrt(v[own]), "*"))))
        one <- colSums(inv)
        p <- inv - tcrossprod(one) / sum(one)
        list(value = log(sum(one)) - as.numeric(determinant(inv)$modulus) + sum(y * (p %*% y)), p = p)
    }
    v <- rep(stats::var(y) / k, k)
    floor <- c(rep(0, k - 1L), 1e-8 * mean((y - mean(y))^2))
    now <- state(v)
    for (iteration in seq_len(200L)) {
        g <- crossprod(z, now$p %*% z)
        slope <- as.vector(rowsum(as.vector(crossprod(z, now$p %*% y))^2 - diag(g), own))
        info <- unname(t(rowsum(t(rowsum(g^2, own)), own)))
        free <- v > floor | slope > 0
        e <- eigen(info[free, free, drop = FALSE], symmetric = TRUE)
        use <- e$values > 1e-10 * e$values[1L]
        u <- e$vectors[, use, drop = FALSE]
        step <- numeric(k)
        step[free] <- u %*% (crossprod(u, slope[free]) / e$values[use])
        for (half in 0.5^(0:29)) {
            new <- pmax(v + half * step, floor)
            after <- state(new)
            if (after$value < now$value) break
        }
        gain <- now$value - after$value
        if (!(gain > 0)) break
        v <- new
        now <- after
        if (gain < 1e-11) break
    }
    v / sum(v)
}

.pvca <- function(y, meta, names, threshold = 0.6, interactions = TRUE) {
    n <- nrow(y)
    groups <- lapply(stats::setNames(names, names), function(m) {
        if (anyNA(meta[[m]])) stop("The column '", m, "' has missing values.")
        code <- match(meta[[m]], unique(meta[[m]]))
        if (max(code) < 2L || max(code) == n) stop("'", m, "' needs at least two values, and one of them in several ",
            "samples. Group numeric covariates into classes first.")
        code
    })
    if (interactions && length(names) > 1L) for (i in utils::combn(names, 2L, simplify = FALSE)) {
        both <- groups[[i[1L]]] * n + groups[[i[2L]]]
        code <- match(both, unique(both))
        if (max(code) < n) groups[[paste(i, collapse = ":")]] <- code
    }
    e <- eigen(stats::cor(t(.center(y))), symmetric = TRUE)
    share <- pmax(e$values, 0) / sum(pmax(e$values, 0))
    keep <- seq_len(min(max(3L, sum(c(0, cumsum(share)[-n]) <= threshold)), n - 1L))
    parts <- vapply(keep, function(i) .varShares(e$vectors[, i], lapply(groups, .ind)), numeric(length(groups) + 1L))
    stats::setNames(as.vector(parts %*% share[keep]) / sum(share[keep]), c(names(groups), "residual"))
}

#' Share of variation explained by batch and other factors (PVCA)
#'
#' Principal variance component analysis (Li et al. 2009). Principal components of the correlation between samples are
#' kept until they explain the given share of the variation, at least three. A model with one random effect per factor,
#' and per pair of factors, splits each of them. The shares are averaged with the size of the components as weights and
#' add up to one. Results agree with the pvca package when both start from the same values; that package first
#' stabilises the variance with vsn.
#'
#' @inheritParams detectBatch
#' @param threshold Share of the variation that the principal components have to explain.
#' @param interactions Also estimate a share for every pair of factors.
#' @param corrected Optional corrected matrix, shown next to the original.
#' @return `batchPVCA()` gives a named vector of shares and `plotPVCA()` a ggplot.
#' @examples
#' se <- syntheticOmics(features = 60)
#' batchPVCA(se, protected = "group")
#' plotPVCA(se, protected = "group")
#' @export
batchPVCA <- function(x, colData = NULL, batch = "batch", protected = character(), threshold = 0.6,
                      interactions = TRUE, assay = 1L) {
    d <- .input(x, colData, assay)
    .columns(d$meta, batch, protected)
    if ("residual" %in% c(batch, protected)) stop("Rename the column 'residual', because the result uses this name.")
    .pvca(t(d$x), d$meta, unique(c(batch, protected)), threshold, interactions)
}

#' @rdname batchPVCA
#' @export
plotPVCA <- function(x, colData = NULL, batch = "batch", protected = character(), corrected = NULL, threshold = 0.6,
                     interactions = TRUE, assay = 1L) {
    d <- .input(x, colData, assay)
    sets <- c(list("Before correction" = d$x), if (!is.null(corrected)) list("After correction" = corrected))
    t <- do.call(rbind, lapply(names(sets), function(n) {
        v <- batchPVCA(sets[[n]], d$meta, batch, protected, threshold, interactions)
        data.frame(set = n, term = names(v), share = unname(v))
    }))
    t$set <- factor(t$set, names(sets))
    t$term <- factor(t$term, rev(unique(t$term)))
    t$kind <- ifelse(t$term == batch, "Batch", ifelse(t$term == "residual", "Not explained", "Other factors"))
    ggplot2::ggplot(t, ggplot2::aes(.data$share, .data$term, fill = .data$kind)) +
        ggplot2::geom_col(width = 0.55) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf(" %.1f%%", 100 * .data$share)), hjust = 0, size = 2.9,
            colour = "#191919") +
        ggplot2::facet_wrap(~set) +
        ggplot2::scale_fill_manual(values = c(Batch = "#f47230", "Other factors" = "#257de0",
            "Not explained" = "#b5b5b5"), guide = "none") +
        ggplot2::scale_x_continuous(labels = function(v) paste0(100 * v, "%"),
            expand = ggplot2::expansion(c(0, 0.2))) +
        ggplot2::labs(x = "Share of variation (PVCA)", y = NULL) + .theme() +
        ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' Is a value missing more often in some batches?
#'
#' Each feature gets a Cochran-Mantel-Haenszel test, which compares batches within groups of the protected covariates.
#' The overall test exchanges batch labels within these groups. Use `set.seed()` for reproducible p-values.
#'
#' @inheritParams detectBatch
#' @param x Measured values before imputation, with features in rows and `NA` where a value is missing, or a
#'   `SummarizedExperiment`.
#' @return A list with `features`, one test per feature, and `overall`, the share of features below q 0.05 and one
#'   p-value for the whole table.
#' @examples
#' se <- syntheticOmics(features = 60)
#' x <- SummarizedExperiment::assay(se)
#' x[1:10, se$batch == se$batch[1]][1:80] <- NA
#' missingByBatch(x, SummarizedExperiment::colData(se), permutations = 99)$overall
#' @export
missingByBatch <- function(x, colData = NULL, batch = "batch", protected = character(), permutations = 999L,
                           assay = 1L) {
    d <- .input(x, colData, assay, missing = TRUE)
    cols <- .columns(d$meta, batch, protected)
    code <- as.integer(cols$batch)
    k <- max(code)
    if (permutations < 1) stop("Supply a positive permutation count.")
    gone <- t(is.na(d$x)) + 0
    if (!any(gone > 0)) stop("The table has no missing values. Supply the values before imputation.")
    spans <- split(seq_along(code), .strata(cols$cov, length(code)))
    spans <- Filter(function(i) length(unique(code[i])) > 1L, spans)
    if (!length(spans)) stop("Batch and the protected covariates are fully confounded.")
    lost <- lapply(spans, function(i) colSums(gone[i, , drop = FALSE]))
    statistic <- function(b) {
        seen <- matrix(0, k - 1L, ncol(gone))
        var <- array(0, c(k - 1L, k - 1L, ncol(gone)))
        for (j in seq_along(spans)) {
            i <- spans[[j]]
            z <- outer(b[i], seq_len(k)[-1L], "==") + 0
            share <- colMeans(z)
            seen <- seen + crossprod(z, gone[i, , drop = FALSE]) - outer(share, lost[[j]])
            var <- var + outer(diag(share, k - 1L) - tcrossprod(share), lost[[j]] * (length(i) - lost[[j]]) /
                (length(i) - 1))
        }
        vapply(seq_len(ncol(gone)), function(f) {
            v <- matrix(var[, , f], k - 1L)
            if (!any(v != 0)) return(c(0, 0))
            e <- eigen(v, symmetric = TRUE)
            use <- e$values > 1e-12 * e$values[1L]
            c(sum(crossprod(e$vectors[, use, drop = FALSE], seen[, f])^2 / e$values[use]), sum(use))
        }, numeric(2))
    }
    s <- statistic(code)
    ok <- s[2L, ] > 0
    p <- ifelse(ok, stats::pchisq(s[1L, ], pmax(s[2L, ], 1), lower.tail = FALSE), NA_real_)
    hits <- sum(vapply(seq_len(permutations), function(i) mean(statistic(.shuffle(code, spans))[1L, ]),
        numeric(1)) >= mean(s[1L, ]) - 1e-12)
    each <- vapply(levels(cols$batch), function(b) colMeans(gone[cols$batch == b, , drop = FALSE]), numeric(ncol(gone)))
    each <- matrix(each, ncol(gone), dimnames = list(NULL, paste0("missing_", levels(cols$batch))))
    q <- stats::p.adjust(p, "BH")
    list(features = data.frame(missing = colMeans(gone), statistic = ifelse(ok, s[1L, ], NA_real_), p_value = p,
            bh_q = q, each, row.names = rownames(d$x), check.names = FALSE),
        overall = c(features_below_q05 = mean(q[ok] < 0.05), p_value = (1 + hits) / (1 + permutations)))
}

#' Samples that are unusual within their own batch
#'
#' Every feature is compared with its median in the batch (and in the group of the protected covariates, when every
#' batch holds five or more samples of each group it has). A sample can stand out by its level (mean of the middle half
#' of the differences), its spread (interquartile range) or its distance (root mean square, which a few extreme
#' features raise). Scores are robust z values.
#'
#' In simulated clean studies, 4% to 11% had such a sample at the default `alpha`, and up to 20% when one source of
#' variation dominated. Only clear outliers are found, and strong biology that is not named in `protected` can look unusual.
#'
#' @inheritParams detectBatch
#' @param x As in [detectBatch()]; missing values are allowed.
#' @param alpha Share of clean studies in which a sample may be called unusual.
#' @return A data frame with one row per sample: the three scores, the `threshold`, whether the sample is `unusual`, and
#'   the `reason`.
#' @examples
#' x <- SummarizedExperiment::assay(se <- syntheticOmics(features = 60))
#' x[, 3] <- x[, 3] + 4
#' subset(outlierSamples(x, SummarizedExperiment::colData(se)), unusual)
#' @export
outlierSamples <- function(x, colData = NULL, batch = "batch", protected = character(), alpha = 0.05, assay = 1L) {
    d <- .input(x, colData, assay, missing = TRUE)
    cols <- .columns(d$meta, batch, protected)
    code <- as.integer(cols$batch)
    if (min(tabulate(code)) < 5L) stop("Every batch needs at least five samples to tell what is usual in it.")
    if (any(colSums(!is.na(d$x)) < 10L)) stop("Every sample needs at least ten measured values.")
    cell <- as.integer(interaction(code, .strata(cols$cov, length(code)), drop = TRUE))
    if (min(tabulate(cell)) < 5L) cell <- code
    r <- d$x
    for (i in split(seq_along(cell), cell))
        r[, i] <- r[, i] - apply(r[, i, drop = FALSE], 1L, stats::median, na.rm = TRUE)
    score <- t(apply(r, 2L, function(v) {
        v <- v[!is.na(v)]
        q <- stats::quantile(v, c(0.25, 0.75), names = FALSE)
        # The median would often be exactly zero, because some samples are the median of their batch.
        c(level = mean(v[v >= q[1L] & v <= q[2L]]), spread = log(max(q[2L] - q[1L], 1e-300)),
            distance = log(max(sqrt(mean(v^2)), 1e-300)))
    }))
    gap <- score - apply(score, 2L, function(v) stats::ave(v, cell, FUN = stats::median))
    # The median of few samples lies close to them, so their differences look too small.
    size <- abs(gap) / sqrt(1 - 1 / tabulate(cell)[cell])
    width <- 1.4826 * apply(size, 2L, stats::median)
    # One strong source of variation gives spread and distance a long upper tail.
    for (k in 2:3) if (any(gap[, k] > 0)) width[k] <- max(width[k], 1.4826 * stats::median(size[gap[, k] > 0, k]))
    z <- sweep(gap, 2L, ifelse(width > 0, width, Inf), "/")
    # The median absolute deviation is as precise as a standard deviation of 37% of the samples.
    n <- length(cell)
    limit <- stats::qt(alpha / (6 * n), max(1, 0.37 * (n - max(cell))), lower.tail = FALSE)
    out <- cbind(abs(z[, 1:2, drop = FALSE]), z[, 3L, drop = FALSE]) > limit
    data.frame(z, threshold = limit, unusual = rowSums(out) > 0,
        reason = apply(out, 1L, function(v) toString(colnames(z)[v])), row.names = colnames(d$x))
}

#' Test of batch for every gene on raw counts
#'
#' Quasi-likelihood F tests of edgeR, with the protected covariates in the model. The Python package runs the same test
#' through InMoose.
#'
#' @inheritParams detectBatch
#' @param x Raw counts with genes in rows, or a `SummarizedExperiment`.
#' @return A data frame with one row per gene: `F`, `p_value` and `bh_q`. Genes without counts get `NA`.
#' @examples
#' if (requireNamespace("edgeR", quietly = TRUE)) {
#'     counts <- matrix(rnbinom(1200, mu = 50, size = 5), 100)
#'     head(countBatchTests(counts, data.frame(batch = rep(c("a", "b"), 6))))
#' }
#' @export
countBatchTests <- function(x, colData = NULL, batch = "batch", protected = character(), assay = 1L) {
    d <- .input(x, colData, assay)
    if (any(d$x < 0) || any(d$x != floor(d$x))) stop("These tests need raw, nonnegative integer counts.")
    if (any(colSums(d$x) == 0)) stop("Every sample needs counts.")
    cols <- .columns(d$meta, batch, protected)
    if (checkDesign(d$meta, batch, protected)$status == "confounded")
        stop("Batch and the protected covariates are fully confounded.")
    .need("edgeR")
    base <- .covDesign(cols$cov, ncol(d$x))
    design <- cbind(base, stats::model.matrix(~cols$batch)[, -1L, drop = FALSE])
    if (qr(design)$rank < ncol(design)) stop("Some protected covariates say the same thing. Leave one of them out.")
    keep <- rowSums(d$x) > 0
    y <- edgeR::calcNormFactors(edgeR::DGEList(d$x[keep, , drop = FALSE]))
    test <- edgeR::glmQLFTest(edgeR::glmQLFit(y, design), coef = seq(ncol(base) + 1L, ncol(design)))$table
    out <- data.frame(F = rep(NA_real_, nrow(d$x)), p_value = NA_real_, row.names = rownames(d$x))
    out[keep, ] <- test[c("F", "PValue")]
    out$bh_q <- stats::p.adjust(out$p_value, "BH")
    out
}

#' Precision of each feature in repeated QC samples
#'
#' Relative standard deviation of the QC samples, and the D-ratio: their standard deviation divided by that of the study
#' samples (Broadhurst et al. 2018). Both are in percent and lower is better.
#'
#' @inheritParams detectBatch
#' @param x Intensities, not log values, with features in rows, or a `SummarizedExperiment`.
#' @param reference Name of the logical column marking the QC samples.
#' @return A data frame with `qc_rsd_pct` and `d_ratio_pct`.
#' @examples
#' x <- matrix(rlnorm(120, 5), 10)
#' qcMetrics(x, data.frame(reference = rep(c(TRUE, FALSE, FALSE), 4)))
#' @export
qcMetrics <- function(x, colData = NULL, reference = "reference", assay = 1L) {
    d <- .input(x, colData, assay)
    qc <- .flags(d$meta, reference)
    if (sum(qc) < 2L || sum(!qc) < 2L) stop("Supply at least two QC samples and two study samples.")
    if (any(d$x < 0)) stop("Use nonnegative intensities and not log values.")
    r <- d$x[, qc, drop = FALSE]
    s <- apply(r, 1L, stats::sd)
    percent <- function(by) ifelse(by > 0, 100 * s / by, NA_real_)
    data.frame(qc_rsd_pct = percent(rowMeans(r)), d_ratio_pct = percent(apply(d$x[, !qc, drop = FALSE], 1L, stats::sd)),
        row.names = rownames(d$x))
}

.permdisp <- function(y, batch, permutations) {
    .need("vegan")
    t <- vegan::permutest(vegan::betadisper(stats::dist(y), batch), permutations = permutations)$tab
    c(F = t[1L, "F"], p_value = t[1L, "Pr(>F)"])
}

# Shares per feature. Categorical columns are random effects and numeric ones fixed effects. Every feature is fitted from
# scratch: fitExtractVarPartModel() starts from an earlier fit, which can leave a share at zero.
.varPart <- function(y, batch, cov) {
    .need("variancePartition")
    .need("lme4")
    info <- c(list(batch), as.list(cov))
    names(info) <- paste0("t", seq_along(info))
    text <- !vapply(info, is.numeric, logical(1))
    term <- ifelse(text, sprintf("(1|%s)", names(info)), names(info))
    model <- stats::reformulate(term, "value")
    info[!text] <- lapply(info[!text], function(v) as.vector(scale(v)))
    data <- data.frame(info)
    v <- vapply(seq_len(ncol(y)), function(j) {
        if (max(y[, j]) == min(y[, j])) return(rep(NA_real_, length(info) + 1L))
        data$value <- as.vector(scale(y[, j]))
        fit <- suppressWarnings(suppressMessages(lme4::lmer(model, data, REML = FALSE,
            control = lme4::lmerControl(calc.derivs = FALSE, check.conv.singular = "ignore"))))
        variancePartition::calcVarPart(fit)[c(names(info), "Residuals")]
    }, numeric(length(info) + 1L))
    # A protected column may itself be called batch.
    out <- c(if ("batch" %in% names(cov)) "batch_tested" else "batch", names(cov), "Residuals")
    data.frame(matrix(t(v), ncol(y), dimnames = list(colnames(y), out)), check.names = FALSE)
}
