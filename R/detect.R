# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Internal functions take samples in rows, matching the Python implementation.
.center <- function(y) sweep(y, 2L, colMeans(y))

.partial <- function(y, batch, cov = NULL) {
    base <- .covDesign(cov, nrow(y))
    z <- stats::model.matrix(~batch)[, -1L, drop = FALSE]
    q0 <- qr(base)
    q1 <- qr(cbind(base, z))
    if (q0$rank < ncol(base) || q1$rank < ncol(base) + ncol(z))
        stop("Design is rank deficient; check confounding and redundant covariates.")
    df <- nrow(y) - q1$rank
    if (df < 1L) stop("Insufficient residual degrees of freedom: too few samples for this many batches and groups.")
    y <- .center(y)
    rss0 <- colSums(qr.resid(q0, y)^2)
    rss1 <- colSums(qr.resid(q1, y)^2)
    total <- colSums(y^2)
    list(rss0 = rss0, rss1 = rss1, total = total, df = df, df0 = nrow(y) - q0$rank,
        k = ncol(z))
}

.shares <- function(y, batch, cov = NULL) {
    p <- .partial(y, batch, cov)
    c(batch_share_total = (sum(p$rss0) - sum(p$rss1)) / sum(p$total),
        batch_share_remaining = 1 - sum(p$rss1) / sum(p$rss0),
        adjusted_batch_share_remaining = 1 - (sum(p$rss1) / p$df) / (sum(p$rss0) / p$df0))
}

.pca <- function(y, k = 30L) {
    s <- svd(.center(y), nv = 0L)
    if (sum(s$d^2) <= 0) stop("PCA requires variation.")
    k <- min(k, sum(s$d > s$d[1L] * 1e-10))
    u <- s$u[, seq_len(k), drop = FALSE]
    sgn <- sign(u[cbind(max.col(t(abs(u)), "first"), seq_len(k))])
    scores <- sweep(u, 2L, s$d[seq_len(k)] * sgn, "*")
    dimnames(scores) <- list(rownames(y), paste0("PC", seq_len(k)))
    list(scores = scores, share = s$d[seq_len(k)]^2 / sum(s$d^2))
}

.strata <- function(cov, n) {
    if (is.null(cov)) return(rep(1L, n))
    num <- vapply(cov, function(v) is.numeric(v) && length(unique(v)) > 10L, logical(1))
    if (any(num)) stop("Permutation needs categorical covariates; bin or drop ",
        toString(names(cov)[num]), ".")
    as.integer(factor(do.call(paste, c(lapply(cov, as.character), sep = "\r"))))
}

.shuffle <- function(b, spans) {
    for (i in spans) b[i] <- b[i][sample.int(length(i))]
    b
}

.permTests <- function(y, batch, cov, permutations) {
    n <- nrow(y)
    code <- as.integer(batch)
    spans <- split(seq_len(n), .strata(cov, n))
    if (!any(vapply(spans, function(i) length(unique(code[i])) > 1L, logical(1))))
        stop("No stratum contains two batches, so labels cannot be exchanged.")
    q <- nlevels(batch) - 1L
    df <- n - length(spans) - q
    if (df < 1L) stop("Insufficient residual degrees of freedom: too few samples for this many batches and groups.")
    within <- function(m) {
        for (i in spans) m[i, ] <- .center(m[i, , drop = FALSE])
        m
    }
    r <- within(y)
    ss <- colSums(r^2)
    use <- ss > .Machine$double.eps * colSums(y^2) * n
    if (!any(use)) stop("No feature varies within strata.")
    r <- r[, use, drop = FALSE]
    ss <- ss[use]
    score <- function(b) {
        s <- svd(within(outer(b, seq_len(q) + 1L, "==") + 0), nv = 0L)
        u <- s$u[, s$d > 1e-9 * max(s$d[1L], 1), drop = FALSE]
        e <- colSums(crossprod(u, r)^2)
        c(mean(e / ss), max(e / ss), sum(e) / sum(ss))
    }
    st <- rbind(score(code), t(vapply(seq_len(permutations),
        function(i) score(.shuffle(code, spans)), numeric(3))))
    rk <- apply(-round(st, 12), 2L, rank, ties.method = "max")
    best <- pmin(rk[, 1L], rk[, 2L])
    v <- st[1L, 3L]
    c(dense_r2 = st[1L, 1L], sparse_r2 = st[1L, 2L], permanova_r2 = v,
        permanova_F = v / q / ((1 - v) / df), dense_p = rk[1L, 1L] / nrow(st),
        sparse_p = rk[1L, 2L] / nrow(st), omnibus_p = mean(best <= best[1L]),
        permanova_p = rk[1L, 3L] / nrow(st))
}

.ind <- function(code) outer(code, seq_len(max(code)), "==") + 0

.dispersion <- function(y, batch, cov, permutations) {
    if (min(table(batch)) < 2L) stop("Every batch needs at least two samples.")
    g <- .strata(cov, nrow(y))
    code <- as.integer(batch)
    spans <- Filter(function(i) sum(table(code[i]) > 1L) > 1L, split(seq_along(g), g))
    if (!length(spans)) stop("No stratum has replicated samples in two batches.")
    rows <- unlist(spans, use.names = FALSE)
    y <- y[rows, , drop = FALSE]
    g <- g[rows]
    lab <- as.integer(factor(code[rows], unique(code[rows])))
    spans <- split(seq_along(g), g)
    cells <- function(l) as.integer(factor(l * (max(g) + 1) + g))
    z <- .ind(cells(lab))
    size <- colSums(z)
    r <- (y - sweep(z, 2L, size, "/") %*% crossprod(z, y)) *
        sqrt(size / pmax(size - 1, 1))[max.col(z)]
    stat <- function(gram, l) {
        z <- .ind(cells(l))
        size <- colSums(z)
        cell <- max.col(z)
        w <- sweep(z, 2L, size, "/")
        inner <- gram %*% w
        sq <- diag(gram) - 2 * inner[cbind(seq_along(cell), cell)] + colSums(w * inner)[cell]
        use <- size[cell] > 1
        d <- sqrt(pmax(sq, 0) * size[cell] / pmax(size[cell] - 1, 1))
        v <- ifelse(use, d, 0)
        b <- .ind(l)[, -1L, drop = FALSE] * use
        for (i in spans) {
            j <- i[use[i]]
            if (length(j)) {
                v[j] <- v[j] - mean(v[j])
                b[j, ] <- .center(b[j, , drop = FALSE])
            }
        }
        s <- svd(b, nv = 0L)
        u <- s$u[, s$d > 1e-9 * max(s$d[1L], 1), drop = FALSE]
        between <- sum(crossprod(u, v)^2)
        df <- sum(use) - length(spans) - ncol(u)
        if (df < 1 || !ncol(u)) return(list(F = NA_real_))
        list(F = between / ncol(u) / ((sum(v^2) - between) / df), spread = tapply(d[use], l[use], mean))
    }
    obs <- stat(tcrossprod(y), lab)
    if (!is.finite(obs$F)) stop("Insufficient replication to compare spread.")
    null <- tcrossprod(r)
    perm <- vapply(seq_len(permutations), function(i) stat(null, .shuffle(lab, spans))$F, numeric(1))
    c(F = obs$F, p_value = (1 + sum(is.na(perm) | perm >= obs$F - 1e-12)) / (1 + permutations),
        max_min_spread_ratio = max(obs$spread) / min(obs$spread))
}

.silhouette <- function(y, batch) {
    d <- as.matrix(stats::dist(y))
    z <- .ind(as.integer(batch))
    size <- colSums(z)
    own <- cbind(seq_len(nrow(y)), as.integer(batch))
    s <- d %*% z
    a <- s[own] / pmax(1, size[as.integer(batch)] - 1)
    m <- sweep(s, 2L, size, "/")
    m[own] <- Inf
    b <- apply(m, 1L, min)
    ifelse(size[as.integer(batch)] > 1 & pmax(a, b) > 0, (b - a) / pmax(a, b), 0)
}

.gpca <- function(y, batch, permutations) {
    y <- .center(y)
    top <- svd(y, 0L, 0L)$d[1L]^2
    delta <- function(b) {
        s <- crossprod(.ind(b), y)
        if (sqrt(sum(s^2)) <= .Machine$double.eps * sqrt(top) * nrow(y)) return(0)
        sum((y %*% svd(s, 0L, 1L)$v)^2) / top
    }
    code <- as.integer(batch)
    d <- delta(code)
    hits <- sum(vapply(seq_len(permutations), function(i) delta(sample(code)), numeric(1)) >= d - 1e-12)
    c(delta = d, p_value = (1 + hits) / (1 + permutations))
}

.energy <- function(y, batch, permutations) {
    d <- as.matrix(stats::dist(y))
    code <- as.integer(batch)
    size <- tabulate(code)
    if (min(size) < 2L) stop("Every batch needs at least two samples.")
    total <- sum(d) / (2 * nrow(y))
    stat <- function(b) {
        z <- .ind(b)
        1 - sum(colSums(z * (d %*% z)) / (2 * size)) / total
    }
    e <- stat(code)
    hits <- sum(vapply(seq_len(permutations), function(i) stat(sample(code)), numeric(1)) >= e - 1e-12)
    c(energy_r2 = e, p_value = (1 + hits) / (1 + permutations))
}

.lisi <- function(y, batch, perplexity = 30) {
    d <- as.matrix(stats::dist(y))
    code <- as.integer(batch)
    k <- min(nrow(y) - 1L, floor(3 * perplexity))
    target <- min(perplexity, k / 3)
    if (target < 2) stop("Too few samples for LISI.")
    vapply(seq_len(nrow(y)), function(i) {
        nb <- setdiff(order(d[i, ]), i)[seq_len(k)]
        v <- d[i, nb] - d[i, nb[1L]]
        lo <- 0
        hi <- Inf
        beta <- 1 / max(mean(v), 1e-12)
        for (it in seq_len(60L)) {
            w <- exp(-v * beta)
            w <- w / sum(w)
            gap <- -sum(w[w > 0] * log(w[w > 0])) - log(target)
            if (abs(gap) < 1e-5) break
            if (gap > 0) {
                lo <- beta
                beta <- if (is.infinite(hi)) beta * 2 else (beta + hi) / 2
            } else {
                hi <- beta
                beta <- (beta + lo) / 2
            }
        }
        1 / sum(rowsum(w, code[nb])^2)
    }, numeric(1))
}

.knnReject <- function(y, batch, alpha = 0.05) {
    code <- as.integer(batch)
    freq <- tabulate(code) / length(code)
    k <- max(10L, as.integer(length(code) / length(freq) / 4))
    if (k >= nrow(y)) stop("Too few samples for the neighbourhood size.")
    d <- as.matrix(stats::dist(y))
    st <- vapply(seq_len(nrow(y)), function(i) {
        n <- tabulate(code[order(d[i, ])[seq_len(k)]], length(freq))
        sum((n - k * freq)^2 / (k * freq))
    }, numeric(1))
    mean(stats::pchisq(st, length(freq) - 1, lower.tail = FALSE) < alpha)
}

.featureF <- function(y, batch, cov) {
    p <- .partial(y, batch, cov)
    ok <- p$rss0 > .Machine$double.eps * p$total
    r2 <- ifelse(ok, 1 - p$rss1 / p$rss0, NA_real_)
    f <- r2 / (1 - r2) * p$df / p$k
    pv <- stats::pf(f, p$k, p$df, lower.tail = FALSE)
    data.frame(partial_r2 = r2, F = f, p_value = pv, bh_q = stats::p.adjust(pv, "BH"),
        row.names = colnames(y))
}

.featureScale <- function(y, batch) {
    if (min(table(batch)) < 3L) stop("Every batch needs at least three samples.")
    z <- y
    for (b in levels(batch)) {
        i <- batch == b
        z[i, ] <- abs(sweep(y[i, , drop = FALSE], 2L, apply(y[i, , drop = FALSE], 2L, stats::median)))
    }
    .featureF(z, batch, NULL)[c("F", "p_value", "bh_q")]
}

.kruskal <- function(y, batch) {
    r <- apply(y, 2L, rank)
    n <- nrow(y)
    m <- rowsum(r, as.integer(batch)) / as.vector(table(batch))
    h <- (n - 1) * colSums(as.vector(table(batch)) * (m - (n + 1) / 2)^2) / colSums((r - (n + 1) / 2)^2)
    p <- stats::pchisq(h, nlevels(batch) - 1, lower.tail = FALSE)
    data.frame(H = h, p_value = p, bh_q = stats::p.adjust(p, "BH"), row.names = colnames(y))
}

.detectDefault <- c("adaptive", "variance", "pcr", "dispersion", "silhouette", "feature_f", "feature_scale")
.detectAll <- c(.detectDefault, "gpca", "kruskal", "energy", "lisi", "knn_rejection", "classifier", "sva_factors",
    "change_points", "icc", "snr", "anosim", "mmd", "pvca")
# These need another package, so "all" leaves them out.
.detectPackages <- c("permdisp", "variancePartition")

#' Detect batch effects
#'
#' Runs one or more detection methods and returns a single tidy table. The
#' default `adaptive` test permutes batch labels within strata of the protected
#' covariates and combines a statistic for widespread shifts with one for
#' shifts in a few features. Samples must be independent.
#'
#' Use `set.seed()` for reproducible permutation p-values. The dispersion test
#' is slightly liberal when batch-by-group cells are very small.
#'
#' @param x A numeric matrix with features in rows and samples in columns, or a
#'   `SummarizedExperiment`, on an analysis scale such as log2.
#' @param colData Sample metadata; not needed for a `SummarizedExperiment`.
#' @param batch Name of the batch column.
#' @param protected Names of covariates whose effects must be kept.
#' @param methods Method ids, "all", or NULL for the default set. See
#'   [listMethods()]. `permdisp` and `variancePartition` need the vegan and
#'   variancePartition packages, and "all" leaves them out.
#' @param permutations Number of permutations.
#' @param alpha Level used for the overall call.
#' @param order Run-order column, used by `change_points`.
#' @param sample Column that is equal for repeats of one sample, used by `icc` and `snr`.
#' @param assay Assay index or name for a `SummarizedExperiment`.
#' @return A list of class `BatchDetection` with `table`, `features` (per-feature
#'   results), `design` and `detected`.
#' @examples
#' se <- syntheticOmics(features = 60)
#' set.seed(1)
#' detectBatch(se, protected = "group", permutations = 99)
#' @export
detectBatch <- function(x, colData = NULL, batch = "batch", protected = character(),
                        methods = NULL, permutations = 999L, alpha = 0.05,
                        order = "order", sample = "sample", assay = 1L) {
    d <- .input(x, colData, assay)
    y <- t(d$x)
    cols <- .columns(d$meta, batch, protected)
    b <- cols$batch
    cov <- cols$cov
    if (is.null(methods)) methods <- .detectDefault
    if (identical(methods, "all")) methods <- .detectAll
    bad <- setdiff(methods, c(.detectAll, .detectPackages))
    if (length(bad)) stop("Unknown detection methods: ", toString(bad), ".")
    features <- list()
    pcs <- NULL
    if (any(c("silhouette", "lisi", "knn_rejection") %in% methods)) pcs <- .pca(y)$scores
    need <- function(column, m) {
        if (!column %in% names(d$meta)) stop("'", m, "' needs the column '", column, "' in the sample data.")
        d$meta[[column]]
    }
    run <- function(m) {
        if (m == "variancePartition") {
            features[[m]] <<- .varPart(y, b, cov)
            return(colMeans(features[[m]], na.rm = TRUE))
        }
        if (m == "icc") {
            features$icc <<- .icc(y, need(sample, m))
            return(c(median_icc = stats::median(features$icc$icc, na.rm = TRUE)))
        }
        if (m %in% c("feature_f", "feature_scale", "kruskal")) {
            out <- switch(m, feature_f = .featureF(y, b, cov), feature_scale = .featureScale(y, b),
                kruskal = .kruskal(y, b))
            features[[m]] <<- out
            return(c(features_below_q05 = mean(out$bh_q < 0.05, na.rm = TRUE)))
        }
        switch(m,
            adaptive = .permTests(y, b, cov, permutations),
            variance = .shares(y, b, cov),
            pcr = {
                p <- .pca(y, nrow(y))
                k <- min(which(cumsum(p$share) >= 0.9 - 1e-12))
                c(.shares(p$scores[, seq_len(k), drop = FALSE], b, cov),
                    retained_fraction = sum(p$share[seq_len(k)]), components = k)
            },
            dispersion = .dispersion(y, b, cov, permutations),
            silhouette = c(mean_silhouette = mean(.silhouette(pcs, b))),
            gpca = .gpca(y, b, permutations),
            energy = .energy(y, b, permutations),
            lisi = c(median_lisi = stats::median(.lisi(pcs, b)),
                best_possible = 1 / sum((table(b) / length(b))^2)),
            knn_rejection = c(rejection_rate = .knnReject(pcs, b)),
            classifier = .classifier(y, b, permutations),
            sva_factors = .hiddenFactors(y, b, cov),
            change_points = {
                j <- .jumps(y, need(order, m), permutations, alpha)
                c(jumps = nrow(j), largest_r2 = max(0, j$r2))
            },
            anosim = .anosim(y, b, permutations),
            mmd = .mmd(y, b, permutations),
            pvca = .pvca(y, d$meta, unique(c(batch, protected))),
            permdisp = .permdisp(y, b, permutations),
            snr = c(decibels = .snr(y, need(sample, m))))
    }
    free <- c("silhouette", "gpca", "kruskal", "energy", "lisi", "knn_rejection", "feature_scale", "classifier",
        "anosim", "mmd", "permdisp")
    rows <- lapply(methods, function(m) tryCatch({
        v <- run(m)
        data.frame(method = m, metric = names(v), value = unname(v),
            status = ifelse(is.finite(v), "ok", "undefined"),
            note = paste(c(if (length(protected) && m %in% free) "not adjusted for protected covariates",
                if (m == "feature_scale" && min(table(b)) < 10L) "often wrong with fewer than ten samples in a batch"),
                collapse = "; "))
    }, error = function(e) data.frame(method = m, metric = NA_character_, value = NA_real_,
        status = "ineligible", note = conditionMessage(e))))
    tab <- do.call(rbind, rows)
    rownames(tab) <- NULL
    p <- tab$value[tab$method == "adaptive" & tab$metric %in% "omnibus_p"]
    structure(list(table = tab, features = features, design = checkDesign(d$meta, batch, protected),
        detected = if (length(p)) p < alpha else NA), class = "BatchDetection")
}

#' @export
print.BatchDetection <- function(x, ...) {
    cat("Batch detection: design ", x$design$status, ", detected ", x$detected, "\n", sep = "")
    print(x$table, row.names = FALSE)
    invisible(x)
}
