# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Local-linear smoothing of QC samples against run order, clamped outside the QC range.
.qcDrift <- function(y, batch, ref, order) {
    m <- t(vapply(levels(batch), function(b) colMeans(y[batch == b & ref, , drop = FALSE]), numeric(ncol(y))))
    target <- colMeans(m)
    for (b in levels(batch)) {
        i <- which(batch == b & ref)
        if (length(unique(order[i])) < 4L) stop("Need four distinct numeric QC run orders per batch.")
        g <- sort(unique(order[i]))
        curve <- rowsum(y[i, , drop = FALSE], order[i]) / as.vector(table(order[i]))
        k <- max(4L, length(g) %/% 2L + 1L)
        fit <- t(vapply(g, function(t0) {
            d <- abs(g - t0)
            w <- pmax(0, 1 - (d / sort(d)[k])^3)^3
            stats::lm.wfit(cbind(1, g - t0), curve, w)$coefficients[1L, ]
        }, numeric(ncol(y))))
        j <- which(batch == b)
        t1 <- pmin(pmax(order[j], g[1L]), g[length(g)])
        lo <- findInterval(t1, g, rightmost.closed = TRUE)
        w <- (t1 - g[lo]) / (g[lo + 1L] - g[lo])
        drift <- (1 - w) * fit[lo, , drop = FALSE] + w * fit[lo + 1L, , drop = FALSE]
        y[j, ] <- y[j, ] - sweep(drift, 2L, target)
    }
    y
}

.qcSpline <- function(x, batch, ref, order) {
    .need("pmp")
    if (any(tapply(ref, batch, sum) < 5L)) stop("'qc_spline' needs at least five QC samples per batch.")
    o <- base::order(order)
    out <- x
    # Hold the curve flat beyond the first and last QC sample; extending it can add more error than it removes.
    for (l in unique(batch)) {
        i <- batch == l
        order[i] <- pmin(pmax(order[i], min(order[i & ref])), max(order[i & ref]))
    }
    # pmp works on positive intensities and on samples in run order.
    out[, o] <- log2(as.matrix(pmp::QCRSC(2^x[, o], order = order[o], batch = as.character(batch)[o],
        classes = ifelse(ref, "QC", "Sample")[o], minQC = 5)))
    if (anyNA(out) && !anyNA(x)) stop("pmp could not fit a curve for some features; try 'qc_drift'.")
    out
}

.tiger <- function(x, batch, ref, order) {
    .need("TIGERr")
    d <- data.frame(id = colnames(x), type = ifelse(ref, "QC", "Sample"), b = as.character(batch), order = order,
        t(2^x), check.names = FALSE)
    names(d)[-(1:4)] <- paste0("f", seq_len(nrow(x)))
    # TIGER trains on four fifths of the QC samples of a batch. With five or fewer left, its forests complain once per
    # feature, but not on Windows, where they run in another process. So count the samples, and say it once.
    utils::capture.output(r <- withCallingHandlers(suppressMessages(TIGERr::run_TIGER(d, d[ref, ], "id", "type",
        "b", "order", parallel.cores = 1)), warning = function(w) {
        if (grepl("five or fewer unique values", conditionMessage(w))) invokeRestart("muffleWarning")
    }))
    if (any(table(d$b[ref]) < 8L))
        warning("TIGER had very few QC samples to learn from in some batches; treat the result with care.", call. = FALSE)
    out <- log2(t(as.matrix(r[match(d$id, r$id), names(d)[-(1:4)]])))
    dimnames(out) <- dimnames(x)
    out
}

# Random-forest QC correction after the SERRF publication: the error of each feature is learned from
# correlated features and run order in QC samples, and predicted for study samples.
.serrf <- function(y, batch, ref, order, neighbors = 10L, trees = 200L) {
    .need("ranger")
    out <- y
    target <- colMeans(y[ref, , drop = FALSE])
    neighbors <- min(neighbors, ncol(y) - 1L)
    scaled <- function(m) {
        m <- .center(m)
        s <- sqrt(colMeans(m^2))
        sweep(m, 2L, ifelse(s > 0, s, 1), "/")
    }
    for (l in levels(batch)) {
        q <- which(batch == l & ref)
        s <- which(batch == l & !ref)
        if (length(q) < 8L) stop("'serrf' needs at least eight QC samples in every batch.")
        if (length(s) < 3L) stop("'serrf' needs at least three study samples in every batch.")
        zq <- scaled(y[q, , drop = FALSE])
        zs <- scaled(y[s, , drop = FALSE])
        # Neighbours must track the feature in both QC and study samples.
        shared <- pmin(abs(crossprod(zq)) / length(q), abs(crossprod(zs)) / length(s))
        diag(shared) <- -1
        when <- (order - mean(order[q])) / max(sqrt(mean((order[q] - mean(order[q]))^2)), 1e-12)
        for (j in seq_len(ncol(y))) {
            top <- base::order(-shared[, j])[seq_len(neighbors)]
            a <- cbind(zq[, top, drop = FALSE], when[q])
            b <- cbind(zs[, top, drop = FALSE], when[s])
            colnames(a) <- colnames(b) <- paste0("v", seq_len(ncol(a)))
            m <- mean(y[q, j])
            fit <- ranger::ranger(x = a, y = y[q, j] - m, num.trees = trees, mtry = ncol(a), min.bucket = 3L, seed = 1L)
            # Out-of-bag predictions keep the precision of the QC samples honest.
            out[q, j] <- y[q, j] - fit$predictions - m + target[j]
            out[s, j] <- y[s, j] - stats::predict(fit, b)$predictions - m + target[j]
        }
    }
    out
}

.batchCorr <- function(x, batch, ref, order) {
    .need("batchCorr")
    if (any(tapply(ref, batch, sum) < 5L)) stop("'batchcorr' needs at least five QC samples per batch.")
    # batchCorr works on intensities, with samples in rows and in run order.
    o <- base::order(order)
    y <- t(2^x[, o, drop = FALSE])
    colnames(y) <- paste0("f", seq_len(ncol(y)))
    group <- ifelse(ref[o], "QC", "Sample")
    b <- as.character(batch)[o]
    if (ncol(y) < 7L) stop("'batchcorr' needs at least seven features to cluster.")
    # batchCorr loses every cluster model if the first one it tries fails, which flexible models do on
    # small panels. Starting with the simplest avoids that without leaving any out.
    shapes <- c("VII", "VVI", "VEI", "VEE", "VEV", "VVE", "VVV")
    few <- character()
    for (l in unique(b)) {
        i <- b == l
        run <- function(shapes, clusters) {
            utils::capture.output(fit <- suppressMessages(batchCorr::correctDrift(y[i, , drop = FALSE],
                injections = order[o][i], sampleGroups = group[i], QCID = "QC", modelNames = shapes,
                G = clusters, report = FALSE)))
            fit
        }
        # Its default of at least five clusters can be too many for a small panel.
        fit <- tryCatch(run(shapes, seq(5L, min(35L, ncol(y) - 1L), 10L)), error = function(e) {
            few <<- c(few, l)
            tryCatch(run(shapes[1:3], 2:4), error = function(e) stop("batchCorr could not cluster the features in ",
                "batch ", l, "; the panel may be too small or too uniform. Try 'qc_drift' or 'qc_spline'.",
                call. = FALSE))
        })
        y[i, ] <- fit$TestFeatsCorr[, colnames(y), drop = FALSE]
    }
    if (length(few)) warning("batchCorr could not fit five or more feature clusters in batch ", toString(few),
        ", so two to four were used there.", call. = FALSE)
    n <- batchCorr::normalizeBatches(peakTableCorr = y, batches = b, sampleGroup = group, refGroup = "QC",
        population = "Sample")
    out <- x
    out[, o] <- log2(t(n$peakTable))
    out
}

.qcRfsc <- function(y, ref, order, trees = 500L) {
    .need("ranger")
    if (sum(ref) < 5L) stop("'qc_rfsc' needs at least five QC samples.")
    raw <- 2^y
    place <- data.frame(place = rank(order, ties.method = "first"))
    for (j in seq_len(ncol(y))) {
        level <- mean(raw[ref, j])
        fit <- ranger::ranger(x = place[ref, , drop = FALSE], y = raw[ref, j] / level, num.trees = trees,
            min.node.size = 5L, seed = 1L)
        drift <- stats::predict(fit, place)$predictions
        # Out-of-bag predictions keep the precision of the QC samples honest.
        drift[ref] <- fit$predictions
        y[, j] <- y[, j] - log2(drift)
    }
    y
}

# Orthogonal W making every W M W' as diagonal as possible, by Jacobi rotations. m is k x k x matrices.
.jointRotation <- function(m, tolerance = 1e-6, sweeps = 1000L) {
    k <- dim(m)[1L]
    w <- diag(k)
    for (sweep in seq_len(sweeps)) {
        moved <- FALSE
        for (i in seq_len(k - 1L)) for (j in seq(i + 1L, k)) {
            a <- m[i, i, ] - m[j, j, ]
            b <- m[i, j, ] + m[j, i, ]
            on <- sum(a^2) - sum(b^2)
            off <- 2 * sum(a * b)
            angle <- 0.5 * atan2(off, on + sqrt(on^2 + off^2))
            co <- cos(angle)
            si <- sin(angle)
            if (abs(si) <= tolerance) next
            moved <- TRUE
            p <- m[i, , ]
            q <- m[j, , ]
            m[i, , ] <- co * p + si * q
            m[j, , ] <- co * q - si * p
            p <- m[, i, ]
            q <- m[, j, ]
            m[, i, ] <- co * p + si * q
            m[, j, ] <- co * q - si * p
            w[c(i, j), ] <- matrix(c(co, -si, si, co), 2L) %*% w[c(i, j), ]
        }
        if (!moved) return(w)
    }
    stop("WaveICA did not converge.")
}

# Independent components of a samples-by-features matrix, x ~ b a'.
.independent <- function(x, k) {
    s <- svd(.center(x - rowMeans(x)), min(k, dim(x)), min(k, dim(x)))
    k <- min(k, if (s$d[1L] > 0) sum(s$d > s$d[1L] * 1e-10) else 0L)
    if (k < 2L) return(NULL)
    keep <- seq_len(k)
    u <- s$v[, keep]
    v <- s$u[, keep]
    d <- s$d[keep]
    r <- stats::cov(u)
    pairs <- which(lower.tri(r, diag = TRUE), arr.ind = TRUE)
    # Fourth-order cumulants across features.
    m <- vapply(seq_len(nrow(pairs)), function(l) {
        p <- pairs[l, 1L]
        q <- pairs[l, 2L]
        cross <- tcrossprod(r[, p], r[, q])
        out <- crossprod(u * (u[, p] * u[, q]), u) / nrow(u) - r[p, q] * r - cross - t(cross)
        if (p == q) out else sqrt(2) * out
    }, r)
    w <- .jointRotation(m)
    list(a = sweep(tcrossprod(u, w), 2L, w %*% (crossprod(v, rowMeans(x)) / d), "+"),
        b = sweep(tcrossprod(sweep(v, 2L, d, "*"), w), 2L, w %*% crossprod(u, colMeans(x)), "+"))
}

# WaveICA: drop batch-related independent components at every wavelet scale. Ported from the WaveICA
# package (MIT, copyright 2021 Kui Deng). Feature means are kept as they were.
.waveica <- function(y, batch, order, cov, components = 20L, cutoff = 0.05) {
    n <- nrow(y)
    if (n < 8L) stop("'waveica' needs at least eight samples.")
    place <- base::order(order)
    linked <- function(b, label) {
        label <- factor(as.character(label)[place])
        size <- as.vector(table(label))
        fitted <- (rowsum(b, label) / size)[as.integer(label), , drop = FALSE]
        inside <- colSums((b - fitted)^2)
        df <- c(length(size) - 1L, n - length(size))
        stats::pf((colSums(.center(b)^2) - inside) / df[1L] / (inside / df[2L]), df[1L], df[2L],
            lower.tail = FALSE) < cutoff
    }
    clean <- function(part) {
        s <- .independent(part, components)
        if (is.null(s)) return(part)
        drop <- linked(s$b, batch)
        for (g in as.list(cov)) drop <- drop & !linked(s$b, g)
        part - tcrossprod(s$b[, drop, drop = FALSE], s$a[, drop, drop = FALSE])
    }
    roll <- function(m, by) m[(seq_len(n) - 1L - by) %% n + 1L, , drop = FALSE]
    smooth <- unname(y[place, , drop = FALSE])
    levels <- floor(log2(n))
    details <- vector("list", levels)
    for (j in seq_len(levels)) {
        back <- roll(smooth, 2^(j - 1))
        details[[j]] <- clean((smooth - back) / 2)
        smooth <- (smooth + back) / 2
    }
    smooth <- clean(smooth)
    for (j in rev(seq_len(levels))) smooth <- (details[[j]] - roll(details[[j]], -2^(j - 1)) + smooth +
        roll(smooth, -2^(j - 1))) / 2
    out <- y
    out[place, ] <- sweep(.center(smooth), 2L, colMeans(y), "+")
    out
}

.probatch <- function(x, batch, order) {
    .need("proBatch")
    if (min(table(batch)) < 8L) stop("'probatch' needs at least eight samples in every batch.")
    ids <- paste0("s", seq_len(ncol(x)))
    m <- x
    dimnames(m) <- list(paste0("f", seq_len(nrow(x))), ids)
    ann <- data.frame(FullRunName = ids, MS_batch = as.character(batch), order = order)
    utils::capture.output(out <- suppressMessages(proBatch::correct_batch_effects(m, ann, format = "wide",
        continuous_func = "loess_regression", discrete_func = "MedianCentering", no_fit_imputed = FALSE)))
    out <- as.matrix(out)[rownames(m), ids]
    dimnames(out) <- dimnames(x)
    out
}

.inSample <- "The curves were fitted to the QC samples, so QC precision looks better than it is."

.corrections$qc_drift <- .method("QC-based local-linear run-order drift correction", function(s)
    .noted(.qcDrift(s$y, s$batch, .refs(s, "qc_drift"), .times(s, "qc_drift")), .inSample))
.corrections$qc_spline <- .method("QC robust spline correction (pmp)", function(s)
    .noted(t(.qcSpline(s$x, s$batch, .refs(s, "qc_spline"), .times(s, "qc_spline"))), .inSample))
.corrections$tiger <- .method("QC-based ensemble learning (TIGERr)", function(s)
    .noted(t(.tiger(s$x, s$batch, .refs(s, "tiger"), .times(s, "tiger"))), .inSample))
.corrections$batchcorr <- .method("QC cluster-based drift correction and batch normalisation (batchCorr)", function(s)
    .noted(t(.batchCorr(s$x, s$batch, .refs(s, "batchcorr"), .times(s, "batchcorr"))), .inSample))
.corrections$serrf <- .method("QC-based random-forest correction after SERRF", function(s, neighbors = 10L, trees = 200L)
    .noted(.serrf(s$y, s$batch, .refs(s, "serrf"), .times(s, "serrf"), neighbors, trees),
        "QC samples were corrected out of sample, so their precision is not overstated."))
.corrections$qc_rfsc <- .method("QC random forest on run position (QC-RFSC, statTarget)", function(s, trees = 500L)
    .noted(.qcRfsc(s$y, .refs(s, "qc_rfsc"), .times(s, "qc_rfsc", TRUE), trees),
        "QC-RFSC learns one curve over the whole run and does not use the batch labels."))
.corrections$waveica <- .method("Remove batch-related independent components at each wavelet scale (WaveICA)",
    function(s, components = 20L, cutoff = 0.05) {
        out <- .waveica(s$y, s$batch, .times(s, "waveica", TRUE), s$cov, components, cutoff)
        if (length(s$protected)) out else .noted(out, "Without protected covariates, 'waveica' may remove biology",
            "that is unevenly spread over batches.")
    })
.corrections$probatch <- .method("LOESS within batches, then median centring (proBatch)", function(s)
    .blind(s, "probatch", t(.probatch(s$x, s$batch, .times(s, "probatch")))))
