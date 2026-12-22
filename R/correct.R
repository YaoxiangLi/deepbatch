.correctMethods <- c(none = "No correction",
    limma = "Linear-model batch offsets with protected covariates (limma)",
    combat = "Empirical Bayes location and scale (ComBat, sva)",
    ratio = "Offsets from a shared reference material in every batch",
    center_mean = "Per-batch mean centring", center_median = "Per-batch median centring",
    zscore = "Per-batch mean and variance alignment",
    quantile = "Quantile normalisation across samples",
    qc_drift = "QC-based local-linear run-order drift correction",
    qc_spline = "QC robust spline correction (pmp)", tiger = "QC-based ensemble learning (TIGERr)",
    batchcorr = "QC cluster-based drift correction and batch normalisation (batchCorr)",
    probatch = "LOESS within batches, then median centring (proBatch)",
    qc_rfsc = "QC random forest on run position (QC-RFSC, statTarget)",
    waveica = "Remove batch-related independent components at each wavelet scale (WaveICA)",
    eigenms = "Remove residual eigen-trends (EigenMS)",
    serrf = "QC-based random-forest correction after SERRF",
    harman = "Constrained principal-component correction (Harman)",
    sva = "Remove estimated hidden factors (sva)",
    plsda_batch = "Remove batch components from CLR-scale data, after setting biology aside (PLSDA-batch)",
    beclear = "Replace only methylation values whose gene differs in one batch (BEclear)",
    ruvg = "Remove factors estimated from control features",
    shrink = "Experimental: batch shifts and spread, shrunk towards no change")

# Batch offsets (batches in rows) centred at the sample-weighted mean.
.offsets <- function(y, batch, cov) {
    base <- .covDesign(cov, nrow(y))
    z <- stats::model.matrix(~batch)[, -1L, drop = FALSE]
    x <- cbind(base, z)
    q <- qr(x)
    if (q$rank < ncol(x)) stop("Design is rank deficient; check confounding and redundant covariates.")
    df <- nrow(y) - ncol(x)
    if (df < 1L) stop("Insufficient residual degrees of freedom.")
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

.combat <- function(x, batch, cov) {
    utils::capture.output(out <- suppressMessages(sva::ComBat(x, batch, mod = .covDesign(cov, ncol(x)))))
    out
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
    s <- sweep(y - base, 2L, sd, "/")[, keep, drop = FALSE]
    out <- y
    for (l in levels(batch)) {
        rows <- s[est & batch == l, , drop = FALSE]
        n <- nrow(rows)
        g <- colMeans(rows)
        d <- colSums(.center(rows)^2) / (n - 1)
        a <- 2 + mean(d)^2 / stats::var(d)
        b <- mean(d) * (a - 1)
        shift <- g
        spread <- d
        for (i in seq_len(1000L)) {
            new <- (stats::var(g) * n * g + spread * mean(g)) / (stats::var(g) * n + spread)
            newer <- (0.5 * colSums(sweep(rows, 2L, new)^2) + b) / (n / 2 + a - 1)
            change <- max(abs(new - shift) / pmax(abs(shift), 1e-12), abs(newer - spread) / pmax(spread, 1e-12))
            shift <- new
            spread <- newer
            if (change < 1e-5) break
        }
        j <- at & batch == l
        out[j, keep] <- sweep(sweep(s[j, , drop = FALSE], 2L, shift), 2L, sd[keep] / sqrt(spread), "*") +
            base[j, keep, drop = FALSE]
    }
    out[at, , drop = FALSE]
}

.apply <- function(y, batch, offsets) y - offsets[as.character(batch), , drop = FALSE]

.refOffsets <- function(y, batch, ref) {
    if (any(tapply(ref, batch, sum) < 1L)) stop("Common reference required in every batch.")
    m <- t(vapply(levels(batch), function(b) colMeans(y[batch == b & ref, , drop = FALSE]), numeric(ncol(y))))
    if (ncol(y) == 1L) m <- matrix(m, ncol = 1L)
    dimnames(m) <- list(levels(batch), colnames(y))
    .center(m)
}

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

#' Correct batch effects
#'
#' `method = "auto"` uses ComBat when batch can be separated from the protected
#' covariates, or "limma" if a batch has a single sample. When the two are fully
#' confounded it uses shared reference samples, and stops if there are none. It
#' warns when the batch shifts look too small to be worth removing. ComBat had
#' the lowest error of the established methods in the deepbatch benchmark.
#'
#' Corrected values suit plots, clustering and prediction. For differential
#' testing, keep the original data and include batch in the model.
#'
#' @inheritParams detectBatch
#' @param method "auto" or a correction id from [listMethods()].
#' @param reference Name of a logical column marking shared reference samples.
#' @param order Name of the numeric run-order column, used by the QC methods.
#' @param controls Control feature names for `method = "ruvg"`.
#' @param k Number of factors for `method = "ruvg"`.
#' @return For a `SummarizedExperiment`, the same object with a `corrected`
#'   assay and details in `metadata(x)$deepbatch`. For a matrix, a list with
#'   `corrected`, `method`, `reason`, `design` and `warnings`.
#' @examples
#' se <- correctBatch(syntheticOmics(features = 60), protected = "group")
#' S4Vectors::metadata(se)$deepbatch$method
#' @export
correctBatch <- function(x, colData = NULL, method = "auto", batch = "batch", protected = character(),
                         reference = "reference", order = "order", controls = NULL, k = 2L, assay = 1L) {
    d <- .input(x, colData, assay)
    y <- t(d$x)
    cols <- .columns(d$meta, batch, protected)
    b <- cols$batch
    if (method %in% c("qc_drift", "qc_spline", "tiger", "batchcorr", "serrf", "qc_rfsc"))
        qc <- .qcCheck(d$meta, reference, order, method)
    if (method %in% c("waveica", "qc_rfsc") && order %in% names(d$meta) && anyDuplicated(d$meta[[order]]))
        stop("'", method, "' follows the whole run, so it needs a run order without repeats. If the order ",
            "restarts in every batch, number the samples through all batches first.")
    if (method %in% c("waveica", "probatch")) {
        if (!is.numeric(d$meta[[order]]) || anyNA(d$meta[[order]]))
            stop("'", method, "' needs a complete numeric run-order column named '", order, "'.")
    }
    design <- checkDesign(d$meta, batch, protected)
    ref <- if (reference %in% names(d$meta)) as.logical(d$meta[[reference]]) else NULL
    reason <- "Chosen by the user."
    if (!method %in% c("auto", names(.correctMethods)))
        stop("Unknown method '", method, "'. Choose from: ", toString(c("auto", names(.correctMethods))), ".")
    auto <- method == "auto"
    note <- NULL
    if (auto) {
        if (design$status != "confounded") {
            f <- .offsets(y, b, cols$cov)
            w <- as.vector(table(b)) / length(b)
            # Subtracting offsets helps only if the true squared shift exceeds the error of its estimate.
            if (sum(w * rowMeans(f$offsets^2)) <= 2 * sum(w * f$unit) * mean(f$noise))
                note <- paste("The estimated batch shifts are no larger than their own error, so correcting may add",
                    "more noise than it removes. Compare the result with method = \"none\". If samples differ in",
                    "known ways, such as material or tissue, protect those columns too: undeclared differences",
                    "count as noise and can hide a batch effect.")
            method <- if (.combatReady(y, b)) "combat" else "limma"
            reason <- if (method == "combat") paste("Batch can be separated from the protected covariates, and",
                "ComBat had the lowest error of the established methods in the deepbatch benchmark.") else
                paste("Batch can be separated from the protected covariates. ComBat, the usual choice, needs two",
                    "samples in every batch and two features that vary within every batch.")
        } else if (!is.null(ref) && min(tapply(ref, b, sum)) >= 2L) {
            method <- "ratio"
            reason <- "Batch and biology are confounded, but every batch has shared reference samples."
        } else stop("Batch and the protected covariates are fully confounded and there are no shared ",
            "reference samples in every batch. No method can separate them. Add bridging samples, or ",
            "analyse each batch separately and combine the results.")
    }
    warn <- design$messages
    if (method == "beclear" && length(protected)) warn <- c(warn, paste("'beclear' cannot protect covariates;",
        "check that groups are spread evenly over batches."))
    warn <- c(warn, note)
    if (auto && !is.null(ref) && order %in% names(d$meta) && is.numeric(d$meta[[order]]) &&
        min(tapply(ifelse(ref, d$meta[[order]], NA), b, function(v) length(unique(v[!is.na(v)])))) >= 4L)
        warn <- c(warn, paste("Shared QC samples and run order are available, so 'qc_drift' may also remove",
            "drift within batches; compare the two."))
    if (method %in% c("center_mean", "center_median", "zscore", "probatch")) {
        if (design$status == "confounded") stop("'", method, "' would remove the biology here: ",
            "batch and protected covariates are confounded.")
        if (design$status == "partial") warn <- c(warn, paste0("'", method,
            "' ignores the protected covariates and will remove real biology in this design."))
    }
    out <- switch(method,
        none = y,
        limma = {
            if (design$status == "confounded") stop("Batch is not estimable in this design.")
            t(limma::removeBatchEffect(d$x, batch = b, design = .covDesign(cols$cov, nrow(y))))
        },
        combat = t(.combat(d$x, b, cols$cov)),
        shrink = .shrinkApply(y, b, cols$cov),
        ratio = {
            if (is.null(ref)) stop("'ratio' needs a logical '", reference, "' column marking shared samples.")
            .apply(y, b, .refOffsets(y, b, ref))
        },
        center_mean = , center_median = {
            f <- if (method == "center_mean") mean else stats::median
            off <- t(vapply(levels(b), function(l) apply(y[b == l, , drop = FALSE], 2L, f), numeric(ncol(y))))
            .apply(y, b, sweep(off, 2L, apply(y, 2L, f)))
        },
        zscore = .zscore(y, b),
        qc_drift = .qcDrift(y, b, qc, d$meta[[order]]),
        qc_spline = t(.qcSpline(d$x, b, qc, d$meta[[order]])),
        tiger = t(.tiger(d$x, b, qc, d$meta[[order]])),
        qc_rfsc = .qcRfsc(y, qc, d$meta[[order]]),
        waveica = .waveica(y, b, d$meta[[order]], cols$cov),
        eigenms = .eigenms(y, cols$cov),
        probatch = t(.probatch(d$x, b, d$meta[[order]])),
        serrf = .serrf(y, b, qc, d$meta[[order]]),
        batchcorr = t(.batchCorr(d$x, b, qc, d$meta[[order]])),
        harman = t(.harman(d$x, b, cols$cov)),
        sva = t(.sva(d$x, cols$cov)),
        plsda_batch = .plsda(y, b, cols$cov),
        beclear = t(.beclear(d$x, b)),
        quantile = t(limma::normalizeQuantiles(d$x)),
        ruvg = {
            if (!length(controls) || !all(controls %in% colnames(y)))
                stop("'ruvg' needs 'controls': names of features that should not differ between groups.")
            s <- svd(.center(y[, controls, drop = FALSE]), nv = 0L)
            w <- s$u[, seq_len(min(k, sum(s$d > s$d[1L] * 1e-10))), drop = FALSE]
            y - w %*% crossprod(w, .center(y))
        })
    warn <- c(warn, attr(out, "note"), switch(method,
        qc_drift = , qc_spline = , tiger = , batchcorr =
            "The curves were fitted to the QC samples, so QC precision looks better than it is.",
        ratio = "The offsets come from the reference samples, so their agreement looks better than it is.",
        serrf = "QC samples were corrected out of sample, so their precision is not overstated.",
        qc_rfsc = "QC-RFSC learns one curve over the whole run and does not use the batch labels.",
        quantile = "Quantile normalisation aligns whole samples and may leave feature-level batch effects.",
        waveica = if (!length(protected)) paste("Without protected covariates, 'waveica' may remove biology that is",
            "unevenly spread over batches.")))
    out <- matrix(t(out), nrow(d$x), dimnames = dimnames(d$x))
    info <- list(method = method, reason = reason, design = design, warnings = warn)
    if (methods::is(x, "SummarizedExperiment")) {
        SummarizedExperiment::assay(x, "corrected", withDimnames = FALSE) <- out
        S4Vectors::metadata(x)$deepbatch <- info
        return(x)
    }
    c(list(corrected = out), info)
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

#' Compare corrections on held-out samples
#'
#' Offsets are estimated on half of the samples and scored on the other half.
#' In-sample scores would make any linear correction look perfect.
#'
#' @inheritParams correctBatch
#' @param methods Any of "none", "limma", "shrink", "combat" and "ratio".
#' @param repeats Number of random splits; each is used in both directions.
#' @return A data frame ordered by rank. `batch_left` is the adjusted share of
#'   variation still explained by batch (0 is ideal), and `biology_kept` the
#'   share explained by the protected groups.
#' @examples
#' set.seed(1)
#' compareMethods(syntheticOmics(features = 60), protected = "group", repeats = 2)
#' @export
compareMethods <- function(x, colData = NULL, batch = "batch", protected = character(),
                           reference = "reference", methods = c("none", "limma", "shrink", "combat", "ratio"),
                           repeats = 5L, assay = 1L) {
    methods <- match.arg(methods, several.ok = TRUE)
    d <- .input(x, colData, assay)
    y <- t(d$x)
    if (checkDesign(d$meta, batch, protected)$status == "confounded")
        stop("Methods cannot be compared when batch and biology are fully confounded.")
    cols <- .columns(d$meta, batch, protected)
    b <- cols$batch
    ref <- if (reference %in% names(d$meta)) as.logical(d$meta[[reference]]) else NULL
    grp <- if (length(protected)) factor(do.call(paste, lapply(cols$cov, as.character))) else NULL
    keys <- c(list(b), Filter(function(v) length(unique(v)) <= 10L, as.list(cols$cov)))
    sub <- function(v, i) if (is.null(v)) NULL else v[i, , drop = FALSE]
    one <- function(m, tr) {
        te <- !tr
        off <- switch(m, shrink = , combat = NULL, none = matrix(0, nlevels(b), ncol(y), dimnames = list(levels(b), NULL)),
            limma = .offsets(y[tr, ], b[tr], sub(cols$cov, tr))$offsets,
            ratio = if (is.null(ref)) stop("No reference samples.") else .refOffsets(y[tr, ], b[tr], ref[tr]))
        out <- switch(m, shrink = .shrinkApply(y, b, cols$cov, te), combat = .combatApply(y, b, cols$cov, te),
            .apply(y[te, ], b[te], off))
        bio <- if (is.null(grp)) NA_real_ else
            .shares(out, droplevels(grp[te]), data.frame(b = b[te]))[[3L]]
        c(.shares(out, b[te], sub(cols$cov, te))[[3L]], bio)
    }
    res <- list()
    for (r in seq_len(repeats)) {
        rk <- stats::ave(stats::runif(length(b)), interaction(keys, drop = TRUE), FUN = rank)
        half <- (rk + r) %% 2 == 0
        for (tr in list(half, !half)) for (m in methods)
            res[[length(res) + 1L]] <- tryCatch({
                v <- one(m, tr)
                data.frame(method = m, batch_left = v[1L], biology_kept = v[2L], note = "")
            }, error = function(e) data.frame(method = m, batch_left = NA_real_, biology_kept = NA_real_,
                note = conditionMessage(e)))
    }
    res <- do.call(rbind, res)
    avg <- function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
    out <- data.frame(method = methods,
        batch_left = vapply(methods, function(m) avg(res$batch_left[res$method == m]), 1),
        biology_kept = vapply(methods, function(m) avg(res$biology_kept[res$method == m]), 1),
        note = vapply(methods, function(m) c(setdiff(res$note[res$method == m], ""), "")[1L], ""))
    score <- round(pmax(out$batch_left, 0), 4) -
        ifelse(is.na(out$biology_kept), 0, round(out$biology_kept, 4))
    out$rank <- rank(score, ties.method = "min", na.last = "keep")
    out <- out[order(out$rank), ]
    rownames(out) <- NULL
    out
}
