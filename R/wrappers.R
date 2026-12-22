.need <- function(pkg) if (!requireNamespace(pkg, quietly = TRUE))
    stop("This method needs the '", pkg, "' package: BiocManager::install(\"", pkg, "\").")

.qcCheck <- function(meta, reference, order, method) {
    miss <- setdiff(c(reference, order), names(meta))
    if (length(miss)) stop("'", method, "' needs the columns: ", toString(miss), ".")
    if (!is.numeric(meta[[order]]) || anyNA(meta[[order]])) stop("Run order must be numeric and complete.")
    as.logical(meta[[reference]])
}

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
    few <- FALSE
    # The forests repeat one warning per feature when QC samples are few; report it once.
    utils::capture.output(r <- withCallingHandlers(suppressMessages(TIGERr::run_TIGER(d, d[ref, ], "id", "type",
        "b", "order", parallel.cores = 1)), warning = function(w) {
        if (grepl("five or fewer unique values", conditionMessage(w))) {
            few <<- TRUE
            invokeRestart("muffleWarning")
        }
    }))
    if (few) warning("TIGER had very few QC samples to learn from in some batches; treat the result with care.",
        call. = FALSE)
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

.countMethods <- c("combat_seq", "ruvseq", "mmuphin")
.integrateMethods <- c("harmony", "mnn", "seurat", "signac")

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

.signac <- function(counts, batch, components) {
    .need("Signac")
    .need("Seurat")
    ids <- colnames(counts)
    dimnames(counts) <- list(paste0("f", seq_len(nrow(counts))), paste0("c", seq_len(ncol(counts))))
    m <- methods::as(counts, "CsparseMatrix")
    b <- as.character(batch)
    npc <- min(components, nrow(m) - 1L, min(table(b)) - 1L)
    lsi <- function(i) {
        s <- Seurat::CreateSeuratObject(m[, i], assay = "peaks")
        s <- Signac::FindTopFeatures(Signac::RunTFIDF(s, verbose = FALSE), min.cutoff = "q0")
        Signac::RunSVD(s, n = npc, verbose = FALSE)
    }
    parts <- lapply(unique(b), function(l) lsi(which(b == l)))
    smallest <- min(table(b))
    # The first component follows sequencing depth, so the original workflow leaves it out.
    anchors <- Seurat::FindIntegrationAnchors(parts, anchor.features = rownames(m), reduction = "rlsi",
        dims = 2:npc, k.filter = min(200L, smallest), k.score = min(30L, smallest - 1L), verbose = FALSE)
    a <- methods::slot(anchors, "anchors")
    found <- min(vapply(split(a$cell2, paste(a$dataset1, a$dataset2)), function(v) length(unique(v)), 1L))
    if (found < 6L) stop("Too few matching cells between batches for 'signac'; use \"harmony\" instead.")
    out <- Seurat::IntegrateEmbeddings(anchors, reductions = lsi(seq_along(b))[["lsi"]], verbose = FALSE,
        new.reduction.name = "corrected", dims.to.integrate = seq_len(npc), k.weight = min(100L, found - 1L))
    out <- Seurat::Embeddings(out, "corrected")[colnames(m), 2:npc, drop = FALSE]
    rownames(out) <- ids
    out
}

.seurat <- function(x, batch, components, reduction) {
    .need("Seurat")
    m <- SummarizedExperiment::assay(x, 1L)
    ids <- colnames(m)
    # Seurat rejects underscores in feature names, which would otherwise be renamed with a warning.
    dimnames(m) <- list(paste0("f", seq_len(nrow(m))), paste0("c", seq_len(ncol(m))))
    m <- methods::as(m, "CsparseMatrix")
    npc <- min(components, dim(m) - 1L)
    s <- Seurat::CreateSeuratObject(m)
    s <- Seurat::SetAssayData(s, layer = "data", new.data = m)
    s[["RNA"]] <- split(s[["RNA"]], f = as.character(batch))
    Seurat::VariableFeatures(s) <- rownames(m)
    s <- Seurat::RunPCA(Seurat::ScaleData(s, verbose = FALSE), npcs = npc, verbose = FALSE, approx = npc < min(dim(m)) / 2)
    f <- if (reduction == "rpca") Seurat::RPCAIntegration else Seurat::CCAIntegration
    smallest <- min(table(batch))
    s <- Seurat::IntegrateLayers(s, method = f, orig.reduction = "pca", new.reduction = "corrected", dims = seq_len(npc),
        k.weight = min(100L, smallest - 1L), verbose = FALSE)
    out <- Seurat::Embeddings(s, "corrected")[colnames(m), , drop = FALSE]
    rownames(out) <- ids
    out
}

#' Correct raw counts
#'
#' `combat_seq` uses `sva::ComBat_seq()`. `ruvseq` uses `RUVSeq::RUVs()` when
#' `replicates` is given and `RUVSeq::RUVg()` otherwise; both need control genes.
#' `mmuphin` uses `MMUPHin::adjust_batch()`, which allows for the many zeros in
#' microbiome counts.
#'
#' For differential expression, prefer the original counts with batch or the RUV
#' factors in the model.
#'
#' @inheritParams correctBatch
#' @param x Matrix of raw counts with features in rows, or a
#'   `SummarizedExperiment`.
#' @param method "combat_seq", "ruvseq" or "mmuphin".
#' @param replicates Name of a column whose equal values mark replicate samples.
#' @return A matrix of adjusted counts.
#' @examples
#' set.seed(1)
#' counts <- matrix(rnbinom(1200, mu = 50, size = 5), 100)
#' meta <- data.frame(batch = rep(c("A", "B"), each = 6))
#' dim(correctCounts(counts, meta))
#' @export
correctCounts <- function(x, colData = NULL, method = c("combat_seq", "ruvseq", "mmuphin"), batch = "batch",
                          protected = character(), controls = NULL, replicates = NULL, k = 1L, assay = 1L) {
    method <- match.arg(method)
    d <- .input(x, colData, assay)
    .needCounts(t(d$x))
    if (method == "ruvseq") {
        .need("RUVSeq")
        if (!length(controls) || !all(controls %in% rownames(d$x)))
            stop("'ruvseq' needs 'controls': names of features that should not differ between groups.")
        if (is.null(replicates)) return(RUVSeq::RUVg(d$x, controls, k = k)$normalizedCounts)
        return(RUVSeq::RUVs(d$x, controls, k = k, RUVSeq::makeGroups(.label(d$meta, replicates)))$normalizedCounts)
    }
    cols <- .columns(d$meta, batch, protected)
    if (checkDesign(d$meta, batch, protected)$status == "confounded")
        stop("Batch and the protected covariates are fully confounded.")
    if (method == "mmuphin") {
        .need("MMUPHin")
        info <- data.frame(batch = cols$batch, row.names = colnames(d$x))
        if (!is.null(cols$cov)) info <- cbind(info, cols$cov)
        return(MMUPHin::adjust_batch(d$x, "batch", if (length(protected)) protected, info,
            control = list(verbose = FALSE, diagnostic_plot = NULL))$feature_abd_adj)
    }
    mod <- if (is.null(cols$cov)) NULL else .covDesign(cols$cov, ncol(d$x))[, -1L, drop = FALSE]
    storage.mode(d$x) <- "integer"
    utils::capture.output(out <- sva::ComBat_seq(d$x, cols$batch, covar_mod = mod))
    out
}

#' Integrate single cells across batches
#'
#' Returns a corrected embedding for clustering and visualisation, not corrected
#' expression. A warning is raised when batches still do not mix. That happens
#' when every cluster holds one batch only, and can mean a failed integration or
#' a real absence of shared cell types.
#'
#' @param x Output of [prepareOmics()] for `scrna` or `scatac`. For
#'   `method = "harmony"`, a cells-by-components matrix also works.
#' @param colData Cell metadata when `x` is a matrix.
#' @param method "harmony" (harmony package), "mnn" (`batchelor::fastMNN()`),
#'   "seurat" (`Seurat::IntegrateLayers()`) or "signac" (reciprocal LSI for raw
#'   scATAC peak counts, with cells in columns).
#' @param batch Name of the batch column.
#' @param components Number of components for "mnn", "seurat" and "signac".
#' @param reduction Anchor space for "seurat": "rpca" or "cca".
#' @param theta Harmony mixing strength; NULL keeps its default.
#' @return A matrix with cells in rows and components in columns.
#' @examples
#' if (requireNamespace("harmony", quietly = TRUE)) {
#'     set.seed(1)
#'     z <- matrix(rnorm(600), 100, dimnames = list(paste0("c", 1:100), NULL))
#'     dim(integrateCells(z, data.frame(batch = rep(c("A", "B"), 50))))
#' }
#' @export
integrateCells <- function(x, colData = NULL, method = c("harmony", "mnn", "seurat", "signac"), batch = "batch",
                           components = 30L, theta = NULL, reduction = c("rpca", "cca")) {
    method <- match.arg(method)
    reduction <- match.arg(reduction)
    isSe <- methods::is(x, "SummarizedExperiment")
    if (isSe) colData <- as.data.frame(SummarizedExperiment::colData(x))
    b <- .columns(as.data.frame(colData), batch, character())$batch
    if (method == "harmony") {
        .need("harmony")
        z <- if (isSe) S4Vectors::metadata(x)$embedding else x
        if (is.null(z)) stop("No embedding found; run prepareOmics() with \"scrna\" or \"scatac\" first.")
        if (nrow(z) != length(b)) stop("'x' needs one row per cell.")
        out <- harmony::RunHarmony(z, data.frame(batch = as.character(b)), "batch", theta = theta, verbose = FALSE)
    } else if (method == "signac") {
        m <- if (isSe) SummarizedExperiment::assay(x, 1L) else x
        if (any(m < 0) || any(m != floor(m))) stop("'signac' needs raw peak counts, with cells in columns.")
        if (ncol(m) != length(b)) stop("'x' needs one column per cell.")
        out <- .signac(as.matrix(m), b, components)
    } else if (method == "seurat") {
        if (!isSe) stop("'seurat' needs the output of prepareOmics().")
        out <- .seurat(x, b, components, reduction)
    } else {
        .need("batchelor")
        .need("SingleCellExperiment")
        if (!isSe) stop("'mnn' needs the output of prepareOmics().")
        m <- SummarizedExperiment::assay(x, 1L)
        out <- batchelor::fastMNN(m, batch = b, d = min(components, dim(m) - 1L))
        out <- SingleCellExperiment::reducedDim(out, "corrected")
    }
    if (nrow(out) >= 30L) {
        best <- 1 / sum((table(b) / length(b))^2)
        mixed <- stats::median(.lisi(out, b))
        if (mixed < 1 + 0.1 * (best - 1)) warning("Batches remain separated after ", method, " (median LISI ",
            round(mixed, 2), ", best possible ", round(best, 2), "). Check for shared cell types, or raise 'theta' ",
            "for Harmony.", call. = FALSE)
    }
    out
}
