# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

.keep <- function(st, keep, text) {
    if (!any(keep)) stop("No feature passes the filter. Check the data type and the scale of the values.")
    st$steps <- c(st$steps, sprintf("%s: kept %d of %d features.", text, sum(keep), length(keep)))
    st$y <- st$y[, keep, drop = FALSE]
    st
}

.components <- function(y, k) {
    s <- svd(y, nv = 0L)
    k <- min(k, sum(s$d > s$d[1L] * 1e-10))
    u <- s$u[, seq_len(k), drop = FALSE]
    sgn <- sign(u[cbind(max.col(t(abs(u)), "first"), seq_len(k))])
    sweep(u, 2L, s$d[seq_len(k)] * sgn, "*")
}

.needCounts <- function(y) {
    if (anyNA(y) || any(y < 0) || any(y != floor(y))) stop("This preset needs raw, nonnegative integer counts.")
    if (any(rowSums(y) <= 0)) stop("Some samples have no counts; remove them first.")
}

.prepIntensity <- function(st, type, maxMissing, impute, normalize) {
    y <- st$y
    y[!is.na(y) & y <= 0] <- NA
    st$y <- log2(y)
    lim <- if (impute == "none") 0 else maxMissing
    st <- .keep(st, colMeans(is.na(st$y)) <= lim, sprintf("Missing in at most %.0f%% of samples", 100 * lim))
    st$steps <- c(st$steps, "Zeros treated as missing; log2 intensities.")
    if (is.null(normalize)) normalize <- if (type == "proteomics") "median" else "none"
    if (match.arg(normalize, c("median", "none")) == "median") {
        med <- apply(st$y, 1L, stats::median, na.rm = TRUE)
        st$y <- st$y - (med - mean(med))
        st$steps <- c(st$steps, "Sample medians aligned.")
    }
    if (anyNA(st$y)) {
        st$missing <- is.na(st$y)
        low <- apply(st$y, 2L, min, na.rm = TRUE) - 1
        st$y[st$missing] <- low[col(st$y)[st$missing]]
        st$steps <- c(st$steps, sprintf("Imputed %.1f%% of values with half of the feature minimum.",
            100 * mean(st$missing)))
        if (!is.null(st$batch)) {
            r <- range(tapply(rowMeans(st$missing), st$batch, mean))
            if (diff(r) > 0.05) st$steps <- c(st$steps, sprintf(paste("Warning: missingness differs between",
                "batches (%.0f%% to %.0f%%), so imputed values can themselves look like a batch effect."),
                100 * r[1L], 100 * r[2L]))
        }
    }
    st
}

# Dispersion relative to features of similar mean, ranked inside each batch so that genes that
# merely differ between batches stay out of the embedding.
.variable <- function(raw, by, count) {
    p <- ncol(raw)
    total <- numeric(p)
    for (g in unique(by)) {
        y <- raw[by == g, , drop = FALSE]
        if (nrow(y) < 3L) next
        m <- colMeans(y)
        v <- colSums(sweep(y, 2L, m)^2) / (nrow(y) - 1)
        disp <- log(pmax(ifelse(m > 0, v / m, 0), 1e-12))
        bin <- floor((rank(m, ties.method = "first") - 1) * 20 / p)
        dev <- disp - stats::ave(disp, bin, FUN = stats::median)
        mad <- stats::ave(abs(dev), bin, FUN = stats::median)
        z <- ifelse(mad > 0, dev / mad, 0)
        z[m == 0] <- -Inf
        total <- total + rank(-round(z, 10))
    }
    rank(total, ties.method = "first") <= count
}

.prepCells <- function(st, type, variableFeatures, components) {
    size <- rowSums(st$y)
    if (type == "scrna") {
        st <- .keep(st, colSums(st$y > 0) >= 3, "Detected in at least 3 cells")
        st$y <- log1p(st$y / size * 1e4)
        st$steps <- c(st$steps, "Natural log of counts per 10,000, plus one.")
        if (ncol(st$y) > variableFeatures) {
            by <- if (is.null(st$batch)) rep(1L, nrow(st$y)) else as.character(st$batch)
            st <- .keep(st, .variable(expm1(st$y), by, variableFeatures),
                paste0("Most variable features", if (!is.null(st$batch)) " within batches"))
        }
        z <- .center(st$y)
        s <- sqrt(colSums(z^2) / (nrow(z) - 1))
        z <- pmin(pmax(sweep(z, 2L, ifelse(s > 0, s, 1), "/"), -10), 10)
        score <- .components(.center(z), components)
        prefix <- "PC"
    } else {
        st <- .keep(st, colSums(st$y > 0) >= max(3, 0.005 * nrow(st$y)), "Open in enough cells")
        on <- (st$y > 0) + 0
        st$y <- log1p(sweep(on / pmax(rowSums(on), 1), 2L, nrow(on) / colSums(on), "*") * 1e4)
        st$steps <- c(st$steps, "Binarised, then log TF-IDF with scale factor 10,000.")
        score <- .components(st$y, components + 1L)
        r <- abs(stats::cor(score[, 1L], log(size)))
        if (is.finite(r) && r > 0.5) {
            score <- score[, -1L, drop = FALSE]
            st$steps <- c(st$steps, sprintf("Dropped the first LSI component (correlation with depth %.2f).", r))
        }
        score <- score[, seq_len(min(ncol(score), components)), drop = FALSE]
        prefix <- "LSI"
    }
    dimnames(score) <- list(rownames(st$y), paste0(prefix, seq_len(ncol(score))))
    st$embedding <- score
    st
}

#' Prepare raw measurements for batch analysis
#'
#' Applies the usual scale for each data type and records every step.
#' * `rnaseq`, `atac`: count filter and log2 CPM with a depth-scaled prior.
#' * `scrna`: log-normalised counts, variable genes and PCA.
#' * `scatac`: TF-IDF and LSI, without a depth-driven first component.
#' * `proteomics`, `metabolomics`: log2 intensities, missingness filter, imputation.
#' * `methylation`: beta values to M-values.
#' * `microarray`: log2 when the values are raw.
#' * `microbiome`: centred log-ratio.
#' * `cytometry`: inverse hyperbolic sine. Every cell is kept.
#' * `generic`: used as supplied.
#'
#' @inheritParams detectBatch
#' @param dataType One of the types above.
#' @param maxMissing Largest share of missing values kept per feature.
#' @param impute "feature_min" (half of the smallest intensity) or "none"
#'   (complete features only).
#' @param normalize "median" or "none" for intensities. The default is "median"
#'   for proteomics and "none" for metabolomics.
#' @param minCpm Count filter for bulk data.
#' @param variableFeatures Number of variable genes kept for `scrna`.
#' @param components Number of components for single-cell embeddings.
#' @param cofactor For `cytometry`. Values well below it stay on a linear scale,
#'   larger ones on a log scale. 5 suits mass cytometry, about 150 flow
#'   cytometry and about 6,000 spectral flow cytometry.
#' @return A `SummarizedExperiment` with assay `analysis`, an `imputed` assay
#'   when values were filled in, and `steps` and `embedding` in `metadata()`.
#' @examples
#' set.seed(1)
#' counts <- matrix(rpois(2000, 20), 100)
#' se <- prepareOmics(counts, data.frame(batch = rep(1:2, 10)), "rnaseq")
#' S4Vectors::metadata(se)$steps
#' @export
prepareOmics <- function(x, colData = NULL, dataType = c("rnaseq", "atac", "scrna", "scatac", "proteomics",
        "metabolomics", "methylation", "microarray", "microbiome", "cytometry", "generic"), maxMissing = 0.2,
        impute = c("feature_min", "none"), normalize = NULL, minCpm = 1, variableFeatures = 2000L,
        components = 30L, batch = "batch", assay = 1L, cofactor = 5) {
    type <- match.arg(dataType)
    impute <- match.arg(impute)
    rows <- NULL
    if (methods::is(x, "SummarizedExperiment")) {
        colData <- as.data.frame(SummarizedExperiment::colData(x), optional = TRUE)
        rows <- SummarizedExperiment::rowData(x)
        x <- SummarizedExperiment::assay(x, assay)
    }
    x <- as.matrix(x)
    intensity <- type %in% c("proteomics", "metabolomics")
    gaps <- is.na(x)
    if (any(gaps) && !intensity) stop("Check for missing measurements; this preset needs complete data.")
    if (is.null(colnames(x))) colnames(x) <- paste0("s", seq_len(ncol(x)))
    if (is.null(rownames(x))) rownames(x) <- paste0("f", seq_len(nrow(x)))
    # Reuse the input checks on a filled copy, then work on the real values.
    probe <- x
    probe[gaps] <- 0
    d <- .input(probe, colData)
    st <- list(y = t(x), steps = character(), missing = NULL, embedding = NULL, batch = d$meta[[batch]])
    if (type %in% c("rnaseq", "atac", "scrna", "scatac", "microbiome")) .needCounts(st$y)
    if (type %in% c("rnaseq", "atac")) {
        size <- rowSums(st$y)
        least <- max(2, ceiling(0.1 * nrow(st$y)))
        st <- .keep(st, colSums(st$y / size * 1e6 >= minCpm) >= least,
            sprintf("At least %g CPM in %d samples", minCpm, as.integer(least)))
        prior <- 2 * size / mean(size)
        st$y <- log2((st$y + prior) / (size + 2 * prior) * 1e6)
        st$steps <- c(st$steps, "Log2 counts per million with a depth-scaled prior count of 2.")
    } else if (type %in% c("scrna", "scatac")) {
        st <- .prepCells(st, type, variableFeatures, components)
    } else if (intensity) {
        st <- .prepIntensity(st, type, maxMissing, impute, normalize)
    } else if (type == "methylation") {
        if (min(st$y) < 0 || max(st$y) > 1) stop("The methylation preset needs beta values between 0 and 1.")
        b <- pmin(pmax(st$y, 1e-3), 1 - 1e-3)
        st$y <- log2(b / (1 - b))
        st$steps <- "Beta values converted to M-values, clipped at 0.001 and 0.999."
    } else if (type == "microarray" && max(st$y) > 50) {
        if (min(st$y) < 0) stop("Raw intensities must not be negative.")
        st$y <- log2(st$y + 1)
        st$steps <- "Log2 of intensity plus one."
    } else if (type == "microbiome") {
        st <- .keep(st, colMeans(st$y > 0) >= 0.1, "Present in at least 10% of samples")
        y <- log(st$y + 0.5)
        st$y <- y - rowMeans(y)
        st$steps <- c(st$steps, "Centred log-ratio with a pseudocount of 0.5.")
    } else if (type == "cytometry") {
        if (!is.numeric(cofactor) || length(cofactor) != 1L || !is.finite(cofactor) || cofactor <= 0)
            stop("'cofactor' must be a positive number.")
        largest <- max(st$y)
        if (largest < 20) stop(sprintf("The largest value is %.3g, so the values seem to be transformed already. ",
            largest), "Use \"generic\" for them.")
        st$y <- asinh(st$y / cofactor)
        st$steps <- sprintf("Inverse hyperbolic sine with cofactor %g.", cofactor)
        if (largest > 1e5 && cofactor < 50) st$steps <- c(st$steps,
            "Warning: values this large suggest flow cytometry, where a cofactor of about 150 is usual.")
    } else st$steps <- "Values used as supplied."
    vary <- apply(st$y, 2L, function(v) max(v) > min(v))
    if (!is.null(st$missing)) st$missing <- st$missing[, vary, drop = FALSE]
    st <- .keep(st, vary, "Not constant")
    a <- list(analysis = t(st$y))
    if (!is.null(st$missing)) a$imputed <- t(st$missing)
    out <- SummarizedExperiment::SummarizedExperiment(a,
        colData = S4Vectors::DataFrame(d$meta, check.names = FALSE))
    if (!is.null(rows)) SummarizedExperiment::rowData(out) <- rows[match(rownames(out), rownames(x)), , drop = FALSE]
    S4Vectors::metadata(out) <- list(dataType = type, steps = st$steps, embedding = st$embedding)
    out
}
