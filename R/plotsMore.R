# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

.soft <- "#666666"
.ink <- "#191919"
.axis <- "#c2c2c2"

# Features most affected by batch, strongest first.
.pick <- function(y, meta, batch, protected, count) {
    cols <- .columns(meta, batch, protected)
    r2 <- .featureF(y, cols$batch, cols$cov)$partial_r2
    colnames(y)[utils::head(order(-r2, na.last = NA), count)]
}

# Local-linear curve through (t, y), held flat outside the range of t; NULL with under four times.
.smooth <- function(t, y, new) {
    grid <- sort(unique(t))
    if (length(grid) < 4L) return(NULL)
    m <- as.vector(tapply(y, t, mean))
    k <- max(4L, length(grid) %/% 2L + 1L)
    fit <- vapply(grid, function(g) {
        d <- abs(grid - g)
        w <- pmax(0, 1 - (d / sort(d)[k])^3)^3
        stats::lm.wfit(cbind(1, grid - g), m, w)$coefficients[[1L]]
    }, 1)
    stats::approx(grid, fit, new, rule = 2)$y
}

# Sample positions along the run; an order that restarts in every batch is chained.
.sequence <- function(meta, batch, order) {
    v <- meta[[order]]
    if (!is.numeric(v) || anyNA(v)) stop("Supply a complete numeric run-order column named '", order, "'.")
    if (anyDuplicated(v)) base::order(match(meta[[batch]], unique(meta[[batch]])), v) else base::order(v)
}

.reference <- function(meta, reference, least) {
    if (!reference %in% names(meta))
        stop("This plot needs a logical '", reference, "' column marking shared reference samples.")
    ref <- .flags(meta, reference)
    if (sum(ref) < least) stop("This plot needs at least ", least, " reference samples.")
    ref
}

.binned <- function(x, y, bins) {
    k <- min(bins, max(1L, length(x) %/% 5L))
    g <- ceiling(rank(x, ties.method = "first") * k / length(x))
    data.frame(x = as.vector(tapply(x, g, stats::median)), y = as.vector(tapply(y, g, stats::median)))
}

.percent <- function(v) paste0(round(100 * v, 1), "%")
.noX <- function() ggplot2::theme(axis.text.x = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank())

.shapes <- function(g, lab) if (nlevels(lab) <= length(.shp)) g + ggplot2::scale_shape_manual(values = .shp) else
    g + ggplot2::scale_shape_manual(values = rep(16, nlevels(lab))) +
        ggplot2::guides(colour = "none", shape = "none") +
        ggplot2::labs(caption = "Too many levels to colour separately; facet or subset to identify them.")

#' More plots for batch effects
#'
#' Maps, clustering, missing values, single features, quality-control charts and
#' method comparison. Each function returns a `ggplot`, and shows the data before
#' and after correction when a corrected assay is present or supplied.
#'
#' @details `plotBatchEmbedding()` with "umap" or "tsne" uses random numbers; call
#'   [set.seed()] first for a repeatable picture. The limits in
#'   `plotControlChart()` are robust (median and scaled MAD), so outliers do not
#'   hide themselves.
#'
#' @inheritParams batchPlots
#' @param method "umap", "tsne", "pcoa" (principal coordinates), "nmds" (nonmetric
#'   scaling, with its stress in the title) or "bray" (short for "pcoa" with
#'   Bray-Curtis distances).
#' @param distance For "pcoa" and "nmds", "euclidean" or, for nonnegative
#'   abundances, "bray" (Bray-Curtis).
#' @param embedding Optional matrix with samples in rows whose first two columns
#'   are drawn as they are, such as the output of [integrateCells()].
#' @param components Number of principal components.
#' @param features Number of features to show. For `plotBatchFeatures()`, feature names.
#' @param count Number of features when none are named.
#' @param bins Number of bins along the mean.
#' @param target,baseline Batches to compare; the default is the last minus the first.
#' @param sets Named list of matrices to compare, with features in rows.
#' @param limits Cut-offs to mark, in percent.
#' @param log2 Whether values are log2 and must be converted back.
#' @param sample Column identifying the biological sample, equal for replicates.
#' @return A `ggplot` object.
#' @examples
#' set.seed(1)
#' se <- correctBatch(syntheticOmics(samples = 48, features = 60), protected = "group")
#' plotBatchEmbedding(se, method = "pcoa")
#' plotScree(se)
#' plotBatchHeatmap(se, protected = "group", features = 20)
#' plotBatchDendrogram(se)
#' plotMeanVariance(se)
#' plotBatchMA(se)
#' plotBatchQQ(se, protected = "group")
#' plotBatchForest(se, protected = "group")
#' plotBatchFeatures(se, by = "group")
#' plotDrift(se)
#' plotControlChart(se)
#' plotRSD(list(before = SummarizedExperiment::assay(se, 1)), SummarizedExperiment::colData(se))
#' plotTradeoff(compareMethods(se, protected = "group", repeats = 1))
#' y <- SummarizedExperiment::assay(se, 1)
#' y[1:5, se$batch == se$batch[1]] <- NA
#' plotMissing(y, SummarizedExperiment::colData(se))
#' se$donor <- rep(1:24, 2)
#' plotReplicates(se, sample = "donor")
#' @name moreBatchPlots
NULL

#' @rdname moreBatchPlots
#' @export
plotBatchEmbedding <- function(x, colData = NULL, by = "batch", method = c("umap", "tsne", "pcoa", "nmds", "bray"),
                               corrected = NULL, embedding = NULL, assay = 1L, distance = c("euclidean", "bray")) {
    method <- match.arg(method)
    bray <- match.arg(distance) == "bray" || method == "bray"
    nmds <- is.null(embedding) && method == "nmds"
    if (!is.null(embedding)) {
        meta <- as.data.frame(if (is.null(colData)) SummarizedExperiment::colData(x) else colData,
            optional = TRUE)
        if (nrow(meta) != nrow(embedding) || ncol(embedding) < 2L)
            stop("'embedding' needs one row per sample and at least two columns.")
        p <- list(sets = list(Embedding = embedding), meta = meta)
        axes <- c("Component 1", "Component 2")
    } else {
        p <- .pair(x, colData, assay, corrected)
        axes <- paste(c(umap = "UMAP", tsne = "t-SNE", pcoa = "PCoA", nmds = "NMDS", bray = "PCoA")[[method]], 1:2)
    }
    lab <- .label(p$meta, by)
    if (nmds) levels(lab) <- .short(levels(lab))
    share <- character()
    stress <- numeric()
    d <- .stack(p$sets, function(y) {
        if (!is.null(embedding)) return(data.frame(a = y[, 1L], b = y[, 2L], label = lab))
        if (nrow(y) < 5L) stop("Maps need at least five samples.")
        if (method %in% c("pcoa", "bray", "nmds")) {
            if (nmds && nrow(y) > 2000L) stop("NMDS compares all pairs of samples and is too slow above 2000 of them. ",
                "Use \"umap\" or \"pcoa\", or map a subset.")
            if (bray) {
                if (any(y < 0) || any(rowSums(y) <= 0))
                    stop("Bray-Curtis distances need nonnegative abundances and no empty samples.")
                s <- rowSums(y)
                dd <- as.matrix(stats::dist(y, "manhattan")) / outer(s, s, "+")
            } else dd <- as.matrix(stats::dist(y))
            e <- eigen(-0.5 * .center(t(.center(dd^2))), symmetric = TRUE)
            z <- sweep(e$vectors[, 1:2], 2L, sqrt(pmax(e$values[1:2], 0)), "*")
            z <- sweep(z, 2L, sign(z[cbind(max.col(t(abs(z)), "first"), 1:2)]), "*")
            if (nmds) {
                fit <- .nmds(dd, z)
                z <- fit$x
                stress <<- c(stress, fit$stress)
                share <<- c(share, sprintf("stress %.2f", fit$stress))
            } else share <<- c(share, paste(sprintf("%.0f%%", 100 * e$values[1:2] / sum(e$values[e$values > 0])),
                collapse = " and "))
        } else {
            z <- if (ncol(y) > 30L) .pca(y, 30L)$scores else y
            if (method == "umap") {
                .need("uwot")
                z <- uwot::umap(z, n_neighbors = min(15L, nrow(z) - 1L), n_threads = 1L)
            } else {
                .need("Rtsne")
                z <- Rtsne::Rtsne(z, perplexity = min(30, floor((nrow(z) - 2) / 3)), pca = FALSE,
                    check_duplicates = FALSE)$Y
            }
        }
        data.frame(a = z[, 1L], b = z[, 2L], label = lab)
    })
    if (length(share)) levels(d$set) <- paste0(levels(d$set), " (", share, ")")
    # Draw points in a scattered but fixed order so that no batch covers another.
    d <- d[order((seq_len(nrow(d)) * 0.6180339887) %% 1), ]
    size <- max(0.4, min(2, 60 / sqrt(nrow(p$meta)) / 2))
    g <- ggplot2::ggplot(d, ggplot2::aes(.data$a, .data$b, colour = .data$label, shape = .data$label)) +
        ggplot2::geom_point(size = size) + ggplot2::facet_wrap(~set, scales = "free") + .colours(nlevels(lab)) +
        ggplot2::labs(x = axes[1L], y = axes[2L], colour = by, shape = by) + .theme() +
        ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2)))
    if (is.null(embedding) && method %in% c("umap", "tsne", "nmds")) g <- g +
        ggplot2::theme(axis.text = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank()) +
        ggplot2::labs(caption = "Read which points sit together; distances between separate groups carry little meaning.")
    g <- .shapes(g, lab)
    if (nmds) g + .note(paste(.stressNote(stress), if (nlevels(lab) > length(.shp)) g$labels$caption), length(p$sets)) +
        ggplot2::theme(axis.line = ggplot2::element_line(colour = .axis, linewidth = 0.3)) else g
}

#' @rdname moreBatchPlots
#' @export
plotScree <- function(x, colData = NULL, components = 15L, corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    d <- .stack(p$sets, function(y) {
        s <- .pca(y, components)$share
        data.frame(k = seq_along(s), share = s)
    })
    ggplot2::ggplot(d, ggplot2::aes(.data$k, .data$share)) + ggplot2::geom_col(width = 0.65, fill = .pal[1L]) +
        ggplot2::geom_text(data = d[d$k == 1L, ], ggplot2::aes(label = sprintf("%.0f%%", 100 * .data$share)),
            vjust = -0.4, size = 3, colour = .ink) + ggplot2::facet_wrap(~set) +
        ggplot2::scale_x_continuous(breaks = seq(1, components, 2)) +
        ggplot2::scale_y_continuous(labels = .percent, expand = ggplot2::expansion(c(0, 0.12))) +
        ggplot2::labs(x = "Component", y = "Share of variation") + .theme() +
        ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
}

#' @rdname moreBatchPlots
#' @export
plotBatchHeatmap <- function(x, colData = NULL, batch = "batch", protected = character(), features = 40L,
                             corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    y <- p$sets[[1L]]
    top <- .pick(y, p$meta, batch, protected, features)
    s <- apply(y[, top, drop = FALSE], 2L, stats::sd)
    s[s == 0] <- 1
    scaled <- function(m) sweep(.center(m[, top, drop = FALSE]), 2L, s, "/")
    z <- scaled(y)
    leaf <- function(m) if (nrow(m) > 2L) stats::hclust(stats::dist(m), "average")$order else seq_len(nrow(m))
    lab <- .label(p$meta, batch)
    o <- unlist(lapply(levels(lab), function(l) which(lab == l)[leaf(z[lab == l, , drop = FALSE])]))
    if (length(o) > 200L) o <- o[round(seq(1, length(o), length.out = 200L))]
    rows <- top[leaf(t(z))]
    pos <- stats::ave(seq_along(o), lab[o], FUN = seq_along)
    d <- .stack(p$sets, function(m) data.frame(pos = rep(pos, length(rows)), batch = rep(lab[o], length(rows)),
        y = rep(length(rows) + 1L - seq_along(rows), each = length(o)),
        value = pmin(pmax(as.vector(scaled(m)[o, rows]), -2.5), 2.5)))
    g <- ggplot2::ggplot(d, ggplot2::aes(.data$pos, .data$y)) + ggplot2::geom_raster(ggplot2::aes(fill = .data$value)) +
        ggplot2::scale_fill_gradientn(colours = c("#1b64be", "#84b9f3", "#efefef", "#f29b9b", "#c42f30"),
            limits = c(-2.5, 2.5)) +
        ggplot2::facet_grid(set ~ batch, scales = "free_x", space = "free_x") +
        ggplot2::scale_x_continuous(expand = c(0, 0)) +
        ggplot2::scale_y_continuous(expand = c(0, 0), breaks = if (length(rows) <= 60L) rev(seq_along(rows)),
            labels = if (length(rows) <= 60L) substr(rows, 1L, 24L) else ggplot2::waiver()) +
        ggplot2::labs(x = paste0("Samples by ", batch, if (length(o) < length(lab)) " (200 shown)"), y = NULL,
            fill = "SD from\nfeature mean") + .theme() +
        ggplot2::theme(axis.text.x = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),
            axis.text.y = ggplot2::element_text(size = 5.5), panel.spacing.x = ggplot2::unit(2, "pt"))
    if (!length(protected)) return(g)
    grp <- .label(p$meta, protected[1L])
    if (nlevels(grp) > length(.pal)) return(g)
    # The strip above each panel shows the biological group.
    strip <- data.frame(set = rep(factor(names(p$sets), names(p$sets)), each = length(o)), pos = pos, batch = lab[o],
        y = length(rows) + 0.5 + 0.035 * length(rows), group = grp[o])
    g + ggplot2::geom_segment(data = strip, ggplot2::aes(x = .data$pos - 0.5, xend = .data$pos + 0.5,
        yend = .data$y, colour = .data$group), linewidth = 2.2) + .colours(nlevels(grp)) +
        ggplot2::labs(colour = protected[1L])
}

# Line segments and leaf order of a tree.
.tree <- function(h) {
    n <- length(h$order)
    at <- numeric(n)
    at[h$order] <- seq_len(n)
    mid <- top <- numeric(n - 1L)
    seg <- lapply(seq_len(n - 1L), function(i) {
        k <- h$merge[i, ]
        px <- ifelse(k < 0, at[abs(k)], mid[pmax(k, 1L)])
        py <- ifelse(k < 0, 0, top[pmax(k, 1L)])
        mid[i] <<- mean(px)
        top[i] <<- h$height[i]
        data.frame(x = c(px, px[1L]), y = c(py, h$height[i]), xend = c(px, px[2L]), yend = h$height[i])
    })
    do.call(rbind, seg)
}

#' @rdname moreBatchPlots
#' @export
plotBatchDendrogram <- function(x, colData = NULL, by = "batch", corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    lab <- .label(p$meta, by)
    if (length(lab) < 3L || length(lab) > 300L) stop("A readable tree needs 3 to 300 samples; subset the data first.")
    trees <- lapply(p$sets, function(y) stats::hclust(stats::as.dist(1 - stats::cor(t(.center(y)))), "average"))
    f <- function(n) factor(n, names(trees))
    s <- do.call(rbind, lapply(names(trees), function(n) data.frame(set = f(n), .tree(trees[[n]]))))
    l <- do.call(rbind, lapply(names(trees), function(n) data.frame(set = f(n), x = seq_along(lab),
        y = -0.05 * max(trees[[n]]$height), label = lab[trees[[n]]$order])))
    g <- ggplot2::ggplot(s) + ggplot2::geom_segment(ggplot2::aes(.data$x, .data$y, xend = .data$xend,
        yend = .data$yend), colour = "#9c9c9c", linewidth = 0.3) +
        ggplot2::geom_point(data = l, ggplot2::aes(.data$x, .data$y, colour = .data$label, shape = .data$label),
            size = max(0.6, min(1.8, 130 / length(lab)))) +
        ggplot2::facet_wrap(~set, ncol = 1L, scales = "free_y") + .colours(nlevels(lab)) +
        ggplot2::labs(x = NULL, y = "1 - correlation", colour = by, shape = by) + .theme() + .noX()
    .shapes(g, lab)
}

#' @rdname moreBatchPlots
#' @export
plotMissing <- function(x, colData = NULL, batch = "batch", features = 60L, assay = 1L) {
    if (methods::is(x, "SummarizedExperiment")) {
        colData <- SummarizedExperiment::colData(x)
        x <- SummarizedExperiment::assay(x, assay)
    }
    miss <- is.na(as.matrix(x))
    if (!any(miss)) stop("There are no missing values. If zero means missing, replace zeros first.")
    d <- .input(miss + 0, colData, 1L)
    lab <- .label(d$meta, batch)
    rate <- t(rowsum(t(d$x), lab, reorder = FALSE)) / rep(as.vector(table(lab)), each = nrow(d$x))
    gap <- apply(rate, 1L, max) - apply(rate, 1L, min)
    top <- utils::head(order(-gap), min(features, sum(gap > 0)))
    top <- top[order(-rowMeans(rate[top, , drop = FALSE]))]
    lv <- c("Missing in each sample", sprintf("%d of %d features, differing most between batches", length(top), nrow(rate)))
    back <- factor(levels(lab), rev(levels(lab)))
    a <- data.frame(panel = factor(lv[1L], lv), share = colMeans(d$x), batch = factor(lab, rev(levels(lab))))
    g <- ggplot2::ggplot(a, ggplot2::aes(.data$share, .data$batch))
    if (length(top)) {
        # One column per feature, drawn from 10 to 11 so that this panel can go without axis labels.
        m <- length(top)
        h <- data.frame(panel = factor(lv[2L], lv), share = 10 + rep((seq_len(m) - 0.5) / m, length(back)),
            batch = rep(back, each = m), rate = as.vector(rate[top, , drop = FALSE]))
        g <- g + ggplot2::geom_tile(data = h, ggplot2::aes(fill = .data$rate), width = 1 / m, height = 0.9) +
            ggplot2::scale_fill_gradientn(colours = c("#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"),
                limits = c(0, 1), labels = .percent)
    }
    g + ggplot2::geom_point(position = ggplot2::position_jitter(0, 0.18, seed = 1L), colour = .pal[1L], alpha = 0.6,
            size = 1.3) +
        ggplot2::stat_summary(fun = stats::median, geom = "point", shape = 124, size = 7, colour = .ink,
            orientation = "y") +
        ggplot2::facet_wrap(~panel, scales = "free_x") +
        ggplot2::scale_x_continuous(labels = .percent, breaks = function(l) if (l[1L] > 5) NULL else pretty(l, 4L)) +
        ggplot2::labs(x = "Left: share of features missing (bar: median). Right: one column per feature.", y = batch,
            fill = "Samples\nmissing") + .theme()
}

#' @rdname moreBatchPlots
#' @export
plotMeanVariance <- function(x, colData = NULL, by = "batch", bins = 20L, corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    lab <- .label(p$meta, by)
    d <- .stack(p$sets, function(y) do.call(rbind, lapply(levels(lab), function(l) {
        z <- y[lab == l, , drop = FALSE]
        if (nrow(z) < 3L) return(NULL)
        data.frame(.binned(colMeans(z), apply(z, 2L, stats::sd), bins), label = factor(l, levels(lab)))
    })))
    g <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y, colour = .data$label, shape = .data$label)) +
        ggplot2::geom_line(linewidth = 0.7) + ggplot2::geom_point(size = 1.5) + ggplot2::facet_wrap(~set) +
        .colours(nlevels(lab)) + ggplot2::expand_limits(y = 0) +
        ggplot2::labs(x = "Feature mean", y = "Standard deviation (median)", colour = by, shape = by) + .theme()
    .shapes(g, lab)
}

#' @rdname moreBatchPlots
#' @export
plotBatchMA <- function(x, colData = NULL, by = "batch", assay = 1L) {
    d <- .input(x, colData, assay)
    lab <- .label(d$meta, by)
    if (nlevels(lab) < 2L || nlevels(lab) > 9L) stop("This plot needs two to nine batches.")
    each <- function(l) {
        a <- rowMeans(d$x[, lab == l, drop = FALSE])
        b <- rowMeans(d$x[, lab != l, drop = FALSE])
        data.frame(x = (a + b) / 2, y = a - b, label = factor(l, levels(lab)))
    }
    o <- do.call(rbind, lapply(levels(lab), each))
    line <- do.call(rbind, lapply(split(o, o$label), function(v) data.frame(.binned(v$x, v$y, 15L), label = v$label[1L])))
    ggplot2::ggplot(o, ggplot2::aes(.data$x, .data$y)) + ggplot2::geom_point(size = 0.7, colour = .axis) +
        ggplot2::geom_hline(yintercept = 0, colour = .soft, linewidth = 0.3) +
        ggplot2::geom_line(data = line, colour = .pal[1L], linewidth = 0.8) + ggplot2::facet_wrap(~label) +
        ggplot2::labs(x = "Mean level", y = "Batch minus the rest", caption = paste("Blue line: median difference.",
            "A flat line away from zero is a shift; a slope depends on the level.")) + .theme()
}

#' @rdname moreBatchPlots
#' @export
plotBatchQQ <- function(x, colData = NULL, batch = "batch", protected = character(), assay = 1L) {
    d <- .input(x, colData, assay)
    cols <- .columns(d$meta, batch, protected)
    p <- .featureF(t(d$x), cols$batch, cols$cov)$p_value
    p <- sort(pmax(p[is.finite(p)], 1e-300))
    n <- length(p)
    if (!n) stop("There are no finite p-values.")
    i <- seq_len(n)
    o <- data.frame(x = -log10((i - 0.5) / n), y = -log10(p), lo = -log10(stats::qbeta(0.975, i, n - i + 1)),
        hi = -log10(stats::qbeta(0.025, i, n - i + 1)))
    ggplot2::ggplot(o, ggplot2::aes(.data$x)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = "#e7e7e7") +
        ggplot2::geom_line(ggplot2::aes(y = .data$x), colour = .soft, linewidth = 0.4) +
        ggplot2::geom_point(ggplot2::aes(y = .data$y), colour = .pal[1L], size = 1.2) +
        ggplot2::labs(x = "Expected -log10 p", y = "Observed -log10 p",
            caption = "Grey band: 95% range expected without a batch effect") + .theme()
}

#' @rdname moreBatchPlots
#' @export
plotBatchForest <- function(x, colData = NULL, batch = "batch", protected = character(), target = NULL,
                            baseline = NULL, features = 15L, assay = 1L) {
    d <- .input(x, colData, assay)
    y <- t(d$x)
    cols <- .columns(d$meta, batch, protected)
    lv <- levels(cols$batch)
    if (is.null(baseline)) baseline <- lv[1L]
    if (is.null(target)) target <- lv[length(lv)]
    if (!all(c(target, baseline) %in% lv) || target == baseline) stop("Choose two different batches: ", toString(lv), ".")
    # With the baseline first, the coefficient of the target is the difference itself.
    f <- .offsets(y, cols$batch, cols$cov)
    z <- stats::model.matrix(~b, data.frame(b = stats::relevel(cols$batch, baseline)))[, -1L, drop = FALSE]
    m <- cbind(.covDesign(cols$cov, nrow(y)), z)
    k <- match(paste0("b", target), colnames(m))
    est <- f$offsets[target, ] - f$offsets[baseline, ]
    se <- sqrt(chol2inv(qr.R(qr(m)))[k, k] * f$noise)
    o <- data.frame(name = colnames(y), est = est, half = stats::qt(0.975, nrow(y) - ncol(m)) * se)
    o <- o[utils::head(order(-abs(est / se), na.last = NA), features), ]
    o$name <- factor(o$name, o$name[order(o$est)])
    ggplot2::ggplot(o, ggplot2::aes(.data$est, .data$name)) +
        ggplot2::geom_vline(xintercept = 0, colour = .soft, linewidth = 0.3) +
        ggplot2::geom_segment(ggplot2::aes(x = .data$est - .data$half, xend = .data$est + .data$half,
            yend = .data$name), colour = .pal[1L], linewidth = 0.8) +
        ggplot2::geom_point(colour = .pal[1L], size = 2.4) + ggplot2::scale_y_discrete(labels = function(v) substr(v, 1L, 28L)) +
        ggplot2::labs(x = sprintf("Adjusted difference with 95%% interval, %s minus %s", target, baseline), y = NULL) +
        .theme()
}

#' @rdname moreBatchPlots
#' @export
plotBatchFeatures <- function(x, colData = NULL, features = NULL, batch = "batch", by = NULL, protected = character(),
                              count = 4L, corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    y <- p$sets[[1L]]
    if (is.null(features)) features <- .pick(y, p$meta, batch, protected, count)
    if (!all(features %in% colnames(y))) stop("Unknown features: ", toString(utils::head(setdiff(features, colnames(y)))), ".")
    lab <- .label(p$meta, batch)
    grp <- if (is.null(by)) factor(rep("", nrow(y))) else .label(p$meta, by)
    if (nlevels(grp) > length(.pal)) stop("'", by, "' has too many levels to colour.")
    d <- .stack(p$sets, function(m) data.frame(batch = rep(lab, length(features)), group = rep(grp, length(features)),
        feature = factor(rep(features, each = nrow(m)), features), value = as.vector(m[, features])))
    g <- ggplot2::ggplot(d, ggplot2::aes(.data$batch, .data$value)) +
        ggplot2::geom_point(ggplot2::aes(colour = .data$group, shape = .data$group), size = 1.3, alpha = 0.75,
            position = ggplot2::position_jitter(0.2, 0, seed = 1L)) +
        ggplot2::stat_summary(fun = stats::median, geom = "crossbar", width = 0.64, linewidth = 0.35, colour = .ink) +
        ggplot2::facet_wrap(~set + feature, scales = "free_y", ncol = length(features),
            labeller = ggplot2::labeller(.multi_line = FALSE)) +
        .colours(nlevels(grp)) + ggplot2::scale_shape_manual(values = .shp) +
        ggplot2::labs(x = batch, y = "Value (line: median)", colour = by, shape = by) + .theme() +
        ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 7.5))
    if (is.null(by)) g + ggplot2::guides(colour = "none", shape = "none") else g
}

.starts <- function(lab, sets) {
    at <- which(!duplicated(cumsum(c(TRUE, lab[-1L] != lab[-length(lab)]))))
    data.frame(set = rep(factor(names(sets), names(sets)), each = length(at)), at = at - 0.5, label = as.character(lab[at]))
}

.marks <- function(s) list(
    ggplot2::geom_vline(data = s[s$at > 1, ], ggplot2::aes(xintercept = .data$at), colour = .axis, linewidth = 0.3),
    ggplot2::geom_text(data = s, ggplot2::aes(.data$at, Inf, label = .data$label), hjust = -0.2, vjust = 1.4,
        size = 2.8, colour = .soft, inherit.aes = FALSE))

#' @rdname moreBatchPlots
#' @export
plotControlChart <- function(x, colData = NULL, feature = NULL, batch = "batch", order = "order",
                             reference = "reference", corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    ref <- which(.reference(p$meta, reference, 5L))
    if (!is.null(feature) && !feature %in% colnames(p$sets[[1L]])) stop("Unknown feature '", feature, "'.")
    seq <- ref[.sequence(p$meta[ref, , drop = FALSE], batch, order)]
    d <- .stack(p$sets, function(y) {
        v <- if (is.null(feature)) apply(y[seq, , drop = FALSE], 1L, stats::median) else y[seq, feature]
        mid <- stats::median(v)
        s <- stats::mad(v, mid)
        data.frame(pos = seq_along(v), value = v, mid = mid, sd = s, type = factor(ifelse(abs(v - mid) > 3 * s,
            "Beyond 3 SD", "QC sample"), c("QC sample", "Beyond 3 SD")))
    })
    lines <- unique(d[c("set", "mid", "sd")])
    ggplot2::ggplot(d, ggplot2::aes(.data$pos, .data$value)) +
        ggplot2::geom_rect(data = lines, ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = .data$mid - 2 * .data$sd,
            ymax = .data$mid + 2 * .data$sd), fill = "#f0f0f0", inherit.aes = FALSE) +
        ggplot2::geom_hline(data = lines, ggplot2::aes(yintercept = .data$mid), colour = .soft, linewidth = 0.4) +
        ggplot2::geom_hline(data = lines, ggplot2::aes(yintercept = .data$mid - 3 * .data$sd), colour = .soft,
            linewidth = 0.4, linetype = "dashed") +
        ggplot2::geom_hline(data = lines, ggplot2::aes(yintercept = .data$mid + 3 * .data$sd), colour = .soft, linewidth = 0.4, linetype = "dashed") +
        ggplot2::geom_line(colour = .axis, linewidth = 0.4) +
        ggplot2::geom_point(ggplot2::aes(colour = .data$type, shape = .data$type), size = 1.9) +
        ggplot2::scale_colour_manual(values = c("QC sample" = .pal[1L], "Beyond 3 SD" = "#c42f30")) +
        ggplot2::scale_shape_manual(values = c("QC sample" = 16, "Beyond 3 SD" = 4)) +
        .marks(.starts(as.character(p$meta[[batch]])[seq], p$sets)) + ggplot2::facet_wrap(~set, ncol = 1L) +
        ggplot2::labs(x = "QC samples in run order", y = if (is.null(feature)) "Median of all features" else feature,
            colour = NULL, shape = NULL, caption = "Grey band: 2 SD; dashed lines: 3 SD") + .theme() + .noX()
}

#' @rdname moreBatchPlots
#' @export
plotDrift <- function(x, colData = NULL, feature = NULL, batch = "batch", order = "order",
                      reference = "reference", corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    ref <- .reference(p$meta, reference, 4L)
    seq <- .sequence(p$meta, batch, order)
    if (is.null(feature)) feature <- .pick(p$sets[[1L]], p$meta, batch, character(), 1L)
    if (!feature %in% colnames(p$sets[[1L]])) stop("Unknown feature '", feature, "'.")
    lab <- as.character(p$meta[[batch]])[seq]
    q <- ref[seq]
    pos <- seq_along(seq)
    d <- .stack(p$sets, function(y) {
        v <- y[seq, feature]
        curve <- rep(NA_real_, length(v))
        for (l in unique(lab)) {
            i <- which(lab == l)
            fit <- .smooth(pos[i][q[i]], v[i][q[i]], pos[i])
            if (!is.null(fit)) curve[i] <- fit
        }
        data.frame(pos = pos, value = v, curve = curve, batch = lab,
            type = factor(ifelse(q, "Reference / QC", "Study samples"), c("Study samples", "Reference / QC")))
    })
    ggplot2::ggplot(d[order(d$type), ], ggplot2::aes(.data$pos, .data$value)) +
        ggplot2::geom_point(ggplot2::aes(colour = .data$type, shape = .data$type), size = 1.5) +
        ggplot2::geom_line(data = d[!is.na(d$curve), ], ggplot2::aes(y = .data$curve, group = .data$batch),
            colour = .pal[1L], linewidth = 0.8) +
        ggplot2::scale_colour_manual(values = c("Study samples" = .axis, "Reference / QC" = .pal[2L])) +
        ggplot2::scale_shape_manual(values = c("Study samples" = 16, "Reference / QC" = 18)) +
        ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2.5))) +
        .marks(.starts(lab, p$sets)) + ggplot2::facet_wrap(~set, ncol = 1L) +
        ggplot2::labs(x = "Run order", y = feature, colour = NULL, shape = NULL,
            caption = "Blue line: trend of the QC samples in each batch") + .theme()
}

.rsd <- function(x, log2) {
    if (log2) x <- 2^x
    m <- rowMeans(x)
    ifelse(m > 0, 100 * apply(x, 1L, stats::sd) / m, NA_real_)
}

#' @rdname moreBatchPlots
#' @export
plotRSD <- function(sets, colData, reference = "reference", limits = c(20, 30), log2 = TRUE) {
    if (!is.list(sets) || is.null(names(sets))) stop("Supply 'sets' as a named list of matrices.")
    if (length(sets) > length(.pal)) stop("Compare at most ", length(.pal), " versions in one plot.")
    d <- do.call(rbind, lapply(names(sets), function(n) {
        i <- .input(sets[[n]], colData)
        v <- sort(.rsd(i$x[, .reference(i$meta, reference, 3L), drop = FALSE], log2))
        data.frame(set = sprintf("%s (median %.1f%%)", n, stats::median(v)), rsd = c(0, v),
            share = seq(0, length(v)) / nrow(i$x))
    }))
    d$set <- factor(d$set, unique(d$set))
    right <- max(1.5 * max(limits), min(100, max(tapply(d$rsd, d$set, stats::quantile, 0.9))))
    ggplot2::ggplot(d, ggplot2::aes(.data$rsd, .data$share, colour = .data$set)) +
        ggplot2::geom_vline(xintercept = limits, colour = .soft, linewidth = 0.3, linetype = "dashed") +
        ggplot2::geom_step(linewidth = 0.8) + .colours(nlevels(d$set)) +
        ggplot2::coord_cartesian(xlim = c(0, right), ylim = c(0, 1)) +
        ggplot2::scale_x_continuous(labels = function(v) paste0(v, "%")) +
        ggplot2::scale_y_continuous(labels = .percent) +
        ggplot2::labs(x = "Relative standard deviation of the QC samples", y = "Features at or below", colour = NULL) +
        .theme()
}

#' @rdname moreBatchPlots
#' @export
plotReplicates <- function(x, colData = NULL, sample, batch = "batch", corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    s <- as.character(p$meta[[sample]])
    if (!length(s)) stop("Column not found in the sample data: ", sample, ".")
    b <- as.character(p$meta[[batch]])
    k <- which(upper.tri(diag(length(s))), arr.ind = TRUE)
    k <- k[!is.na(s[k[, 1L]]) & !is.na(s[k[, 2L]]), , drop = FALSE]
    lv <- c("Same sample,\nsame batch", "Same sample,\nother batch", "Different\nsamples")
    same <- s[k[, 1L]] == s[k[, 2L]]
    if (!any(same)) stop("No value of '", sample, "' occurs twice, so there are no replicates to compare.")
    kind <- factor(ifelse(!same, lv[3L], ifelse(b[k[, 1L]] == b[k[, 2L]], lv[1L], lv[2L])), lv)
    d <- .stack(p$sets, function(y) data.frame(r = stats::cor(t(.center(y)))[k], kind = kind))
    m <- stats::aggregate(r ~ kind + set, d, stats::median)
    # Thin very large groups evenly; medians use every pair.
    shown <- unlist(lapply(split(seq_len(nrow(d)), list(d$set, d$kind), drop = TRUE), function(i)
        if (length(i) > 1500L) i[round(seq(1, length(i), length.out = 1500L))] else i))
    ggplot2::ggplot(d[shown, ], ggplot2::aes(.data$kind, .data$r)) +
        ggplot2::geom_point(position = ggplot2::position_jitter(0.25, 0, seed = 1L), colour = .pal[1L], alpha = 0.35,
            size = 0.9) +
        ggplot2::geom_crossbar(data = m, ggplot2::aes(ymin = .data$r, ymax = .data$r), width = 0.72, linewidth = 0.35,
            colour = .ink) +
        ggplot2::geom_text(data = m, ggplot2::aes(label = sprintf("%.2f", .data$r)), nudge_x = 0.36, hjust = -0.1,
            size = 3, colour = .ink) +
        ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = c(0.5, 0.85))) +
        ggplot2::facet_wrap(~set) + ggplot2::labs(x = NULL, y = "Correlation (line: median)") + .theme() +
        ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
}

#' @rdname moreBatchPlots
#' @export
plotTradeoff <- function(comparison) {
    t <- comparison[!is.na(comparison$batch_left) & !is.na(comparison$biology_kept), ]
    if (!nrow(t)) stop("This plot needs methods with both scores; run compareMethods() with protected covariates.")
    t$type <- factor(ifelse(t$method == "none", "No correction", "Method"), c("Method", "No correction"))
    # Stack the labels of close points above them.
    t <- t[order(t$batch_left), ]
    wide <- 0.16 * max(t$batch_left)
    step <- 0.06 * max(t$biology_kept)
    t$at <- t$biology_kept + step
    for (i in seq_len(nrow(t))[-1L]) {
        near <- which(t$batch_left[seq_len(i - 1L)] > t$batch_left[i] - wide)
        while (any(abs(t$at[near] - t$at[i]) < step)) t$at[i] <- t$at[i] + step / 2
    }
    ggplot2::ggplot(t, ggplot2::aes(.data$batch_left, .data$biology_kept)) +
        ggplot2::geom_segment(ggplot2::aes(xend = .data$batch_left, yend = .data$at - step / 3), colour = .axis,
            linewidth = 0.3) +
        ggplot2::geom_point(ggplot2::aes(colour = .data$type, shape = .data$type), size = 3) +
        ggplot2::geom_text(ggplot2::aes(y = .data$at, label = .data$method), size = 3, hjust = 0, colour = .ink) +
        ggplot2::scale_colour_manual(values = c(Method = .pal[1L], "No correction" = "#9c9c9c")) +
        ggplot2::scale_shape_manual(values = c(Method = 16, "No correction" = 15)) +
        ggplot2::expand_limits(x = 0, y = 0) +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(c(0.03, 0.2))) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(0, 0.1))) +
        ggplot2::labs(x = "Batch signal left (lower is better)", y = "Biology kept (higher is better)", colour = NULL,
            shape = NULL) + .theme()
}
