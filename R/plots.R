# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

.pal <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
.shp <- c(16, 17, 15, 18, 25, 8, 4, 3)

.theme <- function() ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(colour = "#e7e7e7", linewidth = 0.3),
    axis.text = ggplot2::element_text(colour = "#666666"),
    axis.title = ggplot2::element_text(colour = "#666666"),
    plot.title = ggplot2::element_text(face = "bold", size = 11, colour = "#191919"),
    strip.text = ggplot2::element_text(face = "bold", hjust = 0, colour = "#191919"),
    plot.background = ggplot2::element_rect(fill = "white", colour = NA))

.colours <- function(n, what = "colour") {
    v <- if (n <= length(.pal)) .pal[seq_len(n)] else rep("#9c9c9c", n)
    if (what == "fill") ggplot2::scale_fill_manual(values = v) else ggplot2::scale_colour_manual(values = v)
}

# Observed data and, when present, the corrected assay; samples in rows.
.pair <- function(x, colData, assay, corrected, missing = FALSE) {
    d <- .input(x, colData, assay, missing)
    sets <- list("Before correction" = t(d$x))
    if (is.null(corrected) && methods::is(x, "SummarizedExperiment") &&
        "corrected" %in% SummarizedExperiment::assayNames(x))
        corrected <- SummarizedExperiment::assay(x, "corrected")
    if (!is.null(corrected)) {
        if (!identical(dim(corrected), dim(d$x))) stop("'corrected' must have the same dimensions as 'x'.")
        sets[["After correction"]] <- t(corrected)
    }
    list(sets = sets, meta = d$meta)
}

.stack <- function(sets, f) {
    out <- do.call(rbind, lapply(names(sets), function(n) data.frame(set = n, f(sets[[n]]))))
    out$set <- factor(out$set, names(sets))
    out
}

.label <- function(meta, by) {
    if (!by %in% names(meta)) stop("Column not found in the sample data: ", by, ".")
    factor(meta[[by]], unique(meta[[by]]))
}

#' Plots for batch effects
#'
#' Each function returns a `ggplot`. Plots show the data before and after
#' correction side by side when a corrected assay is present or supplied.
#'
#' @inheritParams correctBatch
#' @param corrected Optional corrected matrix; found automatically in a
#'   `SummarizedExperiment` returned by [correctBatch()].
#' @param by Column used for colour.
#' @param ellipse Whether to draw the outline expected to hold 95% of each group.
#' @param covariate Covariate to tabulate against batch.
#' @param feature Feature name; the default is the one most affected by batch.
#' @param comparison Output of [compareMethods()].
#' @return A `ggplot` object.
#' @examples
#' set.seed(1)
#' se <- correctBatch(syntheticOmics(features = 60), protected = "group")
#' plotBatchPCA(se)
#' plotBatchVariance(se, protected = "group")
#' plotBatchRLE(se)
#' plotBatchDensity(se)
#' plotBatchCorrelation(se)
#' plotConfounding(se, covariate = "group")
#' plotBatchPvalues(se, protected = "group")
#' plotBatchVolcano(se, protected = "group")
#' plotRunOrder(se)
#' plotMethodComparison(compareMethods(se, protected = "group", repeats = 1))
#' @name batchPlots
NULL

#' @rdname batchPlots
#' @export
plotBatchPCA <- function(x, colData = NULL, by = "batch", corrected = NULL, ellipse = FALSE, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    lab <- .label(p$meta, by)
    d <- .stack(p$sets, function(y) {
        s <- .pca(y, 2L)
        if (ncol(s$scores) < 2L) stop("PCA plots need at least two components.")
        data.frame(s$scores, label = lab)
    })
    v <- vapply(p$sets, function(y) sprintf("PC1 %.0f%%, PC2 %.0f%%", 100 * .pca(y, 2L)$share[1L],
        100 * .pca(y, 2L)$share[2L]), "")
    levels(d$set) <- paste0(names(v), " (", v, ")")
    g <- ggplot2::ggplot(d, ggplot2::aes(.data$PC1, .data$PC2, colour = .data$label)) +
        ggplot2::facet_wrap(~set, scales = "free") + .colours(nlevels(lab)) +
        ggplot2::labs(colour = by, shape = by) + .theme()
    if (ellipse && nlevels(lab) <= length(.pal))
        g <- g + ggplot2::stat_ellipse(type = "norm", linewidth = 0.4, show.legend = FALSE, na.rm = TRUE)
    if (nlevels(lab) <= length(.shp)) g + ggplot2::geom_point(ggplot2::aes(shape = .data$label), size = 2) +
        ggplot2::scale_shape_manual(values = .shp)
    else g + ggplot2::geom_point(size = 1.5) + ggplot2::guides(colour = "none") +
        ggplot2::labs(caption = "Too many levels to colour separately; facet or subset to identify them.")
}

#' @rdname batchPlots
#' @export
plotBatchVariance <- function(x, colData = NULL, batch = "batch", protected = character(),
                              corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    terms <- c(batch, protected)
    d <- .stack(p$sets, function(y) {
        y <- .center(y)
        data.frame(term = factor(terms, rev(terms)), share = vapply(terms, function(t) {
            q <- qr(stats::model.matrix(~., p$meta[t]))
            1 - sum(qr.resid(q, y)^2) / sum(y^2)
        }, 1))
    })
    ggplot2::ggplot(d, ggplot2::aes(.data$share, .data$term)) +
        ggplot2::geom_col(width = 0.45, fill = .pal[1L]) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", 100 * .data$share)), hjust = -0.15,
            size = 3, colour = "#191919") +
        ggplot2::facet_wrap(~set) +
        ggplot2::scale_x_continuous(labels = function(v) paste0(round(100 * v), "%"),
            expand = ggplot2::expansion(c(0, 0.2))) +
        ggplot2::labs(x = "Variation explained, one factor at a time", y = NULL) + .theme() +
        ggplot2::theme(panel.spacing.x = ggplot2::unit(1.5, "lines"))
}

#' @rdname batchPlots
#' @export
plotBatchRLE <- function(x, colData = NULL, by = "batch", corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    lab <- .label(p$meta, by)
    o <- order(lab)
    if (length(o) > 120L) o <- o[round(seq(1, length(o), length.out = 120L))]
    d <- .stack(p$sets, function(y) {
        r <- sweep(y, 2L, apply(y, 2L, stats::median))[o, , drop = FALSE]
        q <- t(apply(r, 1L, stats::quantile, c(0.1, 0.25, 0.5, 0.75, 0.9), names = FALSE))
        data.frame(pos = seq_along(o), q, label = lab[o])
    })
    ggplot2::ggplot(d, ggplot2::aes(.data$pos, colour = .data$label)) +
        ggplot2::geom_linerange(ggplot2::aes(ymin = .data$X1, ymax = .data$X5), linewidth = 0.4, alpha = 0.5) +
        ggplot2::geom_linerange(ggplot2::aes(ymin = .data$X2, ymax = .data$X4), linewidth = 1.3) +
        ggplot2::geom_point(ggplot2::aes(y = .data$X3), size = 0.5, colour = "#191919") +
        ggplot2::geom_hline(yintercept = 0, colour = "#666666", linewidth = 0.3) +
        ggplot2::facet_wrap(~set, ncol = 1L) + .colours(nlevels(lab)) +
        ggplot2::labs(x = paste0("Samples, grouped by ", by, if (length(o) < length(lab)) " (120 shown)"),
            y = "Deviation from feature median", colour = by) + .theme() +
        ggplot2::theme(axis.text.x = ggplot2::element_blank(), panel.grid.major.x = ggplot2::element_blank())
}

#' @rdname batchPlots
#' @export
plotBatchDensity <- function(x, colData = NULL, by = "batch", corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    lab <- .label(p$meta, by)
    d <- .stack(p$sets, function(y) do.call(rbind, lapply(levels(lab), function(l) {
        k <- stats::density(y[lab == l, ], n = 256L)
        data.frame(value = k$x, density = k$y, label = factor(l, levels(lab)))
    })))
    ggplot2::ggplot(d, ggplot2::aes(.data$value, .data$density, colour = .data$label)) +
        ggplot2::geom_line(linewidth = 0.7) + ggplot2::facet_wrap(~set) + .colours(nlevels(lab)) +
        ggplot2::labs(x = "Value", y = "Density", colour = by) + .theme()
}

#' @rdname batchPlots
#' @export
plotBatchCorrelation <- function(x, colData = NULL, by = "batch", corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    lab <- .label(p$meta, by)
    o <- order(lab)
    if (length(o) > 150L) o <- o[round(seq(1, length(o), length.out = 150L))]
    n <- length(o)
    d <- .stack(p$sets, function(y) data.frame(i = rep(seq_len(n), n), j = rep(seq_len(n), each = n),
        r = as.vector(stats::cor(t(.center(y)[o, , drop = FALSE])))))
    top <- stats::quantile(abs(d$r[d$i != d$j]), 0.99, names = FALSE)
    d$r <- pmin(pmax(d$r, -top), top)
    cut <- which(diff(as.integer(lab[o])) != 0) + 0.5
    ggplot2::ggplot(d, ggplot2::aes(.data$i, .data$j, fill = .data$r)) + ggplot2::geom_raster() +
        ggplot2::geom_vline(xintercept = cut, colour = "white", linewidth = 0.5) +
        ggplot2::geom_hline(yintercept = cut, colour = "white", linewidth = 0.5) +
        ggplot2::scale_fill_gradientn(colours = c("#1b64be", "#84b9f3", "#efefef", "#f29b9b", "#c42f30"),
            limits = c(-top, top)) +
        ggplot2::scale_y_reverse() + ggplot2::facet_wrap(~set) +
        ggplot2::labs(x = paste("Samples, grouped by", by), y = NULL, fill = "Correlation") + .theme() +
        ggplot2::theme(axis.text = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(), aspect.ratio = 1)
}

#' @rdname batchPlots
#' @export
plotConfounding <- function(x, colData = NULL, batch = "batch", covariate, assay = 1L) {
    m <- .input(x, colData, assay)$meta
    d <- as.data.frame(table(batch = .label(m, batch), group = .label(m, covariate)))
    ggplot2::ggplot(d, ggplot2::aes(.data$group, .data$batch, fill = .data$Freq)) +
        ggplot2::geom_tile(colour = "white", linewidth = 0.8) +
        ggplot2::geom_text(ggplot2::aes(label = .data$Freq), size = 3.2,
            colour = ifelse(d$Freq > 0.55 * max(d$Freq), "white", "#191919")) +
        ggplot2::scale_fill_gradientn(colours = c("#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be"),
            limits = c(0, max(d$Freq))) +
        ggplot2::labs(x = covariate, y = batch, fill = "Samples") + .theme() +
        ggplot2::theme(panel.grid = ggplot2::element_blank())
}

#' @rdname batchPlots
#' @export
plotBatchPvalues <- function(x, colData = NULL, batch = "batch", protected = character(), assay = 1L) {
    d <- .input(x, colData, assay)
    cols <- .columns(d$meta, batch, protected)
    p <- .featureF(t(d$x), cols$batch, cols$cov)
    p <- p[is.finite(p$p_value), ]
    ggplot2::ggplot(p, ggplot2::aes(.data$p_value)) +
        ggplot2::geom_histogram(breaks = seq(0, 1, 0.05), fill = .pal[1L], colour = "white") +
        ggplot2::geom_hline(yintercept = nrow(p) / 20, linetype = "dashed", colour = "#666666") +
        ggplot2::labs(x = "p-value", y = "Features",
            caption = "Dashed line: expected height without any batch effect") + .theme()
}

#' @rdname batchPlots
#' @export
plotBatchVolcano <- function(x, colData = NULL, batch = "batch", protected = character(), assay = 1L) {
    d <- .input(x, colData, assay)
    y <- t(d$x)
    cols <- .columns(d$meta, batch, protected)
    lv <- levels(cols$batch)
    base <- .covDesign(cols$cov, nrow(y))
    f <- .offsets(y, cols$batch, cols$cov)
    m <- cbind(base, stats::model.matrix(~batch, data.frame(batch = cols$batch))[, -1L, drop = FALSE])
    se <- sqrt(chol2inv(qr.R(qr(m)))[ncol(m), ncol(m)] * f$noise)
    est <- f$offsets[length(lv), ] - f$offsets[1L, ]
    p <- 2 * stats::pt(-abs(est / se), nrow(y) - ncol(m))
    o <- data.frame(est = est, y = -log10(pmax(p, 1e-300)),
        hit = factor(ifelse(stats::p.adjust(p, "BH") < 0.05, "BH q < 0.05", "Not significant"),
            c("Not significant", "BH q < 0.05")))
    o <- o[is.finite(o$y), ]
    ggplot2::ggplot(o, ggplot2::aes(.data$est, .data$y, colour = .data$hit)) +
        ggplot2::geom_vline(xintercept = 0, colour = "#c2c2c2") + ggplot2::geom_point(size = 1.4) +
        ggplot2::scale_colour_manual(values = c("Not significant" = "#c2c2c2", "BH q < 0.05" = .pal[1L])) +
        ggplot2::labs(x = paste("Adjusted difference,", lv[length(lv)], "minus", lv[1L]), y = "-log10 p",
            colour = NULL) + .theme()
}

#' @rdname batchPlots
#' @export
plotRunOrder <- function(x, colData = NULL, feature = NULL, batch = "batch", order = "order",
                         reference = "reference", assay = 1L) {
    d <- .input(x, colData, assay)
    if (!order %in% names(d$meta) || !is.numeric(d$meta[[order]]))
        stop("Supply a numeric run-order column named '", order, "'.")
    b <- .columns(d$meta, batch, character())$batch
    if (is.null(feature)) feature <- rownames(d$x)[which.max(.featureF(t(d$x), b, NULL)$partial_r2)]
    if (!feature %in% rownames(d$x)) stop("Unknown feature '", feature, "'.")
    ref <- .marked(d$meta, reference) %||% rep(FALSE, length(b))
    o <- data.frame(order = d$meta[[order]], value = d$x[feature, ], batch = b,
        type = factor(ifelse(ref, "Reference / QC", "Study samples"), c("Study samples", "Reference / QC")))
    ggplot2::ggplot(o[order(ref), ], ggplot2::aes(.data$order, .data$value, colour = .data$type, shape = .data$type)) +
        ggplot2::geom_point(size = 1.8) + ggplot2::facet_grid(~batch, scales = "free_x", space = "free_x") +
        ggplot2::scale_colour_manual(values = c("Study samples" = "#9c9c9c", "Reference / QC" = .pal[2L])) +
        ggplot2::scale_shape_manual(values = c("Study samples" = 16, "Reference / QC" = 18)) +
        ggplot2::labs(x = "Run order", y = feature, colour = NULL, shape = NULL) + .theme()
}

#' @rdname batchPlots
#' @export
plotMethodComparison <- function(comparison) {
    t <- comparison[!is.na(comparison$batch_left), ]
    lv <- c("Batch signal left (lower is better)", "Biology kept (higher is better)")
    d <- data.frame(method = factor(rep(t$method, 2L), rev(t$method)), value = c(t$batch_left, t$biology_kept),
        panel = factor(rep(lv, each = nrow(t)), lv))
    d <- d[!is.na(d$value), ]
    ggplot2::ggplot(d, ggplot2::aes(.data$value, .data$method)) +
        ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$value, yend = .data$method), colour = "#e7e7e7") +
        ggplot2::geom_point(size = 3, colour = .pal[1L]) +
        ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", .data$value)), hjust = -0.35, size = 3) +
        ggplot2::facet_wrap(~panel, scales = "free_x") +
        ggplot2::scale_x_continuous(expand = ggplot2::expansion(c(0.05, 0.25))) +
        ggplot2::labs(x = "Adjusted share of held-out variation", y = NULL) + .theme()
}

#' @importFrom ggplot2 .data
NULL
