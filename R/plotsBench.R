# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

.mix <- function(colour, other, share) {
    v <- grDevices::col2rgb(c(colour, other))
    grDevices::rgb(t(round(v[, 1L] + share * (v[, 2L] - v[, 1L]))), maxColorValue = 255)
}

# Five steps of one colour, light for the worst and dark for the best.
.tones <- function(colour) c(.mix(colour, "#ffffff", 0.86), .mix(colour, "#ffffff", 0.55), .mix(colour, "#ffffff", 0.2),
    .mix(colour, "#000000", 0.2), .mix(colour, "#000000", 0.5))

.looks <- function(methods, soft = 0) {
    v <- if (length(methods) > length(.pal)) rep(.pal[1L], length(methods)) else .pal[seq_along(methods)]
    stats::setNames(vapply(v, .mix, "", other = "#ffffff", share = soft), methods)
}

# A benchmark as one row per method, criterion and dataset.
.long <- function(results, lower = character()) {
    results <- as.data.frame(results)
    if (!all(c("method", "criterion", "value") %in% names(results))) {
        name <- if ("method" %in% names(results)) as.character(results$method) else rownames(results)
        wide <- results[vapply(results, is.numeric, NA) & names(results) != "rank"]
        if (!length(wide)) stop("Supply the columns method, criterion and value, or a table with methods in rows and ",
            "criteria in columns.")
        results <- data.frame(method = rep(name, length(wide)), criterion = rep(names(wide), each = nrow(wide)),
            value = unlist(wide, use.names = FALSE))
    }
    if (!"dataset" %in% names(results)) results$dataset <- "all"
    key <- c("method", "criterion", "dataset")
    results[key] <- lapply(results[key], as.character)
    if (length(unknown <- setdiff(lower, results$criterion)))
        stop("Not a criterion of these results: ", paste(unknown, collapse = ", "), ".")
    id <- do.call(paste, c(results[key], sep = "\r"))
    out <- results[!duplicated(id), key]
    out$value <- as.vector(tapply(results$value, factor(id, unique(id)), .average))
    rownames(out) <- NULL
    out
}

.average <- function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)

.wide <- function(value, rows, columns) {
    out <- tapply(value, list(factor(rows, unique(rows)), factor(columns, unique(columns))), .average)
    array(out, dim(out), dimnames(out))
}

# Mean value of each method and criterion, scaled so that the best method has 1 and the worst 0.
.scaled <- function(t, lower) {
    x <- .wide(t$value, t$method, t$criterion)
    s <- apply(sweep(x, 2L, ifelse(colnames(x) %in% lower, -1, 1), "*"), 2L, function(v) {
        r <- if (all(is.na(v))) c(0, 0) else range(v, na.rm = TRUE)
        if (r[2L] > r[1L]) (v - r[1L]) / (r[2L] - r[1L]) else ifelse(is.na(v), NA, 1)
    })
    list(x = x, score = matrix(s, nrow(x), dimnames = dimnames(x)))
}

# The group of every criterion, or the family of every method, from an argument or a column of the results.
.choice <- function(given, results, by, column, items) {
    if (is.null(given) && all(c(by, column) %in% names(results))) {
        d <- results[!duplicated(results[[by]]), ]
        given <- stats::setNames(as.character(d[[column]]), d[[by]])
    }
    if (is.null(given)) return(stats::setNames(rep("", length(items)), items))
    out <- as.character(unlist(given)[items])
    stats::setNames(ifelse(is.na(out), "Other", out), items)
}

#' Figures for benchmarks
#'
#' Figures that compare many methods over many datasets and criteria: a table of
#' dots, ranks, scores, robustness, and a map for every method.
#'
#' The colours of `plotScoreboard()` run from the worst to the best method in each
#' column, so they show the order and not how large the differences are;
#' `values = TRUE` writes the values too. The bars show the mean of the scaled
#' scores. Its text has the right size when the figure is drawn as large as
#' `attr(plot, "inches")` says.
#'
#' For `rankScores()` and `plotRanks()`, the methods are ranked for each dataset
#' and criterion, and the rank is divided by the number of methods, so that the
#' best has 1. The score is the mean over the criteria. Methods without a value
#' get no rank.
#'
#' @param results One row per method, criterion and, if there are several,
#'   dataset, with the columns `method`, `criterion`, `value` and `dataset`; or a
#'   table with methods in rows and criteria in columns, such as the output of
#'   [compareMethods()].
#' @param lower Criteria for which lower values are better.
#' @param groups Optional named vector that puts criteria under a common heading,
#'   or a column `group` of the results.
#' @param families The same for methods, or a column `family`.
#' @param values Whether to write the values in the dots.
#' @param ncol Number of panels in a row.
#' @param along Column with a setting that changes, such as the number of samples
#'   or the strength of the batch effect.
#' @param criterion Which criterion to draw; not needed if there is only one.
#' @param sets Named list of features-by-samples matrices or results of
#'   [correctBatch()], such as the truth, the uncorrected data and each method.
#' @param colData Sample data for the matrices.
#' @param by Column used for colour.
#' @param group Optional column used for the shape, such as the biology to keep.
#' @param scores Optional named vector with a number or text to print for each map.
#' @return A `ggplot` object; `rankScores()` returns a matrix with methods in rows
#'   and datasets in columns.
#' @references Li H et al. (2023) Nature Communications 14, 1548,
#'   \doi{10.1038/s41467-023-37168-7}, for the table of dots.
#'
#'   Li B et al. (2022) Nature Methods 19, 662-670,
#'   \doi{10.1038/s41592-022-01480-9}, for ranks, scores and robustness.
#' @examples
#' set.seed(1)
#' d <- expand.grid(method = c("none", "limma", "ComBat"), criterion = c("Error", "Biology kept"),
#'     dataset = paste("Study", 1:6), strength = c(1, 2))
#' d$value <- runif(nrow(d)) + 0.5 * (d$method == "none") * (d$criterion == "Error")
#' plotScoreboard(d, lower = "Error")
#' plotRanks(d, lower = "Error")
#' plotScores(d, lower = "Error")
#' plotRobustness(d, "strength", criterion = "Error", lower = "Error")
#' se <- syntheticOmics(features = 60)
#' x <- SummarizedExperiment::assay(se)
#' plotGallery(list("No correction" = x, limma = correctBatch(x, SummarizedExperiment::colData(se),
#'     method = "limma", protected = "group")), SummarizedExperiment::colData(se), group = "group")
#' @name benchmarkPlots
NULL

#' @rdname benchmarkPlots
#' @export
rankScores <- function(results, lower = character()) {
    t <- .long(results, lower)
    good <- ifelse(t$criterion %in% lower, -1, 1) * t$value
    score <- stats::ave(good, t$dataset, t$criterion, FUN = function(v) rank(v, na.last = "keep") / sum(!is.na(v)))
    .wide(score, t$method, t$dataset)
}

#' @rdname benchmarkPlots
#' @export
plotScoreboard <- function(results, lower = character(), groups = NULL, families = NULL, values = FALSE) {
    s <- .scaled(.long(results, lower), lower)
    x <- s$x
    score <- s$score
    groups <- .choice(groups, results, "criterion", "group", colnames(x))
    families <- .choice(families, results, "method", "family", rownames(x))
    heads <- unique(unname(groups))
    parts <- vapply(heads, function(g) rowMeans(score[, groups == g, drop = FALSE], na.rm = TRUE), numeric(nrow(x)))
    parts <- matrix(parts, nrow(x), dimnames = list(rownames(x), NULL))
    overall <- rowMeans(parts, na.rm = TRUE)
    unit <- 0.27  # Inches for one cell; 0.062 inches for one letter.
    slope <- 1.06 * 0.062 * sin(pi / 4) / unit

    # Rows from top to bottom: family headings and methods.
    best <- sort(tapply(overall, factor(families, unique(families)), max, na.rm = TRUE), decreasing = TRUE)
    rows <- do.call(rbind, lapply(names(best), function(f) {
        m <- names(sort(-overall[families == f], na.last = TRUE))
        data.frame(name = c(if (nzchar(f)) f, m), head = c(if (nzchar(f)) TRUE, rep(FALSE, length(m))),
            odd = c(if (nzchar(f)) FALSE, seq_along(m) %% 2L == 0L))
    }))
    rows$y <- -seq_len(nrow(rows)) + 1
    lines <- rows[!rows$head, ]

    # Places of the dots and of the bar of each group from left to right.
    at <- 1.5
    place <- stats::setNames(numeric(ncol(x)), colnames(x))
    bar <- right <- left <- numeric(length(heads))
    for (i in seq_along(heads)) {
        k <- which(groups == heads[i])
        place[k] <- at + 0.9 + seq_along(k) - 1
        left[i] <- at + 0.4
        at <- max(place[k])
        bar[i] <- at + 0.75
        if (length(heads) > 1L) at <- at + 2.3
        right[i] <- if (length(heads) > 1L) at else at + 0.5
    }
    several <- length(heads) > 1L
    names <- max(nchar(rows$name)) * 0.062 / unit + 0.7
    tall <- max(nchar(colnames(x)), 7L) * slope + 1.5
    reach <- max(place + nchar(colnames(x)) * slope + 0.3, at + 0.4)
    tones <- vapply(.pal[c(2L, 1L, 3L, 7L, 4L, 5L, 6L, 8L)][(seq_along(heads) - 1L) %% 8L + 1L], .tones, character(5L))
    tones <- matrix(tones, 5L)
    pick <- function(g, v) tones[cbind(pmin(4, floor(v * 5)) + 1, g)]

    box <- function(x0, x1, y, half, fill) data.frame(xmin = x0, xmax = x1, ymin = y - half, ymax = y + half, fill = fill)
    boxes <- rbind(
        if (any(rows$head)) box(-names, at + 0.4, rows$y[rows$head], 0.5, "#f5efe3"),
        if (any(rows$odd)) box(-names, at + 0.4, rows$y[rows$odd], 0.5, "#f3f3f3"),
        box(0.15, 0.15 + 1.35 * overall[lines$name], lines$y, 0.32,
            vapply(overall[lines$name], function(v) .mix("#4a4a4a", "#ffffff", 0.55 * (1 - v)), "")),
        if (several) do.call(rbind, lapply(seq_along(heads), function(i) box(bar[i], bar[i] + 1.35 * parts[lines$name, i],
            lines$y, 0.32, pick(i, parts[lines$name, i])))),
        if (any(nzchar(heads))) box(left, right, tall + 0.475, 0.475, tones[5L, ])[nzchar(heads), ])
    boxes <- boxes[!is.na(boxes$xmax), ]

    dots <- data.frame(x = rep(unname(place), each = nrow(lines)), y = rep(lines$y, ncol(x)),
        value = as.vector(x[lines$name, ]), score = as.vector(score[lines$name, ]),
        group = rep(match(groups, heads), each = nrow(lines)))
    gone <- dots[is.na(dots$score), ]
    dots <- dots[!is.na(dots$score), ]
    dots$fill <- pick(dots$group, dots$score)
    circle <- function(d, r) {
        a <- seq(0, 2 * pi, length.out = 41L)[-41L]
        data.frame(x = rep(d$x, each = 40L) + r * cos(a), y = rep(d$y, each = 40L) + r * sin(a),
            id = rep(seq_len(nrow(d)), each = 40L), fill = rep(d$fill, each = 40L), edge = rep(d$edge, each = 40L))
    }
    dots$edge <- ifelse(dots$score < 0.2, .axis, "#ffffff")
    foot <- min(rows$y) - 1.5
    key <- data.frame(x = -names + 0.2 + 7 * 0.062 / unit + (rep(0:4, length(heads))) * 0.62,
        y = foot - (rep(seq_along(heads), each = 5L) - 1) * 0.62, fill = as.vector(tones), edge = rep(c(.axis, rep("#ffffff", 4L)),
            length(heads)))
    notes <- c(if (any(colnames(x) %in% lower)) "Lower values are better", if (nrow(gone)) "No result; not in the bars")
    low <- foot - 0.8 * (length(heads) - 1 + seq_along(notes))
    points <- data.frame(x = c(place[colnames(x) %in% lower], if (length(lower)) -names + 0.4),
        y = c(rep(0.7, sum(colnames(x) %in% lower)), if (length(lower)) low[1L]))
    if (nrow(gone) || length(notes) == 2L) gone <- rbind(gone[c("x", "y")], data.frame(x = -names + 0.4, y = low[length(low)]))
    triangle <- data.frame(x = rep(points$x, each = 3L) + c(-0.15, 0.15, 0), y = rep(points$y, each = 3L) + c(0.12, 0.12, -0.14),
        id = rep(seq_len(nrow(points)), each = 3L))
    text <- function(d, size, ...) ggplot2::geom_text(ggplot2::aes(.data$x, .data$y, label = .data$text), d,
        size = size / ggplot2::.pt, ...)
    label <- data.frame(x = place, y = 1, text = colnames(x))
    bars <- data.frame(x = c(0.35, if (several) bar + 0.2), y = 1, text = "Overall")
    titles <- data.frame(x = (left + right) / 2, y = tall + 0.475, text = heads)[nzchar(heads), ]
    bottom <- min(foot, low) - 0.6
    top <- tall + if (any(nzchar(heads))) 1.1 else 0
    g <- ggplot2::ggplot() +
        ggplot2::geom_rect(ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax,
            fill = .data$fill), boxes) +
        ggplot2::geom_polygon(ggplot2::aes(.data$x, .data$y, group = .data$id, fill = .data$fill, colour = .data$edge),
            circle(dots, 0.38), linewidth = 0.25) +
        ggplot2::geom_polygon(ggplot2::aes(.data$x, .data$y, group = .data$id, fill = .data$fill, colour = .data$edge),
            circle(key, 0.26), linewidth = 0.25) +
        text(data.frame(x = -0.1, y = lines$y, text = lines$name), 8.5, hjust = 1, colour = .ink) +
        text(label, 7.8, angle = 45, hjust = 0, vjust = 0, colour = .soft) +
        text(bars, 7.8, angle = 45, hjust = 0, vjust = 0, colour = .ink, fontface = "bold") +
        text(data.frame(x = c(-names + 0.2, max(key$x) + 0.6), y = foot, text = c("Worst", "Best in the column")), 7.5,
            hjust = 0, colour = .soft)
    if (any(rows$head)) g <- g + text(data.frame(x = -names + 0.2, y = rows$y, text = rows$name)[rows$head, ], 8.5, hjust = 0,
        colour = .ink, fontface = "bold")
    if (nrow(titles)) {
        room <- (right - left - 0.3)[nzchar(heads)] * unit / (nchar(titles$text) * 0.075)
        g <- g + text(titles, pmin(8.5, 8.5 * room), colour = "white", fontface = "bold")
    }
    if (nrow(points)) g <- g + ggplot2::geom_polygon(ggplot2::aes(.data$x, .data$y, group = .data$id), triangle, fill = .soft)
    if (nrow(gone)) g <- g + ggplot2::geom_segment(ggplot2::aes(x = .data$x - 0.15, xend = .data$x + 0.15, y = .data$y,
        yend = .data$y), gone, colour = .axis, linewidth = 0.6)
    if (length(notes)) g <- g + text(data.frame(x = -names + 0.9, y = low, text = notes), 7.5, hjust = 0, colour = .soft)
    if (values) g <- g + text(data.frame(dots[c("x", "y")], text = format(signif(dots$value, 2L), trim = TRUE,
        drop0trailing = TRUE)[seq_len(nrow(dots))]), 5.5, colour = ifelse(dots$score >= 0.6, "white", .ink))
    g <- g + ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
        ggplot2::coord_equal(xlim = c(-names, reach + 0.4), ylim = c(bottom, top), expand = FALSE) + ggplot2::theme_void() +
        ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
    attr(g, "inches") <- c(names + reach + 0.4, top - bottom) * unit
    g
}

# Mean and half the width of its 95% confidence interval.
.limits <- function(v) {
    v <- v[!is.na(v)]
    n <- length(v)
    c(mean = if (n) mean(v) else NA_real_, half = if (n > 1L) stats::qt(0.975, n - 1) * stats::sd(v) / sqrt(n) else 0)
}

#' @rdname benchmarkPlots
#' @export
plotRanks <- function(results, lower = character()) {
    s <- rankScores(results, lower)
    middle <- apply(s, 1L, stats::median, na.rm = TRUE)
    order <- rownames(s)[order(-middle, -rowMeans(s, na.rm = TRUE))]
    d <- data.frame(method = factor(rep(rownames(s), ncol(s)), rev(order)), score = as.vector(s))
    d <- d[!is.na(d$score), ]
    few <- ncol(s) <= 60L
    g <- ggplot2::ggplot(d, ggplot2::aes(.data$score, .data$method, fill = .data$method)) +
        ggplot2::geom_boxplot(width = 0.62, colour = .soft, linewidth = 0.4, outlier.shape = if (few) NA else 16,
            outlier.size = 0.8, outlier.alpha = 0.5, show.legend = FALSE)
    if (few) {
        # Spread the dots in the same way every time without using random numbers of the session.
        d$y <- as.integer(d$method) + 0.34 * ((seq_len(nrow(d)) * 0.618) %% 1 - 0.5)
        g <- g + ggplot2::geom_point(ggplot2::aes(y = .data$y), d, size = 1.1, stroke = 0, alpha = 0.5, colour = .ink,
            show.legend = FALSE)
    }
    g + ggplot2::scale_fill_manual(values = .looks(order, 0.35)) +
        ggplot2::scale_x_continuous(limits = c(0, 1.03), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
        ggplot2::labs(title = sprintf("All datasets (n = %d)", ncol(s)), y = NULL,
            x = "Accuracy score (mean rank; 1 = best everywhere)") + .theme() +
        .note(paste0("Line: median. Box: middle half of the datasets.", if (few) " Dots: datasets."), 1L) + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' @rdname benchmarkPlots
#' @export
plotScores <- function(results, lower = character(), ncol = 3L) {
    t <- .long(results, lower)
    s <- rowMeans(rankScores(results, lower), na.rm = TRUE)
    order <- names(s)[order(-s)]
    n <- length(unique(t$dataset))
    panel <- function(k) factor(paste0(k, ifelse(k %in% lower, "\nLower is better", "\nHigher is better")),
        paste0(unique(t$criterion), ifelse(unique(t$criterion) %in% lower, "\nLower is better", "\nHigher is better")))
    m <- unique(t[c("method", "criterion")])
    m <- cbind(m, t(mapply(function(a, b) .limits(t$value[t$method == a & t$criterion == b]), m$method, m$criterion)))
    m$panel <- panel(m$criterion)
    m <- m[!is.na(m$mean), ]
    m$method <- factor(m$method, rev(order))
    t <- t[!is.na(t$value), ]
    t$panel <- panel(t$criterion)
    t$method <- factor(t$method, rev(order))
    g <- ggplot2::ggplot(m, ggplot2::aes(.data$mean, .data$method)) +
        ggplot2::geom_col(ggplot2::aes(fill = .data$method), width = 0.7, show.legend = FALSE)
    if (n > 1L && n <= 12L) g <- g + ggplot2::geom_point(ggplot2::aes(.data$value), t, shape = "|", size = 2, colour = .soft,
        alpha = 0.6)
    if (any(m$half > 0)) g <- g + ggplot2::geom_segment(ggplot2::aes(x = .data$mean - .data$half,
        xend = .data$mean + .data$half, yend = .data$method), m[m$half > 0, ], colour = .ink, linewidth = 0.7)
    g <- g + ggplot2::facet_wrap(~panel, scales = "free_x", ncol = min(ncol, nlevels(m$panel))) +
        ggplot2::scale_fill_manual(values = .looks(order, 0.25)) +
        ggplot2::labs(x = NULL, y = NULL) + .theme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
    if (n < 2L) return(g)
    g + .note(paste0("Bars: mean of ", n, " datasets. Lines: 95% confidence interval of the mean.",
        if (n <= 12L) " Ticks: datasets."), min(ncol, nlevels(m$panel)))
}

#' @rdname benchmarkPlots
#' @export
plotRobustness <- function(results, along, criterion = NULL, lower = character()) {
    results <- as.data.frame(results)
    if (!along %in% names(results)) stop("Column not found in the results: ", along, ".")
    options <- unique(as.character(results$criterion))
    if (is.null(criterion) && length(options) > 1L) stop("Choose a criterion: ", paste(options, collapse = ", "), ".")
    if (is.null(criterion) && length(options)) criterion <- options
    if (!is.null(criterion)) {
        if (!criterion %in% options) stop("Unknown criterion '", criterion, "'. Choose from: ", paste(options, collapse = ", "),
            ".")
        results <- results[as.character(results$criterion) == criterion, ]
    }
    v <- results[[along]]
    steps <- if (is.numeric(v)) sort(unique(v)) else unique(as.character(v))
    if (length(steps) < 2L) stop("'", along, "' needs at least two values.")
    down <- isTRUE(criterion %in% lower)
    d <- expand.grid(method = unique(as.character(results$method)), step = seq_along(steps), stringsAsFactors = FALSE)
    d <- cbind(d, t(mapply(function(m, k) .limits(results$value[results$method == m & as.character(v) == as.character(steps[k])]),
        d$method, d$step)))
    d <- d[!is.na(d$mean), ]
    mean <- tapply(d$mean, factor(d$method, unique(d$method)), mean)
    order <- names(mean)[order(if (down) mean else -mean)]
    top <- order[seq_len(min(length(order), length(.pal)))]
    rest <- d[!d$method %in% top, ]
    d <- d[d$method %in% top, ]
    d$method <- factor(d$method, top)
    d$x <- d$step + ((as.integer(d$method) - 1) / max(1L, length(top) - 1L) - 0.5) * 0.012 * length(top)
    g <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$mean, colour = .data$method, shape = .data$method))
    if (nrow(rest)) g <- g + ggplot2::geom_line(ggplot2::aes(.data$step, .data$mean, group = .data$method), rest, colour = .axis,
        linewidth = 0.4, inherit.aes = FALSE)
    g + ggplot2::geom_line(linewidth = 0.8) +
        ggplot2::geom_segment(ggplot2::aes(y = .data$mean - .data$half, yend = .data$mean + .data$half, xend = .data$x),
            linewidth = 0.45, show.legend = FALSE) + ggplot2::geom_point(size = 2.2) +
        ggplot2::scale_colour_manual(values = .looks(top)) + ggplot2::scale_shape_manual(values = .shp) +
        ggplot2::scale_x_continuous(breaks = seq_along(steps), labels = format(steps, trim = TRUE, drop0trailing = TRUE)) +
        ggplot2::labs(title = if (is.null(criterion)) "Value" else criterion, x = along, colour = "Method", shape = "Method",
            y = if (down) "Lower is better" else "Higher is better") + .theme() +
        .note(paste0("Points: mean. Lines: 95% confidence interval.",
            if (nrow(rest)) sprintf(" The %d best methods are coloured.", length(top))), 1L)
}

#' @rdname benchmarkPlots
#' @export
plotGallery <- function(sets, colData, by = "batch", group = NULL, scores = NULL, ncol = 5L) {
    if (!length(sets) || is.null(names(sets))) stop("Supply a named list with at least one matrix.")
    meta <- as.data.frame(colData, optional = TRUE)
    lab <- .label(meta, by)
    kind <- if (!is.null(group)) .label(meta, group)
    if (nlevels(kind) > length(.shp)) stop("At most ", length(.shp), " groups can have their own shape.")
    sets <- lapply(sets, function(y) if (methods::is(y, "SummarizedExperiment"))
        SummarizedExperiment::assay(y, if ("corrected" %in% SummarizedExperiment::assayNames(y)) "corrected" else 1L) else
        if (is.list(y) && !is.data.frame(y)) y$corrected else as.matrix(y))
    note <- character()
    d <- do.call(rbind, lapply(names(sets), function(n) {
        if (ncol(sets[[n]]) != nrow(meta)) stop("Every matrix needs one column per row of 'colData'.")
        p <- .pca(t(sets[[n]]), 2L)
        v <- if (n %in% names(scores)) scores[[n]]
        note[[n]] <<- paste0(n, "\n", if (is.numeric(v)) sprintf("%.2f\n", v) else if (length(v)) paste0(v, "\n") else if (length(scores)) " \n",
            sprintf("PC1 %.0f%%, PC2 %.0f%%", 100 * p$share[1L], 100 * p$share[2L]))
        out <- data.frame(set = n, PC1 = p$scores[, 1L], PC2 = p$scores[, 2L], label = lab)
        if (is.null(kind)) out else cbind(out, kind = kind)
    }))
    d$set <- factor(d$set, names(sets), note[names(sets)])
    many <- nlevels(lab) > length(.pal)
    g <- ggplot2::ggplot(d, ggplot2::aes(.data$PC1, .data$PC2, colour = .data$label)) +
        ggplot2::facet_wrap(~set, scales = "free", ncol = min(ncol, length(sets)))
    g <- g + if (is.null(kind)) ggplot2::geom_point(size = 1.4) else
        ggplot2::geom_point(ggplot2::aes(shape = .data$kind), size = 1.4)
    if (!is.null(kind)) g <- g + ggplot2::scale_shape_manual(values = .shp)
    if (many) g <- g + ggplot2::guides(colour = "none")
    g <- g + ggplot2::scale_colour_manual(values = rep_len(.pal, nlevels(lab))) +
        ggplot2::labs(x = NULL, y = NULL, colour = by, shape = group) + .theme() +
        ggplot2::theme(axis.text = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(),
            panel.border = ggplot2::element_rect(fill = NA, colour = "#e7e7e7"))
    if (many) g + .note(paste0("Colour: ", by, ". Colours repeat, because there are too many batches.")) else g
}
