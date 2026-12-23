# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Long names without their middle, but long enough to tell them apart.
.short <- function(x, most = 24L) {
    x <- as.character(x)
    repeat {
        half <- most %/% 2L
        out <- ifelse(nchar(x) <= most, x, paste0(substr(x, 1L, half - 2L), "...", substring(x, nchar(x) - half + 2L)))
        if (length(unique(out)) == length(unique(x))) return(out)
        most <- most + 2L
    }
}

# All measured values of a batch or sample.
.present <- function(v) {
    v <- v[!is.na(v)]
    if (length(v) < 2L) stop("A batch or sample has fewer than two measured values. Remove it before drawing.")
    v
}

# A note under the plot, in lines that fit a figure of 8.6 inches, or 4.6 with one panel.
.note <- function(text, panels = 2L) list(ggplot2::labs(caption = paste(strwrap(text, if (panels > 1L) 135L else 75L),
    collapse = "\n")),
    ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, colour = .soft), plot.caption.position = "plot"))

#' Distributions, priors, group differences and interactive maps
#'
#' Violins and ridgelines of the values, a check of the priors that ComBat
#' assumes, group differences before against after correction, and a map to
#' explore in a browser.
#'
#' @details `plotContrastChange()` is the check for lost or invented biology.
#'   Its left panel compares with the data before correction as they are, batch
#'   effect included. Its right panel compares with a model of those data that
#'   includes batch, which is the analysis to prefer for testing. Points off the
#'   line there are differences that the correction removed or made up.
#'
#'   `plotCombatPrior()` shows the quantities that `sva::ComBat(prior.plots = TRUE)`
#'   draws. ComBat assumes that the shifts of all features in a batch follow a
#'   normal distribution and their variances an inverse gamma distribution. If
#'   the estimates do not follow these curves, `sva::ComBat(par.prior = FALSE)` is safer.
#'
#'   Ridgelines need about 0.17 inches of height for each row.
#'
#' @inheritParams batchPlots
#' @param rows "sample" for one curve per sample or "batch" for one per batch.
#' @param maxRows Largest number of rows. Above it, evenly spaced rows are shown.
#' @param group Column that holds the groups to compare.
#' @param target,baseline For `plotCombatPrior()`, `target` is the batch to show;
#'   the default is the first. For `plotContrastChange()`, the two groups; the
#'   default is the two largest, the later minus the earlier.
#' @param label How many of the most changed features to name.
#' @param dimensions 2 or 3.
#' @param embedding Optional matrix with samples in rows to draw instead of the
#'   principal components, such as the output of [integrateCells()].
#' @param hover Columns to show for the sample under the pointer; the default is the first 12.
#' @param file Optional HTML file to write. It holds everything it needs and
#'   opens without an internet connection.
#' @return A `ggplot` object. `plotInteractive()` returns a `plotly` widget.
#' @examples
#' set.seed(1)
#' se <- correctBatch(syntheticOmics(samples = 24, features = 60), protected = "group")
#' plotBatchViolin(se)
#' plotBatchRidges(se)
#' plotBatchRidges(se, rows = "batch")
#' plotCombatPrior(se, protected = "group")
#' plotContrastChange(se, group = "group")
#' if (requireNamespace("plotly", quietly = TRUE)) plotInteractive(se, by = "group", dimensions = 3)
#' @name extraBatchPlots
NULL

#' @rdname extraBatchPlots
#' @export
plotBatchViolin <- function(x, colData = NULL, by = "batch", corrected = NULL, assay = 1L) {
    p <- .pair(x, colData, assay, corrected, missing = TRUE)
    lab <- .label(p$meta, by)
    k <- seq_len(nlevels(lab))
    parts <- lapply(p$sets, function(y) lapply(levels(lab), function(l) .present(y[lab == l, ])))
    shape <- .stack(parts, function(v) do.call(rbind, lapply(k, function(i) {
        r <- range(v[[i]])
        # A batch without any variation has no shape to draw, only a median.
        if (r[1L] == r[2L]) return(data.frame(batch = i, value = r[1L], half = 0))
        h <- stats::density(v[[i]], from = r[1L], to = r[2L], n = 256L)
        data.frame(batch = i, value = h$x, half = h$y)
    })))
    shape$half <- 0.45 * shape$half / max(shape$half, 1e-300)
    box <- .stack(parts, function(v) data.frame(batch = k,
        t(vapply(v, stats::quantile, numeric(3L), c(0.25, 0.5, 0.75), names = FALSE))))
    all <- .stack(parts, function(v) data.frame(mid = stats::median(unlist(v))))
    many <- length(k) > 12L  # Many batches need the full width.
    names <- .short(levels(lab))
    g <- ggplot2::ggplot(shape) + ggplot2::geom_hline(data = all, ggplot2::aes(yintercept = .data$mid), colour = .soft,
            linewidth = 0.3, linetype = "42") +
        ggplot2::geom_ribbon(ggplot2::aes(y = .data$value, xmin = .data$batch - .data$half,
            xmax = .data$batch + .data$half, group = .data$batch, fill = factor(.data$batch, k)), alpha = 0.55,
            orientation = "y", show.legend = FALSE) +
        ggplot2::geom_linerange(data = box, ggplot2::aes(x = .data$batch, ymin = .data$X1, ymax = .data$X3),
            linewidth = 1.2, colour = .ink) +
        ggplot2::geom_point(data = box, ggplot2::aes(.data$batch, .data$X2), shape = 21, size = 1.7, fill = "white",
            colour = .ink) +
        ggplot2::facet_wrap(~set, ncol = if (many) 1L) + .colours(length(k), "fill") +
        ggplot2::scale_x_continuous(breaks = k, labels = names) + ggplot2::labs(x = by, y = "Value") + .theme() +
        ggplot2::theme(panel.grid.major.x = ggplot2::element_blank()) +
        .note("Dot: median. Bar: middle half of the values. Dashed line: median of all batches together.",
            length(p$sets))
    # Names that would touch are turned; a panel is about 3.6 or 7.9 inches wide.
    if (sum(nchar(names) + 1L) * 0.07 <= if (many) 7.9 else 3.6) return(g)
    g + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
}

#' @rdname extraBatchPlots
#' @export
plotBatchRidges <- function(x, colData = NULL, by = "batch", rows = c("sample", "batch"), corrected = NULL,
                            maxRows = 40L, assay = 1L) {
    rows <- match.arg(rows)
    p <- .pair(x, colData, assay, corrected, missing = TRUE)
    lab <- .label(p$meta, by)
    lv <- .short(levels(lab))
    if (rows == "sample") {
        member <- as.list(order(lab))
        owner <- sort(as.integer(lab))
        names <- rownames(p$sets[[1L]])[order(lab)]
    } else {
        member <- split(seq_along(lab), lab)
        owner <- seq_along(lv)
        names <- levels(lab)
    }
    note <- ""
    if (length(names) > maxRows) {
        note <- sprintf("%d of %d %s shown. ", as.integer(maxRows), length(names), if (rows == "sample") "samples" else "batches")
        keep <- floor(seq(1, length(names), length.out = maxRows))
        member <- member[keep]
        owner <- owner[keep]
        names <- names[keep]
    }
    n <- length(names)
    ends <- stats::quantile(unlist(p$sets), c(0.001, 0.999), na.rm = TRUE, names = FALSE)
    if (ends[1L] == ends[2L]) stop("The values do not vary, so there is no distribution to draw.")
    many <- length(lv) > length(.pal)
    d <- .stack(p$sets, function(y) do.call(rbind, lapply(seq_len(n), function(i) {
        h <- stats::density(.present(y[member[[i]], ]), from = ends[1L], to = ends[2L], n = 256L)
        data.frame(row = i, value = h$x, height = h$y, owner = owner[i])
    })))
    d$height <- (if (n > 8L) 1.9 else 1.3) * d$height / max(d$height) - d$row
    # The part of each median line that the rows below leave visible.
    mid <- .stack(p$sets, function(y) data.frame(row = seq_len(n), value = vapply(member, function(m)
        stats::median(y[m, ], na.rm = TRUE), 1)))
    line <- do.call(rbind, lapply(split(mid, mid$set), function(m) do.call(rbind, lapply(seq_len(n), function(i) {
        at <- vapply(i:min(n, i + 2L), function(j) {
            r <- d[d$set == m$set[1L] & d$row == j, ]
            stats::approx(r$value, r$height, m$value[i], rule = 2)$y
        }, 1)
        data.frame(set = m$set[i], value = m$value[i], top = at[1L], low = max(-i, at[-1L]))
    }))))
    line <- line[line$top > line$low, ]
    fill <- if (many && rows == "sample") .pal[2L - d$owner %% 2L] else if (many) "#9c9c9c" else .pal[d$owner]
    key <- function(o) factor(lv[o], unique(lv[owner]))
    g <- ggplot2::ggplot(d) + ggplot2::geom_ribbon(ggplot2::aes(.data$value, ymin = -.data$row, ymax = .data$height,
            group = .data$row, fill = if (many) fill else key(.data$owner)), alpha = 0.85, colour = "white",
            linewidth = 0.3, outline.type = "upper", show.legend = !many && rows == "sample") +
        ggplot2::geom_segment(data = line, ggplot2::aes(.data$value, .data$low, xend = .data$value, yend = .data$top),
            linewidth = 0.4, colour = .ink) +
        ggplot2::facet_wrap(~set) + ggplot2::coord_cartesian(xlim = ends, expand = FALSE) +
        ggplot2::labs(x = "Value", y = NULL, fill = by) + .theme() + .note(paste0(note, "Black line: median."), length(p$sets)) +
        ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
            axis.text.y = ggplot2::element_text(size = if (n <= 20L) 8 else 6.5))
    g <- g + if (many) ggplot2::scale_fill_identity() else ggplot2::scale_fill_manual(values = .pal[unique(owner)])
    # With many batches, two colours take turns and the batch is named beside its samples.
    side <- if (many && rows == "sample") ggplot2::sec_axis(~., breaks = -as.vector(tapply(seq_len(n), owner, mean)),
        labels = lv[sort(unique(owner))]) else ggplot2::waiver()
    g + ggplot2::scale_y_continuous(breaks = -seq_len(n), labels = .short(names), sec.axis = side,
        limits = c(-n - 0.4, max(d$height) + 0.2))
}

# Closest nondecreasing sequence (least squares), by pooling neighbours that go down. isoreg() is slow for long input.
.monotone <- function(y) {
    size <- rep(1, length(y))
    while (any(down <- diff(y) < 0)) {
        end <- which(c(!down, TRUE))
        total <- diff(c(0, cumsum(size)[end]))
        y <- diff(c(0, cumsum(y * size)[end])) / total
        size <- total
    }
    rep(y, size)
}

# Nonmetric scaling of a distance matrix (Kruskal's stress 1, by majorisation), with the stress of the map.
.nmds <- function(d, start, iterations = 1000L) {
    if (max(d) == 0) stop("All samples hold the same values, so there is nothing to map.")
    low <- lower.tri(d)
    rank <- round(d[low] / max(d), 10L)  # Distances that differ only by rounding count as equal.
    o <- order(rank)
    ties <- anyDuplicated(rank) > 0L
    x <- best <- start
    stress <- Inf
    for (k in seq_len(iterations)) {
        gap <- as.vector(stats::dist(x))
        if (ties) o <- order(rank, gap)  # Tied distances may take any order, so use the one that fits best.
        fit <- gap
        fit[o] <- .monotone(gap[o])
        now <- sqrt(sum((gap - fit)^2) / sum(gap^2))
        if (stress - now < 1e-6) break
        best <- x
        stress <- now
        b <- matrix(0, nrow(d), nrow(d))
        b[low] <- -ifelse(gap > 0, fit / gap, 0) * sqrt(sum(gap^2) / sum(fit^2))
        b <- b + t(b)
        diag(b) <- -rowSums(b)
        x <- 2 * b %*% x / nrow(d) - x  # The doubled step needs about half as many rounds.
    }
    s <- svd(.center(best), nv = 0L)
    turn <- sign(s$u[cbind(max.col(t(abs(s$u)), "first"), seq_along(s$d))])
    list(x = sweep(s$u, 2L, s$d * turn, "*"), stress = stress)
}

# Warns about maps that should not be trusted (limits of Clarke 1993); returns the note under the map.
.stressNote <- function(stress) {
    if (max(stress) > 0.2) warning(sprintf("The NMDS stress is %.2f. Above 0.2, positions on the map are ", max(stress)),
        "unreliable. Compare with method = \"pcoa\", or map fewer samples.", call. = FALSE)
    if (min(stress) < 0.001) warning("The NMDS stress is almost zero. This happens with few samples, or when groups lie ",
        "so far apart that the map cannot show distances within them. Use method = \"pcoa\" instead.", call. = FALSE)
    paste0("Stress says how far the map bends the order of the true distances: below 0.1 is good, above 0.2 is unreliable.",
        if (min(stress) < 0.001) " Almost zero means that groups were drawn into single spots, because they are far apart.")
}

# Shift and spread of every feature in one batch as ComBat estimates them, before it shrinks them.
.combatEstimates <- function(y, batch, cov, target) {
    z <- outer(as.integer(batch), seq_len(nlevels(batch)), "==") + 0
    x <- cbind(z, .covDesign(cov, nrow(y))[, -1L, drop = FALSE])
    own <- seq_len(ncol(z))
    q <- qr(x)
    if (min(colSums(z)) < 2 || q$rank < ncol(x)) stop("ComBat needs two samples in every batch, and a design in which ",
        "batch and the protected covariates can be separated.")
    y <- y[, .varied(y, batch), drop = FALSE]
    if (ncol(y) < 2L) stop("ComBat needs at least two features that vary within every batch.")
    coef <- qr.coef(q, y)
    base <- rep(colSums(coef[own, , drop = FALSE] * colSums(z)) / nrow(y), each = nrow(y)) +
        x[, -own, drop = FALSE] %*% coef[-own, , drop = FALSE]
    s <- sweep(y - base, 2L, sqrt(colMeans(qr.resid(q, y)^2)), "/")[batch == target, , drop = FALSE]
    list(shift = colMeans(s), spread = colSums(.center(s)^2) / (nrow(s) - 1))
}

#' @rdname extraBatchPlots
#' @export
plotCombatPrior <- function(x, colData = NULL, batch = "batch", protected = character(), target = NULL, assay = 1L) {
    d <- .input(x, colData, assay)
    cols <- .columns(d$meta, batch, protected)
    lv <- levels(cols$batch)
    if (is.null(target)) target <- lv[1L]
    if (!target %in% lv) stop("Unknown batch '", target, "'. Choose from: ", toString(lv), ".")
    est <- .combatEstimates(t(d$x), cols$batch, cols$cov, target)
    m <- vapply(est, mean, 1)
    v <- vapply(est, stats::var, 1)
    if (min(v) <= 0) stop("All features have the same shift or spread, so ComBat has no prior to fit.")
    shape <- 2 + m[["spread"]]^2 / v[["spread"]]
    rate <- m[["spread"]] * (shape - 1)
    prior <- list(function(q) stats::dnorm(q, m[["shift"]], sqrt(v[["shift"]])),
        function(q) ifelse(q > 0, stats::dgamma(1 / q, shape, rate) / q^2, 0))
    p <- stats::ppoints(length(est$shift))
    expected <- list(stats::qnorm(p, m[["shift"]], sqrt(v[["shift"]])), 1 / stats::qgamma(1 - p, shape, rate))
    what <- c("Shifts", "Spreads (variances)")
    name <- .short(lv)[match(target, lv)]
    panels <- c(rbind(paste(what, "in batch", name), paste("Q-Q plot of the", c("shifts", "spreads"))))
    panel <- function(i) factor(panels[i], panels)
    curves <- do.call(rbind, lapply(1:2, function(i) {
        e <- est[[i]]
        ends <- range(e) + c(-0.5, 0.5) * stats::sd(e)
        if (i == 2L) ends[1L] <- max(0, ends[1L])
        h <- stats::density(e, from = ends[1L], to = ends[2L], n = 256L)
        data.frame(panel = panel(2L * i - 1L), x = h$x, y = c(h$y, prior[[i]](h$x)),
            what = factor(rep(c("Estimated", "Prior"), each = 256L), c("Estimated", "Prior")))
    }))
    dots <- do.call(rbind, lapply(1:2, function(i) data.frame(panel = panel(2L * i), x = expected[[i]], y = sort(est[[i]]))))
    # The corner note, and the room above the curves that it needs.
    text <- data.frame(panel = panel(c(1L, 3L)), y = 1.25 * as.vector(tapply(curves$y, droplevels(curves$panel), max)),
        x = as.vector(tapply(curves$x, droplevels(curves$panel), min)),
        label = c(sprintf("Normal prior, mean %.2f, SD %.2f", m[["shift"]], sqrt(v[["shift"]])),
            sprintf("Inverse gamma prior, shape %.1f, rate %.1f", shape, rate)))
    ggplot2::ggplot(curves, ggplot2::aes(.data$x, .data$y)) +
        ggplot2::geom_area(data = curves[curves$what == "Estimated", ], fill = .pal[1L], alpha = 0.15) +
        ggplot2::geom_line(ggplot2::aes(colour = .data$what, linetype = .data$what), linewidth = 0.7) +
        ggplot2::geom_abline(data = data.frame(panel = panel(c(2L, 4L)), slope = 1, intercept = 0),
            ggplot2::aes(slope = .data$slope, intercept = .data$intercept), colour = .ink, linetype = "42", linewidth = 0.5) +
        ggplot2::geom_point(data = dots, size = 0.9, colour = .pal[1L]) +
        ggplot2::geom_text(data = text, ggplot2::aes(label = .data$label), hjust = 0, vjust = 1, size = 2.9, colour = .soft) +
        ggplot2::facet_wrap(~panel, scales = "free", ncol = 2L) +
        ggplot2::scale_colour_manual(values = c(Estimated = .pal[1L], Prior = .ink)) +
        ggplot2::scale_linetype_manual(values = c(Estimated = "solid", Prior = "42")) +
        ggplot2::labs(x = "Left: estimate for each feature. Right: value expected from the prior.",
            y = "Left: density. Right: estimate.", colour = NULL, linetype = NULL) + .theme() +
        ggplot2::theme(legend.position = "top", legend.justification = "left") +
        .note(paste("The parametric version of ComBat fits if the curves agree and the dots follow the line.",
            "If not, the non-parametric version is safer."))
}

# Group difference of every feature, and its BH-adjusted p-value, from a linear model with other columns.
# NULL if the design cannot separate the groups from the other columns.
.difference <- function(y, group, others, target, baseline) {
    x <- cbind(stats::model.matrix(~g, data.frame(g = stats::relevel(group, baseline))),
        .covDesign(others, nrow(y))[, -1L, drop = FALSE])
    q <- qr(x)
    df <- nrow(y) - ncol(x)
    if (q$rank < ncol(x) || df < 1L) return(NULL)
    # Constant, apart from rounding by the correction.
    y[, apply(y, 2L, function(v) diff(range(v)) <= 1e-10 * max(abs(v)))] <- 0
    k <- match(paste0("g", target), colnames(x))
    est <- qr.coef(q, y)[k, ]
    se <- sqrt(chol2inv(qr.R(q))[k, k] * colSums(qr.resid(q, y)^2) / df)
    list(estimate = est, q = stats::p.adjust(2 * stats::pt(-abs(est / se), df), "BH"))
}

# Differences before (a) and after (b): whether each is significant, and whether the sign changes.
.contrastTable <- function(a, b) {
    was <- !is.na(a$q) & a$q < 0.05
    is <- !is.na(b$q) & b$q < 0.05
    state <- c("neither", "before and after", "only before (lost)", "only after (gained)")
    data.frame(feature = names(a$estimate), before = a$estimate, after = b$estimate,
        state = factor(state[1L + (was & is) + 2L * (was & !is) + 3L * (is & !was)], state),
        flips = a$estimate * b$estimate < 0)
}

# The features that changed most and matter, leaving out those whose names would cover each other.
.toName <- function(t, count, edge) {
    t <- t[as.integer(t$state) > 2L | (t$flips & as.integer(t$state) == 2L), ]
    named <- integer()
    for (i in order(-abs(t$after - t$before)))
        if (length(named) < count && all(abs(t$after[i] - t$after[named]) > 0.09 * edge)) named <- c(named, i)
    t <- t[named, ]
    t$name <- .short(t$feature)
    # Outwards, unless the name would leave the panel.
    t$right <- (t$before > 0) == (abs(t$before) + 0.035 * edge * nchar(t$name) < edge)
    t$from <- ifelse(t$right, 0.03, -0.03)  # Start and end of the name, in units of edge.
    t$to <- t$from + ifelse(t$right, 0.03, -0.03) * nchar(t$name)
    t
}

#' @rdname extraBatchPlots
#' @export
plotContrastChange <- function(x, colData = NULL, group, batch = "batch", protected = character(), target = NULL,
                               baseline = NULL, corrected = NULL, label = 5L, assay = 1L) {
    p <- .pair(x, colData, assay, corrected)
    if (length(p$sets) < 2L) stop("Supply 'corrected', or the output of correctBatch().")
    y <- p$sets[[1L]]
    z <- p$sets[[2L]]
    if (!is.null(rownames(z)) && !is.null(colnames(z))) {
        if (!setequal(rownames(z), rownames(y)) || !setequal(colnames(z), colnames(y)))
            stop("The data before and after correction must hold the same samples and features.")
        z <- z[rownames(y), colnames(y), drop = FALSE]
    }
    others <- setdiff(protected, c(group, batch))
    cols <- .columns(p$meta, batch, c(group, others))
    g <- factor(p$meta[[group]], unique(p$meta[[group]]))
    lv <- levels(g)
    if (length(lv) < 2L || (is.numeric(p$meta[[group]]) && length(lv) > 10L))
        stop("'", group, "' must hold at least two groups of samples, not a measurement.")
    big <- sort(order(-as.vector(table(g)))[1:2])
    if (is.null(baseline)) baseline <- lv[big[1L]]
    if (is.null(target)) target <- lv[big[2L]]
    if (!all(c(target, baseline) %in% lv) || target == baseline) stop("Choose two different groups: ", toString(lv), ".")
    cov <- cols$cov[-1L]
    after <- .difference(z, g, cov, target, baseline)
    if (is.null(after)) stop("The groups cannot be separated from the protected covariates, or there are too few samples.")
    panels <- list("Batch ignored" = .difference(y, g, cov, target, baseline),
        "Batch in the model" = .difference(y, g, cbind(cov, .batch = cols$batch), target, baseline))
    note <- c("Significant: BH q below 0.05. Crosses change sign.", if (is.null(panels[[2L]])) paste("Batch and group",
        "cannot be separated in this design, so a change can be a removed batch effect or lost biology.") else paste(
        "Left: distance from the line includes the batch effect that was removed. Right: distance from the line is lost",
        "or invented biology. Features on the line that become significant show that tests on corrected data are too",
        "optimistic."))
    d <- .stack(Filter(Negate(is.null), panels), function(b) .contrastTable(b, after))
    d <- d[order(d$state), ]
    edge <- 1.1 * max(abs(c(d$before, d$after)))
    if (edge == 0) edge <- 1
    named <- do.call(rbind, lapply(split(d, d$set), .toName, label, edge))
    text <- do.call(rbind, lapply(split(d, d$set), function(t) data.frame(set = t$set[1L], label = sprintf(
        "Correlation %.2f\nLost %d, gained %d\nChange sign: %d (%d significant)", stats::cor(t$before, t$after),
        sum(as.integer(t$state) == 3L), sum(as.integer(t$state) == 4L), sum(t$flips),
        sum(t$flips & as.integer(t$state) > 1L)))))
    loud <- as.integer(d$state) > 2L
    pair <- paste(.short(c(target, baseline)), collapse = " minus ")
    ggplot2::ggplot(d, ggplot2::aes(.data$before, .data$after, colour = .data$state)) +
        ggplot2::geom_hline(yintercept = 0, colour = .axis, linewidth = 0.3) +
        ggplot2::geom_vline(xintercept = 0, colour = .axis, linewidth = 0.3) +
        ggplot2::geom_abline(slope = 1, intercept = 0, colour = .soft, linewidth = 0.4, linetype = "42") +
        ggplot2::geom_point(data = d[!loud, ], ggplot2::aes(shape = .data$flips), size = 1.1) +
        ggplot2::geom_point(data = d[loud, ], ggplot2::aes(shape = .data$flips), size = 1.8) +
        ggplot2::geom_rect(data = named, ggplot2::aes(xmin = .data$before + .data$from * edge, ymin = .data$after - 0.04 * edge,
            xmax = .data$before + .data$to * edge, ymax = .data$after + 0.04 * edge), fill = "white", alpha = 0.7, colour = NA) +
        ggplot2::geom_text(data = named, ggplot2::aes(.data$before + .data$from * edge, label = .data$name,
            hjust = ifelse(.data$right, 0, 1)), size = 2.5, colour = .ink) +
        ggplot2::geom_text(data = text, ggplot2::aes(label = .data$label), x = -0.95 * edge, y = 0.95 * edge, hjust = 0,
            vjust = 1, size = 2.8, colour = .ink) +
        ggplot2::facet_wrap(~set) +
        ggplot2::coord_equal(xlim = c(-edge, edge), ylim = c(-edge, edge), expand = FALSE, clip = "off") +
        ggplot2::scale_colour_manual(values = stats::setNames(c(.axis, .soft, .pal[2:1]), levels(d$state)), drop = FALSE) +
        ggplot2::scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 4), guide = "none") +
        ggplot2::labs(x = paste0("Difference before correction\n", pair), y = paste0("Difference after correction\n", pair),
            colour = "Significant") + .theme() + .note(paste(note, collapse = " "), nlevels(d$set))
}

# Name and metadata of every sample as hover text.
.hover <- function(meta, columns) {
    show <- function(v) ifelse(is.na(v), "missing", if (is.double(v)) formatC(v, digits = 6L, format = "g") else
        .esc(as.character(v)))
    do.call(paste, c(list(paste0("<b>", .esc(rownames(meta)), "</b>")),
        lapply(columns, function(k) paste0(.esc(k), ": ", trimws(show(meta[[k]])))), sep = "<br>"))
}

#' @rdname extraBatchPlots
#' @export
plotInteractive <- function(x, colData = NULL, by = "batch", dimensions = 2L, corrected = NULL, embedding = NULL,
                            hover = NULL, file = NULL, assay = 1L) {
    .need("plotly")
    if (!dimensions %in% 2:3) stop("'dimensions' must be 2 or 3.")
    if (is.null(embedding)) p <- .pair(x, colData, assay, corrected) else {
        p <- list(meta = as.data.frame(if (is.null(colData)) SummarizedExperiment::colData(x) else colData,
            optional = TRUE),
            sets = if (is.list(embedding) && !is.data.frame(embedding)) embedding else list(Map = embedding))
        if (is.null(names(p$sets))) names(p$sets) <- c("Before correction", "After correction")[seq_along(p$sets)]
    }
    meta <- p$meta
    if (is.null(hover)) hover <- utils::head(c(by, setdiff(names(meta), by)), 12L)
    lost <- setdiff(c(by, hover), names(meta))
    if (length(lost)) stop("Columns not found in the sample data: ", toString(lost), ".")
    text <- .hover(meta, hover)
    v <- meta[[by]]
    seen <- !is.na(v)
    lv <- unique(as.character(v[seen]))
    scale <- is.numeric(v) && length(lv) > length(.pal)
    groups <- if (scale) stats::setNames(list(seen), by) else
        stats::setNames(lapply(lv, function(l) seen & as.character(v) == l), .short(lv, 36L))
    if (!all(seen)) groups$missing <- !seen
    symbols <- if (dimensions == 2L) c("circle", "triangle-up", "square", "diamond", "triangle-down", "cross", "x", "star") else
        c("circle", "square", "diamond", "cross", "x", "circle-open", "square-open", "diamond-open")
    ax <- function(title, ...) list(title = list(text = .esc(title), font = list(color = .soft, size = 12)),
        gridcolor = "#e7e7e7", zeroline = FALSE, linecolor = .axis, tickfont = list(color = .soft, size = 11), ...)
    traces <- list()
    layout <- list(paper_bgcolor = "white", plot_bgcolor = "white", margin = list(l = 60, r = 20, t = 50, b = 60),
        font = list(family = "Arial, Helvetica, sans-serif", color = .ink), hoverlabel = list(bgcolor = "white",
            align = "left"), hovermode = "closest", annotations = list(),
        legend = list(title = list(text = .esc(by)), itemsizing = "constant", font = list(color = .soft)))
    for (k in seq_along(p$sets)) {
        m <- as.matrix(p$sets[[k]])
        if (is.null(embedding)) {
            s <- .pca(m, dimensions)
            m <- s$scores
            axis <- sprintf("PC%d (%.0f%%)", seq_along(s$share), 100 * s$share)
        } else {
            if (nrow(m) != nrow(meta)) stop("'embedding' needs one row per sample.")
            if (setequal(rownames(m), rownames(meta))) m <- m[rownames(meta), , drop = FALSE]
            axis <- if (is.null(colnames(m))) paste("Component", seq_len(ncol(m))) else colnames(m)
        }
        if (ncol(m) < dimensions) stop("A map in ", dimensions, " dimensions needs at least ", dimensions, " components.")
        end <- if (k > 1L) k else ""
        domain <- if (length(p$sets) == 1L) c(0, 1) else c(0, 0.46) + 0.54 * (k - 1)
        for (i in seq_along(groups)) {
            on <- which(groups[[i]])
            # Beyond eight groups the symbol tells apart groups that share a colour.
            marker <- list(size = if (dimensions == 2L) 8 else 5, line = list(width = 0.6, color = "white"), opacity = 0.9,
                color = .pal[(i - 1L) %% 8L + 1L], symbol = symbols[(i - 1L + (i - 1L) %/% 8L) %% 8L + 1L])
            if (!any(seen[on])) marker[c("color", "symbol")] <- list("#9c9c9c", "circle")
            else if (scale) marker <- utils::modifyList(marker, list(color = I(as.numeric(v[on])), symbol = "circle",
                showscale = k == 1L, cmin = min(v, na.rm = TRUE), cmax = max(v, na.rm = TRUE),
                colorscale = lapply(1:5, function(j) list((j - 1) / 4, c("#cce3fd", "#84b9f3", "#338ced", "#1b64be",
                    "#0e3d7e")[j])), colorbar = list(title = list(text = .esc(by)), len = 0.7)))
            place <- if (dimensions == 2L) list(type = if (length(v) > 5000L) "scattergl" else "scatter",
                xaxis = paste0("x", end), yaxis = paste0("y", end)) else
                list(type = "scatter3d", scene = paste0("scene", end), z = I(m[on, 3L]))
            traces[[length(traces) + 1L]] <- c(place, list(x = I(m[on, 1L]), y = I(m[on, 2L]), mode = "markers",
                marker = marker, name = .esc(names(groups)[i]), legendgroup = names(groups)[i],
                showlegend = k == 1L && !(scale && i == 1L), hoverinfo = "text", text = I(text[on])))
        }
        if (dimensions == 2L) {
            layout[[paste0("xaxis", end)]] <- ax(axis[1L], domain = domain, anchor = paste0("y", end), automargin = TRUE)
            layout[[paste0("yaxis", end)]] <- ax(axis[2L], anchor = paste0("x", end), automargin = TRUE)
        } else layout[[paste0("scene", end)]] <- list(xaxis = ax(axis[1L]), yaxis = ax(axis[2L]), zaxis = ax(axis[3L]),
            domain = list(x = domain), aspectmode = "cube",
            camera = list(eye = list(x = 1.8, y = 1.8, z = 1.2), center = list(x = 0, y = 0, z = -0.15)))
        layout$annotations[[k]] <- list(text = paste0("<b>", names(p$sets)[k], "</b>"), x = domain[1L], y = 1,
            xref = "paper", yref = "paper", xanchor = "left", yanchor = "bottom", showarrow = FALSE,
            font = list(color = .ink, size = 14))
    }
    config <- list(displaylogo = FALSE, responsive = TRUE)
    out <- plotly::as_widget(list(data = traces, layout = layout, config = config))
    if (!is.null(file)) {
        lib <- Filter(function(d) d$name == "plotly-main", out$dependencies)[[1L]]
        js <- readLines(system.file(lib$src$file, lib$script, package = "plotly", mustWork = TRUE), warn = FALSE,
            encoding = "UTF-8")
        # In a script element, "</" could end the script early.
        json <- function(v) gsub("</", "<\\/", jsonlite::toJSON(v, auto_unbox = TRUE, digits = 8, na = "null"), fixed = TRUE)
        writeLines(enc2utf8(c("<!doctype html><html><head><meta charset=\"utf-8\"><title>Map of the samples</title><script>",
            js, "</script></head><body style=\"margin:0\"><div id=\"map\" style=\"height:100vh\"></div><script>",
            paste0("Plotly.newPlot(\"map\", ", json(traces), ", ", json(layout), ", ", json(config), ");"),
            "</script></body></html>")), file, useBytes = TRUE)
    }
    out
}

# Width and greatest height in mm, smallest and largest text in points, from the author guidelines in December 2026.
# Nature: https://research-figure-guide.nature.com/figures/building-and-exporting-figure-panels/
#   and https://www.nature.com/documents/nature-final-artwork.pdf (1.5 columns: 120 or 136 mm)
# Science: https://www.science.org/content/page/instructions-preparing-revised-manuscript (1, 2 and 3 columns)
# Cell Press: https://www.cell.com/information-for-authors/figure-guidelines (1.5 columns: 114 mm)
# PLOS: https://journals.plos.org/plosone/s/figures (text column and page width)
.sizes <- list("nature-single" = c(89, 170, 5, 7), "nature-double" = c(183, 170, 5, 7),
    "science-single" = c(57, NA, 5, 7), "science-double" = c(121, NA, 5, 7), "science-full" = c(184, NA, 5, 7),
    "cell-single" = c(85, 200, 6, 8), "cell-double" = c(174, 200, 6, 8),
    "plos-single" = c(132, 222, 8, 12), "plos-double" = c(190.5, 222, 8, 12))

# The same plot with text between two sizes in points, and with points and lines scaled alike.
.resize <- function(g, least, most) {
    full <- ggplot2::theme_get() + g$theme
    size <- function(n) ggplot2::calc_element(n, full)$size
    scale <- min(1, most / max(size("text"), if (!is.null(g$labels$title)) size("plot.title")))
    fit <- function(pt) min(most, max(least, scale * pt))
    for (n in names(full)) if (inherits(full[[n]], "element_text") && !is.null(size(n)))
        g <- g + do.call(ggplot2::theme, stats::setNames(list(ggplot2::element_text(size = fit(size(n)))), n))
    g <- g + ggplot2::theme(legend.key.size = scale * full$legend.key.size)
    # Layers are shared between plots, so change copies.
    g$layers <- lapply(g$layers, function(l) {
        new <- ggplot2::ggproto(NULL, l)
        own <- l$aes_params
        if (inherits(l$geom, c("GeomText", "GeomLabel")))
            own$size <- fit(if (is.null(own$size)) 11 else own$size * ggplot2::.pt) / ggplot2::.pt
        else for (k in intersect(c("size", "linewidth", "stroke"), names(own))) own[[k]] <- scale * own[[k]]
        new$aes_params <- own
        new
    })
    g
}

#' Save a plot in the column width of a journal
#'
#' Writes a plot at its final size, with text that is readable there and fonts
#' that are embedded.
#'
#' @param plot A `ggplot`, such as the output of the plot functions of this package.
#' @param file File to write. Its ending sets the format: `.pdf` (fonts embedded),
#'   `.svg` (text as outlines, so no font is needed), `.png` or `.tiff` (LZW, no transparency).
#' @param size A width in millimetres, or a name: `"nature-single"` (89 mm),
#'   `"nature-double"` (183 mm), `"science-single"` (57 mm), `"science-double"`
#'   (121 mm), `"science-full"` (184 mm), `"cell-single"` (85 mm), `"cell-double"`
#'   (174 mm), `"plos-single"` (132 mm) or `"plos-double"` (190.5 mm).
#' @param height Height in millimetres; by default it follows the panels of the plot.
#' @param dpi Resolution of `.png` and `.tiff` files.
#' @details Text is kept between 5 and 7 points for Nature and Science, 6 and 8 for
#'   Cell Press and for a width in millimetres, and 8 and 12 for PLOS. PLOS takes
#'   TIFF files; the others prefer PDF. Guidelines change, so check those of your journal.
#' @return The file name, invisibly.
#' @examples
#' set.seed(1)
#' se <- syntheticOmics(samples = 24, features = 60)
#' saveBatchPlot(plotBatchPCA(se), tempfile(fileext = ".pdf"), "nature-single")
#' @export
saveBatchPlot <- function(plot, file, size, height = NULL, dpi = 600) {
    if (!inherits(plot, "ggplot"))
        stop("saveBatchPlot() takes a ggplot. plotInteractive() writes its own file: use its 'file' argument.")
    if (is.character(size) && !size %in% names(.sizes))
        stop("Unknown size '", size, "'. Give a width in millimetres or one of: ", toString(names(.sizes)), ".")
    s <- if (is.character(size)) .sizes[[size]] else c(size, NA, 6, 8)
    kind <- sub("^tif$", "tiff", tolower(tools::file_ext(file)))
    if (!kind %in% c("pdf", "svg", "png", "tiff")) stop("The file name must end in .pdf, .svg, .png or .tiff.")
    if (s[1L] < 20 || s[1L] > 1000) stop("The width must be between 20 and 1000 millimetres.")
    if (!capabilities("cairo")) stop("Saving with embedded fonts needs an R with cairo support, see capabilities().")
    g <- .resize(plot, s[3L], s[4L])
    if (!is.null(g$labels$caption)) g <- g + ggplot2::labs(caption = paste(strwrap(gsub("\n", " ", g$labels$caption),
        # Letters are about half as wide as high.
        (s[1L] - 8) / (0.5 * ggplot2::calc_element("plot.caption", ggplot2::theme_get() + g$theme)$size * 0.353)),
        collapse = "\n"))
    fit <- .layout(g, s[1L])
    if (is.null(height)) height <- min(fit$height, s[2L], na.rm = TRUE)
    else if (!is.na(s[2L]) && height > s[2L])
        warning("The figure is ", height, " mm high, more than the ", s[2L], " mm this journal allows.", call. = FALSE)
    inch <- c(s[1L], height) / 25.4
    switch(kind, pdf = grDevices::cairo_pdf(file, inch[1L], inch[2L]), svg = grDevices::svg(file, inch[1L], inch[2L]),
        png = grDevices::png(file, inch[1L], inch[2L], "in", res = dpi, type = "cairo", bg = "white"),
        tiff = grDevices::tiff(file, inch[1L], inch[2L], "in", res = dpi, type = "cairo", compression = "lzw", bg = "white"))
    on.exit(grDevices::dev.off())
    print(g)
    if (fit$crowded) warning(sprintf("At %g mm, labels are cut off or leave no room for the data. ", s[1L]),
        "Use a wider size, or a plot with fewer panels.", call. = FALSE)
    invisible(file)
}

# The height in mm that suits the panels of a plot, and whether its labels are cut or leave no room for the panels.
.layout <- function(g, width) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    b <- ggplot2::ggplot_build(g)
    t <- suppressWarnings(ggplot2::ggplot_gtable(b))
    full <- ggplot2::theme_get() + g$theme
    look <- function(n) ggplot2::calc_element(n, full)
    panels <- b$layout$layout
    rows <- max(panels$ROW)
    room <- (width - sum(grid::convertWidth(t$widths, "mm", valueOnly = TRUE))) / max(panels$COL)
    wide <- function(text, size, face = "plain") vapply(as.character(text), function(v) grid::convertWidth(grid::grobWidth(
        grid::textGrob(v, gp = grid::gpar(fontsize = size, fontface = face))), "mm", valueOnly = TRUE), 1)
    ticks <- function(axis) {
        get <- b$layout$panel_params[[1L]][[axis]]$get_labels
        if (is.null(get)) character() else stats::na.omit(as.character(get()))
    }
    titles <- panels[setdiff(names(panels), c("PANEL", "ROW", "COL", "SCALE_X", "SCALE_Y", "COORD"))]
    inside <- unlist(lapply(b$data, function(d) if (!is.null(d$label)) wide(d$label, max(d$size) * ggplot2::.pt)))
    # Every row label needs its own line, and so does a turned label under the panel.
    line <- 1.2 * 0.353
    lines <- length(ticks("y")) * line * max(0, look("axis.text.y")$size)
    under <- look("axis.text.x")
    under <- if (length(ticks("x")) && !is.null(under$size)) sum(if (isTRUE(under$angle %in% c(90, 270))) line * under$size *
        length(ticks("x")) / 1.2 else wide(ticks("x"), under$size)) else 0
    tall <- max(lines, min((if (isTRUE(t$respect)) 1 else 0.78) * room, 80 / rows))
    list(height = rows * tall + sum(grid::convertHeight(t$heights, "mm", valueOnly = TRUE)),
        crowded = room < 15 || max(under, inside, wide(unlist(titles), look("strip.text.x")$size,
            look("strip.text.x")$face)) > room || max(0, wide(g$labels$x, look("axis.title.x")$size)) > width - 5)
}
