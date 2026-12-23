# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Planning before the first measurement: batches, run order, what a design can show, and power.

.qcs <- function(samples, every) if (every > 0) 1 + ceiling(samples / every) else 0

# One column per level of every variable and per combination, and one that counts the samples.
.balanceMarks <- function(table, balance) {
    parts <- lapply(balance, function(m) {
        v <- table[[m]]
        if (anyNA(v)) stop("The column '", m, "' has missing values.")
        if (is.numeric(v) && length(unique(v)) > 6L) v <- ceiling(4 * rank(v) / length(v))  # Quarters
        match(v, unique(v))
    })
    joint <- function(p) {
        v <- do.call(paste, p)
        match(v, unique(v))
    }
    all <- parts
    if (length(parts) > 1L) all <- c(all, utils::combn(parts, 2L, joint, simplify = FALSE))
    if (length(parts) > 2L) all <- c(all, list(joint(parts)))
    do.call(cbind, c(list(rep(1, nrow(table))), lapply(all, .ind)))
}

# Batch of every unit (samples that stay together), as even as possible. NULL if they do not fit.
.evenly <- function(units, batches, room, swaps) {
    weight <- batches / colSums(units)
    count <- matrix(0, batches, ncol(units))
    batch <- integer(nrow(units))
    turn <- sample.int(nrow(units))
    for (u in turn[order(-units[turn, 1L])]) {
        add <- rep(units[u, ], each = batches)
        cost <- round(as.vector((2 * count * add + add^2) %*% weight), 9)
        cost[count[, 1L] + units[u, 1L] > room] <- Inf
        if (all(is.infinite(cost))) return(NULL)
        best <- which(cost == min(cost))
        batch[u] <- best[sample.int(length(best), 1L)]
        count[batch[u], ] <- count[batch[u], ] + units[u, ]
    }
    pair <- matrix(sample.int(nrow(units), 2L * swaps, TRUE), ncol = 2L)
    for (i in seq_len(swaps)) {
        u <- pair[i, 1L]
        v <- pair[i, 2L]
        a <- batch[u]
        b <- batch[v]
        if (a == b) next
        gain <- units[v, ] - units[u, ]
        if (count[a, 1L] + gain[1L] <= room && count[b, 1L] - gain[1L] <= room &&
            sum(weight * gain * (count[a, ] - count[b, ] + gain)) < 1e-9) {
            count[a, ] <- count[a, ] + gain
            count[b, ] <- count[b, ] - gain
            batch[c(u, v)] <- c(b, a)
        }
    }
    batch
}

#' Plan batches and run order
#'
#' Divides samples into batches so that groups are spread evenly, and puts them in a random run order. Use `set.seed()`
#' to get the same plan again.
#'
#' @param samples A data frame with one row per sample.
#' @param size Positions in one batch, including QC samples. Or give the number of `batches` instead.
#' @param batches Number of batches.
#' @param balance Columns to spread evenly over the batches, such as group and sex. Numeric columns are split into
#'   quarters.
#' @param subject Column of the person or animal. All samples of one subject stay in the same batch.
#' @param qcEvery Put a pooled QC sample at the start of each batch and after every so many samples.
#' @return The table in run order, with `batch`, `position` in the batch, `order` over all batches, and `reference`,
#'   which marks the QC samples. These are the names that the other functions look for.
#' @examples
#' samples <- data.frame(group = rep(c("case", "control"), 20), sex = rep(c("f", "f", "m", "m"), 10))
#' set.seed(1)
#' plan <- planBatches(samples, size = 16, balance = c("group", "sex"), qcEvery = 8)
#' table(plan$batch, plan$group)
#' @export
planBatches <- function(samples, size = NULL, batches = NULL, balance = character(), subject = NULL, qcEvery = 0L) {
    samples <- as.data.frame(samples, optional = TRUE)
    lost <- setdiff(c(balance, subject), names(samples))
    if (length(lost)) stop("Columns not found in the table: ", toString(lost), ".")
    taken <- intersect(c("batch", "position", "order", "reference"), names(samples))
    if (length(taken)) stop("Rename these columns first, because the plan adds them: ", toString(taken), ".")
    if (is.null(size) == is.null(batches)) stop("Give either 'size' or 'batches'.")
    n <- nrow(samples)
    if (n < 2L) stop("Supply at least two samples.")
    if (qcEvery < 0 || (!is.null(batches) && (batches < 1 || batches > n)))
        stop("Give between one batch and one per sample, and a 'qcEvery' of zero or more.")
    k <- batches
    most <- n
    if (!is.null(size)) {
        fits <- seq_len(n) + vapply(seq_len(n), .qcs, numeric(1), every = qcEvery) <= size
        if (!any(fits)) stop("A batch of this size has no room for a sample next to its QC samples.")
        most <- max(which(fits))
        k <- ceiling(n / most)
    }
    unit <- if (is.null(subject)) seq_len(n) else .ownSets(samples[[subject]])
    units <- unname(rowsum(.balanceMarks(samples, balance), unit))
    if (max(units[, 1L]) > most) stop("One subject has more samples than fit in a batch.")
    if (!is.null(batches) && k > nrow(units)) stop("There are fewer subjects than batches.")
    repeat {
        for (room in seq(ceiling(n / k), most)) {
            batch <- .evenly(units, k, room, 40L * nrow(units))
            if (!is.null(batch)) break
        }
        if (!is.null(batch)) break
        k <- k + 1
    }
    batch <- sample.int(k)[batch][unit]
    rows <- do.call(rbind, lapply(seq_len(k), function(b) {
        i <- which(batch == b)
        i <- i[sample.int(length(i))]
        if (qcEvery > 0) i <- c(unlist(lapply(split(i, (seq_along(i) - 1L) %/% qcEvery), function(s) c(NA, s)),
            use.names = FALSE), NA)
        cbind(i, b, seq_along(i))
    }))
    qc <- is.na(rows[, 1L])
    names <- rownames(samples)[rows[, 1L]]
    names[qc] <- paste0("QC", seq_len(sum(qc)))
    if (anyDuplicated(names)) stop("Sample names such as 'QC1' are needed for the QC samples. Rename yours.")
    plan <- samples[rows[, 1L], , drop = FALSE]
    rownames(plan) <- names
    cbind(plan, batch = paste0("batch", rows[, 2L]), position = as.integer(rows[, 3L]), order = seq_along(qc),
        reference = qc)
}

# Variance factor of each group comparison without and with batch in the model, and the residual df.
.comparisons <- function(meta, batch, group, protected) {
    meta <- as.data.frame(meta, optional = TRUE)
    lost <- setdiff(c(batch, group, protected), names(meta))
    if (length(lost)) stop("Columns not found in the sample data: ", toString(lost), ".")
    shared <- .marked(meta)
    if (!is.null(shared)) meta <- meta[!shared, , drop = FALSE]
    if (anyNA(meta[c(batch, group, protected)])) stop("Batch and group columns have missing values.")
    g <- meta[[group]]
    # Columns with mean 0 and spread 1, so that large numbers do not hide small ones.
    spread <- function(v) if (max(v) > min(v)) stats::sd(v) else 1
    unit <- 1
    if (is.numeric(g)) {
        unit <- spread(g)
        marks <- cbind((g - mean(g)) / unit)
        pairs <- stats::setNames(list(1), paste0(group, ", per unit"))
    } else {
        levels <- as.character(unique(g))
        if (length(levels) < 2L) stop("Supply at least two groups.")
        marks <- outer(as.character(g), levels, "==") + 0
        both <- utils::combn(length(levels), 2L, simplify = FALSE)
        one <- diag(length(levels))
        pairs <- stats::setNames(lapply(both, function(i) one[i[2L], ] - one[i[1L], ]),
            vapply(both, function(i) paste(levels[i[2L]], "-", levels[i[1L]]), ""))
    }
    cov <- if (length(protected)) {
        cov <- meta[protected]
        cov[] <- lapply(cov, function(v) if (is.numeric(v)) v else factor(v))
        cov
    }
    other <- .covDesign(cov, nrow(meta))
    other[, -1L] <- apply(other[, -1L, drop = FALSE], 2L, function(v) (v - mean(v)) / spread(v))
    factorOf <- function(base) {
        x <- cbind(marks, base)
        e <- eigen(crossprod(x), symmetric = TRUE)
        use <- e$values > 1e-10 * e$values[1L]
        v <- e$vectors[, use, drop = FALSE]
        f <- vapply(pairs, function(p) {
            p <- c(p, numeric(ncol(base)))
            part <- crossprod(v, p)
            if (max(abs(v %*% part - p)) > 1e-6) Inf else sum(part^2 / e$values[use]) / unit^2
        }, numeric(1))
        list(f = f, df = nrow(x) - qr(x)$rank)
    }
    b <- meta[[batch]]
    joint <- factorOf(cbind(other, .ind(match(b, unique(b)))))
    list(alone = factorOf(other)$f, joint = joint$f, df = joint$df, n = nrow(meta))
}

#' What a design can show
#'
#' `designEfficiency()` tells how much of the information about group differences is left once batch is in the model. An
#' efficiency of 1 means that batch costs nothing, 0.5 that the study is as precise as one with half the samples and no
#' batches, and 0 that the groups cannot be compared at all. `groupPower()` gives the chance to find a group difference
#' with a two-sided t-test that has batch in the model. QC samples, marked in `reference`, are left out.
#'
#' @param colData A data frame with one row per sample, such as the result of [planBatches()].
#' @param batch,group Names of the batch column and of the column to compare.
#' @param protected Names of further covariates in the model.
#' @param effect True difference, on the scale of the data (1 is a doubling on log2 values). May be a vector.
#' @param sd Standard deviation between samples of one group and batch, on the same scale.
#' @param alpha Limit for the p-value of one feature. Use a small one when many features are tested, such as 0.001.
#' @return A data frame with one row per comparison, and per effect for `groupPower()`.
#' @examples
#' set.seed(1)
#' plan <- planBatches(data.frame(group = rep(c("case", "control"), 20)), batches = 4, balance = "group")
#' designEfficiency(plan)
#' groupPower(plan, effect = c(0.5, 1), sd = 0.8)
#' @export
designEfficiency <- function(colData, batch = "batch", group = "group", protected = character()) {
    v <- .comparisons(colData, batch, group, protected)
    if (any(is.infinite(v$alone))) stop("The group and the protected covariates are fully confounded.")
    e <- unname(pmin(1, ifelse(is.infinite(v$joint), 0, v$alone / v$joint)))
    words <- ifelse(e == 0, "Cannot be compared: no batch, or chain of batches, holds both.",
        sprintf("Batch costs %s: %d samples count like %d.", ifelse(e >= 0.95, "almost nothing",
            ifelse(e >= 0.7, "some precision", "much precision")), v$n, as.integer(floor(e * v$n + 0.5))))
    data.frame(comparison = names(v$joint), efficiency = e, samples_worth = e * v$n, meaning = words)
}

#' @rdname designEfficiency
#' @export
groupPower <- function(colData, effect, sd, batch = "batch", group = "group", protected = character(), alpha = 0.05) {
    if (!sd > 0 || !(alpha > 0 && alpha < 1) || any(!is.finite(effect)))
        stop("Use a positive 'sd', an 'alpha' between 0 and 1, and finite effects.")
    v <- .comparisons(colData, batch, group, protected)
    if (v$df < 1) stop("There are too few samples for this many groups and batches.")
    cut <- stats::qt(alpha / 2, v$df, lower.tail = FALSE)
    out <- expand.grid(effect = effect, comparison = names(v$joint), stringsAsFactors = FALSE)[c("comparison", "effect")]
    f <- unname(v$joint[out$comparison])
    shift <- abs(out$effect) / (sd * sqrt(f))
    out$power <- ifelse(is.infinite(f), 0, ifelse(shift == 0, alpha,
        pmin(1, stats::pt(cut, v$df, shift, lower.tail = FALSE) + stats::pt(-cut, v$df, shift))))
    out
}

#' Show where every sample sits
#'
#' One panel per batch, filled row by row in run order. Q marks QC samples.
#'
#' @param plan Table from [planBatches()].
#' @param by Column to colour, for example the group. The first column of the sample table by default.
#' @param columns Positions in one row.
#' @return A ggplot.
#' @examples
#' set.seed(1)
#' plan <- planBatches(data.frame(group = rep(c("case", "control"), 20)), batches = 4, balance = "group", qcEvery = 5)
#' plotLayout(plan)
#' @export
plotLayout <- function(plan, by = NULL, columns = 12L) {
    if (is.null(by)) by <- setdiff(names(plan), c("batch", "position", "order", "reference"))[1L]
    lost <- setdiff(c(by, "batch", "position"), names(plan))
    if (length(lost)) stop("Columns not found in the plan: ", toString(lost), ".")
    qc <- .marked(plan) %||% rep(FALSE, nrow(plan))
    v <- plan[[by]]
    number <- is.numeric(v) && length(unique(v[!qc])) > 8L
    if (!number) v <- factor(v, unique(v[!qc]))
    if (!number && nlevels(v) > length(.pal))
        stop("'", by, "' has more than ", length(.pal), " values. Colour by a column with fewer.")
    d <- data.frame(batch = factor(plan$batch, unique(plan$batch)), row = (plan$position - 1) %/% columns,
        column = (plan$position - 1) %% columns, value = v)
    rows <- max(d$row)
    p <- ggplot2::ggplot(d[!qc, ], ggplot2::aes(.data$column, .data$row)) +
        ggplot2::geom_tile(ggplot2::aes(fill = .data$value), width = 0.84, height = 0.84) +
        ggplot2::geom_tile(data = d[qc, ], fill = "#e7e7e7", width = 0.84, height = 0.84) +
        ggplot2::geom_text(data = d[qc, ], label = "Q", size = 2.4, colour = "#191919") +
        ggplot2::facet_wrap(~batch, ncol = if (columns <= 12L) 3L else 2L) +
        ggplot2::scale_x_continuous(breaks = NULL, limits = c(-0.6, columns - 0.4)) +
        ggplot2::scale_y_reverse(breaks = 0:rows, labels = 0:rows * columns + 1, limits = c(rows + 0.6, -0.6)) +
        ggplot2::coord_equal() + ggplot2::labs(x = NULL, y = NULL, fill = by) + .theme() +
        ggplot2::theme(panel.grid.major = ggplot2::element_blank())
    p + if (number) ggplot2::scale_fill_gradientn(colours = c("#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e")) else
        .colours(nlevels(v), "fill")
}
