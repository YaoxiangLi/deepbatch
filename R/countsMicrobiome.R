# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# ConQuR, written from Ling et al. (2022), doi:10.1038/s41467-022-33071-9. For each taxon, a logistic model gives the
# chance that it is present, and quantile regression the spread of its nonzero counts. Each count keeps its place in
# this distribution while the batch changes to the reference batch.

# Quantiles of the count at each level (samples in rows): zeros first, then those of the nonzero counts.
# score: log odds that the taxon is present in each sample.
.conqurCurve <- function(score, nonzero) {
    k <- ncol(nonzero) + 1
    place <- 1 - outer(1 / stats::plogis(pmin(pmax(score, -30), 30)), 1 - seq_len(k - 1) / k)
    # The nearest fitted level. The small margin settles ties in the same way everywhere.
    nearest <- pmin(pmax(ceiling(place * k - 0.5 - 1e-6), 1), k - 1)
    out <- nonzero[cbind(as.vector(row(place)), as.vector(nearest))]
    matrix(ifelse(place > 1e-9, out, 0), nrow(place))
}

# Moves each count to the target quantile at the levels where its own quantiles equal it. Several such levels are
# averaged. Without any, the highest level below the count is used.
.conqurMove <- function(y, own, target) {
    same <- own == y
    below <- own < y
    hits <- rowSums(same)
    last <- ifelse(rowSums(below) > 0, max.col(below, "last"), 1L)
    pmax(round(ifelse(hits > 0, rowSums(same * target) / pmax(hits, 1), target[cbind(seq_along(y), last)])), 0)
}

# One taxon; NULL if its nonzero counts cannot support the model. The batch is the last column of 'terms' and its
# first level is the reference. full: the model matrix of all samples.
.conqurTaxon <- function(y, terms, full, taus, u = NULL) {
    on <- y > 0
    used <- terms[vapply(terms, function(v) !is.factor(v) || length(unique(v[on])) > 1L, NA)]
    # Every level of a term counts, also those without a nonzero count.
    if (sum(on) <= 1 + sum(vapply(used, function(v) max(nlevels(v) - 1, 1), 1))) return(NULL)
    x <- if (length(used)) stats::model.matrix(~., droplevels(used[on, , drop = FALSE])) else full[on, 1L, drop = FALSE]
    if (qr(x)$rank < ncol(x)) return(NULL)
    # Numbers between 0 and 1 that look random but are the same in every run.
    if (is.null(u)) u <- (sqrt(2) * seq_len(sum(on)) + sqrt(3) * seq_len(sum(on))^2) %% 1
    # They break ties between counts. As tiny differences in weight, they also leave a single best solution.
    w <- 1 + 1e-5 * u
    fit <- function(tau) suppressWarnings(quantreg::rq.fit.br(x * w, (y[on] + u) * w, tau))$coefficients
    spread <- matrix(vapply(taus, fit, numeric(ncol(x))), ncol(x), dimnames = list(colnames(x), NULL))
    score <- suppressWarnings(stats::glm.fit(full, on, family = stats::binomial()))$coefficients
    curve <- function(all) {
        own <- intersect(all, colnames(x))
        .conqurCurve(drop(full[, all, drop = FALSE] %*% score[all]),
            ceiling(full[, own, drop = FALSE] %*% spread[own, , drop = FALSE] - 1))
    }
    # Without the batch columns, every sample is in the reference batch.
    .conqurMove(y, curve(colnames(full)), curve(colnames(full)[attr(full, "assign") < ncol(terms)]))
}

# Without covariates: moves the observed quantiles of each batch to those of the reference batch.
.conqurMatch <- function(y, batch, quantiles) {
    curves <- vapply(split(y, batch), function(v) sort(v)[-((-length(v) * seq_len(quantiles)) %/% (quantiles + 1))],
        numeric(quantiles))
    curves <- matrix(curves, nlevels(batch), quantiles, byrow = TRUE)
    .conqurMove(y, curves[as.integer(batch), , drop = FALSE], curves[rep(1L, length(y)), , drop = FALSE])
}

.countCorrections$conqur <- .method("Conditional quantile regression for microbiome counts (ConQuR)",
    function(s, referenceBatch = NULL, quantiles = 199L) {
        sizes <- table(s$batch)
        if (min(sizes) < 2L) stop("'conqur' needs at least two samples per batch.")
        if (quantiles != round(quantiles) || quantiles < 1) stop("'quantiles' must be a whole number of at least 1.")
        note <- character()
        if (is.null(referenceBatch)) {
            referenceBatch <- names(sizes)[which.max(sizes)]
            note <- paste0("Batch '", referenceBatch, "' is the reference because it has the most samples. The other ",
                "batches are moved to its level, so set 'referenceBatch' to the batch you trust most.")
        } else if (!as.character(referenceBatch) %in% names(sizes)) stop("There is no batch '", referenceBatch,
            "'. Choose 'referenceBatch' from: ", toString(names(sizes)), ".")
        batch <- stats::relevel(s$batch, as.character(referenceBatch))
        cov <- Filter(function(v) length(unique(v)) > 1L, as.list(s$cov))
        if (length(cov)) {
            .need("quantreg")
            terms <- data.frame(lapply(cov, function(v) if (is.factor(v)) v else as.vector(scale(v))), batch)
            # The dot keeps the names of covariates and of their levels apart.
            names(terms) <- paste0("v", seq_along(terms), ".")
            full <- stats::model.matrix(~., terms)
            if (qr(full)$rank < ncol(full))
                stop("Some protected covariates carry the same information. Drop one of them.")
        }
        out <- s$x
        seen <- which(rowSums(out) > 0)
        left <- 0L
        for (j in seen) {
            y <- as.numeric(s$x[j, ])
            new <- if (length(cov)) .conqurTaxon(y, terms, full, seq_len(quantiles) / (quantiles + 1)) else
                .conqurMatch(y, batch, quantiles)
            if (is.null(new)) left <- left + 1L else out[j, ] <- new
        }
        if (left == length(seen))
            stop("No taxon has enough nonzero counts for this many batches and protected covariates.")
        if (left) note <- c(note, paste(left, "of", nrow(out), "taxa were left as they were, because they have too few",
            "nonzero counts to separate batch from the protected covariates."))
        gone <- sum(rowSums(out[seen, , drop = FALSE]) == 0)
        if (gone) note <- c(note, paste(gone, "of", nrow(out), "taxa do not occur in the reference batch and are now",
            "zero in every sample."))
        structure(out, note = note)
    })
