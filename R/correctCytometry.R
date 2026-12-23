# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Each marker as z-scores or ranks inside its batch, so that cells of all batches can be clustered together.
.withinBatches <- function(y, batch, scaling) {
    for (l in levels(batch)) {
        i <- which(batch == l)
        y[i, ] <- apply(y[i, , drop = FALSE], 2L, function(v) if (max(v) == min(v)) 0 * v else
            if (scaling == "rank") rank(v) / length(v) else (v - mean(v)) / stats::sd(v))
    }
    y
}

# Covariates that the cells of one cluster can support: all levels occur there, at least five cells per level lie
# outside the largest one, and batch does not explain them.
.supported <- function(cov, batch) {
    x <- .ind(as.integer(batch))
    keep <- character()
    for (v in names(cov)) {
        size <- if (is.factor(cov[[v]])) table(cov[[v]])
        wider <- cbind(x, .covDesign(cov[v], nrow(cov))[, -1L, drop = FALSE])
        if ((is.null(size) || sum(size) - max(size) >= 5 * length(size)) && qr(wider)$rank == ncol(wider)) {
            x <- wider
            keep <- c(keep, v)
        }
    }
    keep
}

# ComBat inside each cluster of cells, kept inside the range of the cluster. Ported from the cyCombine R package (MIT,
# copyright 2020 Lars Rønn Olsen). Marks the cells whose cluster was corrected, used all covariates, and has two cells
# or more from each of its batches.
.cycombine <- function(x, batch, cov, clusters) {
    cov <- Filter(function(v) length(unique(v)) > 1L, cov)
    done <- covered <- repeated <- rep(TRUE, ncol(x))
    for (i in split(seq_len(ncol(x)), clusters)) {
        b <- droplevels(batch[i])
        here <- if (length(cov)) cov[i, , drop = FALSE]
        keep <- .supported(here, b)
        y <- x[, i, drop = FALSE]
        # sva::ComBat() fails where the cells are too few or too alike. A batch with a single cell has no spread.
        fixed <- if (nlevels(b) > 1L) tryCatch(.combat(y, b, if (length(keep)) here[keep],
            meanOnly = min(table(b)) < 2L), error = function(e) NULL)
        done[i] <- !is.null(fixed) && !anyNA(fixed)
        covered[i] <- length(keep) == length(cov)
        repeated[i] <- min(table(b)) > 1L
        if (done[i[1L]]) x[, i] <- pmin(pmax(fixed, apply(y, 1L, min)), apply(y, 1L, max))
    }
    list(y = t(x), done = done, covered = covered, repeated = repeated)
}

# The user's own clusters: labels in the order of the cells, or the name of a column.
.cellLabels <- function(clusters, meta) {
    if (is.character(clusters) && length(clusters) == 1L) {
        if (!clusters %in% names(meta)) stop("There is no column '", clusters, "' in the sample data.")
        clusters <- meta[[clusters]]
    }
    if (length(clusters) != nrow(meta) || anyNA(clusters)) stop("'clusters' needs one label for every cell.")
    clusters
}

.cellMap <- function(s, grid, scaling) {
    if (!is.numeric(grid) || length(grid) != 2L || min(grid) < 1)
        stop("'grid' needs two whole numbers, such as c(8, 8).")
    least <- 10 * prod(grid)
    if (nrow(s$y) < least) stop("'cycombine' needs at least ", least, " cells for a map of ", grid[1L], " by ",
        grid[2L], " nodes. Choose a smaller 'grid', or \"combat\" if the samples are not cells.")
    if (prod(grid) == 1) return(rep(1L, nrow(s$y)))
    .need("kohonen")
    kohonen::som(.withinBatches(s$y, s$batch, scaling), kohonen::somgrid(grid[1L], grid[2L]), rlen = 10,
        dist.fcts = "euclidean")$unit.classif
}

.corrections$cycombine <- .method("Cytometry: ComBat inside clusters of similar cells (cyCombine)",
    function(s, grid = c(8L, 8L), scaling = c("zscore", "rank"), clusters = NULL) {
        scaling <- match.arg(scaling)
        if (s$design$status == "confounded")
            stop("'cycombine' cannot separate batch from the protected covariates here: they are confounded.")
        if (ncol(s$y) < 2L) stop("'cycombine' needs at least two markers.")
        clusters <- if (is.null(clusters)) .cellMap(s, grid, scaling) else .cellLabels(clusters, s$meta)
        r <- .cycombine(s$x, s$batch, s$cov, clusters)
        if (!any(r$done)) stop("'cycombine' could not correct any cluster: none holds several cells from two batches ",
            "and two markers that vary. Clusters found on uncorrected data often follow the batches; without ",
            "'clusters', the method finds its own.")
        found <- length(unique(clusters[r$done]))
        note <- sprintf("Cells were corrected inside %d cluster%s.", found, if (found > 1L) "s" else "")
        tell <- function(cells, ...) if (any(cells))
            note <<- c(note, sprintf("%s: %d of %d cells.", paste(...), sum(cells), length(cells)))
        tell(!r$done, "Left as they were, because their cluster holds one batch only or too few cells")
        tell(r$done & !r$covered, "Corrected without full protection of biology, because in their cluster a group is",
            "missing, rare or found in one batch only")
        tell(r$done & !r$repeated, "Shifted only, and less than usual, because their cluster holds a single cell of",
            "some batch")
        many <- s$batch %in% names(which(table(s$batch) > 1L))
        flat <- colnames(s$y)[!.varied(s$y[many, , drop = FALSE], droplevels(s$batch[many]))]
        if (length(flat)) note <- c(note, paste0("Some markers hold a single value in a whole batch and were not ",
            "aligned with it: ", toString(flat), "."))
        if (max(s$y) > 50) note <- c(note, sprintf(paste("The largest value is %.0f. Transform raw intensities first,",
            "for example with prepareOmics(x, colData, \"cytometry\")."), max(s$y)))
        .noted(r$y, note)
    })
