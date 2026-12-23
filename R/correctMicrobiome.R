# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Written from Gibbons et al. (2018), doi:10.1371/journal.pcbi.1006102.
.corrections$percentile <- .method("Percentiles of the controls in each batch, for case-control studies",
    function(s, group = NULL, control = "control", spreadZeros = TRUE) {
        if (is.null(group)) {
            if (length(s$protected) != 1L)
                stop("'percentile' needs 'group': the name of the column that says which samples are controls.")
            group <- s$protected
        }
        label <- as.character(.label(s$meta, group))
        if (anyNA(label)) stop("Metadata contains missing values.")
        known <- label == as.character(control)
        if (!any(known)) stop("Column '", group, "' has no level '", control,
            "'. Set 'control' to the level that marks the controls: ", toString(unique(label)), ".")
        size <- tapply(known, s$batch, sum)
        if (min(size) == 0) stop("'percentile' needs controls in every batch. There are none in: ",
            toString(names(size)[size == 0]), ".")
        note <- "The result holds percentiles among the controls of each batch (0 to 100), not abundances."
        if (min(size) < 30) note <- c(note, paste0("Batch '", names(size)[which.min(size)], "' has only ", min(size),
            " controls. The authors of the method strongly advise against fewer than 30, and their own tool refuses ",
            "fewer than 10."))
        y <- s$y
        zero <- y == 0
        if (all(y >= 0 & y == floor(y))) note <- c(note, paste("The values look like raw counts. Supply proportions",
            "instead, or samples with more reads get higher percentiles."))
        others <- setdiff(s$protected, group)
        if (length(others)) note <- c(note, paste0("'percentile' ignores the protected covariates ", toString(others),
            ". Differences in them between the controls of the batches are removed as well."))
        # Random values below every other one. Tied zeros would sit at a different percentile in each batch.
        if (spreadZeros && all(y >= 0) && !all(zero)) y[zero] <- stats::runif(sum(zero)) * min(y[!zero])
        out <- y
        for (b in levels(s$batch)) {
            at <- s$batch == b
            for (j in seq_len(ncol(y))) {
                base <- sort(y[at & known, j])
                out[at, j] <- 50 * (findInterval(y[at, j], base, left.open = TRUE) + findInterval(y[at, j], base)) /
                    length(base)
            }
        }
        structure(out, note = note)
    })
