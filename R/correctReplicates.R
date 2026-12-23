# RUV-III, written from the paper; samples in rows. Feature means are kept.
.ruv3 <- function(y, sets, controls, k) {
    z <- .center(y)
    within <- z - (rowsum(z, sets, reorder = FALSE) / as.vector(table(factor(sets, unique(sets)))))[
        match(sets, unique(sets)), , drop = FALSE]  # What differs between replicates.
    s <- svd(within, nv = 0L)
    most <- min(sum(s$d > s$d[1L] * 1e-10), length(controls))
    if (k > most) stop("These replicates and controls allow at most ", most, " factors, so lower 'k'.")
    loading <- crossprod(s$u[, seq_len(k), drop = FALSE], z)
    factor <- t(qr.solve(t(loading[, controls, drop = FALSE]), t(z[, controls, drop = FALSE])))
    y - factor %*% loading
}

.corrections$ruv3 <- .method("Remove factors that differ between replicates (RUV-III)",
    function(s, replicates = NULL, controls = NULL, k = 2L) {
        if (k != round(k) || k < 1) stop("'k' must be a whole number of at least 1.")
        note <- character()
        n <- nrow(s$y)
        if (is.null(replicates)) {
            if (!s$reference %in% names(s$meta))
                stop("'ruv3' needs 'replicates': the column whose equal values mark replicates of one sample.")
            shared <- .flags(s$meta, s$reference)
            if (sum(shared) < 2L)
                stop("'ruv3' needs at least two shared reference samples, or the setting 'replicates'.")
            sets <- ifelse(shared, 0L, seq_len(n))
            note <- "The shared reference samples served as replicates of one sample."
        } else {
            if (!replicates %in% names(s$meta)) stop("Column not found in the sample data: ", replicates, ".")
            v <- as.character(s$meta[[replicates]])
            sets <- match(v, unique(v))
            sets[is.na(v)] <- n + seq_len(sum(is.na(v)))  # A sample without a value is a set of its own.
            if (!anyDuplicated(sets))
                stop("'ruv3' needs replicates, but every sample has its own value in '", replicates, "'.")
        }
        for (p in s$protected) if (any(tapply(s$meta[[p]], sets, function(v) length(unique(v))) > 1L))
            stop("Replicates of one sample differ in '", p, "', so its effect would be removed. Check the column that ",
                "marks the replicates.")
        # Batches are linked when replicates of one sample were measured in both.
        code <- as.integer(s$batch)
        group <- seq_len(nlevels(s$batch))
        for (i in unique(sets[duplicated(sets)])) {
            joined <- group[code[sets == i]]
            group[group %in% joined] <- min(joined)
        }
        parts <- length(unique(group))
        if (parts > 1L && parts == length(group))
            stop("No sample has replicates in different batches, so 'ruv3' cannot learn how batches differ.")
        if (parts > 1L) note <- c(note, paste("Replicates do not link all batches with each other, so differences",
            "between some batches may stay."))
        if (is.null(controls)) {
            controls <- seq_len(ncol(s$y))
            note <- c(note, paste("No control features were named, so all features served as controls. Biology that",
                "changes many features can then be weakened."))
        } else {
            if (!length(controls) || !all(controls %in% colnames(s$y)))
                stop("Some control features are not in the data.")
            controls <- match(unique(controls), colnames(s$y))
        }
        structure(.ruv3(s$y, sets, controls, k), note = note)
    })
