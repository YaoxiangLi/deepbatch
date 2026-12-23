# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

#' Compare corrections on held-out samples
#'
#' Offsets are estimated on half of the samples and scored on the other half.
#' In-sample scores would make any linear correction look perfect.
#'
#' @inheritParams correctBatch
#' @param methods Any of "none", "limma", "shrink", "combat" and "ratio".
#' @param repeats Number of random splits; each is used in both directions.
#' @return A data frame ordered by rank. `batch_left` is the adjusted share of
#'   variation still explained by batch (0 is ideal), and `biology_kept` the
#'   share explained by the protected groups.
#' @examples
#' set.seed(1)
#' compareMethods(syntheticOmics(features = 60), protected = "group", repeats = 2)
#' @export
compareMethods <- function(x, colData = NULL, batch = "batch", protected = character(),
                           reference = "reference", methods = c("none", "limma", "shrink", "combat", "ratio"),
                           repeats = 5L, assay = 1L) {
    methods <- match.arg(methods, several.ok = TRUE)
    d <- .input(x, colData, assay)
    y <- t(d$x)
    if (checkDesign(d$meta, batch, protected)$status == "confounded")
        stop("Methods cannot be compared when batch and biology are fully confounded.")
    cols <- .columns(d$meta, batch, protected)
    b <- cols$batch
    ref <- .marked(d$meta, reference)
    grp <- if (length(protected)) factor(do.call(paste, lapply(cols$cov, as.character))) else NULL
    keys <- c(list(b), Filter(function(v) length(unique(v)) <= 10L, as.list(cols$cov)))
    sub <- function(v, i) if (is.null(v)) NULL else v[i, , drop = FALSE]
    one <- function(m, tr) {
        te <- !tr
        off <- switch(m, shrink = , combat = NULL, none = matrix(0, nlevels(b), ncol(y), dimnames = list(levels(b), NULL)),
            limma = .offsets(y[tr, ], b[tr], sub(cols$cov, tr))$offsets,
            ratio = if (is.null(ref)) stop("No reference samples.") else .refOffsets(y[tr, ], b[tr], ref[tr]))
        out <- switch(m, shrink = .shrinkApply(y, b, cols$cov, te), combat = .combatApply(y, b, cols$cov, te),
            .apply(y[te, ], b[te], off))
        bio <- if (is.null(grp)) NA_real_ else
            .shares(out, droplevels(grp[te]), data.frame(b = b[te]))[[3L]]
        c(.shares(out, b[te], sub(cols$cov, te))[[3L]], bio)
    }
    res <- list()
    for (r in seq_len(repeats)) {
        rk <- stats::ave(stats::runif(length(b)), interaction(keys, drop = TRUE), FUN = rank)
        half <- (rk + r) %% 2 == 0
        for (tr in list(half, !half)) for (m in methods)
            res[[length(res) + 1L]] <- tryCatch({
                v <- one(m, tr)
                data.frame(method = m, batch_left = v[1L], biology_kept = v[2L], note = "")
            }, error = function(e) data.frame(method = m, batch_left = NA_real_, biology_kept = NA_real_,
                note = conditionMessage(e)))
    }
    res <- do.call(rbind, res)
    avg <- function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE)
    out <- data.frame(method = methods,
        batch_left = vapply(methods, function(m) avg(res$batch_left[res$method == m]), 1),
        biology_kept = vapply(methods, function(m) avg(res$biology_kept[res$method == m]), 1),
        note = vapply(methods, function(m) c(setdiff(res$note[res$method == m], ""), "")[1L], ""))
    score <- round(pmax(out$batch_left, 0), 4) -
        ifelse(is.na(out$biology_kept), 0, round(out$biology_kept, 4))
    out$rank <- rank(score, ties.method = "min", na.last = "keep")
    out <- out[order(out$rank), ]
    rownames(out) <- NULL
    out
}
