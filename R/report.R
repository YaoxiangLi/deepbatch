# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

.esc <- function(v) {
    for (p in list(c("&", "&amp;"), c("<", "&lt;"), c(">", "&gt;"), c("\"", "&quot;")))
        v <- gsub(p[1L], p[2L], v, fixed = TRUE)
    v
}

.img <- function(g, alt, width, height) {
    f <- tempfile(fileext = ".png")
    on.exit(unlink(f))
    ggplot2::ggsave(f, g, width = width, height = height, dpi = 170, bg = "white")
    sprintf("<div class=card><img alt=\"%s\" src=\"data:image/png;base64,%s\"></div>", .esc(alt),
        jsonlite::base64_enc(readBin(f, "raw", file.size(f))))
}

.html <- function(d) {
    num <- vapply(d, is.numeric, logical(1))
    d[] <- lapply(d, function(v) if (is.numeric(v)) ifelse(is.na(v), "", formatC(v, digits = 4, format = "g"))
        else .esc(ifelse(is.na(v), "", as.character(v))))
    cls <- ifelse(num, " class=n", "")
    rows <- apply(d, 1L, function(r) paste0("<tr>", paste0("<td", cls, ">", r, "</td>", collapse = ""), "</tr>"))
    paste0("<table><tr>", paste0("<th", cls, ">", names(d), "</th>", collapse = ""), "</tr>",
        paste(rows, collapse = ""), "</table>")
}

# The papers behind the given methods, as a list with links.
.references <- function(ids) {
    papers <- .papers(ids)
    url <- paste0("https://doi.org/", names(papers))
    text <- substring(papers, 1L, nchar(papers) - nchar(url))
    c("<ol>", sprintf("<li>%s<a href=\"%s\">%s</a></li>", .esc(text), .esc(url), .esc(url)), "</ol>")
}

#' Write a batch-effect report
#'
#' Detects, corrects and compares, then writes one HTML file with the design
#' check, figures, warnings, result tables, a methods paragraph and its
#' references. The file has no external dependencies. Preparation steps recorded
#' by [prepareOmics()] are included.
#'
#' @inheritParams correctBatch
#' @param file Output path ending in `.html`.
#' @param permutations Number of permutations.
#' @param title Report title.
#' @param raw Optional matrix of the measured values before imputation, for a map of missing values. Zeros that mean missing
#'   must be `NA`.
#' @return The path, invisibly.
#' @examples
#' set.seed(1)
#' out <- tempfile(fileext = ".html")
#' batchReport(syntheticOmics(features = 60), out, protected = "group", permutations = 49)
#' file.exists(out)
#' @export
batchReport <- function(x, file, colData = NULL, batch = "batch", protected = character(), method = "auto",
                        reference = "reference", order = "order", permutations = 999L,
                        title = "Batch effect report", raw = NULL, ..., assay = 1L) {
    steps <- if (methods::is(x, "SummarizedExperiment")) S4Vectors::metadata(x)$steps
    d <- .input(x, colData, assay)
    m <- d$meta
    found <- detectBatch(d$x, m, batch, protected, permutations = permutations)
    note <- found$design$messages
    fail <- function(prefix) function(e) {
        note <<- c(note, paste(prefix, conditionMessage(e)))
        NULL
    }
    res <- tryCatch(correctBatch(d$x, m, method, batch, protected, reference, order, ...),
        error = fail("No correction was applied."))
    note <- unique(c(note, res$warnings))
    cmp <- tryCatch(compareMethods(d$x, m, batch, protected, reference), error = fail("Method comparison skipped."))
    # Batches can be too small for this, or a protected covariate continuous.
    odd <- tryCatch(outlierSamples(d$x, m, batch, protected), error = function(e) NULL)
    odd <- odd[odd$unusual, ]
    if (NROW(odd)) note <- c(note, paste0("Unusual within their batch: ",
        toString(utils::head(sprintf("%s (%s)", rownames(odd), odd$reason), 10L)),
        if (nrow(odd) > 10L) sprintf(" and %d more", nrow(odd) - 10L),
        ". Check these samples before correcting; they are still included here."))
    figs <- character()
    add <- function(head, text, plot, width = 8.6, height = 3.6) {
        out <- tryCatch(.img(plot, head, width, height), error = fail(paste0("Figure '", head, "' skipped.")))
        if (!is.null(out)) figs <<- c(figs, paste0("<h2>", .esc(head), "</h2><p>", .esc(text), "</p>", out))
    }
    after <- res$corrected
    few <- protected[vapply(protected, function(p) length(unique(m[[p]])) <= 20L, logical(1))]
    for (p in few) add(paste("Study design:", p), paste("Empty cells mean that batch and group overlap",
        "completely there, which limits what any correction can do."), plotConfounding(d$x, m, batch, p), 6, 3)
    add("Main patterns", paste("Samples that group by batch before correction, and mix after it, point to a",
        "batch effect that was reduced."), plotBatchPCA(d$x, m, batch, after))
    for (p in few) add(paste("Main patterns by", p), paste("Biological groups should stay as distinct after",
        "correction as before."), plotBatchPCA(d$x, m, p, after))
    add("What explains the variation", "Each factor is taken alone, so shares can overlap.",
        plotBatchVariance(d$x, m, batch, few, after), 8.6, 2 + 0.4 * length(few))
    if (!is.null(raw) && anyNA(raw)) {
        p <- tryCatch(missingByBatch(raw[, colnames(d$x), drop = FALSE], m, batch,
            permutations = min(permutations, 199L))$overall[["p_value"]], error = function(e) NA)
        if (!is.na(p) && p < 0.05) note <- c(note, sprintf(paste("Values are missing more often in some batches",
            "(permutation p = %.3g). Imputation can turn this into a batch effect."), p))
    }
    if (!is.null(raw) && anyNA(raw)) add("Missing values", paste("Features that are missing mostly in one batch",
        "can look like a batch effect after imputation."), plotMissing(raw[, colnames(d$x), drop = FALSE], m, batch))
    add("Sample distributions", "Bars show the middle half of each sample's values; thin lines cover 10% to 90%.",
        plotBatchRLE(d$x, m, batch, after), 8.6, 4.6)
    add("Value distributions", "Curves that differ between batches suggest shifts in level or spread.",
        plotBatchDensity(d$x, m, batch, after))
    add("Level and spread of each batch", paste("The same values, batch by batch. After correction, medians should sit",
        "near the dashed line and shapes should look alike."), plotBatchViolin(d$x, m, batch, after), 8.6,
        if (length(unique(m[[batch]])) > 12L) 6.4 else 4)
    add("Sample correlation", "Blocks along the diagonal show samples resembling their own batch.",
        plotBatchCorrelation(d$x, m, batch, after), 8.6, 4)
    if (ncol(d$x) <= 120L) add("Sample clustering", "Branches made of one batch show samples resembling their own batch.",
        plotBatchDendrogram(d$x, m, batch, after), 8.6, 4.6)
    if (ncol(d$x) >= 200L && requireNamespace("uwot", quietly = TRUE)) add("Map of the samples",
        "Groups that hold a single batch before correction should mix after it.",
        plotBatchEmbedding(d$x, m, batch, "umap", after))
    add("Mean and spread", "Curves that differ between batches mean that batch also changes the spread.",
        plotMeanVariance(d$x, m, batch, corrected = after))
    add("Features affected", "A peak near zero means that many features differ between batches.",
        plotBatchPvalues(d$x, m, batch, protected), 6, 3.4)
    add("Most affected features", paste("Samples are grouped by batch. Colours that change at the white lines before",
        "correction, and no longer do after it, show a reduced batch effect."),
        plotBatchHeatmap(d$x, m, batch, few, corrected = after, features = 30L), 8.6, if (is.null(after)) 3.8 else 6.4)
    add("Closest look", "The features most affected by batch, before and after correction.",
        plotBatchFeatures(d$x, m, NULL, batch, if (length(few) && length(unique(m[[few[1L]]])) <= 8L) few[1L],
            protected, corrected = after), 8.6, if (is.null(after)) 2.8 else 4.8)
    for (p in if (!is.null(after)) few) {
        n <- length(unique(m[[p]]))
        if (n > 1L && (n <= 10L || !is.numeric(m[[p]]))) add(paste("Group differences:", p), paste("One point per feature,",
            "for the two largest groups. If correction kept the biology, points in the right panel lie on the line."),
            plotContrastChange(d$x, m, p, batch, protected, corrected = after), 8.6, 4.8)
    }
    timed <- order %in% names(m) && is.numeric(m[[order]])
    refs <- sum(.marked(m, reference))
    if (timed && refs >= 5L) add("Control chart", paste("Shared reference samples should stay near the centre line.",
        "Steps between batches or slopes within them are technical."),
        plotControlChart(d$x, m, NULL, batch, order, reference, after), 8.6, 4.6)
    if (timed && refs >= 4L) add("Run order", "The feature most affected by batch, in the order samples were run.",
        plotDrift(d$x, m, NULL, batch, order, reference, after), 8.6, 4.6)
    else if (timed) add("Run order",
        "The feature most affected by batch, in the order samples were run.",
        plotRunOrder(d$x, m, NULL, batch, order, reference), 8.6, 3)
    if (!is.null(cmp)) add("Method comparison", paste("Each method was estimated on half of the samples and",
        "scored on the other half. Small differences between methods are not meaningful."),
        plotMethodComparison(cmp), 8.6, 2.8)
    if (!is.null(cmp) && any(!is.na(cmp$biology_kept))) add("Batch removal against biology",
        "A good method removes batch without losing biology.", plotTradeoff(cmp), 6, 3.8)
    val <- function(a, b) {
        v <- found$table$value[found$table$method == a & found$table$metric %in% b]
        if (length(v)) v else NA_real_
    }
    pct <- function(v) if (is.na(v)) "n/a" else sprintf("%.1f%%", 100 * max(v, 0))
    p <- val("adaptive", "omnibus_p")
    used <- if (is.null(res)) "None" else res$method
    desc <- if (is.null(res)) "" else if (used == "custom") "User-supplied function" else .corrections[[used]]$title
    nb <- length(unique(m[[batch]]))
    tiles <- rbind(c("Batch effect", if (is.na(p)) "Not tested" else if (p < 0.05) "Detected" else "Not detected",
            if (is.na(p)) "see the notes" else sprintf("permutation p = %.3g", p)),
        c("Variation due to batch", pct(val("variance", "adjusted_batch_share_remaining")),
            if (length(protected)) "after accounting for biology" else "of the total"),
        c("Features affected", pct(val("feature_f", "features_below_q05")), "BH q below 0.05"),
        c("Study design", tools::toTitleCase(found$design$status), sprintf("%d batches, %d samples", nb, ncol(d$x))),
        c("Correction", used, desc))
    css <- paste0("*{box-sizing:border-box}body{margin:0;background:#f9f9f9;color:#191919;font:15px/1.55 ",
        "system-ui,sans-serif}main{max-width:980px;margin:auto;padding:32px 16px 64px}h2{font-size:19px;",
        "margin:36px 0 8px}p{max-width:70ch}.tiles{display:grid;grid-template-columns:repeat(auto-fit,",
        "minmax(170px,1fr));gap:12px}.tile,.card{background:#fff;border:1px solid #e7e7e7;border-radius:8px;",
        "padding:14px 16px}.tile b{display:block;font-size:22px}.tile span{color:#666;font-size:13px}",
        ".card{margin:12px 0;overflow-x:auto}img{max-width:100%;height:auto;display:block}.note{border-left:",
        "3px solid #f2a600;background:#fff;padding:8px 14px;margin:8px 0}table{border-collapse:collapse;",
        "font-size:13px;width:100%}th,td{text-align:left;padding:5px 10px;border-bottom:1px solid #e7e7e7}",
        ".n{text-align:right}")
    known <- .methodList()
    cited <- vapply(known, function(m) if (nzchar(m$doi)) sub(",.*", "", m$cite) else "", "")
    named <- function(ids) paste0(vapply(known[ids], `[[`, "", "title"),
        ifelse(nzchar(cited[ids]), paste0(" (", cited[ids], ")"), ""), collapse = "; ")
    tested <- unique(found$table$method[found$table$status != "ineligible"])
    applied <- setdiff(used, c("None", "custom"))
    compared <- intersect(names(known), cmp$method[!is.na(cmp$batch_left)])
    text <- paste(c(
        paste0("Batch effects were assessed with deepbatch ", utils::packageVersion("deepbatch"), " on ", ncol(d$x),
            " samples, ", nrow(d$x), " features and ", nb, " batches",
            if (length(protected)) paste0(", protecting ", toString(protected)), "."),
        paste0("Detection methods: ", named(tested), "."),
        if (any(c("adaptive", "dispersion") %in% tested)) paste0("The permutation tests used ", permutations,
            " permutations", if (length(protected)) " within strata of the protected covariates", "."),
        if (is.null(res)) "No correction was applied." else paste0("Data were corrected with '", used, "' (",
            paste(c(desc, setdiff(cited[applied], "")), collapse = "; "), "). ", res$reason),
        if (length(compared))
            paste0("Corrections compared on samples not used to estimate them: ", named(compared), ".")), collapse = " ")
    out <- c("<!doctype html><html lang=en><head><meta charset=utf-8>",
        "<meta name=viewport content='width=device-width,initial-scale=1'>",
        paste0("<title>", .esc(title), "</title><style>", css, "</style></head><body><main><h1>", .esc(title), "</h1>"),
        "<div class=tiles>", sprintf("<div class=tile><span>%s</span><b>%s</b><span>%s</span></div>",
            .esc(tiles[, 1L]), .esc(tiles[, 2L]), .esc(tiles[, 3L])), "</div>",
        if (length(note)) sprintf("<div class=note>%s</div>", .esc(note)),
        if (length(steps)) c("<h2>Data preparation</h2><ol>", sprintf("<li>%s</li>", .esc(steps)), "</ol>"), figs,
        if (!is.null(cmp)) paste0("<details class=card><summary>Method comparison values</summary>", .html(cmp),
            "</details>"),
        "<details class=card><summary>All detection results</summary>", .html(found$table), "</details>",
        "<h2>Using the corrected data</h2><p>Corrected values suit plots, clustering and prediction. For",
        "differential testing, use the original data and include batch in the model.</p><h2>Methods text</h2>",
        paste0("<p>", .esc(text), "</p><h2>References</h2>"), .references(c(tested, applied, compared)),
        "</main></body></html>")
    writeLines(enc2utf8(out), file, useBytes = TRUE)
    invisible(file)
}
