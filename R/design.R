# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

#' Pull a samples-in-columns matrix and metadata out of the supported inputs
#' @noRd
.input <- function(x, colData = NULL, assay = 1L, missing = FALSE) {
    if (methods::is(x, "SummarizedExperiment")) {
        colData <- as.data.frame(SummarizedExperiment::colData(x), optional = TRUE)
        x <- SummarizedExperiment::assay(x, assay)
    }
    if (is.null(colData)) stop("Supply 'colData' with one row per sample.")
    x <- as.matrix(x)
    colData <- as.data.frame(colData, optional = TRUE)
    if (!is.numeric(x) || !length(x)) stop("Supply a nonempty numeric matrix.")
    if (any(if (missing) is.infinite(x) else !is.finite(x)))
        stop("Check for missing or infinite measurements; impute or filter first.")
    if (nrow(colData) != ncol(x)) stop("'colData' needs one row per column of 'x'.")
    if (is.null(colnames(x))) colnames(x) <- paste0("s", seq_len(ncol(x)))
    if (is.null(rownames(x))) rownames(x) <- paste0("f", seq_len(nrow(x)))
    if (all(colnames(x) %in% rownames(colData)))
        colData <- colData[colnames(x), , drop = FALSE]
    else if (!identical(rownames(colData), as.character(seq_len(nrow(colData)))))
        stop("Sample names in 'x' and 'colData' must match.")
    rownames(colData) <- colnames(x)
    list(x = x, meta = colData)
}

.readFlags <- function(v) {
    if (is.numeric(v) || is.logical(v)) return(as.logical(ifelse(v %in% 0:1, v, NA)))
    v <- toupper(as.character(v))
    as.logical(ifelse(v %in% c("1", "1.0"), "TRUE", ifelse(v %in% c("0", "0.0"), "FALSE", v)))
}

# The flags, or NULL without such a column. A `reference` column about something else, such as a genome, counts as none.
.marked <- function(meta, name = "reference") {
    if (!name %in% names(meta) || (name == "reference" && all(is.na(.readFlags(meta[[name]]))))) return(NULL)
    .flags(meta, name)
}

# Number of the set of each sample. A sample with a missing or blank value is a set of its own.
.ownSets <- function(v) {
    v <- trimws(as.character(v))
    sets <- match(v, unique(v))
    alone <- is.na(v) | !nzchar(v)
    sets[alone] <- length(v) + seq_len(sum(alone))
    match(sets, unique(sets))
}

# A logical column, which may also hold 1/0 or the words as text.
.flags <- function(meta, name) {
    v <- meta[[name]]
    out <- .readFlags(v)
    if (anyNA(out)) stop("Column '", name, "' must hold TRUE or FALSE for every sample.")
    out
}

.columns <- function(meta, batch, protected) {
    miss <- setdiff(c(batch, protected), names(meta))
    if (length(miss)) stop("Columns not found in the sample data: ", toString(miss), ".")
    if (anyNA(meta[c(batch, protected)])) stop("Metadata contains missing values.")
    b <- factor(meta[[batch]], levels = unique(meta[[batch]]))
    if (nlevels(b) < 2L) stop("At least two observed batches are required.")
    cov <- if (length(protected)) meta[protected] else NULL
    if (!is.null(cov)) cov[] <- lapply(cov, function(v)
        if (is.numeric(v)) v else factor(v))
    list(batch = b, cov = cov)
}

.covDesign <- function(cov, n) {
    if (is.null(cov)) return(matrix(1, n, 1L))
    keep <- vapply(cov, function(v) !is.factor(v) || nlevels(v) > 1L, logical(1))
    if (!any(keep)) return(matrix(1, n, 1L))
    stats::model.matrix(~., cov[keep])
}

.cramersV <- function(a, b) {
    tab <- table(a, b)
    k <- min(dim(tab)) - 1
    if (k < 1) return(NA_real_)
    e <- outer(rowSums(tab), colSums(tab)) / sum(tab)
    sqrt(sum((tab - e)^2 / e) / (sum(tab) * k))
}

#' Check whether batch and biology can be separated
#'
#' A design is "confounded" when batch cannot be estimated once the protected
#' covariates are in the model. No correction can separate the two in that case
#' unless every batch contains shared reference samples.
#'
#' @param colData Sample metadata, one row per sample.
#' @param batch Name of the batch column.
#' @param protected Names of covariates whose effects must be kept.
#' @return A list with `status` ("balanced", "partial" or "confounded"),
#'   `batchSizes`, `association` (Cramer's V, or the correlation ratio for
#'   numeric covariates) and `messages`.
#' @examples
#' meta <- data.frame(batch = rep(c("A", "B"), each = 4), group = rep(c("x", "y"), 4))
#' checkDesign(meta, "batch", "group")$status
#' @export
checkDesign <- function(colData, batch = "batch", protected = character()) {
    cols <- .columns(as.data.frame(colData, optional = TRUE), batch, protected)
    b <- cols$batch
    msg <- character()
    status <- "balanced"
    if (min(table(b)) < 2L) msg <- "Some batches contain a single sample."
    assoc <- vapply(cols$cov, function(v) {
        if (is.factor(v)) return(.cramersV(b, v))
        total <- sum((v - mean(v))^2)
        if (total > 0) sqrt(sum((stats::ave(v, b) - mean(v))^2) / total) else NA_real_
    }, numeric(1))
    if (length(protected)) {
        base <- .covDesign(cols$cov, length(b))
        z <- stats::model.matrix(~b)[, -1L, drop = FALSE]
        if (qr(cbind(base, z))$rank - qr(base)$rank < ncol(z)) {
            status <- "confounded"
            msg <- c(msg, "Batch and the protected covariates cannot be separated in this design.")
        } else if (max(c(assoc, 0), na.rm = TRUE) > 0.1) {
            status <- "partial"
            msg <- c(msg, "Batch is associated with a protected covariate; keep it in the model.")
        }
    }
    list(status = status, batchSizes = table(b), association = assoc, messages = msg)
}

.confounded <- paste("Batch and the protected covariates are fully confounded and there are no shared reference",
    "samples in every batch. No method can separate them. Add bridging samples, or analyse each batch separately and",
    "combine the results.")

.dataTypes <- c("rnaseq", "scrna", "atac", "scatac", "proteomics", "metabolomics", "methylation", "microarray",
    "microbiome", "cytometry", "spatial", "imaging")

# The method list and its papers, by id and by DOI.
.shipped <- function(file) jsonlite::fromJSON(system.file(file, package = "deepbatch"), simplifyDataFrame = FALSE)
.methodList <- function() {
    m <- .shipped("methods.json")
    stats::setNames(m, vapply(m, `[[`, "", "id"))
}

# Settings of a correction as text, such as "trees = 200, neighbors = 10".
.options <- function(id) {
    f <- c(.corrections, .countCorrections, .integrations)[[id]]$run
    v <- if (is.function(f)) as.list(formals(f))[-1L]
    if (length(v)) paste(names(v), vapply(v, deparse1, ""), sep = " = ", collapse = ", ") else ""
}

# The papers behind the given methods, each one once, named by DOI in the order of the methods.
.papers <- function(ids, as = "text") {
    doi <- unique(vapply(.methodList()[ids], `[[`, "", "doi"))
    vapply(.shipped("references.json")[doi[nzchar(doi)]], `[[`, "", as)
}

#' List detection and correction methods
#'
#' The same list ships with the Python package, so availability can be compared.
#' The columns `r` and `python` tell how a method runs in each language: "native"
#' (our own code), "wrapper" (through the package named beside it) or "absent"
#' (not available in this language). `options` shows the R settings of a
#' correction with their defaults. `cite` and `doi` name the paper, `use_when`
#' says when a method suits, and `avoid_when` what it assumes or when it fails.
#'
#' @param task "detect", "correct" or NULL for both.
#' @param data Data type: "rnaseq", "scrna", "atac", "scatac", "proteomics",
#'   "metabolomics", "methylation", "microarray", "microbiome", "cytometry",
#'   "spatial" or "imaging".
#' @param available TRUE keeps methods that run today from R.
#' @return A data frame with one row per method.
#' @examples
#' head(listMethods("correct", data = "proteomics", available = TRUE))
#' @export
listMethods <- function(task = NULL, data = NULL, available = NULL) {
    na <- function(v) if (is.null(v)) NA_character_ else v
    out <- do.call(rbind, lapply(.methodList(), function(m) data.frame(id = m$id, title = m$title,
        task = m$task, data = toString(unlist(m$data)), needs = toString(unlist(m$needs)), options = .options(m$id),
        r = m$r$status, r_package = na(m$r$package), python = m$python$status,
        python_package = na(m$python$package), licence = m$licence, note = m$note, cite = m$cite, doi = m$doi,
        use_when = m$use_when, avoid_when = m$avoid_when)))
    if (!is.null(task)) out <- out[out$task == match.arg(task, c("detect", "correct")), ]
    if (!is.null(data)) {
        if (!data %in% .dataTypes) stop("Unknown data type '", data, "'. Choose from: ", toString(.dataTypes), ".")
        out <- out[vapply(strsplit(out$data, ", "), function(v) any(c("any", data) %in% v), logical(1)), ]
    }
    if (!is.null(available)) out <- out[(out$r != "absent") == available, ]
    rownames(out) <- NULL
    out
}

#' References for the papers behind methods
#'
#' A paper shared by several methods is given once, and methods without a paper
#' are named at the end. The references ship with the package, so no network is
#' needed.
#'
#' @param ids One or more ids from [listMethods()].
#' @param bibtex TRUE returns BibTeX entries.
#' @return A character vector with one reference per element. Show it, or save
#'   it as a .bib file, with `writeLines()`.
#' @examples
#' writeLines(citeMethods(c("combat", "limma", "center_mean")))
#' writeLines(citeMethods("combat", bibtex = TRUE))
#' @export
citeMethods <- function(ids, bibtex = FALSE) {
    ids <- unique(ids)
    source <- vapply(.methodList(), `[[`, "", "cite")
    bad <- setdiff(ids, names(source))
    if (length(bad)) stop("Unknown methods: ", toString(bad), ". listMethods() shows all ids.")
    plain <- function(from, text) if (any(source[ids] == from))
        paste0(if (bibtex) "% ", toString(ids[source[ids] == from]), ": ", text)
    c(unname(.papers(ids, if (bibtex) "bibtex" else "text")),
        plain("deepbatch", "part of deepbatch itself. Cite the package and its version."),
        plain("Standard practice", "standard practice, without a paper to cite."))
}
