.load <- function(path, header = TRUE, ...) {
    f <- if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) "," else "\t"
    utils::read.table(path, sep = f, header = header, quote = "\"", comment.char = "", check.names = FALSE,
        stringsAsFactors = FALSE, fill = TRUE, na.strings = c("NA", "", "NaN"), ...)
}

.numeric <- function(d, features, zeroMissing) {
    m <- matrix(suppressWarnings(as.numeric(unlist(d, use.names = FALSE))), nrow(d),
        dimnames = list(features, names(d)))
    if (anyDuplicated(colnames(m))) stop("Sample names must be unique.")
    if (zeroMissing) m[!is.na(m) & m <= 0] <- NA_real_
    m
}

.se <- function(m, rows = NULL, cols = NULL) {
    if (is.null(cols)) cols <- data.frame(row.names = colnames(m))
    if (is.null(rows)) rows <- data.frame(row.names = rownames(m))
    SummarizedExperiment::SummarizedExperiment(list(raw = m),
        rowData = S4Vectors::DataFrame(rows, row.names = rownames(m), check.names = FALSE),
        colData = S4Vectors::DataFrame(cols, row.names = colnames(m), check.names = FALSE))
}

.dedupe <- function(v) {
    n <- stats::ave(seq_along(v), v, FUN = seq_along)
    ifelse(n > 1, paste0(v, "_", n), v)
}

.addMeta <- function(se, meta) {
    miss <- setdiff(colnames(se), rownames(meta))
    if (length(miss)) stop("No metadata for ", length(miss), " samples, for example: ",
        toString(utils::head(miss, 3L)), ".")
    SummarizedExperiment::colData(se) <- S4Vectors::DataFrame(meta[colnames(se), , drop = FALSE],
        check.names = FALSE)
    se
}

#' Read omics tables
#'
#' Readers for a plain matrix and for exports from MaxQuant
#' (`proteinGroups.txt`), DIA-NN (`report.pg_matrix.tsv`) and MS-DIAL
#' (alignment result). Zero intensities from mass-spectrometry tools become
#' missing values.
#'
#' @param path A CSV or tab-separated file with features in rows.
#' @param metadata Optional file with sample names in the first column.
#' @param quantity MaxQuant column prefix, such as "LFQ intensity" or "iBAQ".
#' @return A `SummarizedExperiment` with an assay named `raw`.
#' @examples
#' f <- tempfile(fileext = ".csv")
#' writeLines(c("id,a,b", "g1,1,2", "g2,3,4"), f)
#' readOmicsTable(f)
#' @name readers
NULL

#' @rdname readers
#' @export
readOmicsTable <- function(path, metadata = NULL) {
    d <- .load(path)
    m <- .numeric(d[-1L], .dedupe(as.character(d[[1L]])), FALSE)
    bad <- colnames(m)[colSums(!is.na(m)) < colSums(!is.na(d[-1L]))]
    if (length(bad)) stop("Non-numeric values in: ", toString(utils::head(bad, 5L)),
        ". Drop annotation columns first.")
    se <- .se(m)
    if (is.null(metadata)) return(se)
    meta <- .load(metadata)
    rownames(meta) <- meta[[1L]]
    .addMeta(se, meta[-1L])
}

#' @rdname readers
#' @export
readMaxQuant <- function(path, quantity = "LFQ intensity") {
    d <- .load(path)
    cols <- grep(paste0(quantity, " "), names(d), fixed = TRUE, value = TRUE)
    cols <- cols[startsWith(cols, quantity)]
    if (!length(cols)) stop("No '", quantity, " <sample>' columns found. Try quantity = \"Intensity\" or \"iBAQ\".")
    flags <- intersect(c("Reverse", "Potential contaminant", "Contaminant", "Only identified by site"), names(d))
    drop <- Reduce(`|`, lapply(d[flags], function(v) v %in% "+"), rep(FALSE, nrow(d)))
    d <- d[!drop, ]
    id <- if ("Majority protein IDs" %in% names(d)) "Majority protein IDs" else "Protein IDs"
    v <- d[cols]
    names(v) <- substring(cols, nchar(quantity) + 2L)
    info <- intersect(c("Protein IDs", "Majority protein IDs", "Gene names", "Protein names"), names(d))
    .se(.numeric(v, .dedupe(sub(";.*", "", d[[id]])), TRUE), d[info])
}

#' @rdname readers
#' @export
readDiann <- function(path) {
    d <- .load(path)
    info <- intersect(c("Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description",
        "Proteotypic", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge", "Precursor.Id",
        "N.Sequences", "N.Proteotypic.Sequences"), names(d))
    key <- intersect(c("Precursor.Id", "Protein.Group", "Genes"), info)
    if (!length(key)) stop("This does not look like a DIA-NN matrix; expected columns such as 'Protein.Group'.")
    v <- d[setdiff(names(d), info)]
    names(v) <- sub("\\.(raw|d|mzML|wiff|dia)$", "", sub(".*[/\\\\]", "", names(v)), ignore.case = TRUE)
    .se(.numeric(v, .dedupe(as.character(d[[key[1L]]])), TRUE), d[info])
}

#' @rdname readers
#' @export
readMsdial <- function(path) {
    d <- .load(path, header = FALSE, colClasses = "character")
    at <- which(as.matrix(utils::head(d, 10L)) == "Class", arr.ind = TRUE)
    if (!nrow(at)) stop("This does not look like an MS-DIAL alignment export; no 'Class' row was found.")
    top <- at[1L, 1L]
    lab <- at[1L, 2L]
    tags <- tolower(trimws(d[top + 0:5, lab]))
    row <- function(t) top + match(t, tags) - 1L
    if (is.na(row("file type")) || is.na(row("injection order")))
        stop("Expected 'File type' and 'Injection order' rows below 'Class'.")
    head <- max(row("file type"), row("injection order"), row("batch id"), na.rm = TRUE) + 1L
    kind <- tolower(trimws(unlist(d[row("file type"), ])))
    use <- which(seq_along(kind) > lab & kind %in% c("sample", "qc", "blank", "standard"))
    get <- function(r) unlist(d[r, use], use.names = FALSE)
    body <- d[-seq_len(head), ]
    v <- body[use]
    names(v) <- get(head)
    info <- body[seq_len(lab)]
    names(info) <- unlist(d[head, seq_len(lab)])
    meta <- data.frame(class = get(top), type = get(row("file type")), order = as.numeric(get(row("injection order"))),
        reference = kind[use] == "qc", row.names = names(v))
    if (!is.na(row("batch id"))) meta$batch <- get(row("batch id"))
    .se(.numeric(v, .dedupe(as.character(body[[1L]])), TRUE), info, meta)
}
