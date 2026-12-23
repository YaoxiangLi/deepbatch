# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# What each tool calls its columns and which rows to drop. The Python package has the same file.
.tableLayout <- function(tool) jsonlite::fromJSON(system.file("layouts.json", package = "deepbatch"))[[tool]]

.runEnding <- "\\.(raw|d|mzx?ml|mzdata|cdf|wiff2?|dia|htrms|bam|sam)$"

# Reads CSV, TSV and Excel. The type and the separator come from the content, because names and endings are often
# wrong. Without a header, all cells stay text.
.load <- function(path, header = TRUE, sheet = 1L) {
    missing <- c("", "NA", "NaN", "N/A", "n/a", "#N/A", "null", "NULL", "None", "Filtered")
    start <- readBin(path, "raw", 2L)
    if (identical(start, charToRaw("PK")) || identical(start, as.raw(c(0xd0, 0xcf)))) {
        .need("readxl")
        d <- as.data.frame(readxl::read_excel(path, sheet, col_names = header, na = missing, guess_max = 1e6,
            col_types = if (header) NULL else "text", .name_repair = "minimal"))
    } else {
        d <- .loadText(path, header, missing)
    }
    if (!header) return(d)
    names(d)[is.na(names(d))] <- ""
    d[nzchar(names(d)) | colSums(!is.na(d)) > 0L]
}

.loadText <- function(path, header, missing) {
    lines <- readLines(path, 50L, warn = FALSE)
    if (!length(lines)) stop(path, " is empty.")
    # featureCounts and biom write a comment above the header.
    skip <- match(TRUE, grepl("\t", lines, fixed = TRUE, useBytes = TRUE) | !startsWith(lines, "# "), nomatch = 1L) - 1L
    lines <- lines[seq_along(lines) > skip]
    plain <- gsub("\"[^\"]*\"", "", lines, useBytes = TRUE)
    sep <- Find(function(s) grepl(s, plain[1L], fixed = TRUE, useBytes = TRUE), c("\t", ";", ",", " "), nomatch = ",")
    cells <- gsub("[\" ]", "", unlist(strsplit(lines[-1L], sep, fixed = TRUE, useBytes = TRUE)), useBytes = TRUE)
    # Cells such as 1,234 may also have a comma between thousands, so they do not decide about a decimal comma.
    number <- "^(-?[0-9]+),([0-9]+([eE][-+]?[0-9]+)?)$"
    decided <- cells[!grepl("^-?[1-9][0-9]{0,2},[0-9]{3}$", cells, useBytes = TRUE)]
    comma <- sep != "," && any(grepl(number, decided, useBytes = TRUE)) &&
        !any(grepl("^-?[0-9]+\\.[0-9]+$", cells, useBytes = TRUE))
    width <- max(nchar(gsub(paste0("[^", sep, "]"), "", plain, useBytes = TRUE))) + 1L
    d <- do.call(utils::read.table, c(list(path, sep = sep, quote = if (sep == "\t") "" else "\"", skip = skip,
        header = header, comment.char = "", check.names = FALSE, fill = TRUE, colClasses = "character", na.strings = NULL),
        if (!header) list(col.names = paste0("V", seq_len(width)))))
    # R writes row names without a heading.
    if (.row_names_info(d) > 0L) d <- cbind(stats::setNames(data.frame(rownames(d)), ""), d, row.names = NULL)
    text <- function(v) {
        bad <- !validUTF8(v)
        v[bad] <- iconv(v[bad], "UTF-8", "UTF-8", sub = "?")
        Encoding(v) <- "UTF-8"
        # In a TSV file a quote can be part of the text, as in 5"-nucleotidase, but whole cells can be quoted too.
        cell <- sep == "\t" & startsWith(v, "\"") & endsWith(v, "\"") & nchar(v) > 1L
        v[cell] <- gsub("\"\"", "\"", substring(v[cell], 2L, nchar(v[cell]) - 1L), fixed = TRUE)
        v
    }
    clean <- function(v) {
        if (header && !comma) { # Most columns are plain numbers, which need no cleaning.
            x <- utils::type.convert(v, na.strings = missing, as.is = TRUE, tryLogical = FALSE)
            if (is.numeric(x)) return(x)
        }
        v <- text(v)
        if (comma) v <- sub(number, "\\1.\\2", v)
        v[v %in% missing] <- NA
        if (!header) return(v)
        v <- utils::type.convert(v, as.is = TRUE, tryLogical = FALSE)
        if (is.character(v) && all(toupper(v) %in% c("TRUE", "FALSE", NA))) as.logical(toupper(v)) else v
    }
    # The first cell may begin with a byte-order mark.
    if (header) names(d)[1L] <- sub("^\ufeff", "", names(d)[1L]) else d[1L, 1L] <- sub("^\ufeff", "", d[1L, 1L])
    names(d) <- text(names(d))
    d[] <- lapply(d, clean)
    d
}

# Turns text columns that hold only numbers into numbers.
.typedColumns <- function(d) {
    d[] <- lapply(d, function(v) {
        x <- suppressWarnings(as.numeric(v))
        if (sum(!is.na(x)) == sum(!is.na(v))) x else v
    })
    d
}

# Numbers from cells. Text is an error, so that it cannot pass for a missing value.
.numeric <- function(d, features, zeroMissing = FALSE) {
    m <- matrix(vapply(d, function(v) suppressWarnings(as.numeric(v)), numeric(nrow(d))), nrow(d), length(d),
        dimnames = list(features, names(d)))
    text <- which(vapply(d, is.character, NA))
    bad <- is.na(m[, text, drop = FALSE]) & !is.na(d[text]) & d[text] != "nan"
    if (any(bad)) stop("Non-numeric values in: ", toString(utils::head(names(d)[text][colSums(bad) > 0L], 5L)),
        ", for example '", t(as.matrix(d[text]))[t(bad)][1L], "'. Drop annotation columns first.")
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

# Names as text; large whole numbers are written out.
.asText <- function(v) {
    v <- if (is.double(v)) sprintf("%.15g", v) else as.character(v)
    v[is.na(v)] <- "NA"
    v
}

.dedupe <- function(v) {
    v <- .asText(v)
    n <- stats::ave(seq_along(v), v, FUN = seq_along)
    ifelse(n > 1, paste0(v, "_", n), v)
}

.addMeta <- function(se, meta) {
    miss <- setdiff(colnames(se), rownames(meta))
    if (length(miss)) stop("No metadata for ", length(miss), " samples, for example: ",
        toString(utils::head(miss, 3L)), ".")
    old <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
    SummarizedExperiment::colData(se) <- S4Vectors::DataFrame(old[setdiff(names(old), names(meta))],
        meta[colnames(se), , drop = FALSE], check.names = FALSE)
    se
}

# Compare names without case, punctuation or the difference between -ise and -ize.
.nameKey <- function(x) gsub("z", "s", gsub("[^a-z0-9]", "", tolower(x)))

.runNames <- function(x) sub(.runEnding, "", sub(".*[/\\\\]", "", x), ignore.case = TRUE)

.checkColumns <- function(d, columns) {
    lost <- setdiff(columns, names(d))
    if (length(lost)) stop("No column '", toString(utils::head(lost, 5L)), "'. This file has: ",
        toString(utils::head(names(d), 10L)), ".")
}

# Columns named like raw files or, without such names, all number columns that the tool does not explain.
.sampleColumns <- function(d, known) {
    rest <- setdiff(names(d), known)
    runs <- grep(.runEnding, rest, ignore.case = TRUE, value = TRUE)
    number <- function(v) all(is.na(v)) || any(!is.na(suppressWarnings(as.numeric(v))))
    if (length(runs)) runs else rest[vapply(d[rest], number, NA)]
}

# One column for each named group of a pattern.
.namedGroups <- function(pattern, x) {
    m <- regexpr(pattern, x, perl = TRUE)
    at <- attr(m, "capture.start")
    part <- substring(x, at, at + attr(m, "capture.length") - 1L)
    part[at < 1L] <- NA
    as.data.frame(matrix(part, length(x), dimnames = list(NULL, colnames(at))))
}

# Reads a table with one row per feature and one column per sample, as layouts.json describes it for the tool.
.wideTable <- function(d, tool, quantity = "", samples = NULL) {
    layout <- .tableLayout(tool)
    ids <- intersect(layout$ids, names(d))
    if (!length(ids)) stop("This does not look like ", layout$what, ". Columns looked for: ", toString(layout$ids), ".")
    flags <- intersect(names(layout$drop), names(d))
    hit <- function(f) grepl(layout$drop[[f]], ifelse(is.na(d[[f]]), "", as.character(d[[f]])), perl = TRUE)
    drop <- Reduce(`|`, lapply(flags, hit), logical(nrow(d)))
    if (nrow(d) && all(drop)) stop("No rows are left after filtering by ", toString(flags), ".")
    d <- d[!drop, , drop = FALSE]
    cols <- NULL
    if (!is.null(layout$columns)) {
        part <- .namedGroups(sub("{quantity}", paste0("\\Q", quantity, "\\E"), layout$columns, fixed = TRUE), names(d))
        info <- is.na(part$quantity)
        use <- !info & .nameKey(part$quantity) == .nameKey(quantity)
        found <- unique(part$quantity[!info])
        if (!any(use)) stop("No '", quantity, "' sample columns found. ", if (length(found)) "This file has: "
            else "They look like '", if (length(found)) toString(found) else paste0(layout$example, "'"), ".")
        samples <- part$sample[use]
        cols <- part[use, setdiff(names(part), c("quantity", "sample")), drop = FALSE]
        cols[cols == ""] <- NA
        cols <- cols[colSums(!is.na(cols)) > 0L]
    } else {
        use <- names(d) %in% if (is.null(samples)) .sampleColumns(d, layout$known) else samples
        if (!any(use)) stop("No sample columns found. This file has: ", toString(utils::head(names(d), 10L)), ".")
        info <- !use
        samples <- names(d)[use]
    }
    if (isTRUE(layout$files)) samples <- .runNames(samples)
    id <- .asText(d[[ids[1L]]])
    for (other in ids[-1L]) id <- ifelse(id == "NA", .asText(d[[other]]), id)
    if (isTRUE(layout$first_id)) id <- sub(";.*", "", id)
    if (!is.null(layout$info)) info <- info & names(d) %in% layout$info
    zeros <- is.null(layout$data) || grepl("count|nrof", quantity, ignore.case = TRUE)
    .se(.numeric(stats::setNames(d[use], samples), .dedupe(id), !zeros), d[info], cols)
}

#' Read tables from proteomics and metabolomics software
#'
#' Each reader takes the file that the tool writes and keeps what the file says about samples and features.
#' `readOmicsTable()` reads a plain matrix from any source. Files may be CSV or tab-separated text, also with a decimal
#' comma or compressed with gzip, or Excel workbooks (needs readxl).
#'
#' Zero intensities become missing values, because these tools write zero for "not detected". Counts keep their zeros.
#'
#' * `readMaxQuant()`: `proteinGroups.txt`, without decoys, contaminants and proteins known only from a modified site.
#' * `readDiann()`: `report.pg_matrix.tsv`, or the matrix of genes or precursors.
#' * `readFragPipe()`: `combined_protein.tsv`, without decoys and contaminants.
#' * `readSpectronaut()`: a pivot report, whose sample columns look like `[1] run.raw.PG.Quantity`.
#' * `readProteomeDiscoverer()`: the protein table, saved as text or Excel. Contaminants are dropped, and so are
#'   proteins that are not master proteins, because many repeat the values of their master protein. Samples are named
#'   by file and channel, such as `F1` or `F1_127N`.
#' * `readSkyline()`: a Skyline report or MSstats input, which are long tables with one row per transition, precursor or
#'   peptide and run. Peak areas are added up for each peptide or molecule and charge.
#' * `readMsdial()`: the alignment result of MS-DIAL.
#' * `readMzmine()`: the feature table (CSV) of any MZmine version.
#' * `readXcms()`: feature values saved as CSV, with or without the feature definitions. Sample columns are those named
#'   like raw files or, without such names, the number columns that XCMS does not explain.
#' * `readProgenesis()`: the compound table (CSV) of Progenesis QI. The condition of each run goes to the column
#'   `class` of the sample data.
#'
#' @param path Path of the file.
#' @param metadata Optional file with a table of the samples, with sample names in the first column.
#' @param samples For `readOmicsTable()`, whether samples are in "columns" or in "rows". For `readXcms()`, the names of
#'   the sample columns, in case the automatic choice is wrong.
#' @param idColumn Name or number of the column with the feature names or, with samples in rows, the sample names.
#' @param sheet Name or number of the sheet in an Excel workbook.
#' @param quantity The values to read, as the tool names them. MaxQuant: "LFQ intensity", "Intensity" or "iBAQ".
#'   FragPipe: "MaxLFQ Intensity", "Intensity" or "Spectral Count". Spectronaut: "PG.Quantity" or another column of the
#'   report. Proteome Discoverer: "Abundance", "Abundances (Normalized)" or "Abundances (Scaled)". MZmine: "area" or
#'   "height". Progenesis: "Normalised abundance" or "Raw abundance". Skyline: any column; the default is the first of
#'   Area, Intensity, Total Area and Normalized Area.
#' @return A `SummarizedExperiment` with the values in an assay named `raw`.
#' @examples
#' example <- function(name) system.file("extdata", name, package = "deepbatch")
#' se <- readFragPipe(example("fragpipe.tsv"))
#' SummarizedExperiment::assay(se)
#' SummarizedExperiment::colData(readSkyline(example("skyline.csv")))
#' readMzmine(example("mzmine.csv"), quantity = "height")
#'
#' f <- tempfile(fileext = ".csv")
#' writeLines(c("id,a,b", "g1,1,2", "g2,3,4"), f)
#' readOmicsTable(f)
#' @name readers
NULL

#' @rdname readers
#' @export
readOmicsTable <- function(path, metadata = NULL, samples = c("columns", "rows"), idColumn = 1L, sheet = 1L) {
    samples <- match.arg(samples)
    d <- .load(path, sheet = sheet)
    # write.csv() leaves the name of the first column empty.
    blank <- which(is.na(names(d)) | !nzchar(names(d)))
    names(d)[blank] <- paste0("column", blank)
    if (is.numeric(idColumn)) idColumn <- names(d)[idColumn]
    .checkColumns(d, idColumn)
    id <- d[[idColumn]]
    d <- d[-match(idColumn, names(d))]
    m <- .numeric(d, if (samples == "columns") .dedupe(id) else .asText(id))
    if (samples == "rows") {
        m <- t(m)
        if (anyDuplicated(colnames(m))) stop("Sample names must be unique.")
        rownames(m) <- .dedupe(rownames(m))
    }
    se <- .se(m)
    if (is.null(metadata)) se else .addMeta(se, .readMetadata(metadata))
}

# A sample table with names from its first column. QIIME 2 may add a row with the column types.
.readMetadata <- function(path) {
    d <- .load(path)
    types <- startsWith(.asText(d[[1L]]), "#q2:")
    if (any(types)) d <- .typedColumns(d[!types, , drop = FALSE])
    if (anyDuplicated(d[[1L]])) stop("Sample names in the metadata must be unique.")
    data.frame(d[-1L], row.names = .asText(d[[1L]]), check.names = FALSE)
}

#' @rdname readers
#' @export
readMaxQuant <- function(path, quantity = "LFQ intensity") .wideTable(.load(path), "maxquant", quantity)

#' @rdname readers
#' @export
readDiann <- function(path) .wideTable(.load(path), "diann")

#' @rdname readers
#' @export
readFragPipe <- function(path, quantity = "MaxLFQ Intensity") .wideTable(.load(path), "fragpipe", quantity)

#' @rdname readers
#' @export
readSpectronaut <- function(path, quantity = "PG.Quantity") .wideTable(.load(path), "spectronaut", quantity)

#' @rdname readers
#' @export
readProteomeDiscoverer <- function(path, quantity = "Abundance", sheet = 1L) {
    se <- .wideTable(.load(path, sheet = sheet), "proteome_discoverer", quantity)
    colnames(se) <- sub("^(F[0-9]+)[: ]+", "\\1_", colnames(se))
    se
}

#' @rdname readers
#' @export
readSkyline <- function(path, quantity = NULL) {
    d <- .load(path)
    find <- function(what, options) {
        at <- match(.nameKey(options), .nameKey(names(d)))
        if (all(is.na(at)) && nzchar(what))
            stop("No ", what, " column found. Columns looked for: ", toString(options), ".")
        stats::na.omit(names(d)[at])[1L]
    }
    run <- find("run", c("Replicate Name", "Replicate", "Run", "File Name"))
    value <- find("value", if (is.null(quantity)) c("Area", "Intensity", "Total Area", "Normalized Area") else quantity)
    molecule <- find("peptide or molecule", c("Peptide Modified Sequence",
        "Peptide Modified Sequence Monoisotopic Masses", "Modified Sequence", "Peptide Sequence", "Peptide",
        "Molecule Name", "Molecule"))
    protein <- find("", c("Protein Name", "Protein", "Molecule List Name", "Molecule List"))
    charge <- find("", c("Precursor Charge", "Precursor Adduct"))
    label <- find("", c("Isotope Label Type", "Isotope Label"))
    if (!is.na(protein)) d <- d[!grepl("^decoys?$", d[[protein]], ignore.case = TRUE), , drop = FALSE]
    labels <- if (!is.na(label)) length(unique(stats::na.omit(d[[label]]))) else 0L
    ids <- stats::na.omit(c(molecule, charge, if (labels > 1L) label))
    feature <- do.call(paste, c(lapply(d[ids], .asText), sep = "_"))
    sample <- .asText(d[[run]])
    if (!.nameKey(value) %in% c("area", "intensity")) { # One value per precursor, repeated for each transition.
        keep <- !duplicated(data.frame(feature, sample, d[[value]]))
        d <- d[keep, , drop = FALSE]
        feature <- feature[keep]
        sample <- sample[keep]
    }
    v <- .numeric(d[value], NULL)[, 1L]
    f <- factor(feature, unique(feature))
    s <- factor(sample, unique(sample))
    cell <- (as.integer(s) - 1L) * nlevels(f) + as.integer(f)
    total <- rowsum(v[!is.na(v)], cell[!is.na(v)])
    m <- matrix(NA_real_, nlevels(f), nlevels(s), dimnames = list(levels(f), .runNames(levels(s))))
    m[as.integer(rownames(total))] <- total
    m[!is.na(m) & m <= 0] <- NA_real_
    if (anyDuplicated(colnames(m))) stop("Sample names must be unique.")
    constant <- function(by, columns) {
        same <- function(v) any(!is.na(v)) && !anyDuplicated(unique(data.frame(by, .asText(v)))$by)
        d[!duplicated(by), columns[vapply(d[columns], same, NA)], drop = FALSE]
    }
    rest <- setdiff(names(d)[!grepl("^(fragment|product)", .nameKey(names(d)))], value)
    cols <- constant(sample, setdiff(rest, c(molecule, protein, charge, label)))
    .se(m, constant(feature, setdiff(rest, names(cols))), cols)
}

#' @rdname readers
#' @export
readMsdial <- function(path) {
    d <- .load(path, header = FALSE)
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

#' @rdname readers
#' @export
readMzmine <- function(path, quantity = "area") .wideTable(.load(path), "mzmine", quantity)

#' @rdname readers
#' @export
readXcms <- function(path, samples = NULL) {
    d <- .load(path)
    mz <- intersect(c("mzmed", "mz"), names(d))[1L]
    rt <- intersect(c("rtmed", "rt"), names(d))[1L]
    isText <- function(v) !anyDuplicated(v) && all(is.na(suppressWarnings(as.numeric(v))))
    name <- which(vapply(utils::head(d, n = c(NA, 3L)), isText, NA))[1L]
    if ((is.na(mz) || is.na(rt)) && (is.na(name) || !all(grepl("^FT[0-9]+$", d[[name]]))))
        stop("This does not look like an XCMS feature table. Columns looked for: mzmed and rtmed, or mz and rt, ",
            "or feature names such as FT001.")
    if (!is.na(name)) names(d)[name] <- "feature"
    # The names that xcms gives: rounded mass and time.
    else d <- cbind(feature = sprintf("M%.0fT%.0f", d[[mz]], d[[rt]]), d)
    if (is.null(samples)) {
        # xcms also writes how many peaks each sample class has: whole numbers up to npeaks.
        isClass <- function(v) is.numeric(v) && !anyNA(v) && all(v == round(v) & v <= d$npeaks)
        classes <- if ("npeaks" %in% names(d)) names(d)[vapply(d, isClass, NA)]
        samples <- .sampleColumns(d, c(.tableLayout("xcms")$known, classes))
    }
    .checkColumns(d, samples)
    .wideTable(d, "xcms", samples = samples)
}

#' @rdname readers
#' @export
readProgenesis <- function(path, quantity = "Normalised abundance") {
    d <- .load(path, header = FALSE)
    top <- which(utils::head(d[[1L]], 6L) == "Compound")[1L]
    if (is.na(top) || top < 3L)
        stop("This does not look like a Progenesis QI compound table; no row starting with 'Compound' was found below ",
            "the rows with the kind of abundance and the condition.")
    row <- function(i) unlist(d[i, ], use.names = FALSE)
    blocks <- row(top - 2L)
    classes <- row(top - 1L)
    names <- row(top)
    starts <- which(!is.na(blocks))
    after <- which(classes %in% "Tags" |
        names %in% c("Accepted Compound ID", "Accepted Description", "Adducts", "Formula"))
    ends <- if (length(starts) > 1L) c(starts[-1L], 2L * max(starts) - starts[length(starts) - 1L])
        else c(after[after > starts], length(names) + 1L)[1L]
    names[is.na(names)] <- ""
    for (k in seq_along(starts)) {
        at <- starts[k]:(ends[k] - 1L)
        class <- c("", classes[at])[cummax(ifelse(is.na(classes[at]), 0L, seq_along(at))) + 1L]
        names[at] <- paste(blocks[starts[k]], class, names[at], sep = "\t")
    }
    names(d) <- names
    .wideTable(.typedColumns(d[-seq_len(top), nzchar(names)]), "progenesis", quantity)
}
