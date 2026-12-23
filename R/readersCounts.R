# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# Files by sample name, from a folder, a vector of files, or a named vector. The sample name is what comes before the
# ending that the tool uses. If that leaves no distinct names, as with Salmon's quant.sf, the folders give the names.
.sampleFiles <- function(source, ending) {
    source <- unlist(source)
    if (!is.null(names(source))) return(source)
    if (length(source) == 1L && dir.exists(source)) source <- sort(method = "radix",
        list.files(source, ending, recursive = TRUE, full.names = TRUE, ignore.case = TRUE))
    if (!length(source)) stop("No files with the expected ending were found.")
    name <- sub(ending, "", basename(source), ignore.case = TRUE)
    if (!all(nzchar(name)) || anyDuplicated(name))
        name <- sub("[._-]quant$", "", basename(dirname(file.path(getwd(), source))))
    if (anyDuplicated(name)) stop("The files give no distinct sample names. Supply a named vector of files.")
    stats::setNames(source, name)
}

# Joins one matrix per sample. Rows that count unassigned reads go to colData.
.sideBySide <- function(tables) {
    base <- rownames(tables[[1L]])
    for (n in names(tables)) if (anyDuplicated(rownames(tables[[n]])) || !setequal(rownames(tables[[n]]), base))
        stop("The files of ", names(tables)[1L], " and ", n, " list different features. Use one annotation for all.")
    m <- do.call(cbind, lapply(unname(tables), function(t) t[base, , drop = FALSE]))
    if (anyDuplicated(colnames(m))) stop("Sample names must be unique.")
    extra <- grepl("^(__|N_(unmapped|multimapping|noFeature|ambiguous)$)", base)
    cols <- as.data.frame(t(m[extra, , drop = FALSE]))
    names(cols) <- sub("^__", "", names(cols))
    .se(m[!extra, , drop = FALSE], NULL, cols)
}

#' Read gene counts from RNA-seq tools
#'
#' `readStar()`, `readHtseq()` and `readSalmon()` join files with one sample each. `readFeatureCounts()` reads the table
#' of featureCounts, with genes or peaks.
#'
#' @param path For `readFeatureCounts()`, the file. For the others, a folder, a vector of files, or a named vector of
#'   files whose names become the sample names. The sample name is otherwise the part of the file name before the ending
#'   that the tool uses, or the name of the folder if the files all have the same name, as with Salmon's `quant.sf`.
#' @param strand Which counts of STAR to use: "unstranded"; "forward" for reads on the strand of the gene, as `yes` in
#'   htseq-count; or "reverse", as for most dUTP and TruSeq stranded libraries.
#' @param tx2gene A data frame or file with transcripts in the first column and genes in the second. Counts are then
#'   added up for each gene.
#' @return A `SummarizedExperiment` with the counts in an assay named `raw`. The numbers of reads that belong to no gene
#'   are in the sample data. Salmon counts are rounded, because count models need whole numbers.
#' @examples
#' example <- function(...) system.file("extdata", ..., package = "deepbatch")
#' readFeatureCounts(example("featurecounts.txt"))
#' readStar(example("star"), strand = "reverse")
#' readHtseq(example("htseq"))
#' readSalmon(example("salmon"), tx2gene = example("salmon", "tx2gene.csv"))
#' @name readCounts
NULL

#' @rdname readCounts
#' @export
readFeatureCounts <- function(path) .wideTable(.load(path), "featurecounts")

#' @rdname readCounts
#' @export
readStar <- function(path, strand = c("unstranded", "forward", "reverse")) {
    strand <- match.arg(strand)
    files <- .sampleFiles(path, "[._-]*ReadsPerGene\\.out\\.tab(\\.gz)?$")
    tables <- lapply(files, function(f) {
        d <- .load(f, header = FALSE)
        if (length(d) != 4L || !"N_unmapped" %in% d[[1L]])
            stop(f, " does not look like STAR gene counts: it needs four columns and a row N_unmapped.")
        .numeric(stats::setNames(d[-1L], c("unstranded", "forward", "reverse")), d[[1L]])
    })
    reads <- Reduce(`+`, lapply(tables, function(m) colSums(m[!startsWith(rownames(m), "N_"), , drop = FALSE])))
    other <- c(forward = "reverse", reverse = "forward")[strand]
    if (!is.na(other) && reads[[strand]] < reads[[other]] / 2)
        warning("Far more reads fit strand = \"", other, "\" than strand = \"", strand, "\". Check the library kit.")
    .sideBySide(Map(function(m, n) matrix(m[, strand], dimnames = list(rownames(m), n)), tables, names(tables)))
}

#' @rdname readCounts
#' @export
readHtseq <- function(path) {
    files <- .sampleFiles(path, "[._-]?(htseq)?[._-]?(counts?)?\\.(txt|tsv|tab|out|counts?)(\\.gz)?$")
    .sideBySide(Map(function(f, name) {
        d <- .load(f, header = FALSE)
        x <- matrix(vapply(d[-1L], function(v) suppressWarnings(as.numeric(v)), numeric(nrow(d))), nrow(d))
        header <- all(is.na(x[1L, ]))
        rows <- seq_len(nrow(d)) > header
        # Columns with gene names and the like are empty in the last rows.
        use <- which(colSums(is.na(x[rows, , drop = FALSE])) == 0L)
        if (!length(use) || !any(rows))
            stop(f, " does not look like htseq-count output: it needs gene names and then counts.")
        label <- if (length(use) == 1L) name
            else if (header) .runNames(unlist(d[1L, use + 1L], use.names = FALSE))
            else paste0(name, "_", seq_along(use))
        matrix(x[rows, use], ncol = length(use), dimnames = list(.asText(d[[1L]][rows]), label))
    }, files, names(files)))
}

#' @rdname readCounts
#' @export
readSalmon <- function(path, tx2gene = NULL) {
    files <- .sampleFiles(path, "[._-]*quant\\.sf(\\.gz)?$")
    se <- .sideBySide(Map(function(f, name) {
        d <- .load(f)
        if (!all(c("Name", "NumReads") %in% names(d)))
            stop(f, " does not look like a Salmon quant.sf. Columns looked for: Name, NumReads.")
        .numeric(stats::setNames(d["NumReads"], name), .asText(d$Name))
    }, files, names(files)))
    m <- SummarizedExperiment::assay(se)
    if (!is.null(tx2gene)) {
        pairs <- if (is.data.frame(tx2gene)) tx2gene else .load(tx2gene, header = FALSE)
        gene <- .genesOf(rownames(m), .asText(pairs[[1L]]), as.character(pairs[[2L]]))
        m <- rowsum(m[!is.na(gene), , drop = FALSE], gene[!is.na(gene)], reorder = FALSE)
    }
    .se(round(m))
}

# The gene of each transcript. Versions, and names after a bar, are ignored if that finds more.
.genesOf <- function(transcripts, known, genes) {
    short <- function(v) sub("(\\.[0-9]+)?(\\|.*)?$", "", v)
    gene <- genes[match(transcripts, known)]
    other <- genes[match(short(transcripts), short(known))]
    if (sum(!is.na(other)) > sum(!is.na(gene))) gene <- other
    lost <- transcripts[is.na(gene)]
    if (length(lost) == length(gene)) stop("No transcript is in tx2gene. The files have names like ", transcripts[1L],
        ", tx2gene like ", known[length(known)], ".")
    if (length(lost)) warning(length(lost), " of ", length(gene), " transcripts are not in tx2gene and were left out, ",
        "for example ", lost[1L], ".")
    gene
}

.tenx <- function(m, cells, info, featureType) {
    if (!is.null(featureType)) {
        kinds <- unique(info$feature_type)
        if (!featureType %in% kinds)
            stop("No '", featureType, "' features. This file has: ", toString(kinds), ".")
        m <- m[info$feature_type == featureType, , drop = FALSE]
        info <- info[info$feature_type == featureType, , drop = FALSE]
    }
    dimnames(m) <- list(.dedupe(info$id), cells)
    .se(m, info)
}

#' Read 10x matrices and merge peaks across runs
#'
#' `read10xH5()` reads the `.h5` file of Cell Ranger (needs rhdf5). `read10xMtx()` reads a folder with `matrix.mtx`,
#' `barcodes.tsv` and `features.tsv`, `genes.tsv` or `peaks.bed`, from Cell Ranger or STARsolo. `mergePeaks()` puts
#' scATAC runs called with different peaks onto one shared set of regions.
#'
#' `mergePeaks()` merges peaks that overlap across runs and adds up their counts. Regions called in only some of the
#' runs are dropped, because their absence elsewhere is not a measured zero. Counting fragments again on the merged
#' regions is better when the fragment files are available.
#'
#' @param path The `.h5` file or the folder.
#' @param featureType The assay to read from files with several, such as "Gene Expression" or "Peaks".
#' @param genome The genome to read from a file with several.
#' @param prefix The start of the file names, for folders with several samples as in many GEO records.
#' @param runs A list of `SummarizedExperiment` objects. Their peaks must have names such as `chr1:100-200`.
#' @param names Names for the runs. They go before the cell names and into the column `batch` of the sample data.
#' @return A `SummarizedExperiment` with a sparse assay named `raw`.
#' @examples
#' if (requireNamespace("Matrix", quietly = TRUE)) {
#'     folder <- system.file("extdata", "tenx_atac", package = "deepbatch")
#'     run <- read10xMtx(folder)
#'     mergePeaks(list(first = run, second = run))
#' }
#' if (requireNamespace("rhdf5", quietly = TRUE))
#'     read10xH5(system.file("extdata", "tenx.h5", package = "deepbatch"), featureType = "Gene Expression")
#' @name read10x
NULL

#' @rdname read10x
#' @export
read10xH5 <- function(path, featureType = NULL, genome = NULL) {
    .need("rhdf5")
    .need("Matrix")
    parts <- rhdf5::h5ls(path)
    read <- function(name) rhdf5::h5read(path, name, bit64conversion = "double")
    if (any(parts$group == "/" & parts$name == "matrix")) {
        g <- read("matrix")
        info <- g$features[intersect(c("id", "name", "feature_type", "genome"), names(g$features))]
        info <- as.data.frame(lapply(info, as.vector))
    } else { # Before Cell Ranger 3: one group for each genome.
        genomes <- sub("^/", "", parts$group[parts$name == "gene_names"])
        if (!length(genomes))
            stop("This does not look like a Cell Ranger file. Groups looked for: matrix or genomes.")
        if (is.null(genome) && length(genomes) == 1L) genome <- genomes
        if (!isTRUE(genome %in% genomes)) stop("Choose the genome to read: ", toString(genomes), ".")
        g <- read(genome)
        info <- data.frame(id = as.vector(g$genes), name = as.vector(g$gene_names), feature_type = "Gene Expression",
            genome = genome)
    }
    m <- Matrix::sparseMatrix(i = as.vector(g$indices), p = as.vector(g$indptr), x = as.numeric(g$data),
        dims = as.integer(g$shape), index1 = FALSE)
    if (!is.null(genome)) {
        keep <- info$genome == genome
        if (!any(keep)) stop("Choose the genome to read: ", toString(unique(info$genome)), ".")
        m <- m[keep, , drop = FALSE]
        info <- info[keep, , drop = FALSE]
    }
    .tenx(m, as.vector(g$barcodes), info, featureType)
}

#' @rdname read10x
#' @export
read10xMtx <- function(path, prefix = "", featureType = NULL) {
    .need("Matrix")
    find <- function(names) {
        f <- file.path(path, paste0(prefix, rep(names, each = 2L), c("", ".gz")))
        f <- f[file.exists(f)]
        if (!length(f)) stop("No ", paste0(prefix, names, collapse = " or "), " (or .gz) in ", path,
            ". If the file names start with a sample name, give it as prefix.")
        f[1L]
    }
    m <- methods::as(Matrix::readMM(gzfile(find("matrix.mtx"))), "CsparseMatrix")
    cells <- .load(find("barcodes.tsv"), header = FALSE)[[1L]]
    file <- find(c("features.tsv", "genes.tsv", "peaks.bed"))
    info <- .load(file, header = FALSE)
    if (grepl("peaks\\.bed", basename(file))) {
        name <- paste0(info[[1L]], ":", info[[2L]], "-", info[[3L]])
        info <- data.frame(id = name, name = name, feature_type = "Peaks")
    } else {
        info <- info[seq_len(min(3L, length(info)))]
        names(info) <- c("id", "name", "feature_type")[seq_along(info)]
        if (is.null(info$feature_type)) info$feature_type <- "Gene Expression"
    }
    if (nrow(m) != nrow(info) || ncol(m) != length(cells))
        stop("The matrix has ", nrow(m), " rows and ", ncol(m), " columns, but the folder lists ", nrow(info),
            " features and ", length(cells), " cells.")
    .tenx(m, cells, info, featureType)
}

#' @rdname read10x
#' @export
mergePeaks <- function(runs, names = base::names(runs)) {
    .need("Matrix")
    names <- as.character(if (is.null(names)) seq_along(runs) else names)
    if (length(runs) < 2L || length(unique(names)) != length(runs))
        stop("Supply at least two runs with distinct names.")
    p <- do.call(rbind, lapply(seq_along(runs), function(i) {
        part <- regmatches(rownames(runs[[i]]), regexec("^(.+)[:_-]([0-9]+)[-_]([0-9]+)$", rownames(runs[[i]])))
        if (any(lengths(part) != 4L)) stop("Peak ids must look like 'chr1:100-200'.")
        part <- do.call(rbind, part)
        data.frame(chrom = part[, 2L], start = as.numeric(part[, 3L]), end = as.numeric(part[, 4L]), run = i,
            row = seq_len(nrow(part)))
    }))
    p <- p[order(p$chrom, p$start, p$end, method = "radix"), ]
    # A region goes on as long as the next peak starts before the furthest end so far.
    reach <- stats::ave(p$end, p$chrom, FUN = function(e) c(-1, cummax(e)[-length(e)]))
    p$region <- cumsum(p$start >= reach)
    keep <- which(tapply(p$run, p$region, function(r) length(unique(r))) == length(runs))
    if (!length(keep)) stop("The runs share no overlapping peaks. Check that they use the same genome build.")
    region <- data.frame(chrom = p$chrom[match(keep, p$region)], start = p$start[match(keep, p$region)],
        end = as.vector(tapply(p$end, p$region, max)[keep]))
    parts <- lapply(seq_along(runs), function(i) {
        mine <- p[p$run == i & p$region %in% keep, ]
        sum <- Matrix::sparseMatrix(i = match(mine$region, keep), j = mine$row, x = 1,
            dims = c(length(keep), nrow(runs[[i]])))
        out <- sum %*% SummarizedExperiment::assay(runs[[i]], 1L)
        cols <- as.data.frame(SummarizedExperiment::colData(runs[[i]]), optional = TRUE)
        cols$batch <- rep(names[i], nrow(cols))
        list(m = out, cols = cols, cells = paste0(names[i], "_", colnames(runs[[i]])))
    })
    m <- do.call(cbind, lapply(parts, `[[`, "m"))
    if (!methods::is(m, "sparseMatrix")) m <- as.matrix(m)
    dimnames(m) <- list(sprintf("%s:%.0f-%.0f", region$chrom, region$start, region$end),
        unlist(lapply(parts, `[[`, "cells")))
    all <- unique(unlist(lapply(parts, function(p) names(p$cols))))
    cols <- do.call(rbind, lapply(parts, function(p) {
        p$cols[setdiff(all, names(p$cols))] <- NA
        p$cols[all]
    }))
    .se(m, region, cols)
}

#' Read a BIOM table
#'
#' Reads microbiome counts from a BIOM file (HDF5, which needs rhdf5, or JSON), or from the text table that
#' `biom convert` makes from a QIIME 2 export. Files ending in `.qza` must be exported first with `qiime tools export`.
#'
#' @param path Path of the file.
#' @param taxonomy Optional `taxonomy.tsv` exported from QIIME 2.
#' @param metadata Optional table of the samples, such as the QIIME 2 metadata file, with sample names in the first
#'   column.
#' @return A `SummarizedExperiment` with the counts in an assay named `raw`. The taxonomy is in the row data as text,
#'   with "; " between the ranks.
#' @examples
#' folder <- system.file("extdata", "qiime2", package = "deepbatch")
#' se <- readBiom(file.path(folder, "feature-table.tsv"), taxonomy = file.path(folder, "taxonomy.tsv"),
#'     metadata = file.path(folder, "metadata.tsv"))
#' SummarizedExperiment::rowData(se)
#' @export
readBiom <- function(path, taxonomy = NULL, metadata = NULL) {
    if (grepl("\\.qz[av]$", path, ignore.case = TRUE))
        stop("Export the QIIME 2 file first: qiime tools export --input-path table.qza --output-path out.")
    d <- if (identical(readBin(path, "raw", 4L), as.raw(c(0x89, 0x48, 0x44, 0x46)))) .biomHdf5(path)
        else if (isTRUE(startsWith(trimws(readLines(path, 1L, warn = FALSE)), "{"))) .biomJson(path)
        else .biomTsv(path)
    if (!is.null(taxonomy)) {
        t <- .load(taxonomy)
        if (!"Taxon" %in% names(t))
            stop("This does not look like a QIIME 2 taxonomy.tsv. Columns looked for: Feature ID, Taxon.")
        t <- t[match(rownames(d$m), .asText(t[[1L]])), ]
        if (all(is.na(t$Taxon))) stop("None of the features are in the taxonomy file.")
        d$rows$taxonomy <- t$Taxon
        d$rows$Confidence <- t$Confidence
    }
    se <- .se(d$m, d$rows, d$cols)
    if (is.null(metadata)) se else .addMeta(se, .readMetadata(metadata))
}

# A list, such as the ranks of a taxonomy, becomes text with "; " between the parts.
.joinedText <- function(v) if (length(v) == 1L && !is.list(v)) v else {
    v <- unlist(v)
    paste(v[!is.na(v) & nzchar(v)], collapse = "; ")
}

.biomHdf5 <- function(path) {
    .need("rhdf5")
    parts <- rhdf5::h5ls(path)
    parts <- paste0(sub("/$", "", parts$group), "/", parts$name)
    if (!all(c("/observation/matrix", "/sample/ids") %in% parts))
        stop("This HDF5 file is not a BIOM table. It has no observation/matrix and sample/ids.")
    describe <- function(group) {
        ids <- as.vector(rhdf5::h5read(path, paste0(group, "/ids")))
        d <- data.frame(row.names = seq_along(ids))
        for (p in parts[dirname(parts) == paste0("/", group, "/metadata")]) {
            v <- rhdf5::h5read(path, p)
            d[[basename(p)]] <- if (length(dim(v)) > 1L) apply(v, 2L, .joinedText) else as.vector(v)
        }
        list(ids = ids, d = d)
    }
    rows <- describe("observation")
    cols <- describe("sample")
    x <- rhdf5::h5read(path, "observation/matrix")
    m <- matrix(0, length(rows$ids), length(cols$ids), dimnames = list(rows$ids, cols$ids))
    m[cbind(rep(seq_along(rows$ids), diff(x$indptr)), x$indices + 1L)] <- x$data
    list(m = m, rows = rows$d, cols = cols$d)
}

.biomJson <- function(path) {
    d <- jsonlite::fromJSON(paste(readLines(path, warn = FALSE), collapse = "\n"), simplifyVector = FALSE)
    if (!all(c("rows", "columns", "data") %in% names(d)))
        stop("This JSON file is not a BIOM table. Entries looked for: rows, columns, data.")
    describe <- function(items) {
        fields <- unique(unlist(lapply(items, function(i) names(i$metadata))))
        value <- function(i, f) if (is.null(i$metadata[[f]])) NA else .joinedText(i$metadata[[f]])
        d <- lapply(stats::setNames(nm = fields), function(f) unlist(lapply(items, value, f)))
        list(ids = vapply(items, function(i) as.character(i$id), ""),
            d = as.data.frame(d, optional = TRUE, row.names = seq_along(items)))
    }
    rows <- describe(d$rows)
    cols <- describe(d$columns)
    m <- matrix(0, length(rows$ids), length(cols$ids), dimnames = list(rows$ids, cols$ids))
    data <- matrix(as.numeric(unlist(d$data)), length(d$data), byrow = TRUE)
    if (identical(d$matrix_type, "dense")) m[] <- data
    else if (length(data)) m[data[, 1:2, drop = FALSE] + 1] <- data[, 3L]
    list(m = m, rows = rows$d, cols = cols$d)
}

.biomTsv <- function(path) {
    d <- .load(path)
    if (!.nameKey(names(d)[1L]) %in% c("otuid", "asvid", "featureid"))
        stop("This does not look like a BIOM table. As text it starts with a column '#OTU ID' or 'Feature ID', not '",
            names(d)[1L], "'. Use readOmicsTable() for other tables.")
    ranks <- .nameKey(names(d)) %in% c("taxonomy", "taxon", "consensuslineage")
    rows <- d[ranks]
    names(rows) <- rep("taxonomy", length(rows))
    list(m = .numeric(d[!ranks][-1L], .dedupe(d[[1L]])), rows = rows, cols = NULL)
}

#' Read FCS files from flow or mass cytometry
#'
#' Reads one or more files into one table with a column for each event (needs flowCore). Channels get the name of the
#' marker where the file has one. Values are on the linear scale, without compensation or transformation: logarithmic
#' amplifiers are undone, gains divided out and times given in seconds.
#'
#' @param path A folder, a vector of files, or a named vector of files. All files must have the same channels.
#' @param events Keep at most this many events of each file, spread evenly over the file.
#' @return A `SummarizedExperiment` with an assay named `raw` and the file of each event in the column `file` of the
#'   sample data.
#' @examples
#' if (requireNamespace("flowCore", quietly = TRUE))
#'     readFcs(system.file("extdata", "fcs", package = "deepbatch"), events = 2)
#' @export
readFcs <- function(path, events = NULL) {
    .need("flowCore")
    files <- .sampleFiles(path, "\\.(fcs|lmd)$")
    parts <- lapply(files, function(f) {
        read <- function(empty) flowCore::read.FCS(f, transformation = FALSE, truncate_max_range = FALSE,
            emptyValue = empty)
        fail <- function(e) stop(f, " cannot be read as an FCS file: ", conditionMessage(e), call. = FALSE)
        ff <- tryCatch(read(TRUE), error = function(e) tryCatch(read(FALSE), error = fail))
        x <- .fcsLinear(flowCore::exprs(ff), flowCore::keyword(ff))
        n <- nrow(x)
        use <- if (is.null(events) || n <= events) seq_len(n)
            else as.integer(((seq_len(events) - 1) * n) %/% events + 1)
        info <- flowCore::parameters(ff)
        list(x = x[use, , drop = FALSE], use = use, channel = .dedupe(.fcsLabels(info$name)),
            marker = .fcsLabels(info$desc))
    })
    first <- parts[[1L]]
    for (n in names(parts)) {
        p <- parts[[n]]
        other <- sort(c(setdiff(p$channel, first$channel), setdiff(first$channel, p$channel)), method = "radix")
        if (length(other)) stop("Read files of one panel at a time. ", n, " and ", names(parts)[1L], " differ in: ",
            toString(utils::head(other, 5L)), ".")
        at <- match(p$channel, first$channel)
        differ <- p$channel[p$marker != first$marker[at]]
        if (length(differ)) warning(n, " has other marker names than ", names(parts)[1L], " for ",
            toString(utils::head(differ, 5L)), ". Those of ", names(parts)[1L], " are used.")
        parts[[n]]$x <- p$x[, order(at), drop = FALSE]
    }
    m <- t(do.call(rbind, lapply(unname(parts), `[[`, "x")))
    dimnames(m) <- list(.dedupe(ifelse(nzchar(first$marker), first$marker, first$channel)),
        unlist(lapply(names(parts), function(n) paste0(n, "_", parts[[n]]$use))))
    .se(m, data.frame(channel = first$channel, marker = first$marker),
        data.frame(file = rep(names(parts), vapply(parts, function(p) nrow(p$x), 1L))))
}

# Channel labels. flowCore writes letters outside ASCII, as in IFN-gamma, as bytes such as <ce><b3>.
.fcsLabels <- function(v) {
    v <- gsub("<([0-9a-f]{2})>", "%\\1", gsub("%", "%25", ifelse(is.na(v), "", v), fixed = TRUE))
    trimws(iconv(vapply(v, utils::URLdecode, "", USE.NAMES = FALSE), "UTF-8", "UTF-8", sub = "?"))
}

# The linear scale as the FCS standard defines it: log amplifiers undone, gains divided out, time in seconds.
.fcsLinear <- function(x, keys) {
    key <- function(name, default) {
        v <- suppressWarnings(as.numeric(strsplit(as.character(c(keys[[name]], "")[1L]), ",")[[1L]]))
        if (length(v) < length(default) || anyNA(v)) default else v
    }
    for (j in seq_len(ncol(x))) {
        log <- key(paste0("$P", j, "E"), c(0, 0))
        gain <- key(paste0("$P", j, "G"), 1)
        if (log[1L] > 0)
            x[, j] <- 10^(log[1L] * x[, j] / key(paste0("$P", j, "R"), 1)) * if (log[2L] > 0) log[2L] else 1
        if (tolower(colnames(x)[j]) == "time") x[, j] <- x[, j] * key("$TIMESTEP", 1)
        else if (gain > 0) x[, j] <- x[, j] / gain
    }
    x
}
