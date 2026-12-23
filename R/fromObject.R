# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

#' Convert objects from other packages
#'
#' Turns an object or an AnnData file into a `SummarizedExperiment` whose first assay is the chosen matrix, because the
#' functions of this package use the first assay. A `SummarizedExperiment`, `SingleCellExperiment` or `DESeqDataSet`
#' works as it is; use `fromObject()` only to choose another of its assays.
#'
#' @param x A `Seurat`, `phyloseq`, `MultiAssayExperiment`, `ExpressionSet`, `DGEList` or `SummarizedExperiment` object,
#'   or the path of an `.h5ad` file.
#' @param assay Name or number of the assay, for objects with several. The default is the active assay of a `Seurat`
#'   object and the first assay of a `SummarizedExperiment`. A `MultiAssayExperiment` with several needs a choice.
#' @param layer The layer of a `Seurat` assay (default "counts") or of an `.h5ad` file (default `X`).
#' @return A `SummarizedExperiment` with the sample and feature tables of `x`. Large sparse matrices stay sparse.
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(list(counts = matrix(1:4, 2), logged = log1p(matrix(1:4, 2))))
#' fromObject(se, assay = "logged")
#' if (requireNamespace("rhdf5", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE))
#'     fromObject(system.file("extdata", "cells.h5ad", package = "deepbatch"))
#' @export
fromObject <- function(x, assay = NULL, layer = NULL) {
    is <- function(class) methods::is(x, class)
    if (is.character(x)) .fromH5ad(x, layer)
    else if (is("Seurat")) .fromSeurat(x, assay, layer)
    else if (is("MultiAssayExperiment")) .fromMulti(x, assay)
    else if (is("phyloseq")) .fromPhyloseq(x)
    else if (is("ExpressionSet")) .se(Biobase::exprs(x), Biobase::fData(x), Biobase::pData(x))
    else if (is("DGEList")) .se(x$counts, x$genes, x$samples)
    else if (is("SummarizedExperiment")) {
        all <- SummarizedExperiment::assays(x)
        first <- .whichPart(if (is.null(assay)) 1L else assay, names(all), "assay")
        SummarizedExperiment::assays(x) <- all[c(first, setdiff(seq_along(all), first))]
        x
    } else stop("fromObject() takes Seurat, phyloseq, MultiAssayExperiment, ExpressionSet, DGEList and ",
        "SummarizedExperiment objects and the path of an .h5ad file, not '", class(x)[1L], "'.")
}

# The position of a part chosen by name or number. Without a choice there must be only one.
.whichPart <- function(which, names, what) {
    at <- if (is.null(which)) seq_along(names) else if (is.character(which)) match(which, names) else which
    if (length(at) != 1L || !at %in% seq_along(names)) stop("Choose ", what, " from: ", toString(names), ".")
    at
}

.fromSeurat <- function(x, assay, layer) {
    .need("SeuratObject")
    all <- SeuratObject::Assays(x)
    data <- x[[all[.whichPart(if (is.null(assay)) SeuratObject::DefaultAssay(x) else assay, all, "assay")]]]
    # Seurat 5 keeps samples in layers such as counts.1 and counts.2 until they are joined.
    if (methods::is(data, "StdAssay")) data <- SeuratObject::JoinLayers(data)
    layers <- SeuratObject::Layers(data)
    layer <- layers[.whichPart(if (is.null(layer)) "counts" else layer, layers, "layer")]
    m <- SeuratObject::LayerData(data, layer = layer)
    .se(m, data[[]][rownames(m), , drop = FALSE], x[[]][colnames(m), , drop = FALSE])
}

.fromMulti <- function(x, assay) {
    all <- MultiAssayExperiment::experiments(x)
    at <- .whichPart(assay, names(all), "assay")
    part <- all[[at]]
    map <- MultiAssayExperiment::sampleMap(x)
    map <- map[map$assay == names(all)[at], ]
    cols <- SummarizedExperiment::colData(x)[map$primary[match(colnames(part), map$colname)], , drop = FALSE]
    rownames(cols) <- colnames(part)
    if (!methods::is(part, "SummarizedExperiment")) return(.se(as.matrix(part), NULL, cols))
    own <- SummarizedExperiment::colData(part)
    cols <- cbind(cols, own[setdiff(names(own), names(cols))])
    .se(SummarizedExperiment::assay(part, 1L), SummarizedExperiment::rowData(part), cols)
}

.fromPhyloseq <- function(x) {
    m <- methods::as(phyloseq::otu_table(x), "matrix")
    if (!phyloseq::taxa_are_rows(x)) m <- t(m)
    ranks <- phyloseq::tax_table(x, errorIfNULL = FALSE)
    meta <- phyloseq::sample_data(x, errorIfNULL = FALSE)
    .se(m, if (!is.null(ranks)) as.data.frame(methods::as(ranks, "matrix")),
        if (!is.null(meta)) data.frame(meta, check.names = FALSE))
}

# Reads the matrix and the two tables of an .h5ad file. HDF5 has the features of a dense matrix in rows for R.
.fromH5ad <- function(path, layer) {
    .need("rhdf5")
    .need("Matrix")
    parts <- rhdf5::h5ls(path, recursive = 2L)
    if (!all(c("obs", "var") %in% parts$name[parts$group == "/" & parts$otype == "H5I_GROUP"]))
        stop("This does not look like an .h5ad file. Groups looked for: obs, var. Files from AnnData before version ",
            "0.7 must be opened and saved again.")
    layers <- parts$name[parts$group == "/layers"]
    if (is.null(layer) && !"X" %in% parts$name[parts$group == "/"])
        stop("This file has no X. Choose layer from: ", toString(layers), ".")
    name <- if (is.null(layer)) "X" else paste0("layers/", layers[.whichPart(layer, layers, "layer")])
    read <- function(name) rhdf5::h5read(path, name, bit64conversion = "double")
    rows <- .h5adTable(read("var"), rhdf5::h5readAttributes(path, "var"))
    cols <- .h5adTable(read("obs"), rhdf5::h5readAttributes(path, "obs"))
    m <- read(name)
    if (is.list(m)) {
        kind <- unlist(rhdf5::h5readAttributes(path, name)[c("encoding-type", "h5sparse_format")])
        # A csr matrix has one run of values for each cell, a csc matrix one for each feature.
        major <- if (startsWith(kind[1L], "csr")) "i" else "j"
        m <- do.call(Matrix::sparseMatrix, c(stats::setNames(list(as.vector(m$indices)), major), list(
            p = as.vector(m$indptr), x = as.numeric(m$data), dims = c(nrow(rows), nrow(cols)), index1 = FALSE)))
    }
    dimnames(m) <- list(rownames(rows), rownames(cols))
    .se(m, rows, cols)
}

.h5adTable <- function(parts, about) {
    column <- function(name) {
        v <- parts[[name]]
        levels <- parts[["__categories"]][[name]]
        if (!is.null(levels)) v <- list(codes = v, categories = levels) # Before AnnData 0.8.
        if (!is.list(v)) v <- list(values = v)
        x <- if (is.null(v$codes)) as.vector(v$values)
            else factor(as.vector(v$codes), seq_along(v$categories) - 1L, as.vector(v$categories))
        if (is.factor(v$values)) x <- as.logical(x) # rhdf5 gives logical values as factors.
        if (!is.null(v$mask)) x[as.logical(as.vector(v$mask))] <- NA
        x
    }
    d <- data.frame(row.names = .dedupe(column(about[["_index"]])))
    for (name in as.character(about[["column-order"]])) d[[name]] <- column(name)
    d
}
