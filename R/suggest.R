# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

.benchmark <- "deepbatch benchmark on simulated, RNA-seq, proteomics and metabolomics data: "
.spreadOf <- "deepbatch benchmark, spread of repeated samples in two metabolomics sets: "
.guidance <- function(paper, doi, on = "")
    paste0("Published guidance", on, ", not our benchmark: ", paper, ", https://doi.org/", doi)
.tran <- .guidance("Tran et al. 2020, Genome Biology", "10.1186/s13059-019-1850-9")
.luecken <- .guidance("Luecken et al. 2022, Nature Methods", "10.1038/s41592-021-01336-8")
.yu <- .guidance("Yu et al. 2023, Genome Biology", "10.1186/s13059-023-03047-z",
    " on RNA, protein and metabolite data")
.wang <- .guidance("Wang and L\u00ea Cao 2023, Briefings in Bioinformatics", "10.1093/bib/bbac622")
# Comparisons in which ComBat did well, for data that our benchmark does not hold.
.combatPapers <- list(
    microarray = .guidance("Chen et al. 2011, PLoS ONE", "10.1371/journal.pone.0017238"),
    methylation = .guidance("Sun et al. 2011, BMC Medical Genomics", "10.1186/1755-8794-4-84"),
    imaging = .guidance("Fortin et al. 2018, NeuroImage", "10.1016/j.neuroimage.2017.11.024"))

# Cells whose batches are joined without looking at the sample table.
.integrated <- c("scrna", "scatac", "spatial")

# One method with its reason and evidence. Without evidence, a method rests on its own paper.
.rule <- function(id, reason, evidence = NA) data.frame(id = id, reason = reason, evidence = evidence)

# Methods for cells, best first.
.cellRules <- function(data, s) {
    three <- "One of three methods recommended after a comparison of 14 methods."
    atlas <- "Did well on complex sets, such as organ atlases, in a comparison of 16 methods."
    two <- "One of two methods that consistently removed scATAC batch effects in a comparison of 16 methods."
    switch(data,
        scrna = rbind(
            .rule("harmony", "Fast, and the first method to try after a comparison of 14 methods.", .tran),
            .rule("seurat", three, .tran),
            .rule("liger", three, .tran),
            .rule("scanorama", atlas, .luecken),
            .rule("scvi", atlas, .luecken),
            .rule("mnn", "Among the best on human immune cells in a comparison of 16 methods.", .luecken)),
        scatac = rbind(.rule("harmony", two, .luecken), .rule("liger", two, .luecken)),
        spatial = .rule("precast", "Uses the position of every spot."),
        cytometry = rbind(
            if (s$references >= 100)
                .rule("cytonorm", "Every batch holds at least 100 cells of the shared control sample."),
            if (s$separable) .rule("cycombine", "Needs no shared control sample.")))
}

# Methods that estimate batch from the study samples themselves.
.modelRules <- function(data, s) {
    if (data == "microbiome") return(rbind(
        .rule("mmuphin", "Allows for the many zeros in microbiome counts."),
        if (!length(s$numeric))
            .rule("plsda_batch", "Sets differences between groups aside before it removes batch."),
        .rule("conqur", "Returns counts that keep their many zeros."),
        .rule("limma", paste("Among the best for balanced designs in a comparison on such data, in which ComBat left",
            "more batch variation than the others."), .wang)))
    new <- if (!data %in% c("rnaseq", "proteomics", "metabolomics")) " Your data type is not part of it."
    rbind(
        if (s$least >= 2) .rule("combat", paste0("Every batch has two or more samples",
            if (length(s$protected)) ", and batch can be separated from the protected covariates", "."),
            .combatPapers[[data]] %||%
                paste0(.benchmark, "the lowest average error of the established methods.", new)),
        .rule("limma", if (s$least >= 2) "A simpler choice when batches differ in level and not in spread." else
            paste("Can use a batch with a single sample, which ComBat cannot, but that sample then adds nothing to",
                "comparisons."),
            paste0(.benchmark, "the second lowest average error of the established methods.", new)),
        if (s$least >= 2) .rule("combat_seq", "Returns whole-number counts, for tools that need them."),
        if (s$controls) rbind(
            .rule("ruvseq", paste0("Control genes are known",
                if (s$repeats) ", and some samples were measured more than once", ".")),
            .rule("ruvg", "Features that should not differ between groups are known.")),
        if (s$least >= 5)
            .rule("beclear", "Changes only genes that differ in a batch, and leaves all other values as measured."),
        if (length(s$curved)) .rule("neuroharmonize",
            paste0("Fits a smooth curve for ", toString(s$curved), ", where ComBat fits a line.")),
        if (s$whole && s$samples >= 8)
            .rule("waveica", "The run order is known, so drift within batches can be removed too.",
                paste0(.spreadOf, "the least of all methods that use the run order.")))
}

# Methods for whole samples, best first.
.bulkRules <- function(data, s) rbind(
    if (s$separable) .modelRules(data, s),
    if (s$standards) rbind(
        if (s$enough) .rule("bmis", "The QC samples show which internal standard suits each feature."),
        if (length(s$protected) && s$separable)
            .rule("ccmn", "Protects the named groups when metabolites interfere with the internal standards."),
        if (s$samples >= s$standards + 3L) .rule("nomis", "Combines all internal standards for each feature."),
        .rule("standard_mean", "The simplest use of the internal standards.")),
    if (s$references >= 1)
        .rule("ratio", if (s$separable) "The same reference was measured in every batch." else
            "Batch and biology overlap completely, so only the shared reference can separate them.",
            if (s$separable && data == "metabolomics")
                paste0(.spreadOf, "less than without correction, but more than after ComBat.") else .yu),
    if (s$bridged)
        .rule("ruv3", "Some samples were measured in more than one batch, and their differences show what to remove."),
    if (s$ordered && s$references >= 8 && s$others >= 3)
        .rule("serrf", "Every batch has eight or more QC samples, enough to learn drift from related features.",
            paste0(.spreadOf, "in the one with enough QC samples, the least of all methods that learn from them.")),
    if (s$runs >= 4)
        .rule("qc_drift", "Every batch has QC samples at four or more places in the run, so drift can be followed.",
            paste0(.spreadOf, "less than without correction, but more than after ComBat.")),
    if (s$ordered && s$least >= 8 && s$design$status == "balanced")
        .rule("probatch", "The run order is known, so drift can be learned from all samples, without QC samples."))

# What the rules look at. Counts are those of the batch that has the fewest.
.facts <- function(meta, batch, protected, reference, order, sample, controls, standards = NULL) {
    b <- .columns(meta, batch, protected)$batch
    ref <- .marked(meta, reference) %||% logical(nrow(meta))
    run <- meta[[order]]
    ordered <- is.numeric(run) && !anyNA(run)
    several <- function(v) length(unique(v[!is.na(v)]))
    numeric <- protected[vapply(meta[protected], is.numeric, logical(1))]
    id <- as.character(meta[[sample]])
    met <- if (length(id)) tapply(b, factor(id, unique(id)), several) == nlevels(b)
    bridged <- length(id) > 0L && any(tapply(b, id, several) > 1L)
    design <- checkDesign(meta, batch, protected)
    list(design = design, separable = design$status != "confounded", samples = nrow(meta), least = min(table(b)),
        bridged = bridged,
        references = min(tapply(ref, b, sum)), others = min(tapply(!ref, b, sum)),
        ordered = ordered, whole = ordered && !anyDuplicated(run),
        runs = if (ordered) min(tapply(ifelse(ref, run, NA), b, several)) else 0,
        protected = protected, numeric = numeric,
        curved = numeric[vapply(meta[numeric], function(v) several(v) > 10, logical(1))],
        standards = length(standards), enough = sum(ref) >= 3L,
        controls = !is.null(controls), repeats = anyDuplicated(id[!is.na(id)]) > 0L,
        everywhere = if (!all(met)) names(met)[met])
}

# What a small change to the sample table would make possible.
.hints <- function(meta, data, s, reference, order) c(
    if (data %in% c("metabolomics", "proteomics") && order %in% names(meta) && !s$ordered)
        paste0("The column '", order, "' is not a complete numeric run order, so methods that need one are left out."),
    if (data == "metabolomics" && s$ordered && !s$whole) paste("The run order holds repeats, so 'waveica' is left out.",
        "If the order restarts in every batch, number the samples through all batches."),
    if (length(s$everywhere) && !reference %in% names(meta)) paste0("Some samples were measured in every batch: ",
        toString(utils::head(s$everywhere, 5L)), ". Mark them in a TRUE/FALSE column named '", reference,
        "' to use them as shared references."))

# What to watch for in this study, besides what the method list says.
.caution <- function(data, m, s) {
    if ("reference" %in% m$needs) return("")
    if (data %in% .integrated) {
        if (!s$separable) " Batch and biology overlap completely here, so real differences can be removed as well."
        else if (length(s$protected)) " The protected covariates are not used, so check that their groups still differ."
        else ""
    } else if (!length(s$protected))
        " No protected covariates were named, so biology that is uneven across batches would be removed as well."
    else if (s$design$status == "partial")
        " Groups are uneven across batches here, so test them on the original data with batch in the model."
    else ""
}

# The call that runs a method. Arguments that keep their default are left out.
.asCall <- function(m, s, meta, batch, columns, sample) {
    cells <- m$id %in% names(.integrations)
    counts <- m$id %in% names(.countCorrections)
    columns <- columns[names(columns) %in% unlist(m$needs) & columns != names(columns)]
    args <- c(if (batch != "batch") list(batch = batch),
        if (length(s$protected) && !cells) list(protected = s$protected),
        columns, if (m$id == "ruv3" || (m$id == "ruvseq" && s$repeats)) list(replicates = sample))
    paste0(if (cells) "integrateCells(" else if (counts) "correctCounts(" else "correctBatch(",
        toString(c(if (counts) "counts" else if (m$id == "beclear") "beta" else "x", if (meta && !cells) "meta",
            paste0("method = \"", m$id, "\""), sprintf("%s = %s", names(args), vapply(args, deparse1, "")),
            if ("controls" %in% m$needs) "controls = controls",
            if ("standards" %in% m$needs) "standards = standards")), ")")
}

#' Suggest corrections that suit a study
#'
#' Looks at what the sample table offers (batches, groups, shared references, run order, repeated samples) and lists
#' corrections that can run now from R, best first. The advice sees the design and not the measurements, so check with
#' [detectBatch()] that there is a batch effect at all.
#'
#' @param x A `SummarizedExperiment`, or a data frame with one row per sample. Single-cell, spatial and cytometry data
#'   need one row per cell.
#' @param dataType A data type named in [listMethods()], such as "rnaseq" or "metabolomics", or "generic" for any other
#'   table.
#' @param batch Name of the batch column.
#' @param protected Names of covariates to keep, such as the biological group.
#' @param reference Name of a logical column marking shared reference or QC samples.
#' @param order Name of the numeric run-order column.
#' @param sample Name of a column that is equal for repeats of one sample.
#' @param controls Names of features that should not differ between groups, if any are known.
#' @param standards Names of the internal standards, if there are any.
#' @return A data frame with one row per method. `reason` and `watch_for` explain the method for this study. `evidence`
#'   names our own benchmark, or says that the advice rests on published work instead. `run_with` is the call to use,
#'   in which `x` stands for the output of [prepareOmics()], `counts` for raw counts, `beta` for methylation beta values
#'   and `meta` for the sample table. `package` is what the method needs installed.
#' @examples
#' se <- syntheticOmics(features = 60)
#' suggestMethods(se, "metabolomics", protected = "group")[c("id", "reason")]
#' @export
suggestMethods <- function(x, dataType, batch = "batch", protected = character(), reference = "reference",
                           order = "order", sample = "sample", controls = NULL, standards = NULL) {
    types <- c(.dataTypes, "generic")
    if (!dataType %in% types) stop("Unknown data type '", dataType, "'. Choose from: ", toString(types), ".")
    se <- methods::is(x, "SummarizedExperiment")
    meta <- as.data.frame(if (se) SummarizedExperiment::colData(x) else x, optional = TRUE)
    named <- c(batch, protected, setdiff(c(reference, order, sample), c("reference", "order", "sample")))
    lacks <- setdiff(named, names(meta))
    if (length(lacks)) stop("Columns not found in the sample data: ", toString(lacks), ".")
    if (dataType %in% .integrated) meta <- meta[unique(c(batch, protected))]
    s <- .facts(meta, batch, protected, reference, order, sample, controls, standards)
    hints <- .hints(meta, dataType, s, reference, order)
    cells <- dataType %in% c(.integrated, "cytometry")
    if (cells) {
        if (s$least <= 30) stop("Methods for cells need one row per cell or spot, with more than 30 in every batch. ",
            "For one row per sample, use 'rnaseq', 'atac' or 'generic'.")
    } else if (s$separable) {
        # Stops with the reason if the linear model behind these methods cannot be fitted.
        cols <- .columns(meta, batch, protected)
        .offsets(matrix(seq_along(cols$batch)), cols$batch, cols$cov)
    } else if (!s$references && !s$bridged && !s$standards) stop(paste(c(.confounded, hints), collapse = " "))
    known <- .methodList()
    rules <- if (cells) .cellRules(dataType, s) else .bulkRules(dataType, s)
    rules <- rules[vapply(known[rules$id], function(m) any(c("any", dataType) %in% m$data), logical(1)), ]
    here <- vapply(known[rules$id], function(m) m$r$status != "absent", logical(1))
    there <- vapply(known[rules$id], function(m) m$python$status != "absent", logical(1))
    if (!any(here)) stop(paste(c(paste("No suitable method for", dataType, "data with this design runs from R."),
        if (any(there)) paste0("The Python package has: ", toString(rules$id[there]), ".") else
            paste0("listMethods(data = \"", dataType, "\") shows what each method needs."), hints), collapse = " "))
    for (h in hints) warning(h, call. = FALSE)
    do.call(rbind, lapply(which(here), function(i) {
        m <- known[[rules$id[i]]]
        data.frame(id = m$id, title = m$title, reason = rules$reason[i],
            watch_for = paste0(m$avoid_when, .caution(dataType, m, s)),
            evidence = if (is.na(rules$evidence[i])) paste0("The method's own paper, not our benchmark: ", m$cite,
                ", https://doi.org/", m$doi) else rules$evidence[i],
            run_with = .asCall(m, s, !se, batch, list(reference = reference, order = order), sample),
            package = m$r$package %||% "")
    }))
}
