quiet <- function(...) suppressWarnings(suggestMethods(...))
meta <- data.frame(batch = rep(c("A", "B"), each = 12), group = rep(c("x", "y"), 12))
tied <- transform(meta, group = batch)

test_that("every method says who to cite, when it suits and when it does not", {
    t <- listMethods()
    expect_setequal(c(t$r, t$python), c("native", "wrapper", "absent"))
    expect_setequal(t$id, c(listMethods(available = TRUE)$id, listMethods(available = FALSE)$id))
    expect_match(t$use_when, "^Suits [^.]+(\\.\\d[^.]*)?\\.$")
    expect_match(t$avoid_when, "^[A-Z][^.]+\\.$")
    paper <- !t$cite %in% c("deepbatch", "Standard practice")
    expect_identical(nzchar(t$doi), paper)
    papers <- .shipped("references.json")
    expect_setequal(names(papers), t$doi[paper])
    for (i in which(paper)) {
        text <- papers[[t$doi[i]]]$text
        expect_match(t$cite[i], "^.+ \\d{4}, .+$")
        expect_true(startsWith(text, sub("( et al\\.| and .*)? \\d{4}, .*", "", t$cite[i])), info = t$id[i])
        expect_match(text, sub(".* (\\d{4}), .*", "(\\1)", t$cite[i]), fixed = TRUE)
        expect_match(text, sub("^.+? \\d{4}, ", "", t$cite[i], perl = TRUE), fixed = TRUE)
        expect_true(endsWith(text, paste0(". https://doi.org/", t$doi[i])))
    }
})

test_that("references are given once, as text or BibTeX", {
    out <- citeMethods(c("ruvg", "ruvseq", "combat", "shrink", "center_mean", "zscore"))
    expect_length(out, 4L)
    expect_match(out[1:2], "^(Risso D, Ngai J|Johnson WE, Li C, Rabinovic A \\(2007\\)).*https://doi.org/10")
    expect_identical(out[3:4], c("shrink: part of deepbatch itself. Cite the package and its version.",
        "center_mean, zscore: standard practice, without a paper to cite."))
    bib <- citeMethods(listMethods()$id, bibtex = TRUE)
    entry <- bib[!startsWith(bib, "% ")]
    expect_match(entry, "^@(article|incollection)\\{[A-Za-z]+\\d{4}[a-z]?,\n.*  doi = \\{10\\..*\\}$")
    expect_false(anyDuplicated(sub(",.*", "", sub("\n.*", "", entry))) > 0)
    expect_error(citeMethods(c("combat", "combatt")), "Unknown methods: combatt")
})

test_that("advice follows the same rules as in the Python package", {
    known <- .methodList()
    runs <- listMethods("correct", available = TRUE)
    studies <- jsonlite::fromJSON(test_path("fixtures", "advice.json"), simplifyDataFrame = FALSE, simplifyMatrix = FALSE)
    for (a in studies) {
        study <- as.data.frame(a$obs)
        s <- .facts(study, "batch", as.character(a$protected), "reference", "order", "sample", if (a$controls) "f1")
        got <- (if (a$data %in% c(.integrated, "cytometry")) .cellRules else .bulkRules)(a$data, s)
        got <- lapply(seq_len(NROW(got)), function(i) c(got$id[i], got$reason[i],
            if (is.na(got$evidence[i])) "" else got$evidence[i], .caution(a$data, known[[got$id[i]]], s)))
        expect_identical(got, a$rules, info = a$data)
        expect_identical(as.character(.hints(study, a$data, s, "reference", "order")),
            gsub("True/False", "TRUE/FALSE", as.character(a$hints)))
        # What is left out belongs to other data types or runs only from Python.
        fits <- vapply(strsplit(runs$data, ", "), function(v) any(c("any", a$data) %in% v), NA)
        advice <- tryCatch(quiet(study, a$data, protected = as.character(a$protected),
            controls = if (a$controls) "f1"), error = function(e) NULL)
        expect_identical(as.character(advice$id), intersect(vapply(a$rules, `[[`, "", 1L), runs$id[fits]))
    }
})

test_that("advice agrees with auto, and every call runs", {
    set.seed(1)
    se <- syntheticOmics(samples = 36, features = 40)
    x <- SummarizedExperiment::assay(se, 1)
    controls <- rownames(x)[1:5]
    run <- as.data.frame(SummarizedExperiment::colData(se))
    run$order <- rank(100 * match(run$batch, unique(run$batch)) + run$order)
    named <- stats::setNames(run, sub("^batch$", "Run day", names(run)))
    seen <- character()
    for (meta in list(run, transform(run, group = batch), named)) {
        batch <- intersect(c("batch", "Run day"), names(meta))
        advice <- quiet(meta, "metabolomics", batch = batch, protected = "group", controls = controls)
        pick <- suppressWarnings(correctBatch(x, meta, batch = batch, protected = "group"))$method
        expect_identical(advice$id[1], pick)
        expect_match(advice$run_with, "protected = \"group\"", fixed = TRUE)
        for (i in which(advice$package %in% c("", "sva", "limma"))) {
            # Fewer components than usual keep WaveICA quick.
            call <- sub("\"waveica\"", "\"waveica\", components = 4", advice$run_with[i])
            expect_identical(suppressWarnings(eval(parse(text = call)))$method, advice$id[i])
            seen <- c(seen, advice$id[i])
        }
    }
    expect_setequal(seen, c("combat", "limma", "ruvg", "waveica", "ratio", "qc_drift"))
})

test_that("advice stops with the reason when nothing can help", {
    expect_error(quiet(tied, "proteomics", protected = "group"), "No method can separate them. Add bridging samples")
    expect_error(quiet(meta, "scrna"), "more than 30 in every batch")
    expect_error(quiet(meta, "dna"), "Unknown data type 'dna'")
    expect_error(quiet(meta, "rnaseq", protected = "sex"), "not found in the sample data: sex")
    expect_warning(suggestMethods(cbind(meta, order = "a"), "proteomics"), "not a complete numeric run order")
    expect_match(quiet(meta, "rnaseq")$watch_for[1], "No protected covariates were named")
})

test_that("reports cite the methods they used", {
    doi <- stats::setNames(listMethods()$doi, listMethods()$id)
    cite <- stats::setNames(sub(",.*", "", listMethods()$cite), listMethods()$id)
    local_mocked_bindings(.img = function(...) "")
    se <- syntheticOmics(features = 20)
    bad <- se
    bad$group <- bad$batch
    bad$reference <- NULL
    both <- c("pcr", "dispersion", "silhouette", "feature_scale", "limma", "combat", "ratio")
    # Where batch and group overlap completely, most methods cannot run and are not cited. Your own function has
    # no paper.
    for (case in list(list(se, "auto", both), list(se, "qc_drift", c(both, "qc_drift")),
        list(bad, "auto", c("silhouette", "feature_scale")),
        list(bad, function(x, batch, protected) x, c("silhouette", "feature_scale")))) {
        f <- tempfile(fileext = ".html")
        suppressWarnings(batchReport(case[[1]], f, protected = "group", method = case[[2]], permutations = 19))
        text <- paste(readLines(f, encoding = "UTF-8"), collapse = "")
        text <- strsplit(text, "<h2>Methods text</h2>|<h2>References</h2>")[[1]]
        links <- regmatches(text[3], gregexpr("(?<=<a href=\"https://doi.org/)[^\"]+", text[3], perl = TRUE))[[1]]
        expect_identical(sort(links), sort(unique(unname(doi[case[[3]]]))))
        expect_identical(lengths(regmatches(text[3], gregexpr("<li>", text[3]))), length(links))
        for (i in case[[3]]) expect_match(text[2], paste0(cite[i], ")"), fixed = TRUE)
        expect_identical(grepl("Johnson", text[2]), "combat" %in% case[[3]])
    }
    expect_match(text[2], "'custom' (User-supplied function)", fixed = TRUE)
})
