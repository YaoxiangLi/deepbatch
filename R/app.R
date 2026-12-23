# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

# The point-and-click app. The server only calls exported functions, so that the script it writes gives the same result.

.appTypes <- c("Any other table, already on a log scale" = "generic", "RNA-seq counts" = "rnaseq",
    "ATAC-seq counts" = "atac", "Proteomics intensities" = "proteomics", "Metabolomics intensities" = "metabolomics",
    "Methylation beta values" = "methylation", "Microarray (log2)" = "microarray", "Microbiome counts" = "microbiome")

.appPlots <- c("Main patterns (PCA)" = "pca", "What explains the variation" = "variance",
    "Variance components (PVCA)" = "pvca", "Sample distributions" = "rle", "Values of each batch" = "violin",
    "Value distributions" = "density", "Sample correlation" = "correlation", "Sample clustering" = "dendrogram",
    "Most affected features, all samples" = "heatmap", "Most affected features, closer" = "features",
    "Mean and spread" = "spread", "Feature p-values, before correction" = "pvalues",
    "Batches against groups" = "design", "Run order" = "order")

.appPlot <- function(kind, x, meta, set, by, after) {
    few <- set$protected[vapply(set$protected, function(p) length(unique(meta[[p]])) <= 20L, logical(1))]
    switch(kind,
        pca = plotBatchPCA(x, meta, by, after),
        variance = plotBatchVariance(x, meta, set$batch, few, after),
        pvca = plotPVCA(x, meta, set$batch, few, after),
        rle = plotBatchRLE(x, meta, by, after),
        violin = plotBatchViolin(x, meta, by, after),
        density = plotBatchDensity(x, meta, by, after),
        correlation = plotBatchCorrelation(x, meta, by, after),
        dendrogram = plotBatchDendrogram(x, meta, by, after),
        heatmap = plotBatchHeatmap(x, meta, set$batch, few, corrected = after, features = 30L),
        features = plotBatchFeatures(x, meta, NULL, set$batch, protected = set$protected, corrected = after),
        spread = plotMeanVariance(x, meta, by, corrected = after),
        pvalues = plotBatchPvalues(x, meta, set$batch, set$protected),
        design = {
            if (!length(few)) stop("Choose a group to keep in step 1 first.")
            plotConfounding(x, meta, set$batch, few[1L])
        },
        order = {
            if (is.null(set$order)) stop("Choose the run-order column in step 1 first.")
            plotRunOrder(x, meta, NULL, set$batch, set$order, set$reference %||% "reference")
        })
}

# The first column whose name matches, or "".
.guess <- function(meta, pattern, fits = function(v) TRUE) {
    hit <- grepl(pattern, names(meta), ignore.case = TRUE) & vapply(meta, fits, logical(1))
    if (any(hit)) names(meta)[which(hit)[1L]] else ""
}
.isFlag <- function(v) !anyNA(.readFlags(v))

# Methods that need no more than what the user has named, and whose package is installed.
.appMethods <- function(set) {
    have <- c("batch", if (!is.null(set$reference)) "reference", if (!is.null(set$order)) "order",
        if (length(set$protected)) "protected")
    fine <- Filter(function(m) m$id %in% names(.corrections) && all(unlist(m$needs) %in% have) &&
        any(c("any", set$type) %in% unlist(m$data)) &&
        (is.null(m$r$package) || requireNamespace(m$r$package, quietly = TRUE)), .methodList())
    stats::setNames(names(fine), vapply(fine, `[[`, "", "title"))
}

.reading <- function(set) {
    if (set$example) return(c("# The example data of the app", "set.seed(1)", "se <- syntheticOmics()"))
    paste0("se <- readOmicsTable(", deparse1(set$table), ", ", deparse1(set$samples),
        if (set$rows) ", samples = \"rows\"", ")")
}

.appScript <- function(set) {
    extra <- c(sprintf("batch = %s", deparse1(set$batch)),
        if (length(set$protected)) sprintf("protected = %s", deparse1(set$protected)))
    names <- c(if (!is.null(set$reference)) sprintf("reference = %s", deparse1(set$reference)),
        if (!is.null(set$order)) sprintf("order = %s", deparse1(set$order)))
    call <- function(f, ...) paste0(f, "(", paste(c("x", "samples", ...), collapse = ", "), ")")
    c("library(deepbatch)", "", .reading(set),
        sprintf("ready <- prepareOmics(se, dataType = %s, batch = %s)", deparse1(set$type), deparse1(set$batch)),
        if (length(set$ignored)) c("# These columns were not chosen in the app.",
            sprintf("SummarizedExperiment::colData(ready)[%s] <- NULL", deparse1(set$ignored))),
        "x <- SummarizedExperiment::assay(ready)",
        "samples <- as.data.frame(SummarizedExperiment::colData(ready), optional = TRUE)",
        "raw <- SummarizedExperiment::assay(se)",
        if (set$type %in% c("proteomics", "metabolomics")) "raw[raw <= 0] <- NA  # Zeros mean missing.",
        "", "# Is there a batch effect?", sprintf("set.seed(%d)", set$seed),
        paste("print(", call("detectBatch", extra), ")", sep = ""),
        if (!is.null(set$method)) c("", "# Remove it", sprintf("set.seed(%d)", set$seed),
            paste("result <-", call("correctBatch", sprintf("method = %s", deparse1(set$method)), extra, names)),
            "result$warnings", "write.csv(result$corrected, \"corrected.csv\")",
            "", sprintf("set.seed(%d)", set$seed),
            sub("(x, samples", "(ready", fixed = TRUE, call("batchReport", "file = \"report.html\"",
                sprintf("method = %s", deparse1(set$method)), extra, names, "raw = raw"))),
        "", "sessionInfo()")
}

.appUi <- function() {
    # The browser's own menus work with every keyboard and screen reader.
    pick <- function(...) shiny::selectInput(..., selectize = FALSE)
    side <- function(...) bslib::sidebar(..., width = 330)
    wait <- function(id, height = "440px") shiny::plotOutput(id, height = height)
    bslib::page_navbar(id = "step", title = "deepbatch", window_title = "deepbatch", lang = "en",
        fillable = FALSE,
        theme = bslib::bs_theme(version = 5, primary = "#1b64be", "navbar-bg" = "#ffffff",
            base_font = bslib::font_collection("system-ui", "Segoe UI", "Helvetica Neue", "Arial", "sans-serif")),
        header = shiny::tags$style(shiny::HTML(paste("table{font-size:.9rem} .shiny-output-error-validation{color:#8a2b06;",
            "background:#fff3ec;padding:.75rem 1rem;border-radius:.4rem;white-space:normal}",
            "h2{font-size:1.15rem;margin-top:.5rem} pre{white-space:pre-wrap} select.form-control{appearance:auto}"))),
        bslib::nav_panel("1. Data", value = "data", bslib::layout_sidebar(fillable = FALSE,
            sidebar = side(
                shiny::radioButtons("source", "Where is the data?", c("Example data" = "example", "My files" = "files")),
                shiny::conditionalPanel("input.source == 'files'",
                    shiny::fileInput("table", "Measurements (csv, tsv or xlsx)", accept = c(".csv", ".tsv", ".txt",
                        ".xlsx", ".gz")),
                    shiny::radioButtons("layout", "In this table, samples are", c("columns", "rows"), inline = TRUE),
                    shiny::fileInput("samples", "Sample table, with sample names in its first column",
                        accept = c(".csv", ".tsv", ".txt", ".gz", ".xlsx"))),
                pick("type", "Type of data", .appTypes),
                pick("batch", "Batch column", NULL),
                shiny::selectInput("protected", "Biology to keep, such as the group", NULL, multiple = TRUE),
                pick("reference", "Column that marks QC or reference samples", c("None" = "")),
                pick("order", "Run-order column", c("None" = "")),
                shiny::helpText("Everything stays on this computer.")),
            shiny::h2("Your study"), shiny::uiOutput("summary"),
            shiny::h2("Sample table"), shiny::div(tabindex = "0", style = "overflow:auto", shiny::tableOutput("meta")),
            shiny::h2("Preparation"), shiny::uiOutput("steps"))),
        bslib::nav_panel("2. Check", value = "check",
            shiny::h2("Is there a batch effect?"), shiny::uiOutput("verdict"), wait("checkPlot"),
            shiny::h2("All tests"), shiny::div(tabindex = "0", style = "overflow:auto", shiny::tableOutput("tests"))),
        bslib::nav_panel("3. Correct", value = "correct", bslib::layout_sidebar(fillable = FALSE,
            sidebar = side(
                pick("method", "Method", c("Choose for me" = "auto")),
                shiny::numericInput("seed", "Random seed", 1, 1, 1e6, 1),
                shiny::actionButton("run", "Correct the data", class = "btn-primary"),
                shiny::actionButton("compare", "Compare the main methods")),
            shiny::uiOutput("done"), wait("correctPlot"),
            shiny::h2("Methods that suit this study"), shiny::div(tabindex = "0", style = "overflow:auto",
                shiny::tableOutput("advice")),
            shiny::h2("Comparison"), wait("comparePlot", "300px"))),
        bslib::nav_panel("4. Plots", value = "plots", bslib::layout_sidebar(fillable = FALSE,
            sidebar = side(
                pick("plot", "Plot", .appPlots),
                pick("by", "Colour or group by", NULL),
                pick("size", "Size of the saved figure", c("Two columns, 183 mm" = "183",
                    "One and a half, 120 mm" = "120", "One column, 89 mm" = "89", "Slide, 250 mm" = "250")),
                pick("format", "File type", c("pdf", "svg", "png", "tiff")),
                shiny::downloadButton("savePlot", "Save this plot")),
            wait("plotted", "620px"))),
        bslib::nav_panel("5. Results", value = "results",
            shiny::h2("Files"),
            shiny::div(class = "d-flex gap-2 flex-wrap", shiny::downloadButton("saveData", "Corrected data (csv)"),
                shiny::downloadButton("saveReport", "Report (html)"), shiny::downloadButton("saveScript", "R script")),
            shiny::p("Corrected values suit plots, clustering and prediction. For differential testing, use the original ",
                "data and include batch in the model."),
            shiny::h2("Please cite"), shiny::uiOutput("cite"),
            shiny::h2("R script that repeats this analysis"), shiny::verbatimTextOutput("script")))
}

.appServer <- function(input, output, session) {
    # Errors of the package already say what to do, so the user sees them as they are.
    friendly <- function(expr) tryCatch(expr, error = function(e) {
        if (inherits(e, "shiny.silent.error")) stop(e)
        shiny::validate(conditionMessage(e))
    })
    quiet <- function(expr) withCallingHandlers(expr, warning = function(w) invokeRestart("muffleWarning"))
    seeded <- function(expr, with = seed()) withr::with_seed(with, expr)
    seed <- shiny::reactive({
        v <- suppressWarnings(as.integer(input$seed))
        if (length(v) != 1L || is.na(v)) 1L else v
    })
    loaded <- shiny::reactive({
        if (identical(input$source, "example")) return(withr::with_seed(1, syntheticOmics()))
        shiny::validate(shiny::need(input$table, "Choose the file with your measurements."),
            shiny::need(input$samples, "Choose the sample table. It needs a column with the batch of every sample."))
        tryCatch(quiet(readOmicsTable(input$table$datapath, input$samples$datapath, input$layout)), error = function(e) {
            text <- conditionMessage(e)
            # The user knows the file by its own name, not by that of the temporary copy.
            for (f in list(input$table, input$samples)) for (known in c(f$datapath, basename(f$datapath)))
                text <- gsub(known, f$name, text, fixed = TRUE)
            shiny::validate(text)
        })
    })
    # Unpacked here, because an S4 function called on a failed reactive hides the message and ends the session.
    study <- shiny::reactive({
        se <- loaded()
        list(se = se, raw = SummarizedExperiment::assay(se), meta = as.data.frame(SummarizedExperiment::colData(se),
            optional = TRUE))
    })
    shiny::observeEvent(study(), {
        m <- study()$meta
        flags <- names(m)[vapply(m, .isFlag, logical(1))]
        numbers <- names(m)[vapply(m, is.numeric, logical(1))]
        ref <- .guess(m, "^(reference|is_?qc|qc|pool)", .isFlag)
        # Without pooled samples in the model, the group they form is no biology.
        shiny::updateSelectInput(session, "batch", choices = names(m), selected = .guess(m, "batch|plate|run_?id|lane"))
        shiny::updateSelectInput(session, "protected", choices = names(m), selected = setdiff(.guess(m,
            "^(group|condition|treatment|disease|status|phenotype|class)$"), ""))
        shiny::updateSelectInput(session, "reference", choices = c("None" = "", flags), selected = ref)
        shiny::updateSelectInput(session, "order", choices = c("None" = "", numbers), selected = .guess(m,
            "order|injection", is.numeric))
    })
    # The choices of step 1. The seed is kept apart, so that a new seed does not reset the later steps.
    choice <- shiny::reactive({
        m <- names(study()$meta)
        shiny::validate(shiny::need(input$batch %in% m, "Choose the batch column in step 1."))
        some <- function(v) if (!is.null(v) && v %in% m) v
        example <- identical(input$source, "example")
        out <- list(example = example, table = if (!example) input$table$name,
            samples = if (!example) input$samples$name, rows = identical(input$layout, "rows"), type = input$type,
            batch = input$batch, protected = setdiff(intersect(input$protected, m), input$batch),
            reference = some(input$reference), order = some(input$order))
        # Functions look for columns with these names, so a column that was not chosen must go.
        out$ignored <- intersect(setdiff(c("reference", "order"), c(out$batch, out$protected, out$reference, out$order)), m)
        out
    })
    set <- shiny::reactive(c(choice(), list(seed = seed())))
    ready <- shiny::reactive({
        s <- choice()
        study()
        se <- friendly(quiet(prepareOmics(study()$se, dataType = s$type, batch = s$batch)))
        if (length(s$ignored)) SummarizedExperiment::colData(se)[s$ignored] <- NULL
        m <- as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)
        raw <- study()$raw
        if (s$type %in% c("proteomics", "metabolomics")) raw[raw <= 0] <- NA  # Zeros mean missing.
        list(se = se, x = SummarizedExperiment::assay(se), meta = m, steps = S4Vectors::metadata(se)$steps,
            raw = if (anyNA(raw)) raw[, rownames(m), drop = FALSE])
    })
    found <- shiny::reactive({
        s <- set()
        d <- ready()
        shiny::withProgress(message = "Testing for batch effects", friendly(quiet(seeded(detectBatch(d$x, d$meta, s$batch,
            s$protected)))))
    })
    advice <- shiny::reactive({
        s <- set()
        friendly(quiet(suggestMethods(ready()$meta, s$type, s$batch, s$protected, s$reference %||% "reference",
            s$order %||% "order")))
    })
    shiny::observeEvent(choice(), {
        shiny::updateSelectInput(session, "method", choices = c("Choose for me" = "auto", .appMethods(choice())),
            selected = "auto")
        shiny::updateSelectInput(session, "by", choices = names(ready()$meta), selected = choice()$batch)
    })
    # What was corrected, together with the settings at that moment. Any change in step 1 clears it.
    result <- shiny::reactiveVal(NULL)
    scores <- shiny::reactiveVal(NULL)
    # The inputs themselves are watched, because the data may fail to load.
    shiny::observeEvent(list(input$source, input$table, input$samples, input$layout, input$type, input$batch,
        input$protected, input$reference, input$order), {
        result(NULL)
        scores(NULL)
    })
    shiny::observeEvent(input$run, {
        s <- set()
        d <- ready()
        s$method <- input$method
        out <- shiny::withProgress(message = "Correcting", tryCatch(quiet(seeded(correctBatch(d$x, d$meta, s$method,
            s$batch, s$protected, s$reference %||% "reference", s$order %||% "order"))),
            error = function(e) list(problem = conditionMessage(e))))
        out$set <- s
        result(out)
    })
    shiny::observeEvent(input$compare, {
        s <- set()
        d <- ready()
        scores(shiny::withProgress(message = "Comparing methods", tryCatch(quiet(seeded(compareMethods(d$x, d$meta, s$batch,
            s$protected, s$reference %||% "reference"))), error = function(e) conditionMessage(e))))
    })
    after <- shiny::reactive(result()$corrected)
    corrected <- shiny::reactive({
        shiny::validate(shiny::need(after(), "Correct the data in step 3 first."))
        result()
    })

    box <- function(title, value, text) bslib::value_box(title, value, shiny::p(text))
    output$summary <- shiny::renderUI({
        d <- ready()
        s <- set()
        bslib::layout_column_wrap(width = "180px", fill = FALSE,
            box("Samples", ncol(d$x), sprintf("in %d batches", length(unique(d$meta[[s$batch]])))),
            box("Features", nrow(d$x), sprintf("of %d in the file", nrow(study()$raw))),
            box("Missing values", if (is.null(d$raw)) "None" else sprintf("%.1f%%", 100 * mean(is.na(d$raw))),
                "before preparation"))
    })
    output$meta <- shiny::renderTable(utils::head(study()$meta, 8L),
        rownames = TRUE, caption = "The first eight samples")
    output$steps <- shiny::renderUI(shiny::tags$ul(lapply(ready()$steps, shiny::tags$li)))
    output$verdict <- shiny::renderUI({
        d <- ready()
        s <- set()
        t <- found()$table
        value <- function(a, b) c(t$value[t$method == a & t$metric %in% b], NA)[1L]
        p <- value("adaptive", "omnibus_p")
        share <- value("variance", "adjusted_batch_share_remaining")
        notes <- found()$design$messages
        odd <- tryCatch(outlierSamples(d$x, d$meta, s$batch, s$protected), error = function(e) NULL)
        odd <- rownames(odd)[odd$unusual]
        if (length(odd)) notes <- c(notes, paste0("Unusual within their batch: ", toString(odd), ". Check these samples ",
            "before you correct."))
        if (!is.null(d$raw)) {
            gaps <- tryCatch(seeded(missingByBatch(d$raw, d$meta, s$batch, permutations = 199L))$overall[["p_value"]],
                error = function(e) NA)
            if (!is.na(gaps) && gaps < 0.05) notes <- c(notes, "Values are missing more often in some batches.")
        }
        shiny::tagList(bslib::layout_column_wrap(width = "220px", fill = FALSE,
            box("Batch effect", if (is.na(p)) "Not tested" else if (p < 0.05) "Detected" else "Not detected",
                if (is.na(p)) "See the table below" else sprintf("permutation p = %.3g", p)),
            box("Variation due to batch", if (is.na(share)) "n/a" else sprintf("%.1f%%", 100 * max(share, 0)),
                if (length(s$protected)) "after accounting for biology" else "of the total"),
            box("Study design", .capital(found()$design$status), "how batch and biology overlap")),
            shiny::tags$ul(lapply(notes, shiny::tags$li)))
    })
    output$tests <- shiny::renderTable({
        t <- found()$table
        known <- .methodList()
        data.frame(Test = vapply(known[t$method], `[[`, "", "title"), Result = gsub("_", " ", t$metric),
            Value = ifelse(is.na(t$value), "", formatC(t$value, digits = 3, format = "g")), Note = t$note)
    })
    main <- function(after) {
        d <- ready()
        friendly(quiet(plotBatchPCA(d$x, d$meta, set()$batch, after)))
    }
    output$checkPlot <- shiny::renderPlot(main(NULL), res = 96, alt = "Samples on two principal components, by batch")
    output$correctPlot <- shiny::renderPlot({
        shiny::req(after())
        main(after())
    }, res = 96, alt = "Samples on two principal components, by batch, before and after correction")
    output$advice <- shiny::renderTable({
        a <- advice()
        data.frame(Method = a$title, Why = a$reason, "Watch out for" = a$watch_for, check.names = FALSE)
    })
    output$done <- shiny::renderUI({
        r <- result()
        if (is.null(r)) return(shiny::p("Choose a method and press the button. The table below explains the choices."))
        shiny::validate(shiny::need(is.null(r$problem), r$problem))
        shiny::div(role = "status", shiny::h2(paste("Corrected with", .methodList()[[r$method]]$title)),
            shiny::p(r$reason), shiny::tags$ul(lapply(r$warnings, shiny::tags$li)))
    })
    output$comparePlot <- shiny::renderPlot({
        v <- scores()
        shiny::validate(shiny::need(v, "Press the button to score the main methods on samples they have not seen."),
            shiny::need(!is.character(v), if (is.character(v)) v))
        plotMethodComparison(v)
    }, res = 96, alt = "Batch effect left and biology kept, one row per method")
    chosen <- shiny::reactive({
        d <- ready()
        shiny::req(input$by %in% names(d$meta))
        friendly(quiet(.appPlot(input$plot, d$x, d$meta, set(), input$by, after())))
    })
    output$plotted <- shiny::renderPlot(chosen(), res = 96, alt = shiny::reactive(paste0(
        names(.appPlots)[.appPlots == input$plot], if (!is.null(after())) ", before and after correction")))
    output$savePlot <- shiny::downloadHandler(function() paste0(input$plot, ".", input$format), function(file)
        quiet(saveBatchPlot(chosen(), file, as.numeric(input$size))))
    output$saveData <- shiny::downloadHandler("corrected.csv", function(file)
        utils::write.csv(corrected()$corrected, file))
    output$saveReport <- shiny::downloadHandler("report.html", function(file) {
        s <- corrected()$set
        d <- ready()
        shiny::withProgress(message = "Writing the report", quiet(seeded(batchReport(d$se, file, NULL, s$batch,
            s$protected, s$method, s$reference %||% "reference", s$order %||% "order", raw = d$raw), s$seed)))
    })
    script <- shiny::reactive(.appScript(if (is.null(after())) set() else result()$set))
    output$saveScript <- shiny::downloadHandler("analysis.R", function(file) writeLines(script(), file))
    output$script <- shiny::renderText(paste(script(), collapse = "\n"))
    output$cite <- shiny::renderUI({
        t <- found()$table
        ids <- unique(c(t$method[t$status == "ok"], if (!is.null(after())) result()$method))
        shiny::tags$ul(lapply(citeMethods(ids), shiny::tags$li))
    })
}

.capital <- function(v) paste0(toupper(substr(v, 1L, 1L)), substring(v, 2L))

#' Point-and-click app
#'
#' Load a table, check it for batch effects, correct it, look at the plots, and save the corrected data, a report and
#' an R script that repeats the analysis. Everything stays on this computer. The app is made for tables with one column
#' per sample; use [integrateCells()] for single cells.
#'
#' @param maxSize Largest file that can be loaded, in megabytes.
#' @return A Shiny app, which starts when printed.
#' @examples
#' if (interactive()) batchApp()
#' @export
batchApp <- function(maxSize = 2000) {
    .need("shiny")
    .need("bslib")
    .need("withr")
    shiny::shinyApp(.appUi(), .appServer, onStart = function() {
        old <- options(shiny.maxRequestSize = maxSize * 1024^2)
        shiny::onStop(function() options(old))
    })
}
