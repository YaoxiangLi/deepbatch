skip_if_not_installed("shiny")
skip_if_not_installed("bslib")

file_input <- function(path) data.frame(name = basename(path), size = 1, type = "", datapath = path)
write_study <- function(folder) {
    dir.create(folder)
    set.seed(2)
    se <- syntheticOmics(samples = 12, features = 40)
    x <- 2^(SummarizedExperiment::assay(se) - 8)
    meta <- as.data.frame(SummarizedExperiment::colData(se))
    names(meta)[1:2] <- c("plate", "condition")
    write.csv(x, file.path(folder, "values.csv"))
    write.csv(meta, file.path(folder, "samples.csv"))
    folder
}
choose <- function(session, ...) session$setInputs(source = "example", type = "generic", layout = "columns",
    batch = "batch", protected = "group", reference = "reference", order = "order", method = "auto", seed = 1,
    plot = "pca", by = "batch", size = "183", format = "png", ...)

test_that("the example goes from data to files", {
    shiny::testServer(.appServer, {
        choose(session)
        expect_equal(dim(ready()$x), c(200, 72))
        expect_true(found()$table$value[found()$table$metric %in% "omnibus_p"] < 0.05)
        expect_match(output$verdict$html, "Detected")
        expect_error(output$saveData, "Correct the data in step 3")
        session$setInputs(run = 1)
        expect_identical(result()$method, "combat")
        expect_match(output$done$html, "Corrected with ComBat", fixed = TRUE)
        saved <- as.matrix(read.csv(output$saveData, row.names = 1))
        expect_equal(saved, after(), tolerance = 1e-12)
        expect_gt(file.size(output$savePlot), 5000)
        expect_match(output$cite$html, "Johnson WE")
        session$setInputs(protected = character())
        expect_null(result())
    })
})

test_that("every plot in the menu is drawn", {
    shiny::testServer(.appServer, {
        choose(session, run = 1)
        session$setInputs(run = 2)
        for (p in .appPlots) {
            session$setInputs(plot = p)
            expect_s3_class(chosen(), "ggplot")
        }
    })
})

test_that("the script repeats what the app did", {
    folder <- write_study(tempfile())
    shiny::testServer(.appServer, {
        choose(session)
        session$setInputs(source = "files", type = "proteomics", table = file_input(file.path(folder, "values.csv")),
            samples = file_input(file.path(folder, "samples.csv")))
        expect_error(set(), "Choose the batch column")
        session$setInputs(batch = "plate", protected = "condition", order = "", by = "plate", method = "limma")
        session$setInputs(run = 1)
        expect_null(ready()$meta$order)
        code <- script()
        env <- new.env()
        old <- setwd(folder)
        on.exit(setwd(old))
        code <- code[!grepl("^library|^batchReport|^sessionInfo", code)]
        capture.output(suppressWarnings(eval(parse(text = code), env)))
        expect_equal(env$result$corrected, after())
        expect_true(file.exists("corrected.csv"))
    })
})

test_that("bad files and choices are explained", {
    folder <- write_study(tempfile())
    writeLines(c("sample,plate", "x1,a", "x2,b"), file.path(folder, "other.csv"))
    writeLines(c("id,sample001,sample002", "f1,high,low"), file.path(folder, "text.csv"))
    writeLines(character(), file.path(folder, "empty.csv"))
    at <- function(f) file_input(file.path(folder, f))
    shiny::testServer(.appServer, {
        choose(session)
        session$setInputs(source = "files")
        expect_error(loaded(), "Choose the file with your measurements")
        session$setInputs(table = at("values.csv"))
        expect_error(loaded(), "Choose the sample table")
        for (bad in list(c("values.csv", "other.csv"), c("text.csv", "samples.csv"), c("empty.csv", "samples.csv"))) {
            session$setInputs(table = at(bad[1]), samples = at(bad[2]))
            e <- tryCatch(loaded(), error = identity)
            expect_s3_class(e, "shiny.silent.error")
            expect_gt(nchar(conditionMessage(e)), 15)
            expect_no_match(conditionMessage(e), "/tmp|Rtmp")
            expect_false(session$isClosed())
        }
        # One sample per batch leaves nothing to estimate from.
        session$setInputs(source = "example", batch = "order", protected = character())
        session$setInputs(run = 1)
        expect_null(after())
        expect_gt(nchar(result()$problem), 20)
    })
})
