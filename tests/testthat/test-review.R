# Awkward but ordinary input: other column types, blanks, large numbers, names with spaces.
s <- data.frame(group = rep(c("a", "b"), 20), batch = rep(1:2, each = 20))
s$cells <- 1 + (seq_len(40) * 7) %% 11 / 5

test_that("units of covariates do not matter for a design", {
    for (size in c(1, 3e4, 1e9)) {
        t <- transform(s, cells = cells * size)
        expect_equal(designEfficiency(t, protected = "cells"), designEfficiency(s, protected = "cells"), tolerance = 1e-8)
        expect_equal(designEfficiency(t, group = "cells"), designEfficiency(s, group = "cells"), tolerance = 1e-8)
        expect_equal(groupPower(t, 0.5 / size, 1, group = "cells")$power, groupPower(s, 0.5, 1, group = "cells")$power,
            tolerance = 1e-8)
    }
})

test_that("reference samples are left out however they are marked", {
    q <- data.frame(group = c(rep(c("a", "b"), 10), rep("QC", 6)), batch = rep(1:2, 13))
    for (mark in list(rep(0:1, c(20, 6)), rep(c("0", "1"), c(20, 6)), rep(c(FALSE, TRUE), c(20, 6))))
        expect_equal(groupPower(cbind(q, reference = mark), 1, 1)$power, 0)
    s$reference_batch <- s$batch == 1
    expect_equal(designEfficiency(s)$samples_worth, 40)
})

test_that("samples without a subject are not one person", {
    p <- data.frame(subject = c("p1", "p1", NA, "", NA, "", NA, ""))
    expect_length(unique(planBatches(p, batches = 4, subject = "subject")$batch), 4)
})

set.seed(1)
se <- syntheticOmics(features = 40)
x <- SummarizedExperiment::assay(se)
meta <- as.data.frame(SummarizedExperiment::colData(se))[c("batch", "group")]

test_that("a reference column about something else does not stop anything", {
    m <- cbind(meta, reference = "hg38", order = seq_len(nrow(meta)))
    expect_identical(correctBatch(x, m, protected = "group")$method, "combat")
    file <- tempfile(fileext = ".html")
    batchReport(x, file, m, protected = "group", permutations = 9)
    expect_true(file.exists(file))
    m$reference <- c(TRUE, rep(NA, nrow(m) - 1))
    expect_error(correctBatch(x, m, protected = "group"), "TRUE or FALSE")
})

test_that("names with spaces work for a SummarizedExperiment", {
    y <- SummarizedExperiment::SummarizedExperiment(list(a = x), colData = S4Vectors::DataFrame("my batch" = meta$batch,
        "my group" = meta$group, row.names = colnames(x), check.names = FALSE))
    a <- detectBatch(y, batch = "my batch", protected = "my group", methods = "variance")
    expect_equal(a$table$value, detectBatch(x, meta, protected = "group", methods = "variance")$table$value)
    expect_identical(names(SummarizedExperiment::colData(prepareOmics(y, dataType = "generic"))), c("my batch", "my group"))
    expect_identical(checkDesign(SummarizedExperiment::colData(y), "my batch", "my group")$status,
        checkDesign(meta, protected = "group")$status)
})

test_that("variancePartition sees a clear batch effect", {
    skip_if_not_installed("variancePartition")
    skip_if_not_installed("lme4")
    set.seed(1)
    y <- matrix(rnorm(1440, 8), 60, dimnames = list(paste0("f", 1:60), paste0("s", 1:24)))
    o <- data.frame(batch = rep(c("A", "B"), 12), group = rep(c("x", "y"), each = 12), row.names = colnames(y))
    y[, o$batch == "B"] <- y[, o$batch == "B"] + 1
    v <- detectBatch(y, o, protected = "group", methods = "variancePartition")
    by_hand <- mean(vapply(1:60, function(i) {
        f <- suppressMessages(lme4::lmer(y[i, ] ~ (1 | batch) + (1 | group), o, REML = FALSE))
        k <- as.data.frame(lme4::VarCorr(f))
        k$vcov[k$grp == "batch"] / sum(k$vcov)
    }, 1))
    expect_gt(by_hand, 0.15)
    expect_equal(v$table$value[v$table$metric == "batch"], by_hand, tolerance = 1e-3)
    names(o) <- c("plate", "batch")
    w <- detectBatch(y, o, "plate", "batch", methods = "variancePartition")$table
    expect_identical(w$metric, c("batch_tested", "batch", "Residuals"))
    expect_equal(w$value, v$table$value)
})

test_that("ccmn refuses directions that the standards do not have", {
    y <- x
    y[2, ] <- 2 * y[1, ]
    expect_error(correctBatch(y, meta, "ccmn", protected = "group", standards = rownames(y)[1:2], components = 2),
        "between 1 and 1")
})

test_that("blank replicates are no set", {
    r <- rep("", ncol(x))
    for (k in 1:4) r[c(k, ncol(x) + 1 - k)] <- paste0("s", k)
    fixed <- function(v) correctBatch(x, cbind(meta, r = v), "ruv3", replicates = "r")$corrected
    expect_equal(fixed(r), fixed(ifelse(r == "", NA, r)))
})

test_that("the app keeps results and settings together", {
    skip_if_not_installed("shiny")
    skip_if_not_installed("bslib")
    shiny::testServer(.appServer, {
        session$setInputs(source = "example", type = "generic", batch = "batch", protected = "group", reference = "",
            order = "", seed = 1, method = "limma", run = 0, compare = 0, layout = "columns")
        session$setInputs(run = 1)
        expect_identical(result()$method, "limma")
        before <- choice()
        session$setInputs(seed = 5)
        expect_identical(choice(), before)
        expect_match(script(), "set.seed(1)", fixed = TRUE, all = FALSE)
        expect_no_match(script(), "set.seed(5)", fixed = TRUE)
        expect_match(script(), "raw = raw", fixed = TRUE, all = FALSE)
        # Another source without files leaves nothing of the old result.
        session$setInputs(source = "files")
        expect_null(result())
    })
})

test_that("the spread test warns in small batches", {
    x <- matrix(sin(seq_len(600)^2), 30, dimnames = list(paste0("f", 1:30), paste0("s", 1:20)))
    note <- function(n) detectBatch(x[, seq_len(2 * n)], data.frame(batch = rep(c("a", "b"), each = n)),
        methods = "feature_scale")$table$note[1]
    expect_match(note(6), "fewer than ten")
    expect_identical(note(10), "")
})
