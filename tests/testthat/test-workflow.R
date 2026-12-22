set.seed(1)
se <- syntheticOmics(features = 80)

test_that("synthetic data are detected and corrected towards the truth", {
    expect_true(detectBatch(se, protected = "group", permutations = 99)$detected)
    truth <- SummarizedExperiment::assay(se, "truth")
    rmse <- function(a) sqrt(mean((a - rowMeans(a) - truth + rowMeans(truth))^2))
    before <- rmse(SummarizedExperiment::assay(se, 1))
    for (m in c("auto", "shrink", "combat", "ratio"))
        expect_lt(rmse(SummarizedExperiment::assay(correctBatch(se, method = m, protected = "group"), "corrected")),
            0.7 * before)
})

test_that("confounded designs are refused without references", {
    bad <- se
    bad$group <- bad$batch
    expect_identical(S4Vectors::metadata(correctBatch(bad, protected = "group"))$deepbatch$method, "ratio")
    bad$reference <- NULL
    expect_error(correctBatch(bad, protected = "group"), "fully confounded")
    expect_error(correctBatch(bad, method = "limma", protected = "group"), "not estimable")
    expect_error(correctBatch(bad, method = "center_mean", protected = "group"), "remove the biology")
})

test_that("the registry agrees with what runs", {
    t <- listMethods(available = TRUE)
    expect_setequal(t$id[t$task == "correct"], c(names(deepbatch:::.correctMethods),
        deepbatch:::.countMethods, deepbatch:::.integrateMethods))
    expect_setequal(t$id[t$task == "detect"], deepbatch:::.detectAll)
})

test_that("inputs are validated", {
    y <- SummarizedExperiment::assay(se, 1)
    m <- as.data.frame(SummarizedExperiment::colData(se))
    y[1] <- NA
    expect_error(detectBatch(y, m), "missing")
    expect_error(detectBatch(se, batch = "nope"), "not found")
    expect_error(correctBatch(se, method = "nope"), "Unknown method")
})

test_that("sample order in the metadata does not matter", {
    y <- SummarizedExperiment::assay(se, 1)
    m <- as.data.frame(SummarizedExperiment::colData(se))
    expect_equal(correctBatch(y, m, protected = "group")$corrected,
        correctBatch(y, m[rev(seq_len(nrow(m))), ], protected = "group")$corrected)
})

test_that("reports are self-contained and escaped", {
    f <- tempfile(fileext = ".html")
    S4Vectors::metadata(se)$steps <- "log2 <scale>"
    batchReport(se, f, protected = "group", permutations = 19, title = "<script>x</script>")
    txt <- paste(readLines(f), collapse = "")
    expect_false(grepl("<script|skipped|src=\"http", txt))
    expect_match(txt, "Methods text")
    expect_match(txt, "log2 &lt;scale&gt;", fixed = TRUE)
})

test_that("auto uses ComBat and warns when there is no batch effect worth removing", {
    set.seed(4)
    run <- function(shift) S4Vectors::metadata(correctBatch(syntheticOmics(samples = 12, features = 100,
        shift = shift, drift = 0), protected = "group"))$deepbatch
    weak <- function(r) any(grepl("may add more noise", r$warnings))
    null <- replicate(20, run(0), simplify = FALSE)
    expect_setequal(vapply(null, `[[`, "", "method"), "combat")
    expect_gte(mean(vapply(null, weak, NA)), 0.9)
    expect_false(weak(run(1)))
})

test_that("auto falls back to limma when ComBat cannot run", {
    one <- se[, se$batch != se$batch[1] | seq_len(ncol(se)) == 1]
    r <- S4Vectors::metadata(correctBatch(one, protected = "group"))$deepbatch
    expect_identical(r$method, "limma")
    expect_match(r$reason, "two samples")
    expect_identical(S4Vectors::metadata(correctBatch(se[1, ], protected = "group"))$deepbatch$method, "limma")
})

test_that("methods say when their result needs care", {
    set.seed(2)
    y <- matrix(rnorm(40 * 150), 150) + outer(rnorm(150, sd = 2), rnorm(40))
    m <- data.frame(batch = rep(c("a", "b"), each = 20), group = rep(c("x", "y"), 20))
    for (k in c("eigenms", "sva")) expect_match(correctBatch(y, m, k, protected = "group")$warnings, "Removed 1",
        all = FALSE)
    expect_match(correctBatch(y, m, "eigenms", protected = "group")$warnings, "too significant", all = FALSE)
    expect_match(S4Vectors::metadata(correctBatch(se, method = "qc_drift"))$deepbatch$warnings, "better than it is",
        all = FALSE)
    expect_null(attr(correctBatch(y, m, "eigenms", protected = "group")$corrected, "note"))
})
