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

test_that("auto leaves data alone when there is no batch effect worth removing", {
    set.seed(4)
    pick <- replicate(20, S4Vectors::metadata(correctBatch(syntheticOmics(samples = 12, features = 100, shift = 0,
        drift = 0), protected = "group"))$deepbatch$method)
    expect_gte(mean(pick == "none"), 0.9)
})
