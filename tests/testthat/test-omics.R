fx <- function(f) test_path("fixtures", f)
raw <- function(se) SummarizedExperiment::assay(se, "raw")

test_that("vendor tables are read", {
    m <- readMaxQuant(fx("maxquant.txt"))
    expect_identical(dimnames(raw(m)), list(c("P1", "P3"), c("A1", "B1")))
    expect_true(is.na(raw(m)["P1", "B1"]))
    expect_error(readMaxQuant(fx("maxquant.txt"), "iBAQ"), "columns found")
    d <- raw(readDiann(fx("diann.tsv")))
    expect_identical(colnames(d), c("A1", "B1"))
    expect_equal(d["P3", "B1"], 4000)
    s <- readMsdial(fx("msdial.txt"))
    expect_identical(colnames(s), c("Q1", "S1", "S2"))
    expect_identical(s$reference, c(TRUE, FALSE, FALSE))
    expect_identical(s$batch, c("1", "1", "2"))
})

set.seed(3)
cnt <- matrix(rnbinom(2400, mu = 60, size = 5), 100, dimnames = list(paste0("g", 1:100), paste0("s", 1:24)))
cnt[1:50, 13:24] <- cnt[1:50, 13:24] * 3L
meta <- data.frame(batch = rep(c("A", "B"), each = 12), group = rep(c("x", "y"), 12), row.names = colnames(cnt))

test_that("count wrappers match the original functions", {
    utils::capture.output(want <- sva::ComBat_seq(cnt, meta$batch, covar_mod = model.matrix(~group, meta)[, -1, drop = FALSE]))
    expect_equal(correctCounts(cnt, meta, protected = "group"), want, ignore_attr = TRUE)
    skip_if_not_installed("RUVSeq")
    ctl <- rownames(cnt)[51:100]
    expect_equal(correctCounts(cnt, meta, "ruvseq", controls = ctl), RUVSeq::RUVg(cnt, ctl, k = 1)$normalizedCounts)
    expect_equal(correctCounts(cnt, meta, "ruvseq", controls = ctl, replicates = "group"),
        RUVSeq::RUVs(cnt, ctl, k = 1, RUVSeq::makeGroups(meta$group))$normalizedCounts)
})

set.seed(1)
se <- syntheticOmics(samples = 36, features = 120, drift = 1.5)
rmse <- function(a) {
    truth <- SummarizedExperiment::assay(se, "truth")
    sqrt(mean((a - rowMeans(a) - truth + rowMeans(truth))^2))
}
before <- rmse(SummarizedExperiment::assay(se, 1))

test_that("QC and factor methods move data towards the truth", {
    for (m in c("qc_drift", "qc_spline", "harman", "sva")) {
        pkg <- c(qc_spline = "pmp", harman = "Harman")[m]
        if (!is.na(pkg) && !requireNamespace(pkg, quietly = TRUE)) next
        out <- SummarizedExperiment::assay(correctBatch(se, method = m, protected = "group"), "corrected")
        expect_lt(rmse(out), 0.8 * before, label = m)
    }
    expect_error(correctBatch(se, method = "qc_drift", order = "nope"), "nope")
    expect_error(correctBatch(se[1:20, ], method = "harman", protected = "group"), "as many features")
})

test_that("Harman and pmp wrappers match direct calls", {
    x <- SummarizedExperiment::assay(se, 1)
    got <- function(m) SummarizedExperiment::assay(correctBatch(se, method = m, protected = "group"), "corrected")
    skip_if_not_installed("Harman")
    expect_equal(got("harman"), Harman::reconstructData(Harman::harman(x, se$group, se$batch)))
    skip_if_not_installed("pmp")
    want <- pmp::QCRSC(2^x, se$order, se$batch, ifelse(se$reference, "QC", "Sample"), minQC = 5)
    expect_equal(2^got("qc_spline"), as.matrix(want), ignore_attr = TRUE)
})

test_that("TIGER runs through the wrapper", {
    skip_if_not_installed("TIGERr")
    sub <- se[1:8, ]
    expect_warning(res <- correctBatch(sub, method = "tiger"), "very few QC")
    out <- SummarizedExperiment::assay(res, "corrected")
    expect_true(all(is.finite(out)))
    truth <- SummarizedExperiment::assay(sub, "truth")
    err <- function(a) sqrt(mean((a - rowMeans(a) - truth + rowMeans(truth))^2))
    expect_lt(err(out), err(SummarizedExperiment::assay(sub, 1)))
})

test_that("cells are integrated, or a warning is given", {
    set.seed(5)
    type <- rep(1:3, each = 100)
    b <- rep(0:1, 150)
    z <- matrix(rnorm(2400), 300) + 8 * diag(8)[type, ]
    rownames(z) <- paste0("c", 1:300)
    m <- data.frame(batch = as.character(b), row.names = rownames(z))
    if (requireNamespace("harmony", quietly = TRUE)) {
        near <- integrateCells(z + outer(b, rnorm(8, sd = 0.8)), m)
        expect_gt(median(deepbatch:::.lisi(near, factor(b))), 1.7)
        expect_warning(integrateCells(z + 60 * b, m), "remain separated")
    }
    skip_if_not_installed("batchelor")
    pr <- prepareOmics(t(z + 10 + outer(b, rnorm(8, sd = 0.8))), m, "generic")
    expect_gt(median(deepbatch:::.lisi(integrateCells(pr, method = "mnn", components = 5), factor(b))), 1.5)
    skip_if_not_installed("Seurat")
    s <- suppressWarnings(integrateCells(pr, method = "seurat", components = 5))
    expect_identical(rownames(s), colnames(pr))
    expect_gt(median(deepbatch:::.lisi(s, factor(b))), 1.5)
})
