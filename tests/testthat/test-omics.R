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
    for (m in c("qc_drift", "qc_spline", "sva")) {
        pkg <- c(qc_spline = "pmp")[m]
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
    # Harman takes much longer with more samples, so give it a small, balanced set.
    small <- syntheticOmics(samples = 12, features = 60)
    if (requireNamespace("Harman", quietly = TRUE)) {
        y <- SummarizedExperiment::assay(small, 1)
        expect_equal(SummarizedExperiment::assay(correctBatch(small, method = "harman", protected = "group"), "corrected"),
            Harman::reconstructData(Harman::harman(y, small$group, small$batch)))
    }
    skip_if_not_installed("pmp")
    want <- pmp::QCRSC(2^x, se$order, se$batch, ifelse(se$reference, "QC", "Sample"), minQC = 5)
    r <- tapply(ifelse(se$reference, se$order, NA), se$batch, range, na.rm = TRUE)[as.character(se$batch)]
    inside <- mapply(function(v, w) v >= w[1L] && v <= w[2L], se$order, r)
    # The level is each feature's median curve, so compare the shape of the correction inside the QC range.
    d <- (got("qc_spline") - log2(as.matrix(want)))[, inside]
    expect_equal(d - rowMeans(d), 0 * d, ignore_attr = TRUE)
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
    # The limit of the future package must not stop it, and stays as it was.
    old <- options(future.globals.maxSize = 10)
    on.exit(options(old))
    s <- suppressWarnings(integrateCells(pr, method = "seurat", components = 5))
    expect_identical(getOption("future.globals.maxSize"), 10)
    expect_identical(rownames(s), colnames(pr))
    expect_gt(median(deepbatch:::.lisi(s, factor(b))), 1.5)
    # Few matching cells used to stop with an error from inside Seurat.
    few <- prepareOmics(t(z[1:90, ] + 10), m[1:90, , drop = FALSE], "generic")
    expect_identical(dim(suppressWarnings(integrateCells(few, method = "seurat", components = 5, reduction = "cca"))),
        c(90L, 5L))
})

test_that("SERRF and batchCorr remove run-order drift", {
    old <- BiocParallel::bpparam()
    BiocParallel::register(BiocParallel::SerialParam())
    on.exit(BiocParallel::register(old))
    set.seed(2)
    n <- 160
    m <- data.frame(batch = rep(c("A", "B"), each = n / 2), order = seq_len(n), reference = seq_len(n) %% 5 == 1)
    m$reference[c(n / 2, n)] <- TRUE
    clean <- matrix(rnorm(30 * n, sd = 0.15), 30) + matrix(rnorm(30 * n, sd = 0.3), 30) * rep(!m$reference, each = 30)
    # Three groups of features drift in different ways, which is what batchCorr looks for.
    curves <- rbind(sin(seq_len(n) / 9), cos(seq_len(n) / 14), seq_len(n) %% 80 / 40 - 1)
    drift <- runif(30, 0.8, 1.5) * curves[rep(1:3, each = 10), ] + rep(m$batch == "B", each = 30)
    y <- 20 + clean + drift
    dimnames(y) <- list(paste0("f", 1:30), rownames(m) <- paste0("s", seq_len(n)))
    err <- function(a) sqrt(mean((a - rowMeans(a) - clean + rowMeans(clean))^2))
    for (k in c(serrf = "ranger", batchcorr = "batchCorr")) {
        if (!requireNamespace(k, quietly = TRUE)) next
        id <- if (k == "ranger") "serrf" else "batchcorr"
        res <- suppressWarnings(correctBatch(y, m, method = id)$corrected)
        expect_identical(dimnames(res), dimnames(y))
        expect_lt(err(res), 0.6 * err(y), label = id)
    }
})

test_that("QC-RFSC, WaveICA and proBatch follow drift; proBatch equals a direct call", {
    set.seed(3)
    n <- 160
    m <- data.frame(batch = rep(c("A", "B"), each = n / 2), order = seq_len(n), reference = seq_len(n) %% 5 == 1)
    m$reference[n] <- TRUE
    rownames(m) <- paste0("s", seq_len(n))
    clean <- matrix(rnorm(40 * n, sd = 0.2), 40, dimnames = list(paste0("f", 1:40), rownames(m)))
    y <- clean + 20 + outer(runif(40, 0.8, 1.5), sin(seq_len(n) / 14) + 1.5 * (m$batch == "B"))
    err <- function(a) sqrt(mean((a - rowMeans(a) - clean + rowMeans(clean))^2))
    for (k in c("waveica", "qc_rfsc", "probatch")) {
        pkg <- c(qc_rfsc = "ranger", probatch = "proBatch")[k]
        if (!is.na(pkg) && !requireNamespace(pkg, quietly = TRUE)) next
        expect_lt(err(correctBatch(y, m, method = k)$corrected), 0.6 * err(y), label = k)
    }
    expect_error(correctBatch(y, m[c("batch", "reference")], method = "waveica"), "run-order")
    skip_if_not_installed("proBatch")
    a <- data.frame(FullRunName = rownames(m), MS_batch = m$batch, order = m$order)
    want <- suppressMessages(proBatch::correct_batch_effects(y, a, format = "wide",
        continuous_func = "loess_regression", discrete_func = "MedianCentering", no_fit_imputed = FALSE))
    expect_equal(correctBatch(y, m, method = "probatch")$corrected, as.matrix(want)[rownames(y), colnames(y)],
        ignore_attr = TRUE)
})
