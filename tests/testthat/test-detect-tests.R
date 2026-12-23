fx <- function(f, ...) read.csv(test_path("fixtures", f), row.names = 1, check.names = FALSE, ...)
x <- t(as.matrix(fx("shifted_x.csv")))
raw <- t(as.matrix(fx("gaps_x.csv")))
obs <- fx("shifted_obs.csv")

test_that("shares, missing values and unusual samples match the Python package", {
    want <- fx("shifted_pvca.csv")
    expect_equal(batchPVCA(x, obs, protected = "group"), setNames(want$share, rownames(want)), tolerance = 1e-5)
    got <- missingByBatch(raw, obs, protected = "group", permutations = 9)
    expect_equal(as.matrix(got$features), as.matrix(fx("gaps_features.csv")), tolerance = 1e-10)
    got <- outlierSamples(raw, obs, protected = "group")
    want <- fx("gaps_unusual.csv")
    expect_equal(as.matrix(got[1:4]), as.matrix(want[1:4]), tolerance = 1e-10)
    expect_identical(got$reason, ifelse(is.na(want$reason), "", want$reason))
})

test_that("the missing-value test equals mantelhaen.test", {
    got <- missingByBatch(raw, obs, protected = "group", permutations = 9)$features
    for (f in c(1, 5, 30)) {
        want <- mantelhaen.test(factor(is.na(raw[f, ])), factor(obs$batch), factor(obs$group), correct = FALSE)
        expect_equal(c(got$statistic[f], got$p_value[f]), unname(c(want$statistic, want$p.value)))
    }
    expect_error(missingByBatch(x, obs), "no missing values")
    expect_error(missingByBatch(raw, transform(obs, group = batch), protected = "group"), "fully confounded")
})

test_that("ANOSIM, MMD, PVCA and PERMDISP agree with the original packages", {
    skip_if_not_installed("vegan")
    skip_if_not_installed("lme4")
    b <- factor(obs$batch)
    expect_equal(.anosim(t(x), b, 9)[["anosim_r"]], vegan::anosim(dist(t(x)), b, permutations = 9)$statistic)
    d <- dist(t(x))
    expect_equal(.permdisp(t(x), b, 99)[["F"]], anova(vegan::betadisper(d, b))[1, "F value"])
    y <- t(x)[, 1]
    f <- lme4::lmer(y ~ (1 | batch) + (1 | group), obs)
    v <- as.data.frame(lme4::VarCorr(f))$vcov
    expect_equal(.varShares(y, list(.ind(as.integer(b)), .ind(match(obs$group, unique(obs$group))))), v / sum(v),
        tolerance = 1e-3)
})

test_that("unusual samples are found and named", {
    y <- t(as.matrix(fx("shifted_x.csv")))
    out <- outlierSamples(y, obs, protected = "group")
    expect_identical(rownames(out)[out$unusual], "s3")
    expect_match(out["s3", "reason"], "level")
    expect_error(outlierSamples(y[, 9:36], obs[9:36, ]), "at least five")
    skip_on_cran()
    f <- tempfile(fileext = ".html")
    set.seed(1)
    batchReport(y, f, obs, protected = "group", permutations = 99)
    expect_match(paste(readLines(f), collapse = ""), "Unusual within their batch: s3 \\(level")
})

test_that("raw counts are tested with edgeR", {
    skip_if_not_installed("edgeR")
    set.seed(1)
    meta <- data.frame(batch = rep(c("a", "a", "b", "b"), 3), group = rep(c("x", "y"), 6))
    mu <- 60 * exp(outer(seq_len(80) <= 15, meta$batch == "b") * 1.5)
    y <- rbind(matrix(rnbinom(960, mu = mu, size = 10), 80), 0)
    out <- countBatchTests(y, meta, protected = "group")
    expect_gt(mean(out$bh_q[1:15] < 0.05), 0.9)
    expect_lt(mean(out$bh_q[16:80] < 0.05), 0.1)
    expect_true(is.na(out$F[81]))
    expect_error(countBatchTests(y + 0.5, meta), "integer counts")
})

test_that("precision in QC samples matches its definition", {
    y <- rbind(c(10, 12, 14, 5, 25), c(0, 0, 0, 1, 2))
    out <- qcMetrics(y, data.frame(reference = c(TRUE, TRUE, TRUE, FALSE, FALSE)))
    expect_equal(out$qc_rsd_pct, c(200 / 12, NA))
    expect_equal(out$d_ratio_pct, c(200 / sd(c(5, 25)), 0))
    expect_error(qcMetrics(-y, data.frame(reference = c(TRUE, TRUE, TRUE, FALSE, FALSE))), "nonnegative")
})

test_that("variancePartition runs through detectBatch", {
    skip_if_not_installed("variancePartition")
    out <- detectBatch(x[1:8, ], obs, protected = "group", methods = "variancePartition", permutations = 9)
    expect_identical(out$table$metric, c("batch", "group", "Residuals"))
    expect_equal(unname(rowSums(out$features$variancePartition)), rep(1, 8))
})

test_that("the PVCA plot shows both data sets", {
    p <- plotPVCA(x, obs, protected = "group", corrected = correctBatch(x, obs, protected = "group")$corrected)
    expect_identical(levels(p$data$set), c("Before correction", "After correction"))
    expect_lt(p$data$share[5], 0.05)
})
