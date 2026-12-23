fx <- function(f) read.csv(test_path("fixtures", f), row.names = 1)
x <- t(as.matrix(fx("standards_x.csv")))
obs <- fx("standards_obs.csv")
obs$reference <- obs$reference == "True"
standards <- paste0("IS", 0:5)

test_that("methods with internal standards match the Python package", {
    for (m in c("standard_mean", "nomis", "ccmn", "bmis")) {
        out <- correctBatch(x, obs, m, protected = "group", standards = standards)
        expect_equal(out$corrected, t(as.matrix(fx(paste0("standards_", m, ".csv")))), tolerance = 1e-8, info = m)
        expect_identical(out$corrected[standards, ], x[standards, ])
        expect_match(out$warnings, "Batch labels were not used", all = FALSE)
        expect_error(correctBatch(x, obs, m, protected = "group"), "needs 'standards'")
    }
})

test_that("B-MIS matches as worked out by hand", {
    y <- rbind(A = c(1, 2, 4, 1, 2), B = c(4, 4, 4, 8, 4), like = c(10, 20, 40, 30, 10), steady = c(7, 7, 7, 9, 7.5))
    meta <- data.frame(batch = c("a", "a", "b", "b", "b"), reference = rep(c(TRUE, FALSE), c(3, 2)))
    out <- 2^correctBatch(log2(y), meta, "bmis", standards = c("A", "B"))$corrected
    expect_equal(unname(out["like", ]), y["like", ] / y["A", ] * 2)
    expect_equal(unname(out["steady", ]), y["steady", ])
    expect_match(correctBatch(log2(y), meta, "bmis", standards = "B", minGain = 0)$warnings, "0 of 3", all = FALSE)
})

test_that("studies that these methods cannot use are explained", {
    run <- function(m, ..., y = x, meta = obs, std = standards, protected = "group")
        correctBatch(y, meta, m, protected = protected, standards = std, ...)
    expect_error(run("nomis", std = "zz"), "not in the data")
    expect_error(run("nomis", std = rownames(x)), "All features")
    expect_error(run("nomis", y = x[, 1:8], meta = transform(obs[1:8, ], batch = rep(c("a", "b"), 4))), "three more samples")
    expect_error(run("ccmn", std = "IS0"), "at least 2")
    expect_error(run("ccmn", protected = character()), "needs protected covariates")
    expect_error(run("ccmn", components = 9), "between 1 and 6")
    flat <- x
    flat["IS1", ] <- 5
    expect_error(run("ccmn", y = flat), "same value in all samples")
    expect_error(run("bmis", meta = transform(obs, reference = FALSE)), "three pooled QC samples")
})

test_that("advice lists them when standards are known", {
    ids <- function(...) suppressWarnings(suggestMethods(obs, "metabolomics", protected = "group", ...))$id
    new <- c("standard_mean", "nomis", "ccmn", "bmis")
    expect_setequal(setdiff(ids(standards = standards), ids()), new)
})
