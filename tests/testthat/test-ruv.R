fx <- function(f) read.csv(test_path("fixtures", f), row.names = 1)
x <- t(as.matrix(fx("ruv_x.csv")))
obs <- fx("ruv_obs.csv")
controls <- rownames(x)[31:120]

test_that("RUV-III matches the Python package", {
    got <- correctBatch(x, obs, "ruv3", replicates = "person", controls = controls)$corrected
    expect_equal(got, t(as.matrix(fx("ruv_ruv3.csv"))), tolerance = 1e-8)
    expect_equal(rowMeans(got), rowMeans(x))
    obs$reference <- obs$person == "p0"
    out <- correctBatch(x, obs, "ruv3", k = 1)
    expect_match(out$warnings, "shared reference samples served|No control features", all = FALSE)
    expect_equal(out$corrected, t(as.matrix(fx("ruv_reference.csv"))), tolerance = 1e-8)
})

test_that("RUVSeq gives the counts of the Python version", {
    skip_if_not_installed("RUVSeq")
    counts <- round(2^x)
    for (r in list(NULL, "person")) expect_equal(correctCounts(counts, obs, "ruvseq", controls = controls, replicates = r, k = 2),
        t(as.matrix(fx(if (is.null(r)) "ruv_counts_g.csv" else "ruv_counts_s.csv"))), ignore_attr = TRUE)
})

test_that("studies that RUV-III cannot use are explained", {
    run <- function(..., meta = obs, replicates = "person") correctBatch(x, meta, "ruv3", replicates = replicates, ...)
    expect_error(run(replicates = NULL), "needs 'replicates'")
    expect_error(run(replicates = "who"), "not found")
    expect_error(run(meta = transform(obs, person = seq_len(40))), "every sample has its own value")
    expect_error(run(meta = transform(obs, person = paste(batch, seq_len(40) %/% 2))), "in different batches")
    expect_error(run(k = 7), "at most 6 factors")
    expect_error(run(k = 0), "whole number")
    expect_error(run(controls = "zz"), "not in the data")
    bad <- transform(obs, group = rep(c("a", "b"), 20), person = sub("^p1$", "p0", person))
    expect_error(run(meta = bad, protected = "group"), "differ in 'group'")
})

test_that("advice names the replicates", {
    advice <- suppressWarnings(suggestMethods(transform(obs, group = rep(c("a", "b"), 20)), "proteomics",
        protected = "group", sample = "person"))
    expect_match(advice$run_with[advice$id == "ruv3"], "replicates = \"person\"")
})
