# The Python package wrote the expected values. Its own tests compare it with ConQuR.
fx <- function(f) read.csv(test_path("fixtures", f), row.names = 1)
d <- fx("microbiome.csv")
meta <- d[c("batch", "group", "age")]
counts <- t(as.matrix(d[paste0("t", 1:10)]))

test_that("ConQuR gives the same counts as the Python package", {
    skip_if_not_installed("quantreg")
    got <- correctCounts(counts, meta, "conqur", protected = c("group", "age"), referenceBatch = "y")
    expect_equal(t(got), as.matrix(fx("counts_conqur.csv")))
    plain <- suppressWarnings(correctCounts(counts, meta, "conqur", referenceBatch = "y"))
    expect_equal(t(plain), as.matrix(fx("counts_conqur_plain.csv")))
})

test_that("ConQuR reports sparse taxa and refuses wrong settings", {
    skip_if_not_installed("quantreg")
    x <- rbind(counts, rare = c(3, rep(0, 60)), never = 0)
    expect_warning(out <- correctCounts(x, meta, "conqur", protected = "group", referenceBatch = "y", quantiles = 9),
        "1 of 12 taxa were left as they were")
    expect_identical(out["rare", ], x["rare", ])
    expect_warning(correctCounts(counts, meta, "conqur"), "Batch 'x' is the reference")
    expect_error(correctCounts(counts, meta, "conqur", referenceBatch = "q"), "There is no batch 'q'")
    expect_error(correctCounts(counts, meta, "conqur", quantiles = 0.5), "whole number")
})

test_that("percentiles match the Python package and PLSDAbatch", {
    share <- sweep(counts, 2, colSums(counts), "/")
    got <- correctBatch(share, meta, "percentile", group = "group", control = "a", spreadZeros = FALSE)$corrected
    expect_equal(t(got), as.matrix(fx("correct_percentile.csv")), tolerance = 1e-10)
    skip_if_not_installed("PLSDAbatch")
    theirs <- PLSDAbatch::percentile_norm(t(share), factor(meta$batch), factor(meta$group), "a")
    # PLSDAbatch 2 ranks a value equal to the highest control of its batch too low, so those values are left out.
    top <- apply(t(share), 2, function(v) v == ave(ifelse(meta$group == "a", v, -Inf), meta$batch, FUN = max))
    expect_lt(mean(top), 0.2)
    expect_equal(t(got)[!top], 100 * as.matrix(theirs)[colnames(share), ][!top], tolerance = 1e-10)
})

test_that("percentile normalisation spreads zeros and names problems", {
    share <- sweep(counts, 2, colSums(counts), "/")
    r <- correctBatch(share, meta, "percentile", group = "group", control = "a")
    tied <- correctBatch(share, meta, "percentile", group = "group", control = "a", spreadZeros = FALSE)$corrected
    expect_equal(r$corrected[share > 0], tied[share > 0])
    expect_gt(length(unique(r$corrected[share == 0])), length(unique(tied[share == 0])))
    expect_match(paste(r$warnings, collapse = " "), "has only [0-9]+ controls")
    expect_error(correctBatch(share, meta, "percentile"), "needs 'group'")
    expect_error(correctBatch(share, meta, "percentile", group = "group", control = "q"), "no level 'q'")
})
