test_that("PLSDA-batch matches the original and keeps the groups", {
    skip_if_not_installed("PLSDAbatch")
    set.seed(3)
    b <- rep(c("a", "b"), each = 20)
    g <- rep(c("x", "y"), 20)
    y <- matrix(rnorm(40 * 30), 40, dimnames = list(paste0("s", 1:40), paste0("f", 1:30)))
    y <- y + outer(b == "b", rnorm(30, sd = 2)) + outer(g == "y", c(rep(2, 5), rep(0, 25)))
    meta <- data.frame(batch = b, group = g)
    got <- t(correctBatch(t(y), meta, "plsda_batch", protected = "group")$corrected)
    want <- PLSDAbatch::PLSDA_batch(y, Y.trt = g, Y.bat = b, ncomp.trt = 1, ncomp.bat = 1)$X.nobatch
    expect_equal(got, want, tolerance = 1e-6, ignore_attr = TRUE)
    expect_lt(mean(abs(colMeans(got[b == "a", ]) - colMeans(got[b == "b", ]))), 0.3)
    expect_gt(mean(colMeans(got[g == "y", 1:5]) - colMeans(got[g == "x", 1:5])), 1)
})

test_that("BEclear changes only the affected methylation values", {
    skip_if_not_installed("BEclear")
    set.seed(4)
    x <- matrix(rbeta(60 * 30, 20, 20), 60, dimnames = list(paste0("cg", 1:60), paste0("s", 1:30)))
    b <- rep(c("a", "b", "c"), each = 10)
    x[1:5, b == "c"] <- x[1:5, b == "c"] + 0.3
    got <- correctBatch(x, data.frame(batch = b), "beclear")$corrected
    expect_equal(got[6:60, ], x[6:60, ])
    # From version 2.29.2 BEclear also reports batch b, which lies below the mean of the others because of c.
    expect_equal(got[, b == "a"], x[, b == "a"])
    expect_lt(mean(got[1:5, b == "c"]), mean(x[1:5, b == "c"]) - 0.1)
    expect_error(correctBatch(x * 10, data.frame(batch = b), "beclear"), "between 0 and 1")
})

test_that("MMUPHin matches the original", {
    skip_if_not_installed("MMUPHin")
    set.seed(5)
    b <- rep(c("a", "b"), each = 25)
    mu <- outer(rgamma(40, 1, 0.02), ifelse(b == "b", 1, 1)) * outer(exp(rnorm(40)), b == "b", function(u, v) ifelse(v, u, 1))
    x <- matrix(rnbinom(length(mu), mu = mu, size = 2), 40, dimnames = list(paste0("t", 1:40), paste0("s", 1:50)))
    x <- x[rowSums(x) > 0, ]
    meta <- data.frame(batch = b, group = rep(c("x", "y"), 25), row.names = colnames(x))
    got <- correctCounts(x, meta, "mmuphin", protected = "group")
    meta$batch <- factor(meta$batch)
    want <- MMUPHin::adjust_batch(x, "batch", "group", meta, list(verbose = FALSE, diagnostic_plot = NULL))$feature_abd_adj
    expect_equal(got, want, ignore_attr = TRUE)
    gap <- function(m) {
        m <- log1p(t(m) / colSums(m) * 1e4)
        mean(abs(colMeans(m[b == "a", ]) - colMeans(m[b == "b", ])))
    }
    expect_lt(gap(got), 0.7 * gap(x))
})

test_that("Signac integration mixes scATAC batches and keeps cell types", {
    skip_if_not_installed("Signac")
    skip_if_not_installed("Seurat")
    set.seed(6)
    type <- rep(1:3, 80)
    b <- rep(c("a", "b"), each = 120)
    p <- matrix(rgamma(3 * 400, 0.3, 1), 400)
    lift <- exp(rnorm(400, sd = 0.8))
    mu <- p[, type] * 0.7 * ifelse(outer(rep(1, 400), b == "b"), lift, 1)
    x <- matrix(rpois(length(mu), mu), 400, dimnames = list(paste0("p", 1:400), paste0("c", 1:240)))
    z <- suppressWarnings(integrateCells(x, data.frame(batch = b), "signac", components = 10))
    expect_identical(rownames(z), colnames(x))
    expect_gt(median(deepbatch:::.lisi(z, factor(b))), 1.5)
    expect_lt(median(deepbatch:::.lisi(z, factor(type))), 1.2)
})
