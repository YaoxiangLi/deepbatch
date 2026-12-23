# Counts of three cell types in two batches that differ by a factor for every gene.
set.seed(3)
b <- rep(c("donor 1", "donor 2"), c(240, 220))
type <- sample(3, 460, TRUE)
mu <- rgamma(120, 2) * exp(matrix(rnorm(360, 0, 0.9), 120))[, type] * exp(matrix(rnorm(240, 0, 0.4), 120))[, factor(b)]
x <- matrix(rpois(length(mu), mu), 120, dimnames = list(paste0("g", 1:120), paste0("c", 1:460)))
meta <- data.frame(batch = b, row.names = colnames(x))
has <- requireNamespace("rliger", quietly = TRUE)

test_that("liger equals rliger whatever the order of the cells, and leaves the random numbers alone", {
    skip_if_not(has, "rliger")
    mixed <- sample(460)
    for (align in c("quantileNorm", "centroidAlign")) {
        set.seed(1)
        state <- .Random.seed
        got <- integrateCells(x[, mixed], meta[mixed, , drop = FALSE], "liger", components = 8, lambda = 3, align = align)
        expect_identical(.Random.seed, state)
        parts <- lapply(split(mixed, factor(b[mixed], unique(b[mixed]))), function(i) x[, i])
        want <- suppressMessages({
            l <- rliger::createLiger(lapply(parts, methods::as, "CsparseMatrix"), verbose = FALSE)
            l <- rliger::scaleNotCenter(rliger::selectGenes(rliger::normalize(l, verbose = FALSE), verbose = FALSE),
                verbose = FALSE)
            l <- rliger::runIntegration(l, k = 8, lambda = 3, seed = 1, verbose = FALSE)
            rliger::getMatrix(rliger::alignFactors(l, method = align), "H.norm")
        })
        expect_equal(unname(got[unlist(lapply(parts, colnames)), ]), unname(want), tolerance = 1e-12)
    }
})

test_that("liger mixes batches, keeps types, and names small batches", {
    skip_if_not(has, "rliger")
    z <- integrateCells(x, meta, "liger", components = 10)
    expect_gt(median(deepbatch:::.lisi(z, factor(b))), 1.6)
    expect_lt(median(deepbatch:::.lisi(z, factor(type))), 1.1)
    few <- 1:300
    expect_warning(integrateCells(x[, few], meta[few, , drop = FALSE], "liger", components = 5),
        "Fewer than 200 cells in batch 'donor 2'")
})

test_that("liger refuses what cannot work", {
    skip_if_not(has, "rliger")
    expect_error(integrateCells(x + 0.5, meta, "liger"), "raw counts")
    few <- 1:250
    expect_error(integrateCells(x[, few], meta[few, , drop = FALSE], "liger"), "at least 20 cells")
    empty <- x
    empty[, 3] <- 0
    expect_error(integrateCells(empty, meta, "liger"), "no counts")
})
