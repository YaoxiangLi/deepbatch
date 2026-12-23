fx <- function(f, ...) read.csv(test_path("fixtures", f), check.names = FALSE, ...)
x <- t(as.matrix(fx("x.csv", row.names = 1)))
obs <- fx("obs.csv", row.names = 1)
obs$batch <- as.character(obs$batch)
means <- correctBatch(x, obs, method = "center_mean")$corrected
draws <- function(g) expect_no_error(ggplot2::ggplotGrob(g))
built <- function(g, layer = 1L) ggplot2::ggplot_build(g)$data[[layer]]

test_that("distribution, prior and difference plots draw", {
    many <- cbind(obs, many = paste("run number", seq_len(nrow(obs)) %% 14))
    holes <- x
    holes[seq(1, length(x), 7)] <- NA
    for (by in c("batch", "many")) for (cor in list(NULL, means)) {
        draws(plotBatchViolin(x, many, by, corrected = cor))
        for (rows in c("sample", "batch")) draws(plotBatchRidges(x, many, by, rows = rows, corrected = cor))
    }
    draws(plotBatchViolin(holes, obs))
    draws(plotBatchRidges(holes, obs))
    draws(plotCombatPrior(x, obs, protected = "group"))
    draws(plotContrastChange(x, obs, "group", corrected = means))
    draws(plotBatchEmbedding(x, obs, method = "nmds", corrected = means))
    empty <- x
    empty[, 1L] <- NA
    expect_error(plotBatchRidges(empty, obs), "fewer than two measured values")
    expect_error(plotContrastChange(x, obs, "group"), "Supply 'corrected'")
    expect_error(plotCombatPrior(x, obs, target = "none"), "Unknown batch")
})

test_that("the numbers behind these plots match the Python package", {
    want <- fx("plot_nmds.csv")
    d <- list(as.matrix(dist(t(x))), as.matrix(dist(t(2^x), "manhattan")) / outer(colSums(2^x), colSums(2^x), "+"))
    for (i in 1:2) {
        e <- eigen(-0.5 * .center(t(.center(d[[i]]^2))), symmetric = TRUE)
        z <- sweep(e$vectors[, 1:2], 2L, sqrt(e$values[1:2]), "*")
        z <- sweep(z, 2L, sign(z[cbind(max.col(t(abs(z)), "first"), 1:2)]), "*")
        expect_equal(unname(.nmds(d[[i]], z)$x), unname(as.matrix(want[2 * i + 0:1])), tolerance = 1e-6)
    }
    want <- fx("plot_prior.csv")
    second <- unique(obs$batch)[2L]
    est <- .combatEstimates(t(x), factor(obs$batch, unique(obs$batch)), obs["group"], second)
    expect_equal(unname(est$shift), want$shift, tolerance = 1e-8)
    expect_equal(unname(est$spread), want$spread, tolerance = 1e-8)
    dots <- built(plotCombatPrior(x, obs, protected = "group", target = second), 4L)
    expect_equal(sort(dots$x), sort(c(want$expected_shift, want$expected_spread)), tolerance = 1e-6)

    want <- fx("plot_contrast.csv")
    got <- plotContrastChange(x, obs, "group", target = "control", baseline = "case", corrected = means)$data
    got <- got[match(paste(want$set, want$feature), paste(got$set, got$feature)), ]
    expect_equal(got$before, want$before, tolerance = 1e-8)
    expect_equal(got$after, want$after, tolerance = 1e-8)
    expect_identical(tolower(as.character(got$flips)), tolower(want$flips))

    want <- as.matrix(fx("plot_violin.csv"))
    got <- plotBatchViolin(x, obs, corrected = means)$data
    expect_equal(got$half / max(got$half), as.vector(want), tolerance = 5e-3)

    want <- fx("plot_hover.csv", row.names = 1)
    show <- transform(obs[c("batch", "group", "order", "sample")], batch = as.integer(batch), dose = want$dose)
    expect_identical(.hover(show, names(show)), want$text)
})

test_that("NMDS keeps the order of the distances and prints its stress", {
    set.seed(3)
    true <- cbind(rnorm(40, sd = 2), rnorm(40))
    d <- as.matrix(dist(true))^3
    fit <- .nmds(d, cmdscale(d))
    expect_lt(fit$stress, 0.01)
    expect_gt(cor(dist(fit$x), dist(true)), 0.999)
    g <- plotBatchEmbedding(x, obs, method = "nmds")
    expect_match(levels(g$data$set), "stress 0\\.")
})

test_that("figures are saved in the width of the journal and with readable text", {
    skip_if_not(capabilities("cairo"))
    dir <- withr::local_tempdir()
    g <- plotBatchViolin(x, obs, corrected = means)
    for (f in c("a.pdf", "a.svg", "a.png")) {
        saveBatchPlot(g, file.path(dir, f), "nature-double", dpi = 100)
        expect_gt(file.size(file.path(dir, f)), 1000)
    }
    size <- readLines(file.path(dir, "a.svg"), 3L)
    expect_match(paste(size, collapse = " "), "width=\"51[89]")
    expect_error(saveBatchPlot(g, file.path(dir, "a.jpg"), 100), "must end in")
    expect_error(saveBatchPlot(g, file.path(dir, "a.pdf"), "leaflet"), "Unknown size")
    expect_error(saveBatchPlot(1, file.path(dir, "a.pdf"), 100), "takes a ggplot")
})

test_that("the interactive map holds every sample and escapes text", {
    skip_if_not_installed("plotly")
    odd <- cbind(obs, note = "<script>alert(1)</script>")
    f <- withr::local_tempfile(fileext = ".html")
    w <- plotInteractive(x, odd, corrected = means, file = f)
    expect_identical(sum(lengths(lapply(w$x$data, function(t) t$x))), 2L * nrow(obs))
    page <- readLines(f, warn = FALSE)
    expect_false(any(grepl("<script>alert", page, fixed = TRUE)))
    expect_no_error(plotInteractive(x, obs, dimensions = 3))
    expect_error(plotInteractive(x, obs, dimensions = 4), "2 or 3")
    expect_error(plotInteractive(x, obs, hover = "nope"), "nope")
})
