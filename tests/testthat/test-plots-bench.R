bench <- read.csv(test_path("fixtures", "bench.csv"))
low <- c("error", "seconds")
draws <- function(g) expect_no_error(ggplot2::ggplotGrob(g))

test_that("benchmark scores match the Python package", {
    want <- as.matrix(read.csv(test_path("fixtures", "bench_scores.csv"), row.names = 1))
    expect_equal(unname(cbind(rankScores(bench, low), .scaled(.long(bench, low), low)$score)), unname(want), tolerance = 1e-12)
})

test_that("ranks follow the published rule and gaps are left out", {
    d <- data.frame(method = rep(c("a", "b", "c"), 2), criterion = rep(c("error", "kept"), each = 3), value = c(1, 2, 3, 9, NA, 5))
    expect_equal(rankScores(d, "error")[, "all"], c(a = 1, b = 2 / 3, c = (1 / 3 + 1 / 2) / 2))
    wide <- data.frame(method = c("a", "b", "c"), error = 1:3, kept = c(9, NA, 5), rank = 3:1)
    expect_equal(rankScores(wide, "error"), rankScores(d, "error"))
})

test_that("benchmark figures draw", {
    family <- c(none = "None", limma = "Models", ComBat = "Models")
    for (values in c(TRUE, FALSE)) draws(plotScoreboard(bench, low, values = values))
    g <- plotScoreboard(bench, low, groups = c(error = "Accuracy", kept = "Accuracy", seconds = "Use"), families = family)
    draws(g)
    expect_length(attr(g, "inches"), 2L)
    draws(plotScoreboard(data.frame(method = c("a", "b"), error = c(1, 1)), "error"))
    draws(plotRanks(bench, low))
    draws(plotScores(bench, low))
    draws(plotScores(bench[bench$dataset == 0, ]))
    bench$size <- bench$dataset * 10
    g <- plotRobustness(bench, "size", "error", low)
    draws(g)
    expect_equal(g$data$mean[g$data$method == "limma"], bench$value[bench$method == "limma" & bench$criterion == "error"])
    expect_error(plotRobustness(bench, "size"), "Choose a criterion")
    expect_error(plotRobustness(bench, "size", "nope"), "Unknown criterion")
    expect_error(plotRobustness(bench, "nope", "error"), "Column not found")
    expect_error(plotRanks(bench, "speed"), "Not a criterion")
    expect_error(rankScores(data.frame(method = "a")), "Supply the columns")
})

test_that("the gallery draws matrices and results", {
    set.seed(1)
    se <- syntheticOmics(features = 30)
    x <- SummarizedExperiment::assay(se)
    meta <- as.data.frame(SummarizedExperiment::colData(se))
    sets <- list(None = x, limma = correctBatch(x, meta, method = "limma"), ComBat = correctBatch(se, method = "combat"))
    draws(plotGallery(sets, meta, group = "group", scores = c(None = 0.5, limma = "good")))
    meta$many <- paste("run", seq_len(nrow(meta)) %% 12)
    draws(plotGallery(sets, meta, "many"))
    expect_error(plotGallery(list(x), meta), "named list")
    expect_error(plotGallery(sets, meta[-1L, ]), "one column per row")
})
