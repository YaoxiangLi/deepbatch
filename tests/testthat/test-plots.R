set.seed(1)
se <- correctBatch(syntheticOmics(samples = 48, features = 60), method = "limma", protected = "group")
raw <- SummarizedExperiment::assay(se, 1)
meta <- as.data.frame(SummarizedExperiment::colData(se))
draws <- function(g) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_no_error(ggplot2::ggplotGrob(g))
}

test_that("every plot draws with and without corrected data", {
    meta$donor <- rep(1:24, 2)
    for (cor in list(NULL, SummarizedExperiment::assay(se, "corrected"))) {
        draws(plotBatchPCA(raw, meta, corrected = cor, ellipse = TRUE))
        draws(plotScree(raw, meta, corrected = cor))
        draws(plotBatchEmbedding(raw, meta, method = "pcoa", corrected = cor))
        draws(plotBatchHeatmap(raw, meta, protected = "group", corrected = cor, features = 20))
        draws(plotBatchDendrogram(raw, meta, corrected = cor))
        draws(plotMeanVariance(raw, meta, corrected = cor))
        draws(plotBatchFeatures(raw, meta, by = "group", corrected = cor))
        draws(plotControlChart(raw, meta, corrected = cor))
        draws(plotDrift(raw, meta, corrected = cor))
        draws(plotReplicates(raw, meta, "donor", corrected = cor))
    }
    draws(plotBatchEmbedding(2^raw, meta, method = "bray"))
    draws(plotBatchEmbedding(raw, meta, embedding = t(raw[1:2, ])))
    draws(plotBatchMA(raw, meta))
    draws(plotBatchQQ(raw, meta, protected = "group"))
    draws(plotRSD(list(a = raw, b = raw), meta))
    draws(plotTradeoff(compareMethods(raw, meta, protected = "group", repeats = 1)))
    meta$many <- paste0("b", seq_len(nrow(meta)) %% 12)
    draws(plotBatchDendrogram(raw, meta, by = "many"))
    draws(plotBatchEmbedding(raw, meta, by = "many", method = "pcoa"))
})

test_that("the numbers behind the plots are right", {
    expect_equal(unname(deepbatch:::.rsd(rbind(log2(1:3), 1), TRUE)), c(50, 0))
    t <- as.numeric(0:9)
    expect_equal(deepbatch:::.smooth(t, 3 + 2 * t, c(-5, 4.5, 20)), c(3, 12, 21))
    pcoa <- ggplot2::ggplot_build(plotBatchEmbedding(raw, meta, method = "pcoa"))$data[[1L]]
    expect_equal(sort(pcoa$x), sort(unname(deepbatch:::.pca(t(raw), 2L)$scores[, 1L])))
    # Intervals of the forest plot equal those of an ordinary linear model.
    d <- plotBatchForest(raw, meta, protected = "group", features = 60)$data
    b <- factor(meta$batch, unique(meta$batch))
    for (f in as.character(d$name)[1:3]) {
        fit <- stats::lm(raw[f, ] ~ b + factor(meta$group))
        k <- paste0("b", levels(b)[nlevels(b)])
        expect_equal(d$est[d$name == f] + c(-1, 1) * d$half[d$name == f], unname(stats::confint(fit)[k, ]))
    }
})

test_that("missing values are mapped, and unusable input is explained", {
    y <- raw
    y[1:5, meta$batch == meta$batch[1L]] <- NA
    draws(plotMissing(y, meta))
    expect_error(plotMissing(raw, meta), "no missing")
    expect_error(plotControlChart(raw, meta[setdiff(names(meta), "reference")]), "reference")
    expect_error(plotDrift(raw, meta[setdiff(names(meta), "order")]), "run-order")
    expect_error(plotReplicates(raw, cbind(meta, donor = seq_len(nrow(meta))), "donor"), "no replicates")
    expect_error(plotBatchFeatures(raw, meta, "nope"), "Unknown feature")
    expect_error(plotBatchEmbedding(raw - 100, meta, method = "bray"), "nonnegative")
})

test_that("UMAP and t-SNE maps draw", {
    skip_if_not_installed("uwot")
    draws(plotBatchEmbedding(raw, meta))
    skip_if_not_installed("Rtsne")
    draws(plotBatchEmbedding(raw, meta, method = "tsne"))
})

test_that("the report shows the new figures without skipping any", {
    y <- raw
    y[1:5, meta$batch == meta$batch[1L]] <- NA
    out <- tempfile(fileext = ".html")
    batchReport(raw, out, meta, protected = "group", permutations = 49, raw = y)
    text <- paste(readLines(out), collapse = "")
    expect_false(grepl("skipped", text))
    for (h in c("Missing values", "Control chart", "Most affected features", "Batch removal against biology"))
        expect_true(grepl(h, text, fixed = TRUE))
})
