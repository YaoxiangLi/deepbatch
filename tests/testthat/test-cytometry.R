fx <- function(f) test_path("fixtures", f)
d <- read.csv(fx("cycombine.csv"), row.names = 1)
x <- t(as.matrix(d[paste0("m", 1:6)]))
meta <- d[c("batch", "group", "cluster", "age")]

test_that("the same clusters give the values of the original", {
    # Invented cells; each cluster holds a special case. The last columns are the output of cyCombine 0.3.0.
    want <- t(as.matrix(d[paste0("original_m", 1:6)]))
    got <- correctBatch(x, meta, "cycombine", protected = "group", clusters = "cluster")
    lost <- meta$cluster == "one_each"
    expect_equal(got$corrected[, !lost], want[, !lost], tolerance = 1e-9, ignore_attr = TRUE)
    # The original loses the cells of a cluster in which every batch has a single cell; here they stay unchanged.
    expect_true(all(is.na(want[, lost])))
    alone <- meta$cluster %in% c("one_batch", "one_each")
    expect_identical(got$corrected[, alone], x[, alone])
    notes <- toString(got$warnings)
    expect_match(notes, "inside 6 clusters")
    expect_match(notes, "too few cells: 12 of 222 cells")
    expect_match(notes, "in one batch only: 69 of 222 cells")
    expect_match(notes, "single cell of some batch: 32 of 222 cells")
})

test_that("cyCombine with a group and an age matches the Python package", {
    want <- t(as.matrix(read.csv(fx("correct_cycombine.csv"), row.names = 1)))
    got <- correctBatch(x, meta, "cycombine", protected = c("group", "age"), clusters = meta$cluster)$corrected
    expect_equal(got, want, tolerance = 1e-9)
})

# Four cell types in three uneven batches. typed: how far the batch shifts differ between cell types.
simulate <- function(typed, n = 1500L) {
    cells <- data.frame(batch = sample(c("A", "B", "C"), n, TRUE, c(0.5, 0.3, 0.2)), type = sample(4L, n, TRUE),
        row.names = paste0("c", 1:n))
    cells$group <- ifelse(runif(n) < c(A = 0.4, B = 0.6, C = 0.5)[cells$batch], "g1", "g2")
    clean <- matrix(runif(40, 0.5, 6), 10)[, cells$type] + rnorm(10 * n, 0, 0.4)
    clean[1L, ] <- clean[1L, ] + 0.8 * (cells$group == "g2")
    dimnames(clean) <- list(paste0("m", 1:10), rownames(cells))
    shift <- matrix(rnorm(30, 0, 0.6), 10)[, match(cells$batch, c("A", "B", "C"))]
    seen <- clean + shift + matrix(rnorm(120, 0, typed), 10)[, interaction(cells$batch, cells$type)]
    list(clean = clean, seen = seen, cells = cells)
}
# Error to the truth without the shift common to a cell type, which no method can know.
error <- function(y, s) sqrt(mean((t(y - s$clean) - apply(t(y - s$clean), 2L, stats::ave, s$cells$type))^2))
biology <- function(y, s) {
    means <- tapply(y[1L, ], s$cells[c("type", "group")], mean)
    unname(means[, "g2"] - means[, "g1"])
}
set.seed(4)
even <- simulate(typed = 0)
uneven <- simulate(typed = 0.6)
seen <- uneven$seen
cells <- uneven$cells

test_that("shifts that differ between cell types are removed when the types are known", {
    got <- correctBatch(seen, cells, "cycombine", protected = "group", clusters = "type")$corrected
    expect_lt(error(got, uneven), 0.1 * error(seen, uneven))
    expect_equal(biology(got, uneven), rep(0.8, 4L), tolerance = 0.15)
    expect_true(all(got >= apply(seen, 1L, min) & got <= apply(seen, 1L, max)))
    plain <- correctBatch(seen, cells, "combat", protected = "group")$corrected
    expect_gt(error(plain, uneven), 0.5 * error(seen, uneven))
})

test_that("markers are scaled inside batches", {
    y <- t(seen[, 1:300])
    batch <- factor(cells$batch[1:300])
    y[batch == "B", 10L] <- 4 # A marker without spread carries no information in that batch.
    z <- deepbatch:::.withinBatches(y, batch, "zscore")
    rank <- deepbatch:::.withinBatches(y, batch, "rank")
    for (b in levels(batch)) {
        i <- batch == b
        spread <- c(rep(1, 9L), b != "B")
        expect_equal(unname(colMeans(z[i, ])), rep(0, 10L))
        expect_equal(unname(apply(z[i, ], 2L, sd)), spread)
        expect_equal(unname(apply(rank[i, ], 2L, sort)), outer(seq_len(sum(i)) / sum(i), spread))
        expect_identical(order(rank[i, 1L]), order(y[i, 1L]))
    }
})

test_that("the map finds clusters in which batches can be aligned", {
    skip_if_not_installed("kohonen")
    for (scaling in c("zscore", "rank")) {
        set.seed(3)
        got <- correctBatch(even$seen, even$cells, "cycombine", protected = "group", grid = c(4, 4), scaling = scaling)
        expect_lt(error(got$corrected, even), 0.35 * error(even$seen, even))
        expect_equal(biology(got$corrected, even), rep(0.8, 4L), tolerance = 0.25)
    }
    set.seed(3)
    again <- correctBatch(even$seen, even$cells, "cycombine", protected = "group", grid = c(4, 4), scaling = "rank")
    expect_identical(again, got)
})

test_that("unsuitable cytometry input is refused", {
    run <- function(..., x = seen, m = cells) correctBatch(x, m, "cycombine", protected = "group", ...)
    expect_error(run(m = transform(cells, group = batch)), "confounded")
    expect_error(run(x = seen[, 1:600], m = cells[1:600, ]), "at least 640 cells")
    expect_error(run(scaling = "log"), "should be one of")
    expect_error(run(grid = 8), "two whole numbers")
    expect_error(run(clusters = "lineage"), "no column 'lineage'")
    expect_error(run(clusters = 1:3), "one label for every cell")
    expect_error(run(clusters = "batch"), "could not correct any cluster")
    expect_error(run(x = seen[1L, , drop = FALSE]), "at least two markers")
    # Spread between markers cannot be estimated from one marker given twice.
    expect_error(run(x = rbind(a = seen[1L, ], b = seen[1L, ]), clusters = "type"), "could not correct any cluster")
})

test_that("raw values and markers without spread are named", {
    raw <- sinh(seen) * 5
    raw["m3", cells$batch == "B"] <- 0
    notes <- toString(correctBatch(raw, cells, "cycombine", clusters = "type")$warnings)
    expect_match(notes, "single value in a whole batch and were not aligned with it: m3.", fixed = TRUE)
    expect_match(notes, "Transform raw intensities first")
})

test_that("the cytometry preset keeps every cell and records the cofactor", {
    raw <- cbind(sinh(seen[, 1:50]) * 5, empty = 0)
    m <- cells[colnames(raw), ]
    rownames(m) <- colnames(raw)
    for (cofactor in c(5, 150)) {
        out <- prepareOmics(raw, m, "cytometry", cofactor = cofactor)
        expect_equal(cofactor * sinh(SummarizedExperiment::assay(out)), raw)
        step <- sprintf("Inverse hyperbolic sine with cofactor %d.", cofactor)
        expect_identical(S4Vectors::metadata(out)$steps, c(step, "Not constant: kept 10 of 10 features."))
    }
    expect_identical(prepareOmics(raw, m, "cytometry"), prepareOmics(raw, m, "cytometry", cofactor = 5))
    expect_error(prepareOmics(seen, cells, "cytometry"), "transformed already")
    expect_error(prepareOmics(raw, m, "cytometry", cofactor = 0), "positive")
    expect_match(toString(S4Vectors::metadata(prepareOmics(raw * 1000, m, "cytometry"))$steps), "about 150 is usual")
})
