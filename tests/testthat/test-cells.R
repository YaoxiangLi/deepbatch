# Log-expression of cells: the first 100 genes are stable, the others may differ between types and groups, and every
# gene shifts between batches. The second batch lacks type C.
set.seed(7)
b <- rep(c("b1", "b2", "b3"), c(60, 50, 40))
type <- c(rep_len(c("A", "B", "C"), 60), rep_len(c("A", "B"), 50), rep_len(c("A", "B", "C"), 40))
group <- ifelse(runif(150) < c(b1 = 0.75, b2 = 0.5, b3 = 0.25)[b], "case", "control")
levels <- cbind(A = rnorm(260, 5, 1), B = 0, C = 0)
levels[, "B"] <- levels[, "A"] + c(rep(0, 100), rnorm(160))
levels[, "C"] <- levels[, "A"] + c(rep(0, 100), rnorm(160))
effect <- c(rep(0, 200), rnorm(60))
shift <- matrix(rnorm(260 * 3, sd = 0.8), 260, dimnames = list(NULL, c("b1", "b2", "b3")))
x <- pmax(levels[, type] + outer(effect, group == "case") + shift[, b] + rnorm(260 * 150, sd = 0.4), 0)
dimnames(x) <- list(paste0("g", 1:260), paste0("cell", 1:150))
meta <- data.frame(batch = b, type = type, group = group, row.names = colnames(x))
stable <- rownames(x)[1:100]
run <- function(...) correctBatch(x, meta, "scmerge", controls = stable, k = 8, ...)
has <- requireNamespace("scMerge", quietly = TRUE)
known <- if (has) run(cellTypes = "type", protected = "group")
centre <- function(m, t, l) rowMeans(m[, type == t & b == l])
gap <- function(m, t = "A", l = "b2") mean(abs(centre(m, t, "b1") - centre(m, t, l)))

test_that("scmerge equals a direct call of scMerge2, on the scale of the input", {
    skip_if_not(has, "scMerge")
    size <- mean(sqrt(colSums(x^2)))
    want <- scMerge::scMerge2(x, b, cellTypes = type, condition = group, ctl = stable, ruvK = 8, verbose = FALSE)
    expect_equal(known$corrected / size, as.matrix(want$newY), tolerance = 1e-12)
    # Without cell types, with a control that is not in the data, and without touching the session's random numbers.
    set.seed(1)
    state <- .Random.seed
    expect_no_warning(got <- correctBatch(x, meta, "scmerge", controls = c("absent", stable), k = 8, seed = 3))
    expect_identical(.Random.seed, state)
    want <- suppressWarnings(scMerge::scMerge2(x, b, ctl = stable, ruvK = 8, verbose = FALSE, seed = 3))
    expect_equal(got$corrected / size, as.matrix(want$newY), tolerance = 1e-12)
    expect_match(got$warnings, "Removed 8 factors, estimated with 100 control genes", all = FALSE)
})

test_that("scmerge aligns batches and keeps cell types and groups", {
    skip_if_not(has, "scMerge")
    y <- known$corrected
    expect_lt(gap(y), 0.4 * gap(x))
    expect_lt(gap(y, "C", "b3"), 0.4 * gap(x, "C", "b3"))
    kept <- function(d, want) sum(d * want) / sum(want^2)
    expect_gt(kept(centre(y, "B", "b1") - centre(y, "A", "b1"), levels[, "B"] - levels[, "A"]), 0.8)
    expect_gt(kept(centre(y, "C", "b1") - centre(y, "A", "b1"), levels[, "C"] - levels[, "A"]), 0.8)
    case <- vapply(c("A", "B", "C"), function(t) rowMeans(y[, type == t & group == "case"]) -
        rowMeans(y[, type == t & group == "control"]), numeric(260))
    expect_gt(kept(rowMeans(case), effect), 0.8)
    expect_false(any(grepl("almost no neighbours|made such types alike", known$warnings)))
})

test_that("scmerge says when batches stay apart", {
    skip_if_not(has, "scMerge")
    # With many neighbours every type is one group. Protecting the types then leaves no groups to match across batches.
    two <- b != "b3" & type != "C"
    left <- correctBatch(x[, two], meta[two, ], "scmerge", controls = stable, k = 8, protected = "type", neighbors = 20)
    expect_match(left$warnings, "Cells of batch b1, b2 still have almost no neighbours", all = FALSE)
    y <- x
    y[, two] <- left$corrected
    expect_gt(gap(y), 0.8 * gap(x))
})

test_that("scmerge refuses data and designs it cannot use", {
    skip_if_not(has, "scMerge")
    expect_error(correctBatch(x, meta, "scmerge"), "needs 'controls'")
    expect_error(correctBatch(x, meta, "scmerge", controls = "ACTB"), "segList")
    expect_error(correctBatch(x, meta, "scmerge", controls = stable, k = 21), "Only 100 control genes")
    expect_error(correctBatch(x, meta, "scmerge", controls = stable, k = 0), "at least 1")
    expect_error(correctBatch(round(2^x), meta, "scmerge", controls = stable), "raw counts")
    empty <- x
    empty[, 5] <- 0
    expect_error(correctBatch(empty, meta, "scmerge", controls = stable, k = 8), "no expression")
    with <- function(...) correctBatch(x, transform(meta, ...), "scmerge", controls = stable, k = 8,
        protected = "group", cellTypes = "type")
    expect_error(with(group = batch), "fully confounded")
    expect_error(with(group = seq_along(batch)), "categorical")
    expect_error(with(group = ifelse(batch == "b3" & type == "A", "treated", "control")), "one batch only: treated")
    expect_error(with(type = "A"), "one cell type each")
    expect_error(with(type = ifelse(type == "A", NA, type)), "missing values")
    expect_error(run(cellTypes = "celltype"), "celltype")
    few <- 1:115
    expect_error(correctBatch(x[, few], meta[few, ], "scmerge", controls = stable, k = 8), "ten cells")
})

test_that("batches that do not mix are named, also when they are small", {
    set.seed(8)
    for (n in c(15, 80)) {
        near <- matrix(rnorm(n * 3 * 40), n * 3)
        l <- factor(rep(c("u", "v", "w"), each = n))
        expect_identical(deepbatch:::.apart(near, l), character())
        expect_identical(deepbatch:::.apart(near + 5 * (l == "w"), l), "w")
    }
})

test_that("types are easy to confuse when two batches each hold one that the other lacks", {
    f <- deepbatch:::.unshared
    expect_identical(f(type, b), character())
    expect_identical(f(c("A", "B", "A", "C"), c("u", "u", "v", "v")), c("B", "C"))
    expect_identical(f(c("A", "B", "A", "B", "A", "C"), c("u", "u", "v", "v", "w", "w")), c("B", "C"))
})
