samples <- data.frame(group = rep(c("case", "control"), 20), sex = rep(c("f", "m"), each = 20),
    age = round(50 + 9 * sin(1:40), 1), id = rep(1:20, each = 2), row.names = paste0("s", 1:40))

test_that("every sample is placed once and groups are even", {
    set.seed(1)
    p <- planBatches(samples, size = 12, balance = c("group", "sex"), qcEvery = 5)
    q <- p[!p$reference, ]
    expect_equal(q[rownames(samples), names(samples)], samples)
    expect_true(all(table(p$batch) <= 12))
    expect_identical(p$order, seq_len(nrow(p)))
    for (b in split(p, p$batch)) {
        expect_identical(b$position, seq_len(nrow(b)))
        expect_true(b$reference[1] && b$reference[nrow(b)])
        expect_lte(max(diff(which(b$reference))), 6)
    }
    for (v in c("group", "sex")) expect_lte(max(apply(table(q$batch, q[[v]]), 2, function(n) diff(range(n)))), 1)
})

test_that("a seed repeats the plan and subjects stay together", {
    plan <- function(k) {
        set.seed(k)
        planBatches(samples, batches = 4, balance = "group", subject = "id")
    }
    expect_identical(plan(1), plan(1))
    expect_false(identical(plan(1), plan(2)))
    expect_true(all(tapply(plan(1)$batch, plan(1)$id, function(b) length(unique(b))) == 1))
    expect_true(all(table(plan(1)$batch) == 10))
})

test_that("impossible plans are explained", {
    expect_error(planBatches(samples), "either 'size' or 'batches'")
    expect_error(planBatches(samples, size = 2, qcEvery = 4), "no room")
    expect_error(planBatches(samples, size = 1, subject = "id"), "more samples than fit")
    expect_error(planBatches(samples, batches = 30, subject = "id"), "fewer subjects")
    expect_error(planBatches(cbind(samples, batch = 1), batches = 2), "Rename these columns")
})

test_that("efficiency and power match the Python package", {
    obs <- read.csv(test_path("fixtures", "plan_obs.csv"), row.names = 1)
    want <- read.csv(test_path("fixtures", "plan_efficiency.csv"))
    got <- designEfficiency(obs, protected = "age")
    expect_equal(got, want)
    expect_equal(groupPower(obs, c(0.5, 1), 0.8, protected = "age"), read.csv(test_path("fixtures", "plan_power.csv")))
    expect_equal(designEfficiency(obs, group = "age"), read.csv(test_path("fixtures", "plan_slope.csv")))
})

test_that("power equals power.t.test when there is one batch", {
    m <- data.frame(batch = "a", group = rep(c("x", "y"), 10))
    expect_equal(groupPower(m, 1, 1)$power, power.t.test(10, 1, 1, strict = TRUE)$power, tolerance = 1e-7)
    m <- data.frame(batch = c("a", "a", "b", "b"), group = c("x", "x", "y", "y"))
    expect_identical(groupPower(m, 1:2, 1)$power, c(0, 0))
    expect_match(designEfficiency(m)$meaning, "Cannot be compared")
})

test_that("the layout plot shows every batch and QC sample", {
    set.seed(1)
    p <- planBatches(samples, size = 12, balance = "group", qcEvery = 5)
    g <- ggplot2::ggplot_build(plotLayout(p))
    expect_equal(nrow(g$layout$layout), length(unique(p$batch)))
    expect_equal(nrow(g$data[[3]]), sum(p$reference))
    expect_s3_class(plotLayout(p, "age"), "ggplot")
    expect_error(plotLayout(transform(p, id = rownames(p)), "id"), "more than 8 values")
})
