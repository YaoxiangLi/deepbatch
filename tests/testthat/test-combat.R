# The Python package wrote the expected values. Its own tests compare it with sva, reComBat and longCombat.
fx <- function(f) test_path("fixtures", f)
x <- t(as.matrix(read.csv(fx("combat_x.csv"), row.names = 1)))
obs <- read.csv(fx("combat_obs.csv"), row.names = 1)
covariates <- c("group", "visit", "age", "smoker")
overlap <- c("group", "site", "age", "smoker") # The site follows from batch.
run <- function(method, protected = covariates, ..., y = x, meta = obs)
    correctBatch(y, meta, method, protected = protected, ...)
settings <- list(default = list(), reference = list(referenceBatch = "y"), mean = list(meanOnly = TRUE),
    nonparametric = list(parametric = FALSE), penalty = list(penalty = 0.5),
    all = list(referenceBatch = "y", meanOnly = TRUE, parametric = FALSE))

for (m in c("combat", "recombat", "longcombat"))
    test_that(paste(m, "matches the Python package in every setting"), {
        want <- read.csv(fx(paste0("settings_", m, ".csv")))
        expect_true(all(want$setting %in% names(settings)))
        for (k in unique(want$setting)) {
            got <- do.call(run, c(list(m, if (m == "recombat") overlap else covariates), settings[[k]]))$corrected
            # sva stops its iteration earlier than the Python package.
            expect_lt(max(abs(t(got) - as.matrix(want[want$setting == k, -(1:2)]))), if (m == "combat") 2e-5 else 2e-8)
        }
    })

test_that("the reference batch stays as it is", {
    ref <- obs$batch == "y"
    for (m in c("combat", "recombat")) {
        got <- run(m, referenceBatch = "y")$corrected
        expect_identical(got[, ref], x[, ref])
        expect_gt(min(abs(got - x)[, !ref]), 0)
    }
    expect_error(run("combat", referenceBatch = "w"), "'w' is not in the data. The batches are: x, y, z")
})

test_that("a batch with one sample needs meanOnly", {
    keep <- obs$batch != "z" | rownames(obs) == "s2"
    expect_error(run("combat", character(), y = x[, keep], meta = obs[keep, ]), "Set meanOnly = TRUE")
    got <- run("combat", character(), meanOnly = TRUE, y = x[, keep], meta = obs[keep, ])$corrected
    away <- function(y) mean(abs(y[, "s2"] - rowMeans(y)))
    expect_lt(away(got), away(x[, keep]))
    expect_error(run("combat", meanOnly = TRUE, referenceBatch = "z", y = x[, keep], meta = obs[keep, ]),
        "at least two samples")
})

test_that("data that sva cannot handle are reported", {
    # The likelihoods of 2000 samples are too small for a computer number, unless their logarithms are used.
    set.seed(1)
    y <- matrix(rnorm(6 * 4000), 6) + matrix(rnorm(12), 6)[, rep(1:2, each = 2000)]
    m <- data.frame(batch = rep(c("a", "b"), each = 2000))
    expect_error(run("combat", character(), parametric = FALSE, y = y, meta = m), "found no value.*'recombat'")
    expect_true(all(is.finite(run("recombat", character(), parametric = FALSE, y = y, meta = m)$corrected)))
})

test_that("a reference batch may have means of exactly zero", {
    # No prior can be estimated from such means, and none is needed.
    set.seed(1)
    m <- data.frame(batch = rep(c("a", "b"), each = 8))
    for (i in 1:20) {
        half <- matrix(sample(1:8, 20, TRUE), 5)
        y <- cbind(half, -half, matrix(rnorm(40, 9, 3), 5))
        got <- run("recombat", character(), referenceBatch = "a", y = y, meta = m)$corrected
        expect_equal(got[, 1:8], y[, 1:8], ignore_attr = TRUE, tolerance = 0)
        expect_lt(max(abs(rowMeans(got[, 9:16]))), 0.5 * min(rowMeans(y[, 9:16])))
    }
})

test_that("recombat runs where combat refuses, and says what the result rests on", {
    expect_error(run("combat", overlap), "cannot separate batch from the protected covariates.*'recombat'")
    expect_match(run("recombat", overlap)$warnings, "rests on the penalty", all = FALSE)
    obs$arm <- ifelse(obs$group == "case", "drug", "placebo")
    expect_error(run("combat", c("arm", "group"), meta = obs), "repeat each other")
    twice <- run("recombat", c("arm", "group", "age"), meta = obs)
    expect_false(any(grepl("rests on the penalty", twice$warnings)))
    expect_lt(max(abs(twice$corrected - run("combat", c("group", "age"))$corrected)), 2e-5)
    expect_error(run("recombat", penalty = -1), "cannot be negative")
})

test_that("the order of factor levels and the contrasts in use do not matter to recombat", {
    want <- run("recombat", overlap)$corrected
    coded <- transform(obs, site = factor(site, c("north", "other", "South"), ordered = TRUE))
    expect_equal(run("recombat", overlap, meta = coded)$corrected, want)
    old <- options(contrasts = c("contr.sum", "contr.poly"))
    on.exit(options(old))
    expect_equal(run("recombat", overlap)$corrected, want)
})

test_that("longcombat takes the subjects from the named column and refuses designs without an answer", {
    named <- transform(obs, patient = paste0("p", subject), subject = NULL)
    expect_equal(run("longcombat", meta = named, subject = "patient")$corrected, run("longcombat")$corrected)
    refused <- function(message, protected = character(), ...)
        expect_error(run("longcombat", protected, meta = transform(obs, ...)), message)
    expect_error(run("longcombat", meta = named), "needs a complete column")
    refused("more than one sample. Without them, use 'combat'", subject = seq_along(subject))
    refused("Leave 'subject' out", "subject")
    refused("cannot tell batch and the protected covariates apart", "site")
    refused("two samples in every batch", batch = replace(batch, 1, "w"))
    refused("more repeated samples", subject = batch)
})

test_that("features without spread stay as they are", {
    x["f3", ] <- 0
    x["f4", ] <- 7
    for (m in c("combat", "recombat", "longcombat")) {
        got <- run(m, y = x)$corrected
        expect_equal(got[c("f3", "f4"), ], x[c("f3", "f4"), ])
        expect_true(all(is.finite(got)))
    }
})

test_that("features that ComBat leaves alone are reported", {
    set.seed(1)
    se <- syntheticOmics(features = 20)
    x <- SummarizedExperiment::assay(se)
    m <- as.data.frame(SummarizedExperiment::colData(se))
    expect_no_match(correctBatch(x, m, "combat")$warnings, "ComBat left")
    x[1:3, m$batch == "B1"] <- 0
    out <- correctBatch(x, m, "combat", protected = "group")
    expect_match(out$warnings, "ComBat left 3 of 20 features", all = FALSE)
    expect_identical(out$corrected[1:3, ], x[1:3, ])
})
