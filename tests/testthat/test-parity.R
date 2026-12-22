fx <- function(f) test_path("fixtures", f)
x <- t(as.matrix(read.csv(fx("x.csv"), row.names = 1)))
obs <- read.csv(fx("obs.csv"), row.names = 1)
obs$reference <- obs$reference == "True"
obs$batch <- as.character(obs$batch)

test_that("detection statistics match the Python package", {
    want <- jsonlite::fromJSON(fx("detect.json"))
    set.seed(1)
    got <- detectBatch(x, obs, protected = "group", methods = "all", permutations = 99, order = "run")$table
    got <- got$value[match(paste(want$method, want$metric), paste(got$method, got$metric))]
    names(got) <- paste(want$method, want$metric)
    expect_equal(got, setNames(want$value, names(got)), tolerance = 1e-5)
})

test_that("replicate and run-order results match the Python package", {
    got <- detectBatch(x, obs, methods = "icc")$features$icc
    expect_equal(got$icc, read.csv(fx("icc.csv"))$icc, tolerance = 1e-8)
    want <- read.csv(fx("jumps.csv"))
    set.seed(1)
    expect_equal(changePoints(x, obs, order = "run")[c("position", "after_sample", "r2")],
        want[c("position", "after_sample", "r2")], tolerance = 1e-8)
})

test_that("feature tests match the Python package", {
    want <- read.csv(fx("feature_f.csv"), row.names = 1)
    got <- detectBatch(x, obs, protected = "group", methods = "feature_f")$features$feature_f
    expect_equal(got$p_value, want$p_value, tolerance = 1e-6)
    expect_equal(got$bh_q, want$bh_q, tolerance = 1e-6)
})

for (m in c("limma", "combat", "ratio", "shrink", "center_mean", "center_median", "zscore", "quantile", "ruvg", "qc_drift"))
    test_that(paste(m, "matches the Python package"), {
        want <- t(as.matrix(read.csv(fx(paste0("correct_", m, ".csv")), row.names = 1)))
        got <- if (m == "ruvg") correctBatch(x, obs, m, controls = rownames(x)[1:10])$corrected else
            correctBatch(x, obs, m, protected = "group")$corrected
        expect_equal(unname(got), unname(want), tolerance = 1e-4)
    })

test_that("ComBat applied to new samples matches the Python package, and sva when none are held out", {
    b <- factor(obs$batch, unique(obs$batch))
    cov <- data.frame(group = factor(obs$group))
    half <- seq_along(b) %% 2 == 0
    expect_equal(unname(deepbatch:::.combatApply(t(x), b, cov, half)),
        unname(as.matrix(read.csv(fx("split_combat.csv"), row.names = 1))), tolerance = 1e-6)
    twice <- rep(seq_along(b), 2)
    same <- deepbatch:::.combatApply(t(x)[twice, ], b[twice], cov[twice, , drop = FALSE], seq_along(twice) > length(b))
    expect_equal(unname(same), unname(t(correctBatch(x, obs, "combat", protected = "group")$corrected)), tolerance = 1e-4)
    scores <- compareMethods(x, obs, protected = "group", repeats = 2)
    expect_true(is.finite(scores$batch_left[scores$method == "combat"]))
})

obs2 <- read.csv(fx("prep_obs.csv"), row.names = 1)
for (k in c("rnaseq", "scrna", "scatac", "microbiome", "proteomics", "metabolomics", "methylation", "cytometry"))
    test_that(paste(k, "preset matches the Python package"), {
        src <- if (k %in% c("proteomics", "metabolomics", "cytometry")) "intensity" else if (k == "methylation") "beta" else "counts"
        get <- function(f) as.matrix(read.csv(fx(f), row.names = 1))
        got <- prepareOmics(t(get(paste0("prep_", src, ".csv"))), obs2, k, components = 5)
        expect_equal(t(SummarizedExperiment::assay(got, 1)), get(paste0("prep_out_", k, ".csv")), tolerance = 1e-8)
        f <- paste0("prep_emb_", k, ".csv")
        if (file.exists(fx(f)))
            expect_equal(unname(S4Vectors::metadata(got)$embedding), unname(get(f)), tolerance = 1e-6)
    })

test_that("variable-feature choice matches the Python package", {
    cnt <- as.matrix(read.csv(fx("prep_counts.csv"), row.names = 1))
    got <- prepareOmics(t(cnt), obs2, "scrna", components = 5, variableFeatures = 30)
    expect_identical(rownames(got), readLines(fx("prep_variable.txt")))
    expect_equal(unname(S4Vectors::metadata(got)$embedding),
        unname(as.matrix(read.csv(fx("prep_emb_variable.csv"), row.names = 1))), tolerance = 1e-6)
})

test_that("Python's surrogate variables match sva", {
    z <- t(as.matrix(read.csv(fx("sva_x.csv"), row.names = 1)))
    m <- read.csv(fx("sva_obs.csv"), row.names = 1, colClasses = "character")
    set.seed(1)
    got <- correctBatch(z, m, method = "sva", protected = "group")$corrected
    expect_equal(got, t(as.matrix(read.csv(fx("correct_sva.csv"), row.names = 1))), tolerance = 1e-4, ignore_attr = TRUE)
})

test_that("EigenMS and WaveICA match the Python package", {
    z <- t(as.matrix(read.csv(fx("sva_x.csv"), row.names = 1)))
    m <- read.csv(fx("sva_obs.csv"), row.names = 1, colClasses = "character")
    set.seed(1)
    got <- correctBatch(z, m, method = "eigenms", protected = "group")$corrected
    expect_equal(got, t(as.matrix(read.csv(fx("correct_eigenms.csv"), row.names = 1))), ignore_attr = TRUE)
    # The order in obs restarts in every batch, which these methods cannot use.
    expect_error(correctBatch(x, obs, method = "waveica"), "restarts")
    expect_error(correctBatch(x, obs, method = "qc_rfsc"), "restarts")
    run <- read.csv(fx("obs_run.csv"), row.names = 1)
    got <- correctBatch(x, run, method = "waveica", protected = "group")$corrected
    expect_equal(got, t(as.matrix(read.csv(fx("correct_waveica.csv"), row.names = 1))), tolerance = 1e-6,
        ignore_attr = TRUE)
})

test_that("shrink aligns spread as the Python package does", {
    y <- t(as.matrix(read.csv(fx("wide_x.csv"), row.names = 1)))
    m <- read.csv(fx("wide_obs.csv"), row.names = 1)
    m$batch <- as.character(m$batch)
    got <- correctBatch(y, m, "shrink", protected = "group")$corrected
    expect_equal(unname(got), unname(t(as.matrix(read.csv(fx("wide_shrink.csv"), row.names = 1)))), tolerance = 1e-6)
    b <- factor(m$batch, unique(m$batch))
    shifted <- deepbatch:::.apply(t(y), b, shrunkenOffsets(y, m, protected = "group"))
    expect_gt(max(abs(got - t(shifted))), 0.1)
})
