fx <- function(f) test_path("fixtures", f)
x <- t(as.matrix(read.csv(fx("x.csv"), row.names = 1)))
obs <- read.csv(fx("obs.csv"), row.names = 1)
obs$reference <- obs$reference == "True"
obs$batch <- as.character(obs$batch)

test_that("detection statistics match the Python package", {
    want <- jsonlite::fromJSON(fx("detect.json"))
    got <- detectBatch(x, obs, protected = "group", methods = "all", permutations = 9)$table
    got <- got$value[match(paste(want$method, want$metric), paste(got$method, got$metric))]
    names(got) <- paste(want$method, want$metric)
    expect_equal(got, setNames(want$value, names(got)), tolerance = 1e-5)
})

test_that("feature tests match the Python package", {
    want <- read.csv(fx("feature_f.csv"), row.names = 1)
    got <- detectBatch(x, obs, protected = "group", methods = "feature_f")$features$feature_f
    expect_equal(got$p_value, want$p_value, tolerance = 1e-6)
    expect_equal(got$bh_q, want$bh_q, tolerance = 1e-6)
})

for (m in c("limma", "combat", "ratio", "shrink", "center_mean", "center_median", "zscore", "quantile", "ruvg"))
    test_that(paste(m, "matches the Python package"), {
        want <- t(as.matrix(read.csv(fx(paste0("correct_", m, ".csv")), row.names = 1)))
        got <- correctBatch(x, obs, m, protected = if (m == "ruvg") character() else "group",
            controls = rownames(x)[1:10])$corrected
        expect_equal(unname(got), unname(want), tolerance = 1e-4)
    })
