# Assisted-by: Claude Code (Anthropic). Code from other projects is listed in inst/NOTICE.

#' Generate synthetic omics data
#'
#' Draws log2 intensities from random-number generators, with batch shifts, run-order
#' drift, a biological group effect and shared reference samples. No measured
#' sample is included or resampled. Typical level, spread and shift size are
#' set to rounded values common in mass-spectrometry data. Call `set.seed()`
#' first for reproducible output.
#'
#' @param samples Samples per batch, including references.
#' @param features Number of features.
#' @param batches Number of batches.
#' @param shift Standard deviation of batch shifts on the log2 scale.
#' @param drift Standard deviation of the total run-order drift per feature.
#' @param confounding From 0 (balanced groups) to 1 (group follows batch).
#' @return A `SummarizedExperiment` with assays `observed` and `truth` (the same
#'   samples without batch shift or drift) and columns `batch`, `group`,
#'   `reference` and `order`.
#' @examples
#' set.seed(1)
#' syntheticOmics(samples = 12, features = 40)
#' @export
syntheticOmics <- function(samples = 24L, features = 200L, batches = 3L, shift = 0.8, drift = 0.3,
                           confounding = 0.3) {
    if (samples < 8L || features < 2L || batches < 2L || confounding < 0 || confounding > 1)
        stop("Use at least 8 samples per batch, 2 features, 2 batches and confounding in [0, 1].")
    n <- samples * batches
    b <- rep(seq_len(batches), each = samples)
    pos <- rep(seq_len(samples), batches)
    ref <- pos %% 6L == 1L
    share <- 0.5 + confounding * ((b - 1) / (batches - 1) - 0.5)
    # Allocate groups by rank within batch so that small studies stay near the target mix.
    r <- stats::ave(stats::runif(n), b, ref, FUN = function(u) (rank(u) - 0.5) / length(u))
    group <- ifelse(ref, "reference", ifelse(r < share, "case", "control"))
    noise <- matrix(stats::rnorm(features * n, sd = 0.6), features)
    person <- matrix(stats::rnorm(features * n, sd = 0.6), features)
    effect <- stats::rnorm(features, sd = 0.8) * (stats::runif(features) < 0.3)
    truth <- stats::rnorm(features, 18, 3) + noise + sweep(person, 2L, !ref, "*") +
        outer(effect, group == "case")
    off <- matrix(stats::rnorm(features * batches, sd = shift), features)
    slope <- matrix(stats::rnorm(features * batches, sd = drift), features)
    seen <- truth + off[, b] + sweep(slope[, b], 2L, (pos - 1) / (samples - 1) - 0.5, "*")
    nm <- list(sprintf("feature%03d", seq_len(features)), sprintf("sample%03d", seq_len(n)))
    dimnames(truth) <- dimnames(seen) <- nm
    SummarizedExperiment::SummarizedExperiment(list(observed = seen, truth = truth),
        colData = S4Vectors::DataFrame(batch = paste0("B", b), group = group, reference = ref,
            order = seq_len(n), row.names = nm[[2L]]))
}
