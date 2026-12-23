# deepbatch 0.99.1

* `correctBatch(method = "tiger")` now warns about too few QC samples on Windows too.

# deepbatch 0.99.0

* `suggestMethods()` lists the corrections that suit a study and can run now, with the reason and the evidence for each. `citeMethods()` gives references as text or BibTeX, reports cite the methods they used, and `listMethods()` says when each method suits and when to avoid it.
* `plsda_batch`, `beclear`, `mmuphin` and `signac` through PLSDAbatch, BEclear, MMUPHin and Signac.
* New detection methods: a classifier tested on unseen samples, hidden factors, jumps along the run order (`changePoints()`), replicate ICC and Quartet-style signal-to-noise.
* 15 more plots: UMAP, t-SNE and PCoA maps, scree, heatmap, dendrogram, missing values, mean and variance, MA, QQ, forest, single features, control chart, drift, RSD, replicate agreement, and batch removal against biology. The report uses those that fit the data.
* `correctBatch(method = "ruv3")` (RUV-III) learns what to remove from samples that were measured again in other batches.
* `detectBatch()` warns that `feature_scale` is often wrong with fewer than ten samples in a batch.
* `integrateCells()` with "seurat" or "signac" no longer stops at the 500 MB limit of the future package.
* The licences of code from other projects are in `inst/NOTICE`.
* Vignettes for proteomics and metabolomics on public data.
* ComBat says how many features it left alone, because they have the same value in all samples of some batch.
* A `reference` column about something else, such as a genome, no longer stops `correctBatch()` and `batchReport()`, and
  blank subjects or replicates no longer count as one.
* `batchApp()`, a point-and-click app from file to report, which also writes an R script of the analysis.
* `readOmicsTable()` reads tables written by `write.csv()`.
* Study planning: `planBatches()`, `designEfficiency()`, `groupPower()` and `plotLayout()`.
* Detection: ANOSIM, MMD, PVCA, PERMDISP and variancePartition in `detectBatch()`; `missingByBatch()`,
  `outlierSamples()`, `countBatchTests()`, `qcMetrics()`, `batchPVCA()` and `plotPVCA()`. Reports name unusual samples
  and say when values are missing more often in some batches.
* Internal standards: `standard_mean`, `nomis`, `ccmn` and `bmis`, checked against crmn and the published B-MIS example.
* `plotBatchViolin()`, `plotBatchRidges()`, NMDS maps in `plotBatchEmbedding()`, `plotCombatPrior()` to check the priors of ComBat, `plotContrastChange()` for group differences before against after correction, `plotInteractive()`, and `saveBatchPlot()`, which writes figures in the sizes that journals ask for.
* Figures for benchmarks: `plotScoreboard()`, `plotRanks()`, `plotScores()`, `plotRobustness()` and `plotGallery()`, with `rankScores()` for the ranks behind them.
* `correctBatch(method = "cycombine")`, checked against cyCombine, and a `cytometry` preset with the inverse hyperbolic sine.
* First version: batch detection, correction, held-out comparison, plots and HTML report.
* Readers for MaxQuant, DIA-NN, MS-DIAL and plain tables, and `prepareOmics()` presets for each data type.
* Native SERRF, WaveICA, EigenMS and QC-RFSC, and wrappers for proBatch, sva, Harman, pmp, TIGERr, batchCorr, RUVSeq, ComBat-seq, harmony, fastMNN and Seurat.
* `correctBatch(method = "shrink")` corrects shifts and spread, and leaves data without a batch effect nearly unchanged (experimental).
* `correctBatch(method = "auto")` uses ComBat, which had the lowest error of the established methods in a benchmark whose rules were fixed beforehand. It warns when batch shifts are no larger than their own error.
* `compareMethods()` also scores ComBat on held-out samples.
* `correctBatch()` and `batchReport()` take the settings of each method, shown by `listMethods()`, and accept your own function as the method.
* Reference columns may hold TRUE/FALSE, 1/0 or the words as text; anything else is refused.
* `combat` can adjust to a reference batch, correct shifts only and use nonparametric priors. New: `recombat` for covariates that overlap with each other or with batch, and `longcombat` for repeated samples of the same subjects.
* `correctCounts(method = "conqur")` for microbiome counts, and `percentile` normalisation for case-control studies.
* `scmerge` (scMerge2) for log-expression of single cells, with stable genes as controls.
* `integrateCells(method = "liger")` through rliger, with quantile or centroid alignment.
* Readers for FragPipe, Spectronaut, Proteome Discoverer, Skyline, MSstats, MZmine, XCMS, Progenesis, STAR, HTSeq,
  Salmon, 10x files and folders, BIOM, QIIME 2 exports and FCS files, and `fromObject()` for Seurat, phyloseq,
  MultiAssayExperiment and other objects and `.h5ad` files.
* More methods say when their result needs care, for example when QC precision looks better than it is.
* `listMethods()` also shows scANVI, which runs in the Python package, and says why scGen is not available.
