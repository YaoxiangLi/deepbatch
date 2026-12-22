# deepbatch 0.99.0

* `plsda_batch`, `beclear`, `mmuphin` and `signac` through PLSDAbatch, BEclear, MMUPHin and Signac.
* New detection methods: a classifier tested on unseen samples, hidden factors, jumps along the run order (`changePoints()`), replicate ICC and Quartet-style signal-to-noise.
* 15 more plots: UMAP, t-SNE and PCoA maps, scree, heatmap, dendrogram, missing values, mean and variance, MA, QQ, forest, single features, control chart, drift, RSD, replicate agreement, and batch removal against biology. The report uses those that fit the data.
* First version: batch detection, correction, held-out comparison, plots and HTML report.
* Readers for MaxQuant, DIA-NN, MS-DIAL and plain tables, and `prepareOmics()` presets for each data type.
* Native SERRF, WaveICA, EigenMS and QC-RFSC, and wrappers for proBatch, sva, Harman, pmp, TIGERr, batchCorr, RUVSeq, ComBat-seq, harmony, fastMNN and Seurat.
* `correctBatch(method = "shrink")` corrects shifts and spread, and leaves data without a batch effect nearly unchanged (experimental).
* `correctBatch(method = "auto")` uses ComBat, which had the lowest error of the established methods in a benchmark whose rules were fixed beforehand. It warns when batch shifts are no larger than their own error.
* `compareMethods()` also scores ComBat on held-out samples.
* More methods say when their result needs care, for example when QC precision looks better than it is.
