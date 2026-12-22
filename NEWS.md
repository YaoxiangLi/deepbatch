# deepbatch 0.99.0

* First version: batch detection, correction, held-out comparison, plots and HTML report.
* Readers for MaxQuant, DIA-NN, MS-DIAL and plain tables, and `prepareOmics()` presets for each data type.
* Native SERRF, WaveICA, EigenMS and QC-RFSC, and wrappers for proBatch, sva, Harman, pmp, TIGERr, batchCorr, RUVSeq, ComBat-seq, harmony, fastMNN and Seurat.
* `correctBatch(method = "auto")` leaves data uncorrected when batch shifts are no larger than their own error.
