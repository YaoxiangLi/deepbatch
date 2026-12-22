# deepbatch (R)

Detect, correct and report batch effects in omics data, with one interface for
any feature-by-sample matrix on an analysis scale such as log2.

```r
library(deepbatch)
set.seed(1)
se <- syntheticOmics()                      # or your own SummarizedExperiment
detectBatch(se, protected = "group")
se <- correctBatch(se, protected = "group")
plotBatchPCA(se)
batchReport(se, "report.html", protected = "group")
```

Plots return `ggplot` objects; see `?batchPlots` and `?moreBatchPlots`:

```r
plotBatchHeatmap(se, protected = "group")
plotBatchEmbedding(se)                      # UMAP, t-SNE or PCoA
plotControlChart(se)                        # needs run order and shared QC samples
```

From raw data, start with the preset for your field:

```r
se <- readMaxQuant("proteinGroups.txt")     # also readDiann(), readMsdial(), readOmicsTable()
colData(se)$batch <- batch
se <- prepareOmics(se, dataType = "proteomics")
cells <- prepareOmics(counts, meta, "scrna")  # or "scatac"
embedding <- integrateCells(cells)
adjusted <- correctCounts(counts, meta)       # ComBat-seq or RUVSeq
```

`listMethods(available = TRUE)` lists what runs today; the full list also shows
methods that are not available in R, marked "absent". The Python package shares
the same method list, and tests hold both packages to the same numerical results.

Licence: Artistic-2.0.
