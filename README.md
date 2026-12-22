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

`listMethods(available = TRUE)` lists what runs today; the full list also shows
planned methods. The Python package shares the same method list, and tests hold
both packages to the same numerical results.

Licence: Artistic-2.0.
