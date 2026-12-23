# deepbatch

Find and remove batch effects in any kind of omics data, look at them, and write
a report. There is a [Python package](https://github.com/YaoxiangLi/deepbatch-python) of the same name with the same
methods, and tests hold both to the same numbers.

```r
BiocManager::install("deepbatch")
```

```r
library(deepbatch)
set.seed(1)
se <- syntheticOmics()                              # or your own SummarizedExperiment
detectBatch(se, protected = "group")                # is there a batch effect?
se <- correctBatch(se, protected = "group")         # remove it, keep the group differences
plotBatchPCA(se)
batchReport(se, "report.html", protected = "group") # all of it in one file
```

`protected` names the biology to keep. If batch and biology cannot be separated,
`correctBatch()` stops and says so.

No code? `batchApp()` opens an app that goes from files to report, and writes an
R script of what you did.

| I want to | Look at |
|---|---|
| read my files | `?readers`, `?readCounts`, `?read10x`, `?fromObject` |
| prepare raw data | `?prepareOmics`, with presets for ten kinds of data |
| know which method fits | `?suggestMethods`, `?listMethods` |
| compare methods on my data | `?compareMethods` |
| work with counts or single cells | `?correctCounts`, `?integrateCells` |
| find odd samples or gaps | `?outlierSamples`, `?missingByBatch` |
| make figures | `?batchPlots`, `?moreBatchPlots`, `?extraBatchPlots` |
| plan a study | `?planBatches`, `?designEfficiency` |

The vignettes hold a general introduction and tutorials for proteomics and
metabolomics on public data.

Corrected values suit plots, clustering and prediction. To test which features
differ between groups, keep the original data and put batch in the model.

Assisted-by: Claude Code (Anthropic). Most of the code, tests and documentation was written with this AI tool under the
direction of the maintainer, who is responsible for the package. The methods `waveica` and `cycombine` are ported from
WaveICA and cyCombine; `recombat` and `longcombat` follow reComBat and longCombat. Their licences are in `inst/NOTICE`.

Licence: Artistic-2.0.
