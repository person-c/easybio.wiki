# GEO data download

Please use the `downlod_geo` to download the GEO dataset.

```r
library(easybio)

x <- download_geo('gseid')
```

It will return a list with count data, sample data and genes data.

# Limma-voom workflow for RNA-seq workflow

There are there function designed to this workflow.

```r
x <- dgeList(count, sample.info, feature.info)
x <- dprocess.DGEList(x, group.column, min.count)
x <- limmaFit(x, group.column)
```

See details behind this in [RNA-seq analysis is easy as 1-2-3 with limma, Glimma and edgeR](https://doi.org/10.12688/f1000research.9005.3).

Then, visualize the differential genes by `plotVolcano`

```r
# See the helppage to learn the arguments.
?plotVolcano
```