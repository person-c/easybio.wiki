Firstly, set the ggplot2 theme.

```r
library(Seurat)
library(ggplot2)
library(data.table)

theme_set(theme_classic())
bf <- theme(
  plot.background = element_rect(fill = "white"),
  panel.background = element_rect(fill = "white"),
  axis.text.x = element_text(angle = 60, size = 8),
  text = element_text(size = 8),
  legend.position = "none"
)
```

Then run Seurat pbmc workflow.

```r
pbmc.data <- Read10X(data.dir = "filtered_gene_bc_matrices/hg19/")
pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmc3k", min.cells = 3, min.features = 200)

pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)

pbmc <- NormalizeData(pbmc)
pbmc <- FindVariableFeatures(pbmc)
pbmc <- ScaleData(pbmc)

pbmc <- RunPCA(pbmc)
pbmc <- FindNeighbors(pbmc, dims = 1:10)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pbmc <- RunUMAP(pbmc, dims = 1:10)
DimPlot(pbmc, reduction = "umap", label = TRUE)
```

```r
marker <- FindAllMarkers(pbmc)
fwrite(marker, file.path(savedir, "exampleMarker.csv"))

easybio single cell workflow to annotate cell.

```r
check_marker(marker, 50, "Human", c(1, 5, 7)) |> DotPlot(pbmc, features = _) + scale_x_discrete(guide = guide_axis(angle = 60)) + bf
check_marker(marker, 50, "Human", c(8)) |> DotPlot(pbmc, features = _) + scale_x_discrete(guide = guide_axis(angle = 60)) + bf
check_marker(marker, 50, "Human", c(3)) |> DotPlot(pbmc, features = _) + scale_x_discrete(guide = guide_axis(angle = 60)) + bf
check_marker(marker, 50, "Human", c(0, 2, 4, 6)) |> DotPlot(pbmc, features = _) + scale_x_discrete(guide = guide_axis(angle = 60)) + bf
```

According to the dotplot; We can annotate the clusters as follow
``r
cluster2cell <- easybio::finsert(expression(
  c(1, 5) == "Monocyte",
  c(7) == "DC",
  c(8) == "megakaryocyte",
  c(3) == "B.cell",
  c(0, 2) == "Naive.CD8.T.cell",
  c(4) == "Cytotoxic.T.Cell",
  c(6) == "Natural.killer.cell"
))
cluster2cell <- setNames(cluster2cell, as.character(0:8))

# add annotation to metadata
pbmc@meta.data$anno <- cluster2cell[as.character(Idents(pbmc))]
```

See the ultimate annotation:

```r
DimPlot(pbmc, reduction = "umap", label = TRUE, group.by = "anno")
```

You can get marker for a specific cell using easybio
```r
easybio::get_marker(spc = "Human", cell = c("Monocyte", "Neutrophil"))
```