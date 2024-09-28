
# **Note**: This wiki is outdated, please see the [vignettes](https://cran.r-project.org/web/packages/easybio/vignettes/example-single-cell-annotation.html) or https://doi.org/10.1101/2024.09.14.609619

# Run Seurat pbmc workflow

Firstly, set the ggplot2 theme.

```r
library(Seurat)
library(ggplot2)
library(easybio)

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

<img src="https://github.com/user-attachments/assets/a3b49016-1149-438c-87bf-46e6bd8bbbdb" alt="umap" width="50%" height="50%"/>

# Use cellmarker2.0 to annoatate cluster

To annotate cell, we need find the top genes for each cluster.

```r
marker <- FindAllMarkers(pbmc)
```

Then, we can use the fucntion `check_marker` to help us to annotate each cluster. We look cluser 8 firstly.

```r
check_marker(marker, 50, "Human", c(8)) |> DotPlot(pbmc, features = _) + scale_x_discrete(guide = guide_axis(angle = 60)) + bf
```

```markdown
Key: <cluster>
   cluster        cell_name   markerWith     N
    <fctr>           <char>       <list> <int>
1:       8    Megakaryocyte PF4, PPB....    51
2:       8 Endothelial cell CLDN5, C....    40
3:       8         Platelet PF4, ITG....    14
4:       8  Progenitor cell GATA2, S....     7
5:       8       Fibroblast MYL9, SP....     6
$Megakaryocyte
[1] "PPBP"   "PF4"    "ITGA2B" "MYL9"   "GP9"    "TUBB1"  "NRGN"   "SPARC"  "GNG11"

$Endothelial.cell
[1] "PECAM1" "VWF"    "CDH5"   "CLDN5"  "CD34"   "FLT1"   "ENG"    "KDR"    "PLVAP"
```

<img src="https://github.com/user-attachments/assets/487865c7-74fc-4794-934c-3308581fde84" alt="dopplot_8" width="50%"/>

What happped behind this?

- First, it will match the top 50 genes in cluster 8 in cellMarker2 database.
- Next, the cell count encountered will be caculated for each matched cell, and print the result to help you check the possible cell type for the cluster.
- Finaly, for the top2 cell encounterd, it will return its corresponding top marker in cellMarker2 database with  a list for later dotPot visulization.

Another tip is to check the adjacent cluster simultaneouly since they are similar.

```r
check_marker(marker, 50, "Human", c(1, 5, 7)) |> DotPlot(pbmc, features = _) + scale_x_discrete(guide = guide_axis(angle = 60)) + bf
```
![dotplot_1_5_7](https://github.com/user-attachments/assets/65ccc628-0196-47ff-b0b2-d742646df2a2)

```r
check_marker(marker, 50, "Human", c(3)) |> DotPlot(pbmc, features = _) + scale_x_discrete(guide = guide_axis(angle = 60)) + bf
```

<img src="https://github.com/user-attachments/assets/73830ab7-ea28-4754-bf8c-a71990d23d67" alt="dopplot_3" width="50%"/>

```r
check_marker(marker, 50, "Human", c(0, 2, 4, 6)) |> DotPlot(pbmc, features = _) + scale_x_discrete(guide = guide_axis(angle = 60)) + bf
```

![dotplot_0_2_4_6](https://github.com/user-attachments/assets/30ce4e89-2ec2-4197-b4ef-23869eaf285e)

According to the dotplot; We can annotate the clusters as follow

```r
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


<img src="https://github.com/user-attachments/assets/a3846941-a5af-4421-a4c7-e9292fcb5d59" alt="umap_anno" width="50%"/>

Also, You can get marker for a specific cell using easybio directly.

```r
easybio::get_marker(spc = "Human", cell = c("Monocyte", "Neutrophil"))
```