# GSEA visualization

The original function is from `fgsea` package, I make a little changes to make it look nicer.

```r
library(fgsea)
library(easybio)

data(examplePathways)
data(exampleRanks)
```

Run fgsea.

```r
fgseaRes <- fgsea(pathways = examplePathways, 
                  stats    = exampleRanks,
                  minSize  = 15,
                  maxSize  = 500)
plotGSEA(
  fgseaRes, 
  pathways = examplePathways, 
  pwayname = "5991130_Programmed_Cell_Death", 
  stats = exampleRanks, 
  save = TRUE
)
```
[5991130_Programmed_Cell_Death.pdf](https://github.com/user-attachments/files/16312491/5991130_Programmed_Cell_Death.pdf)

For best visualization, save the plot.


# ORA visualization




