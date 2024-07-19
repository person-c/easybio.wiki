# GSEA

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


# ORA 

Run ORA.

```r
foraRes <- fora(examplePathways, genes=tail(names(exampleRanks), 200), universe=names(exampleRanks))`r
```

View the result.

```r
# fix the pathway postion in y axis by  padj
foraRes[, pathway := factor(pathway, levels = rev(pathway))]

plotORA(data = foraRes[1:8], x = -log10(padj), y = pathway, size = overlap, fill = 'constant')
```

![ora](https://github.com/user-attachments/assets/50164e97-9f68-4546-b5f5-353bbe217862)
<img src="https://github.com/user-attachments/assets/50164e97-9f68-4546-b5f5-353bbe217862" alt="ora" width="30%"/>





