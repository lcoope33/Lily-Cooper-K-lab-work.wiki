

```bash
getwd()
setwd("C:/blah blah path name”) 

#download packages

source("http://zzlab.net/GAPIT/GAPIT.library.R")
source("http://zzlab.net/GAPIT/gapit_functions.txt")


#Run GAPIT
GAPIT(
  Y = read.table("phenotype.txt", header = TRUE),
  G=read.delim("genotype.hmp.txt", head = FALSE),PCA.total=3,
  model=c("FarmCPU", "BLINK"),
  PCA.3d = TRUE,
)
```