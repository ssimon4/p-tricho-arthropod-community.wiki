## Introduction

This page contains the scripts and instructions for calculating Shannon-Weaver diversity and running a nonmetric-multidimensional scaling (NMDS) analysis for an individual garden and all 2012 survey gardens.

### Activate R packages for analysis
```r
library(vegan)
library(labdsv)
library(ggplot2)
library(ggrepel)
library(plotly)
library(grid)
library(R.devices)
library(goeveg)
library(vegan3d)
library(processx)
library(plot3D)
library(car)
library(rgl)
```

### Import data
Data used here as an example is from the Clatskanie 2012 arthropod surveys and has been subsetted to only include genotypes with replicate observations.
```r
clatskanie_2012_community<-read.table(file="ClatskanieCommunity2012.csv",header=TRUE,sep=",")
attach(clatskanie_2012_community)
```
```r
colnames(clatskanie_2012_community)
```
```r
 [1] "Geno"                     "Latitude"                
 [3] "Longitude"                "River"                   
 [5] "idALL"                    "Garden"                  
 [7] "Year"                     "Block"                   
 [9] "Row"                      "Column"                  
[11] "Agromyzid.fly"            "Blotchminer"             
[13] "CC"                       "Chewing.damage"          
[15] "Chrysomela.scripta"       "Gypsonoma"               
[17] "EdgeLeafMiner"            "EdgeFolder"              
[19] "EggMass"                  "HoleDamage"              
[21] "LeafRoller"               "Phyllocolpa"             
[23] "BottomLeafDamage"         "TopLeafDamage"           
[25] "Phyllocnistis.populiella" "TF"                      
[27] "Harmandia.Cecidomyid" 
```

### NMDS analysis
Columns containing arthropod counts in Clatskanie dataset include 11-27
```r
NMDS5Clats<-metaMDS(insectcommunity[,11:27],k=5,distance="bray")
```
```r
Wisconsin double standardization
Run 0 stress 0.106682 
Run 1 stress 0.1066812 
... New best solution
... Procrustes: rmse 0.0009424693  max resid 0.006869445 
... Similar to previous best
Run 2 stress 0.1066824 
... Procrustes: rmse 0.001068154  max resid 0.007007941 
... Similar to previous best
Run 3 stress 0.1066832 
... Procrustes: rmse 0.001256588  max resid 0.008387305 
... Similar to previous best
Run 4 stress 0.1066822 
... Procrustes: rmse 0.0009515398  max resid 0.006742202 
... Similar to previous best
Run 5 stress 0.1066831 
... Procrustes: rmse 0.001045363  max resid 0.004925082 
... Similar to previous best
Run 6 stress 0.1066823 
... Procrustes: rmse 0.0007087099  max resid 0.004205717 
... Similar to previous best
Run 7 stress 0.1093118 
Run 8 stress 0.1066824 
... Procrustes: rmse 0.0008915908  max resid 0.004837483 
... Similar to previous best
Run 9 stress 0.1066818 
... Procrustes: rmse 0.0006607094  max resid 0.004081229 
... Similar to previous best
Run 10 stress 0.1103118 
Run 11 stress 0.1066817 
... Procrustes: rmse 0.0005322409  max resid 0.003173858 
... Similar to previous best
Run 12 stress 0.1066828 
... Procrustes: rmse 0.00111071  max resid 0.006827668 
... Similar to previous best
Run 13 stress 0.1066828 
... Procrustes: rmse 0.001187134  max resid 0.008010853 
... Similar to previous best
Run 14 stress 0.1067012 
... Procrustes: rmse 0.002764467  max resid 0.01691376 
Run 15 stress 0.1066853 
... Procrustes: rmse 0.001638424  max resid 0.01070771 
Run 16 stress 0.1066899 
... Procrustes: rmse 0.00123904  max resid 0.005867571 
... Similar to previous best
Run 17 stress 0.1066826 
... Procrustes: rmse 0.0005357278  max resid 0.003308485 
... Similar to previous best
Run 18 stress 0.1066816 
... Procrustes: rmse 0.0004574031  max resid 0.003297894 
... Similar to previous best
Run 19 stress 0.1066826 
... Procrustes: rmse 0.0006574115  max resid 0.003201338 
... Similar to previous best
Run 20 stress 0.1068993 
... Procrustes: rmse 0.008358101  max resid 0.04464977 
*** Best solution repeated 15 times
```
### NMDS plot
Create visualization of NMDS analysis and save as pdf in working directory.
```r
NMDSplot = data.frame(MDS1 = NMDS5Clats$points[,1], MDS2 = NMDS5Clats$points[,2], MDS3 = NMDS5Clats$points[,3], MDS4 = NMDS5Clats$points[,4], MDS5 = NMDS5Clats$points[,5])

pdf(file="Clats12-3dPlotFinal.pdf")
scatter3D(NMDSplot$MDS1, NMDSplot$MDS2,NMDSplot$MDS3, theta = 130, bty = "g",
          pch = 20, cex = 2, ticktype = "detailed", colvar = NULL, col="darkred")
dev.off()
```

![Clatskanie 2012 NMDS Plot](https://github.com/ssimon4/p-tricho-arthropod-community/blob/main/figures/Clats12-3dPlotFinal.pdf)