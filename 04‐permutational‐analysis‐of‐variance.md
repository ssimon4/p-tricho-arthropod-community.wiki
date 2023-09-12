## Introduction

This page contains the scripts and instructions for permutational analysis of variance (PERMANOVA) for an individual garden and all 2012 survey gardens.

**Authors of this analysis:** Sandra J. Simon (SJS) and Stephen P. DiFazio (SPD)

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

### Import data (Clatskanie 2012)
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

### PERMANOVA (Clatskanie 2012)
Columns containing arthropod counts in Clatskanie dataset include 11-27.
```r
Clatskanie2012adonis<-adonis(clatskanie_2012_community[,11:27] ~ Latitude + Geno + as.factor(Block), data=clatskanie_2012_community)
```
```r
Clatskanie2012adonis$aov.tab
```
```r
Permutation: free
Number of permutations: 999

Terms added sequentially (first to last)

                 Df SumsOfSqs MeanSqs F.Model      R2 Pr(>F)   
Latitude          1    0.6736 0.67364  3.0718 0.03237  0.002 **
Geno             29    8.6435 0.29805  1.3591 0.41533  0.005 **
as.factor(Block)  2    0.7484 0.37418  1.7063 0.03596  0.052 . 
Residuals        49   10.7455 0.21930         0.51634          
Total            81   20.8110                 1.00000          
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```

### Import data (all gardens 2012)
Now we will run the same analysis but among all gardens surveyed in 2012. Data used here has been subsetted to only include genotypes with replicate observations.
```r
all_gardens_2012<-read.table(file="AllGardens2012.csv",header=TRUE,sep=",")
attach(all_gardens_2012)
```
```r
colnames(all_gardens_2012)
```
```r
 [1] "idALL"                    "Garden"                  
 [3] "Year"                     "Block"                   
 [5] "Row"                      "Column"                  
 [7] "Geno"                     "Latitude"                
 [9] "Longitude"                "River"                   
[11] "Agromyzid.fly"            "Blotchminer"             
[13] "CC"                       "Chewing.damage"          
[15] "Chrysomela.scripta"       "Gypsonoma"               
[17] "EdgeLeafMiner"            "EdgeFolder"              
[19] "EggMass"                  "HoleDamage"              
[21] "LeafFolder"               "LeafRoller"              
[23] "LeafRollingSpider"        "Phyllocolpa"             
[25] "BottomLeafDamage"         "TopLeafDamage"           
[27] "Phyllocnistis.populiella" "TF"                      
[29] "TF.L"                     "T"                       
[31] "Tip.roller"               "TT.Sp"                   
[33] "Harmandia.Cecidomyid"
```

### PERMANOVA (all gardens 2012)
Columns containing arthropod counts in dataset with all 2012 garden surveys include 11-33.
```r
AllGardensAdonis<-adonis(all_gardens_2012[,11:33] ~ Latitude + Garden + Geno + as.factor(Block), data=all_gardens_2012)
```
```r
AllGardensAdonis$aov.tab
```
```r
Permutation: free
Number of permutations: 999

Terms added sequentially (first to last)

                  Df SumsOfSqs MeanSqs F.Model      R2 Pr(>F)    
Latitude           1     1.730  1.7298   9.614 0.02255  0.001 ***
Garden             2    22.630 11.3149  62.883 0.29504  0.001 ***
Geno              36    10.914  0.3032   1.685 0.14229  0.001 ***
as.factor(Block)   7     2.742  0.3917   2.177 0.03575  0.001 ***
Residuals        215    38.686  0.1799         0.50437           
Total            261    76.702                 1.00000           
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
```