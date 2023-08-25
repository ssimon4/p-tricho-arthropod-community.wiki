## Introduction

This page contains the scripts and instructions for permutational analysis pf variance (PERMANOVA) for an individual garden and all 2012 survey gardens.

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
