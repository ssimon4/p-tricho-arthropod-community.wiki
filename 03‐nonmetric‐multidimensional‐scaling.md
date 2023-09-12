## Introduction

This page contains the scripts and instructions for calculating Shannon-Weaver diversity and running a nonmetric-multidimensional scaling (NMDS) analysis for an individual garden and all 2012 survey gardens.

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

### Shannon-Weaver Diversity calculation (Clatskanie 2012)
Columns containing arthropod counts in Clatskanie dataset include 11-27. Diversity values will be in same order as genotypes in input file.
```r
shannon<-diversity(clatskanie_2012_community[,11:27],index="shannon")
write.table(file="ClatskanieShannon2012.csv", shannon, sep =",", row.names=TRUE)
```
```r
shannon
```
```r
 [1] 1.5857708 1.4900936 1.1725315 1.3904258 1.0209608 1.4629538 0.6365142 1.5808185 0.7300592 1.4677339 1.3760553 1.7670092
[13] 1.4377014 1.5229551 0.9074683 1.5607104 1.4306853 0.0000000 1.3176482 1.3545811 1.3421257 1.6539705 1.5444795 1.6343596
[25] 1.7519264 1.8412019 1.2996510 1.4005110 1.5092734 1.3296613 1.5256715 1.5530014 1.2130076 1.8095143 1.8937250 1.0114043
[37] 1.5808185 1.5595812 1.2342679 1.8422069 1.5444795 1.0296530 1.3296613 1.2406843 0.8815937 1.3005501 1.2057895 1.5047883
[49] 1.8095143 1.3806608 0.6108643 0.9251291 0.9502705 1.1648729 1.4898488 1.5595812 1.3035524 1.6740143 0.8617901 0.9950270
[61] 0.4045099 1.3588858 1.3421132 0.0000000 1.6162824 1.5792331 1.7351265 1.5489739 1.5465987 1.0821955 0.9371559 0.8979457
[73] 1.3360074 0.9908354 1.1021950 1.4708085 1.3316643 1.3321790 1.4690345 0.9563572 1.0027183 1.6957425
```

### NMDS analysis (Clatskanie 2012)
Columns containing arthropod counts in Clatskanie dataset include 11-27.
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
### NMDS plot (Clatskanie 2012)
Create visualization of NMDS analysis and save as pdf in working directory.
```r
NMDSplot = data.frame(MDS1 = NMDS5Clats$points[,1], MDS2 = NMDS5Clats$points[,2], MDS3 = NMDS5Clats$points[,3], MDS4 = NMDS5Clats$points[,4], MDS5 = NMDS5Clats$points[,5])

pdf(file="Clats12-3dPlotFinal.pdf")
scatter3D(NMDSplot$MDS1, NMDSplot$MDS2,NMDSplot$MDS3, theta = 130, bty = "g",
          pch = 20, cex = 2, ticktype = "detailed", colvar = NULL, col="darkred")
dev.off()
```
![Clatskanie 2012 NMDS Plot](https://github.com/ssimon4/p-tricho-arthropod-community/blob/main/figures/Clats12-3dPlotFinal.jpeg?raw=true)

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

### NMDS analysis (all gardens 2012)
Columns containing arthropod counts in dataset with all 2012 garden surveys include 11-33.
```r
NMDS4All2012<-metaMDS(all_gardens_2012[,11:33],k=4,distance="bray")
```
```r
Square root transformation
Wisconsin double standardization
Run 0 stress 0.1025187 
Run 1 stress 0.1039631 
Run 2 stress 0.1025173 
... New best solution
... Procrustes: rmse 0.0004234599  max resid 0.005845565 
... Similar to previous best
Run 3 stress 0.1042453 
Run 4 stress 0.1040846 
Run 5 stress 0.1024519 
... New best solution
... Procrustes: rmse 0.0050115  max resid 0.07789733 
Run 6 stress 0.1040575 
Run 7 stress 0.1025188 
... Procrustes: rmse 0.005020734  max resid 0.07805528 
Run 8 stress 0.1024184 
... New best solution
... Procrustes: rmse 0.006133539  max resid 0.0730525 
Run 9 stress 0.1040837 
Run 10 stress 0.1024247 
... Procrustes: rmse 0.005407977  max resid 0.07436334 
Run 11 stress 0.1024264 
... Procrustes: rmse 0.005346563  max resid 0.07420281 
Run 12 stress 0.1028772 
... Procrustes: rmse 0.01017308  max resid 0.08367543 
Run 13 stress 0.10394 
Run 14 stress 0.1039146 
Run 15 stress 0.1039479 
Run 16 stress 0.1040142 
Run 17 stress 0.1038633 
Run 18 stress 0.1024238 
... Procrustes: rmse 0.005516543  max resid 0.07424389 
Run 19 stress 0.1024297 
... Procrustes: rmse 0.005753713  max resid 0.0777838 
Run 20 stress 0.1024467 
... Procrustes: rmse 0.006260656  max resid 0.07760004 
*** Best solution was not repeated -- monoMDS stopping criteria:
    13: no. of iterations >= maxit
     6: stress ratio > sratmax
     1: scale factor of the gradient < sfgrmin
```

### NMDS plot (all gardens 2012)
Create visualization of NMDS analysis and save as pdf in working directory.
```r
NMDS4All2012<-metaMDS(all_gardens_2012[,11:33],k=4,distance="bray") # Dimensions = 3, Stress = 0.10
NMDSAllPlot = data.frame(MDS1 = NMDS4All2012$points[,1], MDS2 = NMDS4All2012$points[,2], MDS3 = NMDS4All2012$points[,3])

pdf(file="AllGardens12-3dPlotFinal.pdf")
scatter3D(NMDSAllPlot$MDS1, NMDSAllPlot$MDS2,NMDSAllPlot$MDS3, theta = 130, bty = "g",
          pch = 20, cex = 2, ticktype = "detailed", colvar = NULL, col= all_gardens_2012$Color)
dev.off()
```
![All Gardens NMDS Plot](https://github.com/ssimon4/p-tricho-arthropod-community/blob/main/figures/AllGardens12-3dPlotFinal.jpeg?raw=true)

### Create interactive 3D plot
```r
fig <- plot_ly(NMDSAllPlot, x = NMDSAllPlot$MDS1, y = NMDSAllPlot$MDS2, z = NMDSAllPlot$MDS3, color = all_gardens_2012$Garden, colors = c('#2345d8', '#990d0d', '#ceae25'))
fig <- fig %>% add_markers()
fig <- fig %>% layout(scene = list(xaxis = list(title = 'NMDS Axis 1'),
                                   yaxis = list(title = 'NMDS Axis 2'),
                                   zaxis = list(title = 'NMDS Axis 3')))
```
