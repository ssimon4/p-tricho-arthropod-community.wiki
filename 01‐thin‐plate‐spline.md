## Introduction

This page contains the scripts and instructions for phenotype spatial data correction using R.

**Authors of this analysis:** Luke M. Evans (LME), Sandra J. Simon (SJS), and Stephen P. DiFazio (SPD)

### Activate R packages for analysis
Package for phenotype spatial correction via fitting a thin plate spline (TPS) surface. 
```r
library(fields)
```

### Import data
Data subsetted to specific survey garden and year for spatial corrections.
```r
raw_data <- read.csv('ArthropodSurveyData.csv', header = T)
july_2012<-subset(raw_data, Year=='Jul-12')
clatskanie_2012<-subset(july_2012, Garden=='Clatskanie')
```

### Create new data object 
Object will be used to save TPS corrected phenotype values to.
```r
geno_trait<- subset(Clatskanie, select=c("Geno","Block", "Row", "Column", "Harmandia.Cecidomyid")) #Subsetting the required columns
attach(geno_trait)
Row<-as.numeric(geno_trait$Row)
Col<-as.numeric(geno_trait$Col)
```

### Fit thin-plate spline (TPS)
Save corrected values to geno_trait data object
```r
fitTps<-Tps(cbind(Row,Col),geno_trait[,5])
geno_trait<-cbind(geno_trait,resid(fitTps),resid(fitTps)+mean(geno_trait[,5]))
colnames(geno_trait)[6:7]<-c(paste('ResidTps_',colnames(geno_trait[5]),sep=""),paste('Tps_adjusted_',colnames(geno_trait[5]),sep=""))
```

### View corrected value output
```r
head(geno_trait)
```

```r
       Geno Block Row Column Harmandia.Cecidomyid ResidTps_Harmandia.Cecidomyid Tps_adjusted_Harmandia.Cecidomyid
1   GW-9804     1  26     35                   72                      45.26271                          52.66720
2  BESC-206     1  29     34                   57                      32.16395                          39.56845
3  BESC-150     1   5     12                   56                      38.39367                          45.79816
4  BESC-877     1  32     22                   55                      39.14132                          46.54581
5  BESC-872     1  29     35                   54                      23.15621                          30.56070
6 HOPF-27-5     1  26      5                   54                      44.88971                          52.29420
```

### Plot phenotype distribution
```r
jpeg(paste("TPS",colnames(geno_trait[5]),".jpg",sep=""), width=7.5, height=7.5, units="in", res=800)
par(mfrow=c(2,2))
plot(fitTps)
dev.off()
```
![TPS surface plot](https://github.com/ssimon4/p-tricho-arthropod-community/blob/main/figures/TPS_surfaceHarmandia.Cecidomyid.jpg?raw=true)

### Plot fit of TPS analysis
```r
jpeg(paste("TPS_surface",colnames(geno_trait[5]),".jpg",sep=""), width=7.5, height=7.5, units="in", res=800)
out.p<-predictSurface(fitTps)
surface(out.p,type="C",xlab="Row",ylab="Col")
dev.off()
```
![TPS fit plot](https://github.com/ssimon4/p-tricho-arthropod-community/blob/main/figures/TPSHarmandia.Cecidomyid.jpg?raw=true)

### Save corrected phenotype values
```r
write.csv(geno_trait,'CorrectedValues.csv',row.names=FALSE)
```
