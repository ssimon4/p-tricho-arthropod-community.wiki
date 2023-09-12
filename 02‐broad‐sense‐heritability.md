## Introduction

This page contains the scripts and instructions for running a linear mixed model and calculating broad-sense heritability of the normally distributed phenotypes in garden surveys.

**Authors of this analysis:** Luke M. Evans (LME), Sandra J. Simon (SJS), and Stephen P. DiFazio (SPD)

### Activate R packages
Analysis packages for linear mixed models, heritability calculation, and significance test. 
```r
library(lme4)
library(RLRsim)
library(spam)
library(msm)
```

### Import data 
Data subsetted to only include genotypes with replicate observations in a single garden survey with Clatskanie 2012 used here as an example.
```r
clatskanie_2012_replicates<-read.csv('Clatskanie2012.csv', header = T)
attach(clatskanie_2012_replicates)
```

### Heritability matrix
Create a matrix object to extract broad-sense heritability statistics from analysis of a specific trait.
```r
H2mat<-matrix(NA,1,5);rownames(H2mat)<-colnames(clatskanie_2012_replicates[12]);colnames(H2mat)<-c("H2","GenoV", "ErrorV", "RLRatio","RLRTpvalue")
```
```r
H2mat
```
```r
                                  H2 GenoV ErrorV RLRatio RLRTpvalue
Tps_adjusted_Harmandia.Cecidomyid NA    NA     NA      NA         NA
```

### Linear mixed model (LME)
```r
fit<-lmer(clatskanie_2012_replicates[,12] ~ (1|Latitude) + (1|Geno))
```

### Broad-sense heritability calculation
```r
Gvar<-VarCorr(fit)$Geno[1,1]
Evar<-sigma(fit)^2
H2<-Gvar/(Gvar+Evar)
H2mat[colnames(geno_trait[7]),1:3]<-c(H2,Gvar,Evar)
```

### Significance test
Using an (exact) restricted likelihood ratio test with simulated values
```r
fit2<-lmer(clatskanie_2012_replicates[,12] ~ Latitude + (1|Geno))
LRTstats<-exactRLRT(fit2)
H2mat[colnames(geno_trait[7]),4]<-LRTstats$statistic
H2mat[colnames(geno_trait[7]),5]<-LRTstats$p.value
```

### Final H2 matrix with saved output
```r
H2mat
```
```r
                                        H2    GenoV   ErrorV  RLRatio RLRTpvalue
Tps_adjusted_Harmandia.Cecidomyid 0.314448 15.01827 32.74248 7.405115     0.0034
```

