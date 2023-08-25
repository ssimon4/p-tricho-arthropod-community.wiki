## Introduction

This page contains the scripts and instructions for running a linear mixed model and calculating broad-sense heritability of the normally distributed phenotypes in garden surveys.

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
