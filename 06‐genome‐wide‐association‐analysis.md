## Introduction

This page contains the link to the repository that contains the code and analysis information to run a genome wide association analysis (GWAS) for univariate arthropod traits in the 2012 Clatskanie and 2015 Corvallis trials of _Populus trichocarpa_.

**Authors of this analysis:** Hari B. Chhetri (HBC) and Stephen P. DiFazio (SPD)

### Populus trichocarpa genome

P. trichocarpa reference genome version 3.0: 
https://phytozome-next.jgi.doe.gov/info/Ptrichocarpa_v3_0

Reference publication: 
Tuskan, G.A., Difazio, S., Jansson, S., Bohlmann, J., Grigoriev, I., Hellsten, U., Putnam, N., Ralph, S., Rombauts, S., Salamov, A. and Schein, J., 2006. The genome of black cottonwood, Populus trichocarpa (Torr. & Gray). science, 313(5793), pp.1596-1604. https://doi.org/10.1126/science.1128691

### Activate R packages for analysis
Package for phenotype spatial correction via fitting a thin plate spline (TPS) surface. 
```r
library(lme4)
```

### Single-trait phenotype file
Ran GWAS for arthropod traits using ~6.78 million SNPs for 882 trees at MAF cutoff of 0.05 (i.e. SNPs with MAF<0.05 removed from the analyses).

California trees/genotypes (CA genotypes) were removed from all analyses to avoid the possible confounding effects of population structure. Creation of the phenotype file for analysis completed in R.

Name files
```r
tfam<-read.table("gatk_882_WG_genotypes_biallelic_snps_VQSR_tranches99_maf005_012.tfam")
Bnames<-read.table('id_to_name_882.txt');colnames(Bnames)<-c("JG1","Geno","JGIname")
```

Phenotype fies
```r
Ins<-read.table('clats_richness.txt')
```

Reformatting for only the traits of interest, renaming columns to match
```r
Inspheno<-Ins[,c(1,2)];colnames(Inspheno)<-c("Geno","clats_richness")
```

Creating merged phenotype matrix:
```r
all.pheno<-merge(Inspheno,Bnames,all.y=T)
attach(all.pheno)
```

Creating the phenotype file in the correct order, same as the tfam file:
```r
MAT<-matrix(NA,1,1)
for(j in 1:nrow(tfam)){
	Pn<-which(all.pheno$JGIname==as.character(tfam[j,1]))
	Pmat<-all.pheno[Pn,2]
	PMAT<-rbind(PMAT,Pmat)
}
PFMAT_3col<-cbind(as.character(tfam[,1]),as.character(tfam[,1]),PMAT[-1,1])
PFMAT<- PFMAT_3col[,c(-1,-2)]
write.table(PFMAT,paste(colnames(Inspheno)[2],"_Pheno.txt",sep=""),row.names=FALSE,quote=FALSE,col.names=FALSE)
```

### Genetic relationship matrix
Genome-wide Efficient Mixed Model Association (GEMMA) produces its own genetic relationship matrix for each of the traits separately. Here is the command for running this: 

```r
/group/difazio/apps/gemma-0.94.1/gemma -gk 1 -g /group/difazio/populus/gatk-882/gatk-882/gatk-882_WG_genotypes_biallelic_snps_VQSR_tranches99_imputation_REF.bimbam.gz -p /group/difazio/populus/gatk-882/tps_arthropod/data_tps_arthropod/phenotypes/${phenotype}_Pheno.txt -o tps_arthropod_relatedness_${phenotype}
```

Remember that the .txt file (list_phenotypes.txt here) might need to be converted to unix format if it is already not in that format. Here's the command for converting dos formatted file to unix.  tr -d '\r' < input.file> output.file

### Single-trait GWAS
Command for running genome wide association analysis (GWAS) with GEMMA:
```r
/group/difazio/apps/gemma-0.94.1/gemma -lmm 1 -g /group/difazio/populus/gatk-882/Al_tolerance/gatk-882_${subset}_genotypes_biallelic_snps_VQSR_tranches99_imputation_REF.bimbam -a /group/difazio/populus/gatk-882/Al_tolerance/gatk-882_${subset}_genotypes_biallelic_snps_VQSR_tranches99_imputation_ANNOT.bimbam -p /group/difazio/populus/gatk-882/tps_arthropod/data_tps_arthropod/phenotypes/${phenotype}_Pheno.txt -k /group/difazio/populus/gatk-882/tps_arthropod/data_tps_arthropod/relatedness/tps_arthropod_relatedness_${phenotype}.cXX.txt -maf 0.01 -o gatk-882_${subset}_${phenotype}_tps_arthropod
```

### SNP MAF<0.05
Keep output with SNP MAF<0.05 and columns 1 (SNP name), 8 (effect size) and 11 (Wald_pvalue). The resulting files are .ps files:
```r
ls -1 *_allsubsets.assoc.txt | while read line ; do awk '{if (NR==1 || $7 >= 0.05 && $7 <= 0.95) print $2"\t"$8"\t"$11}' ${line} > ${line%*_allsubsets.assoc.txt}.ps ; done
```

![Clatskanie richness MH plot](https://github.com/ssimon4/p-tricho-arthropod-community/blob/main/figures/clats_richness_GWAS_plot.jpg?raw=true)

![Clatskanie richness qqplot](https://github.com/ssimon4/p-tricho-arthropod-community/blob/main/figures/clats_richness_step_QQ.jpg?raw=true)

### Multi-trait phenotype file
Ran GWAS for arthropod community NMDS positions using ~6.78 million SNPs for 882 trees at MAF cutoff of 0.05 (i.e. SNPs with MAF<0.05 removed from the analyses).

California trees/genotypes (CA genotypes) were removed from all analyses to avoid the possible confounding effects of population structure. Creation of the phenotype file for analysis completed in R.

Name files:
```r
tfam<-read.table("gatk_882_WG_genotypes_biallelic_snps_VQSR_tranches99_maf005_012.tfam")
Bnames<-read.table('id_to_name_882.txt');colnames(Bnames)<-c("JG1","Geno","JGIname")
```

Phenotype files:
```r
Pheno<-read.table('corv_MDS_MV_outlier_removed_MADmethod.txt')
colnames(Pheno)<-c("Geno","MDS1", "MDS2", "MDS3", "MDS4", "MDS5")
```

Creating merged phenotype and PC matrix:
```r
PhPC<-merge(Pheno,Bnames,all.y=T)
attach(PhPC)
all_pheno<- PhPC[c(-1, -8)]
all_pheno<- all_pheno[c(6,1:5)]
```

Multivariate linear regression for gemma covariates:
```r
all_pheno<- all_pheno[order(JGIname),]
assoc.all_pheno<- all_pheno[2:6]
write.table(assoc.all_pheno, "corv_MDS_MV_Pheno.txt", row.names=FALSE, quote=FALSE, col.names=FALSE)
```

### Multi-trait GWAS

Multi-trait GWAS run using the same command as above with the addition of the ”-n ” option which specifies the number of phenotypes to run in the multivariate analysis from the phenotype file.

Option example:
```r
-n [num1] [num2] [num3] [num4] [num5]
```

![Corvallis 2015 community MH](https://github.com/ssimon4/p-tricho-arthropod-community/blob/main/figures/corv_MDS_MV_GWAS_plot.jpg?raw=true)

![Corvallis 2015 community qqplot](https://github.com/ssimon4/p-tricho-arthropod-community/blob/main/figures/corv_MDS_MV_step_QQ.jpg?raw=true)

The top 0.1% of SNPs (based on top 0.1% of p-values) were extracted from analysis along with nearest gene model for final gene association list.