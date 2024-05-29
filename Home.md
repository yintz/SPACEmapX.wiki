# SPACEmapX Tutorial Page

It is on development stages and will soon be publish as a standard version.


# Introduction
Spatial transcriptomics technology provides histology images with transcriptomic data.it revelotionaized the cancer research compared with single cells and bulk RNA technology without knowing cancer image. 

Copy number variation is a common pattern seen in cancer development. it is rare in other types of diseases. 

inferCNV is computational methods to infer the copy number variations using transcriptomical data. 

we developed this package (spatialinferCNV) to using inferCNV method adopted into spatial transcriptomical slides.

Now, we have 10 patients and each patients has around 10 slides with total 2million transcriptomical data. the spatialinferCNV package can not coop with multiple samples. so we developed this new packages called SpaceMapX.


SpaceMapX also include the methods to work with 10x ST HD slides. 
the methods is in below. 



# Quick Start
spatial transcriptomics copy number variation needs gene expression matrix and annotation file for each spots. 
they name as filtered_feature_bc_matrix.h5 and csv files(exported from loupe browser(all data points annotated by pathologist or other methods to tell the difference of the different dataset.)

# Software Requirements 
R,  
Loupe browser,  
workstation(either Windows/linux based)  



# Data requirement
for multiple samples analysis, it needs a csv file build by users to have these information as input.
![](man/DataDemo.png)
![](https://github.com/yintz/SPACEmapX/tree/3aa863eb1cc5eb2c51a320bec94889f7e506eca9/man)
![](R/DataDemo.png)
![Alt text of the image](https://github.com/yintz/SPACEmapX/blob/e6ac25ed7703291154ab63e4ce0d3cd9a9ec149a/R/DataDemo.png)

[
](https://github.com/yintz/SPACEmapX/blob/e6ac25ed7703291154ab63e4ce0d3cd9a9ec149a/R/DataDemo.png)


# Working Flow
summaries all data needed.

run each individual section without Reference.

select the quietest twig for each section.

merge all quietest twig together and rerun it without reference.

selected the quietest twig from the result as patient Specific Ref for all. 

run each section (check below:pathological interested spots/cluster based spots) again with this reference and select different clone using twig number.

select each clone, combined all clone to plot the global clone heat map.

re-arrange all the clones in order and merge the same clones

based on CNV status, set clone name a-z and X 1 2 3 etc for metastasis clones.

using the clone CSV file and load into loupe browser to make global clone map for illustration. 

## Patient samples
![image](https://github.com/yintz/SPACEmapX/blob/main/Figures/results.png)



## Reference selection
inferCNV analysis needs a Reference zone examine the cancer part to find out the copy number variation. 



### Clusters spots based method
for 10x FFPE V2 slides, 11mm has around 14k spots,(It is a time-consuming job for pathologies to annotate all spots for benign, cancer stages, stroma, etc).and in this test, normally, it requires many sections, like several from prostate local cancer. several lymph nodes sections. it is even harder for most of lab. if you don't have such requirement, you can run analysis based on cluster and gene expression.



### Pathology annotation spots based method
if you have pathlogist to annotate all spots for each section. we recommended to have multiple pathologists to annotate and compare the different spots for double verification.

based on this pathologist annotation, it has more accurate spots and less number of spots to reduce the computation power.


# 10X ST HD slides copy number variation methods

10x FFPE V2 HD is the high resolution HD, it contains more than 42 million 2um square. the barcode naming system has changed and also the size of the expression matrix is around 92G high, so I recommend to use a workstation has at least 200G memory to handle the data.

because of the reading is relatively low in each 2um square now. I removed the criteria UMI count >500. 


I use 8um H5 expression matrix(contain loupe browser file) as input file. based on this, we can change to magnitude of 8um, like 16um 24um etc. I also created a function change the size of bin.

# Script

``` r
install.packages("remotes")
remotes::install_github("yintz/SPACEmapX")

library(devtools)
library(ape)
library(phylogram)
library(tidyverse)
library(preprocessCore)

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(remotes)
library(devtools)
library(ape)
library(phylogram)
library(tidyverse)

library(hdf5r)
library(Cairo)
library(infercnv)
```

``` r
setwd("./Pt2")
``` 

# # reads the expression matrix into R
```r
A1_ENSBMLID_Counts<-ImportCountData("A1", "./A1/filtered_feature_bc_matrix.h5")
A2_ENSBMLID_Counts<-ImportCountData("A2", "./A2/filtered_feature_bc_matrix.h5")
A3_ENSBMLID_Counts<-ImportCountData("A3", "./A3/filtered_feature_bc_matrix.h5")
A4_ENSBMLID_Counts<-ImportCountData("A4", "./A4/filtered_feature_bc_matrix.h5")
A5_ENSBMLID_Counts<-ImportCountData("A5", "./A5/filtered_feature_bc_matrix.h5")
P1_ENSBMLID_Counts<-ImportCountData("P1", "./P1/filtered_feature_bc_matrix.h5")
P2_ENSBMLID_Counts<-ImportCountData("P2", "./P2/filtered_feature_bc_matrix.h5")
P3_ENSBMLID_Counts<-ImportCountData("P3", "./P3/filtered_feature_bc_matrix.h5")
P4_ENSBMLID_Counts<-ImportCountData("P4", "./P4/filtered_feature_bc_matrix.h5")
LCI1_ENSBMLID_Counts<-ImportCountData("LCI1", "./LCI1/filtered_feature_bc_matrix.h5")
LII1_ENSBMLID_Counts<-ImportCountData("LII1", "./LII1/filtered_feature_bc_matrix.h5")


A1_Histology <- ImportHistologicalAnnotations("A1", "./A1/A1.csv")
A2_Histology <- ImportHistologicalAnnotations("A2", "./A2/A2.csv")
A3_Histology <- ImportHistologicalAnnotations("A3", "./A3/A3.csv")
A4_Histology <- ImportHistologicalAnnotations("A4", "./A4/A4.csv")
A5_Histology <- ImportHistologicalAnnotations("A5", "./A5/A5.csv")
P1_Histology <- ImportHistologicalAnnotations("P1", "./P1/P1.csv")
P2_Histology <- ImportHistologicalAnnotations("P2", "./P2/P2.csv")
P3_Histology <- ImportHistologicalAnnotations("P3", "./P3/P3.csv")
P4_Histology <- ImportHistologicalAnnotations("P4", "./P4/P4.csv")
LCI1_Histology <- ImportHistologicalAnnotations("LCI1", "./LCI1/LCI1.csv")
LII1_Histology <- ImportHistologicalAnnotations("LII1", "./LII1/LII1.csv")
``` 

# Citation

# Funding 



