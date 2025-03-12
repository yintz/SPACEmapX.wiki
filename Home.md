# SPACEmapX Tutorial Page

This page is currently under development and will soon be published as a standard version.


# Introduction
Spatial transcriptomics technology provides in situ whole-transcriptome data localised to high resolution tissue regions. It is beginning to transform our understanding of somatic events underlying the development of cancer, compared with previous bulk RNA or even single cell technology. 

Copy number alterations (CNA) are a common feature of cancer development, and can be used to interrogate clonal phylogenetics in pre-cancer and cancerous cells. inferCNV is a computational method to infer the copy number variations from transcriptomical data. It was initially developed for use in single cell RNAseq data (Patel et al, Science 2014; https://github.com/broadinstitute/infercnv) and we have repurposed it for use with visium spatial transcriptomics, developing a package called spatialinferCNV (https://github.com/aerickso/SpatialInferCNV).

Here we extend this package to incorporate the latest visium spatial transcriptomic chemistries (Visium v2 and Visium HD), providing a guide to undertake the following analyses
1. Selection of appropriate patient-specific reference set
2. Generation of a "global" inferCNV heatmap for multiple sections from a single patient
3. Construction of a unifying heatmap including suitable legends corresponding to section of origin, tissue type and clone membership
4. Deduction of a phylogenetic tree reprentative of the clones demonstrated in step 2 and 3
5. Visualisation of clones in a spatial summary of data

For illustration, we have applied SPACEmapX to 10 patients including both prostate and lymph node tissue. Each patients had approximately 10 sections (11mm or 6.5mmsq), totallying 2million transcriptomical data points (spots). Of note, inferCNV is limited to approximately 40,000 data points for plotting, so we demonstrate how to combine 100,000+ spots from a single patient by random selection of spots from each "clone" to facitate inclusion into a "global heatmap" prior to generation of phylogenetic trees and spatial data visulatisation.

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
![](R/dataset.png)
![Alt text of the image](https://github.com/yintz/SPACEmapX/blob/aade49968c3acd8105eb3e1ad01468de1d30101b/Figures/dataset.png)




[
](https://github.com/yintz/SPACEmapX/blob/aade49968c3acd8105eb3e1ad01468de1d30101b/Figures/dataset.png)
Save this File as "SpatialDataTable.csv"

# Work-Flow
Preparation of data
* Construct matrix of all tissue sections to be analysed
* Include: filename; filesource; section name (e.g. A1, A2, A3, P1, etc); tissue type (e.g. prostate or lymph node)

1. Reference set selection
* run each individual section without Reference.
* fun "twig ID" function for section-specific heatmap
* select the quietest twig for each section.
* merge all quietest twig together and rerun it without reference.
* selected the quietest twig from the result as patient Specific Ref for all. 

![Pt15 Patient Ref location on Pt15 A2](https://github.com/yintz/SPACEmapX/blob/fb1578dc52f8bd97b491c34ec92031f0d9ce74d3/Figures/Pt15A2Ref.png)

The black spots are the Ref, we selected from Pt15 patient.


2. Section-specific clone selection
* run each section using reference set from 1) [check below:pathological interested spots/cluster based spots]
* identify each region with common iCNV features and annotate to candidate clone.
* run "twig ID" function for global clone heatmap
* select different clone using twig number.

N.B. Key requirements to consider a region a 'clone'
> * Same copy number features (part manual visualisation; part dendogram)
> * Located in the same place on Loupe Browser
> * Ten or more spots in that location

3. Global clone selection
* SpaceMapX is used to analyze multiple sections of 10x ST slides. The overall number of spots can be very large clones, making it challenging in terms of memory limitation and computation time. Some organisation-controlled workstations do not allow researchers to install DisplayX to remotely display images, and due to Linux package limitations (such as with the Cairo package(only work with less than 40K spots on PNG output). It's important to find ways to reduce the time and spots size needed to combine all clones and generate a global clone heat map. For large clones with more than 100 spots, we randomly select (**R** function **CloneList <- sample_n(CloneList, 100 + ceiling(total_rows * 0.1))** ) 100 spots and 10% of the total clone spots to represent the clone size differences in default setting.

* combine all clone to plot a global clone heat map.
* identify each region of common iCNV features and assign to candidate clone 
(naming convention: primary clone name = a-z; metastatic clone name = X1, X2, X3 etc)
* re-run iCNV heatmap with clone order forced according to assigned clone names

4. Generate phylogenetic tree

The SPACEmapX generates a phylogenetic file SPACEmapX.preliminary.observations_dendrogram.txt
 to further clone selection and refine.

5. Create spatial visualisations
* Use iCNV .csv file to import to Loupe Browser
* Create spatial visualisation of global clone map for figure generation. 



[[Need to add Figure-ready illustrations for each of 3,4,5 above]]

![image](https://github.com/yintz/SPACEmapX/blob/main/Figures/workflow.png)

[[Need to add better figure - lined up correctly, remove typos, correct flow diagram elements etc]]

## Patient samples
![image](https://github.com/yintz/SPACEmapX/blob/main/Figures/results.png)

## Results Demo
![image](https://github.com/yintz/SPACEmapX/blob/main/Figures/P15.preliminary.png)

## Reference selection
inferCNV analysis needs a Reference zone examine the cancer part to find out the copy number variation. 
Run all samples without Ref to select the quietest area. 

for example, in A2 section, the results is like this.
![image](https://github.com/yintz/SPACEmapX/blob/main/Figures/infercnvGroupWardD15.png)
select all quietest in all section and merge all quietest twig into one CSV file and run CNV analysis again. 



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
devtools::install_github("broadinstitute/infercnv@RELEASE_3_16")

```

``` r
setwd("./Pt2")


``` 
[[Need to explain this better]]

Reads the expression matrix into R
if you have CSV file created as above.
```r
dateable<-read.csv("SpatialDataTable.csv")


```
[[need to explain the composition and construction of this csv file; and if not using then how to proceed to next step without this]]



If you didn't create a CSV file, you can use this to load the data
```r
# importCountData() is a function in SPACEmapX to load gene expression matrix from h5 file and create a column with prefix like A1, A2 A3, et al, to different the where the gene expression belongs to. 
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

```r
A1_Joined_Counts <- MergingCountAndAnnotationData("A1",A1_Histology, A1_ENSBMLID_Counts)
A2_Joined_Counts <- MergingCountAndAnnotationData("A2",A2_Histology, A2_ENSBMLID_Counts)
A3_Joined_Counts <- MergingCountAndAnnotationData("A3",A3_Histology, A3_ENSBMLID_Counts)
A4_Joined_Counts <- MergingCountAndAnnotationData("A4",A4_Histology, A4_ENSBMLID_Counts)
A5_Joined_Counts <- MergingCountAndAnnotationData("A5",A5_Histology, A5_ENSBMLID_Counts)
P1_Joined_Counts <- MergingCountAndAnnotationData("P1",P1_Histology, P1_ENSBMLID_Counts)
P2_Joined_Counts <- MergingCountAndAnnotationData("P2",P2_Histology, P2_ENSBMLID_Counts)
P3_Joined_Counts <- MergingCountAndAnnotationData("P3",P3_Histology, P3_ENSBMLID_Counts)
P4_Joined_Counts <- MergingCountAndAnnotationData("P4",P4_Histology, P4_ENSBMLID_Counts)
LCI1_Joined_Counts <- MergingCountAndAnnotationData("LCI1",LCI1_Histology, LCI1_ENSBMLID_Counts)
LII1_Joined_Counts <- MergingCountAndAnnotationData("LII1",LII1_Histology, LII1_ENSBMLID_Counts)



Counts_joined <- A1_Joined_Counts %>% replace(., is.na(.), 0)
Counts_joined <- Counts_joined %>% column_to_rownames(., var = "Genes")
write.table(Counts_joined, "countMatrix.tsv", sep = "\t")
MergeAllAnnotation<-A1_Joined_Counts
MergedAll_Final <- FinalAnnotations(MergeAllAnnotation, Counts_joined)
write.table(MergedAll_Final, "Annotations.tsv", 
            sep = "\t",
            quote = FALSE, 
            col.names = FALSE, 
            row.names = FALSE)


Ref_infCNV <- infercnv::CreateInfercnvObject(raw_counts_matrix="countMatrix.tsv", 
                                             gene_order_file="./siCNV_GeneOrderFile.tsv",
                                             annotations_file="./Annotations.tsv",
                                             delim="\t",
                                             ref_group_names= NULL,
                                             chr_exclude = c("ChrM"))

Ref_infCNVNoGroup = infercnv::run(Ref_infCNVNoGroup,
                                  cutoff=0.1,
                                  out_dir="./Clone", 
                                  num_threads = 10,
                                  denoise=T,
                                  output_format = "png",
                                  hclust_method='ward.D2',
                                  cluster_by_groups=F,
                                  analysis_mode = "samples",
                                  tumor_subcluster_partition_method = "qnorm",
                                  HMM=F)

```




```r
clustering <- read.dendrogram(file="./Clone/infercnv.preliminary.observations_dendrogram.txt")
clustering_phylo <- as.phylo(clustering)
my.subtrees = subtrees(clustering_phylo)  # subtrees() to subset
png("clustering_phylo.png",width=10000,height=10500, res = 300)
plot(clustering_phylo,show.tip.label = FALSE)
nodelabels(text=1:clustering_phylo$Nnode,node=1:clustering_phylo$Nnode+Ntip(clustering_phylo))
dev.off()
```

after select several twig numbers. put these numbers separated by comma into below functions.
```r
ShowTwigSpotsList(3,5,50,100,2002...etc)
```


Save all cancer clone twigs into csv file. and load it back to CNV plot.
Based on similarity, give clone name in order in CSV file and plot in groups manner. 

```r
Ref_infCNV <- infercnv::CreateInfercnvObject(raw_counts_matrix="countMatrix.tsv", 
                                             gene_order_file="./siCNV_GeneOrderFile.tsv",
                                             annotations_file="./Annotations.tsv",
                                             delim="\t",
                                             ref_group_names= NULL,
                                             chr_exclude = c("ChrM"))

Ref_infCNVNoGroup = infercnv::run(Ref_infCNVNoGroup,
                                  cutoff=0.1,
                                  out_dir="./Clone", 
                                  num_threads = 10,
                                  denoise=T,
                                  output_format = "png",
                                  hclust_method='ward.D2',
                                  cluster_by_groups=G,
                                  analysis_mode = "samples",
                                  tumor_subcluster_partition_method = "qnorm",
                                  HMM=F)

```
This creates the final plot of SPACEmapX results

## Results Demo
![image](https://github.com/yintz/SPACEmapX/blob/main/Figures/P15.preliminary.png)










# Citation

# Funding 



