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


## Patient samples
![image](https://github.com/yintz/SPACEmapX/blob/main/Figures/results.png)



## Reference selection
inferCNV analysis needs a Reference zone examine the cancer part to find out the copy number variation. 

we use 
 

### Clusters spots based method

### Pathology annotation spots based method

# 10X ST HD slides copy number variation methods

# Citation

# Funding 



