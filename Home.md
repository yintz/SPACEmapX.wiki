<img src="https://github.com/SPACEgroupX/SPACEmapX/blob/1a223323b56927bec548bd69bb6c846cb4897143/Guide_Figures/QMUL_BCI_logo.png" height="75" /> <img src="https://github.com/SPACEgroupX/SPACEmapX/blob/97bdd80e60785a1d2529439faa2f95d58eb5ff8c/Guide_Figures/updated_Oxford_logo.jpeg" height="75"/> <img src="https://github.com/user-attachments/assets/3615186f-6b02-4df3-a012-afe77714044a" height="75" /> <img src="https://www.spatialresearch.org/wp-content/uploads/2019/09/str-logo-spatial_research_3@2x.png" height="75" /> <img src="https://github.com/SPACEgroupX/SPACEmapX/blob/7855a5e0b84f8b894d832fa9ef5acf7abe7e827a/Guide_Figures/SciLifeLab_logo.png" height="75" />

# SPACEmapX workflow wiki

This page documents the main stages of the SPACEmapX workflow for analysing CNV profiles of data from spatial transcriptomics platforms, in order to determine clonal relationships in solid cancers. 

We would like to express huge thanks to the team at Broad institute who created the inferCNV package used during this pipeline (github.com/broadinstitute).


## Code and example data
The R code present at practise_dataset/minimal_functioning_pipeline.R can be used out-of-the-box, to run the practise_dataset data. 

Users are reccomended to use the mamba virtual environment manager (mamba.readthedocs.io). For which, the practise_dataset/SPACEmapX_mamba_env.yml environment file can be used to easily to install all neccessary packages using "mamba env create -f environment.yml"

The practise dataset includes all required raw data for Patient 20, composed of 7 10x Genomics Visium V2 spatial transcriptomic sections. Along with histology annotations, the siCNV_GeneOrderFile.tsv needed to run inferCNV and some additional files (practise_dataset/clone_splits) required to generate the final clone calls which are explained in more depth throughout the guide below.
 
This pipeline is based on InferCNV v1.22.0 and Seurat v5.0.3, alongisde heavy use of tiydverse v2.0.0 and ggplot2 v3.5.2 with viridis v0.6.5 colour palette.



## Pipeline overview
The table & schematic below summarises the full pipeline, from input Visium data and spot-wise histology annotations through to clone refinement, clonal-tree construction, and spatial clone visualisation.

| Step | Purpose | Main output |
|---|---|---|
| Step1 | Load section-level Visium count matrices, spatial images, and spot-wise histology annotations. | A merged Seurat object containing all sections for one patient, plus matched histology metadata. |
| Step2 | Select the cleanest unaltered benign epithelial reference set. | Set of reference spots for downstream inferCNV runs. |
| Step3 | Cluster epithelial barcodes using inferCNV output. | Initial clone groupings derived from copy-number signal. |
| Step4 | Refine clone assignments. | Final clone labels with unique CNA signal and spatial plausibility. |
| Step5 | Overlay clone calls onto spatial sections. | Spatial maps showing clone distribution across neighbouring tissue sections. |
| Step6 | Generate a clone tree. | Hierarchical clone ordering based on manually assessed major CNAs. |

![SPACEmapX workflow](https://github.com/SPACEgroupX/SPACEmapX/blob/547fe499152a9e925e488d8abcac92eae0f0d865/Guide_Figures/Pipeline_Overview_June26.png)

---

# Step 0 - Set packages and paths

```r
set.seed(365)
options(scipen = 100) # required for large inferCNV runs, forces R to save small numbers as decimal instead of scientific
library(tidyverse)
library(Seurat)
library(infercnv)
library(viridis)
sessionInfo()
# R version 4.4.3 (2025-02-28)
# Other attached packages: viridis_0.6.5, viridisLite_0.4.3, infercnv_1.22.0, Seurat_5.0.3, SeuratObject_5.1.0, sp_2.2-0, lubridate_1.9.4, forcats_1.0.0, stringr_1.6.0, dplyr_1.2.1, purrr_1.2.2, readr_2.1.5, tidyr_1.3.2, tibble_3.3.1, ggplot2_4.0.2, tidyverse_2.0.0

path = "~/SPACEmapX_github/pt20_practise_dataset/outputs"
data_input_path = "~/SPACEmapX_github/pt20_practise_dataset/input_data/Prostate_and_Lymph_nodes"
histology_input_path = "~/SPACEmapX_github/pt20_practise_dataset/input_data/histology_annotations"
gene_order_file_path = "~/SPACEmapX_github/pt20_practise_dataset/input_data/siCNV_GeneOrderFile.tsv"

patient_name <- "20"

  out_dir <- file.path(path, "inferCNV_output")
  out_dir_noRef <- file.path(path, "inferCNV_output_noRef")
  out_dir_clonal <- file.path(path, "inferCNV_output_clonal")
  inputs_dir <- file.path(path, "..", "inputs")
  gene_order_file_path = file.path(inputs_dir,"siCNV_GeneOrderFile.tsv")

  dirs <- c(out_dir,
          out_dir_noRef,
          file.path(out_dir_clonal, "initial_clone_sampled"),
          file.path(out_dir_clonal, "initial_clone_NotSampled"))
  invisible(sapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

# ------------------------------------------------------------------------------

section_names <- c("A1","A2","P1","P2", "LII1", "Bi2", "Bi1.3")
file_location <- c("V52L25-313_A_PROA120_A1", "V52L25-399_A_PROA120_A2",
                     "V52L25-348_B_PROA120_P1", "V52L25_348_A_PROA120_P2",
                     "V42L05-383_A1_PROA120_LII1",
                     "V52L25-347_A_PROA120_Bi2", "V52L25-347_B_PROA120_Bi1-3")
histologyannotations_file_list <- c("A1_20_histology", "A2_20_histology",
                                      "P1_20_histology", "P2_20_histology",
                                      "LII1_20_histology",
                                      "Bi2_20_histology", "Bi1-3_20_histology")
```

---

# Step 1 — Input data

Step 1 imports the raw spatial transcriptomics inputs for each Visium section and aligns them with spot-wise histology annotations. The output is a patient-level Seurat object containing all sections, with every barcode renamed into a globally unique format so that downstream inferCNV and spatial plotting steps can track each spot unambiguously.

The code assumes that each patient has one or more Visium sections, and that each section has:
1. a 10x Genomics `filtered_feature_bc_matrix.h5` count matrix;
2. a matching `spatial/` folder containing the tissue image and spatial coordinate files;
3. a section-specific histology annotation `.csv` file containing barcode-level labels.

There are 3 inputs generated here to be used downstream, 1) a combined dataframe of histology per barcode (histology_annotations), 2) a seurat object of with RNA data from all sections combined (seurat_object), 3) a list of seurat object with RNA data and spatial images (seurat_visium_list)

```r                                      
histology_annotations <- data.frame(Barcode = character(), Histology = character(), stringsAsFactors = FALSE)
seurat_visium_list <- list()
seurat_list <- list()

for (sn in seq_along(section_names)){
  message(section_names[sn])

  ## Load visium RNA data
  count_matrix <- Read10X_h5(file.path(data_input_path, file_location[sn], "filtered_feature_bc_matrix.h5"), use.names = FALSE)
  colnames(count_matrix) <- paste0(patient_name, "_", section_names[sn], "_", colnames(count_matrix))
  colnames(count_matrix) <- gsub("-", ".", colnames(count_matrix))
  
  ## Load histology
  histology_annotations_section <- read.csv(file.path(histology_input_path, paste0(histologyannotations_file_list[sn],".csv")))
  colnames(histology_annotations_section) <- c("Barcode", "Histology")
  histology_annotations_section$Barcode <- paste0(patient_name, "_", section_names[sn], "_", histology_annotations_section$Barcode)
  histology_annotations_section$Barcode <- gsub("-", ".", histology_annotations_section$Barcode)
  rownames(histology_annotations_section) <- histology_annotations_section$Barcode
  histology_annotations_section <- histology_annotations_section[colnames(count_matrix),]
  histology_annotations <- rbind(histology_annotations, histology_annotations_section)
  
  ## Create seurat object of only RNA data
  seurat_list[[sn]] <- CreateSeuratObject(count_matrix, min.cells = 0, min.features = 0,
                                       assay = "Spatial", names.delim = "_", names.field = 2, 
                                       meta.data = histology_annotations_section)
  
  ## Load image data and generate new seurat object with both image and RNA
  seurat_visium_image <- Read10X_Image(file.path(data_input_path, file_location[sn], "spatial"), image.name = "tissue_lowres_image.png",
                                       assay = "Spatial", slice = "slice1",
                                       filter.matrix = TRUE, image.type = "VisiumV2")
  
  seurat_visium <- Load10X_Spatial(file.path(data_input_path, file_location[sn]),
    filename = "filtered_feature_bc_matrix.h5",
    assay = "Spatial", slice = "slice1",
    filter.matrix = TRUE, to.upper = FALSE,
    image=seurat_visium_image)
  seurat_visium <- RenameCells(seurat_visium, new.names = paste0(patient_name, "_", section_names[sn], "_", colnames(seurat_visium)))
  seurat_visium <- RenameCells(seurat_visium, new.names = gsub("-", ".", colnames(seurat_visium)))
  seurat_visium_list[[sn]] <- seurat_visium
}
seurat_object <- merge(seurat_list[[1]], y = seurat_list[-1])
seurat_object[["Spatial"]] <- JoinLayers(seurat_object[["Spatial"]])

seurat_object <- subset(x = seurat_object, subset = nCount_Spatial > 1000)
seurat_object <- subset(x = seurat_object, subset = nFeature_Spatial > 500)

saveRDS(seurat_object, file.path(path, "seurat_object.RDS"))
write.csv(histology_annotations, file.path(path, "annotations_combined.csv"))
```

---

# Step 2 — Reference selection

Step 2 selects a clean benign epithelial reference population for downstream inferCNV analysis. 

Step 2 involves 3 tasks: A) running inferCNV without a reference on only the epithelial benign barcodes, B) scoring each spot for inferCNV copy-number signal using a sum of squares, as an approximation of the total number of gains & losses, C) using iterative K-means clustering to identify a low-CNVscore subcluster that is still large enough to serve as a robust reference



The function below assists with running inferCNV by combining the first step (CreateInfercnvObject) with the major step (run). Within inferCNV there are many parameters that can be changed and this function highlights the most important. 

N.B. If your sample is very large (over ~50,000 barcodes being inputted into inferCNV), then inferCNV struggles with the internal plotting. To overcome this, you can run with no_plot=TRUE and then use the partial outputs to generate the inferCNV heatmap using ComplexHeatmap (this is discussed in further detail at the end of this guide)
```r
  run_infercnv_pipeline <- function(
    raw_counts_matrix_path,
    annotations_path,
    out_dir,
    ref_group_names     = NULL,
    cluster_by_groups   = FALSE,
    resume_mode         = FALSE,
    k_obs_groups        = 1
  ) {
    inferCNV_obj <- infercnv::CreateInfercnvObject(
      raw_counts_matrix = raw_counts_matrix_path,
      annotations       = annotations_path,
      gene_order_file   = gene_order_file_path,
      delim             = "\t",
      ref_group_names   = ref_group_names,
      chr_exclude       = c("chrM", "chrY")
    )
    inferCNV_obj <- infercnv::run(
      inferCNV_obj,
      cutoff              = 0.1,
      out_dir             = out_dir,
      num_threads         = 10,
      save_rds            = FALSE,
      window_length       = 101,
      denoise             = TRUE,
      useRaster           = TRUE,
      hclust_method       = "ward.D2",
      cluster_by_groups   = cluster_by_groups,
      resume_mode         = resume_mode,
      k_obs_groups        = k_obs_groups,
      plot_probabilities  = FALSE,
      inspect_subclusters = FALSE,
      write_phylo         = TRUE,
      analysis_mode       = "samples",
      no_plot = FALSE
    )
    message("inferCNV run complete")
    invisible(inferCNV_obj)
  }
```


## Step 2A) Running inferCNV without a reference on only the epithelial benign barcodes
```r
seurat_iCNV_object_benign <- subset(seurat_object, subset = Histology == "Benign") ## Select barcodes from reference group

data.table::fwrite(as.matrix(seurat_iCNV_object_benign[["Spatial"]]$counts), file.path(out_dir_noRef, "final_counts_benign_noRef.tsv"), sep = "\t", quote = TRUE, row.names = TRUE)
write.table(seurat_iCNV_object_benign@meta.data[,c("Barcode","Histology")], file.path(out_dir_noRef, "final_annotations_benign_noRef.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

message("infercnv for reference selection starting")
inferCNV_object_benign <- run_infercnv_pipeline(
  raw_counts_matrix_path = file.path(out_dir_noRef, "final_counts_benign_noRef.tsv"),
  annotations_path       = file.path(out_dir_noRef, "final_annotations_benign_noRef.tsv"),
  out_dir                = out_dir_noRef,
  cluster_by_groups      = FALSE,
  resume_mode            = TRUE
)
```


## Step 2B) calculating the sum of the squares as an approximate inferCNV score for the total number of gains & losses
```r
express_data <- inferCNV_object_benign@expr.data # extract raw inferCNV output data

CNVscore <- colMeans((express_data - 1)^2) # center the raw data around 0 by minusing 1 (a double loss is now represented by -1), then calculate the of square of differences. Theroetically, a double loss/gain now equals 1, and a single gain/loss equals 0.25. These are then summed per barcode to give the CNVscore
```


## Step 2C) selecting the reference barcodes
Applying an iterative kmeans clustering alongside a local minimum (valley) approach to determine the correct number of Kmeans clusters needed in order to achieve 1 cluster with a relatively low inferCNV score, prioritising a clean reference first but then still aiming for as large of a reference as possible.
```r
k_window = 3                        # size of valley (compares to the neighbouring 3 k's) - default=3
min_size = 0.1 * ncol(express_data) # Minimum size of reference = 10% of benign - default=10%=0.1
k = 2                               # Starting K value - default=2

stat <- tibble()
kres <- list()
## Loop through kmeans ref selection
while (k <= 40) { # hard stop at k=40
  message("Running k = ", k)
  set.seed(365)
  km <- kmeans(t(express_data), centers=k, nstart = 1)
  
  score_barc <- tibble(barcode = colnames(express_data), cluster = factor(km$cluster, levels = 1:k), cnv = CNVscore)
  
  score_clust <- score_barc %>% group_by(cluster) %>%
    summarize(avg  = mean(cnv), size = n(), .groups = "drop")
  
  best_clust <- score_clust %>%
    slice_min(avg) %>%
    pull(cluster) %>%
    as.character()
  
  stat <- bind_rows(
    stat, tibble(
      k = k,
      size = score_clust$size[score_clust$cluster == best_clust],
      cnv  = score_clust$avg [score_clust$cluster == best_clust]))
  kres[[paste0("k", k)]] <- list(k = k, score_barc = score_barc, score_clust = score_clust, best_clust = best_clust)
  
  ## Test if valley reached
  if (nrow(stat) >= (1 + (2*k_window))) {
    idx <- nrow(stat) - k_window
    current   <- stat$cnv[idx]
    pre <- stat$cnv[(idx - k_window):(idx - 1)] # select previous K scores
    post <- stat$cnv[(idx + 1):(idx + k_window)] # select next K scores
    
    if (all(current < pre) && all(current < post) && # if valley is found
        stat$size[idx] >= min_size) { # and if ref size is large enough, then save reference barcodes and exit loop
      k_group_selected <- stat$k[idx]
      ref_entry <- kres[[paste0("k", k_group_selected)]]
      ref_barc <- ref_entry$score_barc$barcode[ref_entry$score_barc$cluster == ref_entry$best_clust]
      break
    }
  }
  k <- k + 1
}
message(paste0("Selected k = ",k_group_selected))
write.csv(ref_barc, paste0(path, "/ref_barcodes_kmeans_", patient_name, ".csv"))
```


## Step 2 plots) Now the reference has been selected, a few different QC plots are generated
```r
## PLOT 2i) Plot the number of kmeans clusters (k) vs CNV variance for each of the k values tested
stat_plot <- stat %>% mutate(
  cnv_norm  = cnv / max(cnv),
  size_prop = size / ncol(express_data))
stat_plot <- stat_plot %>% filter(k <= k_group_selected + k_window)
write_csv(stat_plot, file.path(out_dir_noRef, paste0("cnvVar_up_to_bestKplus", k_window, ".csv")))

png(paste0(out_dir_noRef, "/cnvVar_by_k_window", k_window, ".png"), width = 6, height = 4, units = "in", res = 300)
ggplot(stat_plot, aes(x = k, y = cnv_norm, group = 1)) +
  geom_line(color = "royalblue") +
  geom_point(aes(color=log(size)), size = 3) +
  geom_text(aes(label = k), vjust = -0.5) +
  xlab("k") + ylab("Normalized CNV variance") +
  ggtitle(paste0(patient_name, " / CNV variance valley")) +
  theme_minimal()
dev.off()
```
![Automatic selection of number of Kmeans clusters (k)](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_cnvVar_by_k_window_MB_11June26.png)
In this example, the plot shows that 7 clusters (k=7) should be used when running Kmeans clustering on the inferCNV reference run. 
This is because the CNVscore of the lowest-scoring cluster is the lowest when 7 Kmeans clusters are used.

```r
## PLOT 2ii) Within the number of kmeans clusters (k) chosen, plot each of the clusters against their CNVscore and size (number of barcodes)
kmeans.result <- kres[[paste0("k", k_group_selected)]]
kmeans.result_output <- as.data.frame(kmeans.result[["score_barc"]][["cluster"]])
kmeans.result_output$Barcode <- rownames(kmeans.result_output)
kmeans.result_output$cnv <- as.data.frame(kmeans.result[["score_barc"]][["cnv"]])[,1]
colnames(kmeans.result_output) <- c("k_group", "Barcode", "CNVscore")
kmeans.result_output <- kmeans.result_output %>%
  group_by(k_group) %>%
  mutate(size = n()) %>%
  ungroup()

chosen_k_group=as.data.frame(kres[[paste0("k",k_group_selected)]][["score_clust"]][["cluster"]])
chosen_k_group$CNVscore_mean=kres[[paste0("k",k_group_selected)]][["score_clust"]][["avg"]]

png(paste0(out_dir_noRef, "/k_group_CNVscore_k",k_group_selected, "_", patient_name, ".png"), width = 12, height = 4, units = "in", res = 300)
ggplot(kmeans.result_output, aes(x = as.factor(k_group), y = CNVscore, fill=size)) +
  geom_violin(color = "black", trim = FALSE) +
  geom_boxplot(width = 0.1, outlier.size = 0.5, fill = "white") +
  labs(x = "Group", y = "CNV Score") + theme_minimal() +
  scale_fill_gradient(limits = c(ncol(inferCNV_object_benign@count.data)*0.1, NA)) +
  ggtitle(paste0("CNVscore per group (unfilt) - selected group ", head(chosen_k_group[order(chosen_k_group[,2]),1],1), " with ", length(ref_barc), " barcodes"))
dev.off()
message("CNV variance plot saved")
```
![Automated selection of which Kmeans cluster to use once k was chosen](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_k_group_CNVscore_k_MB_11June26.png)
In this example, the plot shows that when running kmeans with 7 clusters (k=7), cluster 7 has the 
lowest CNVscore, whilst still being larger than the minimum 10% of the total benign barcodes (clusters with <10% are shown in grey).

```r
## PLOT 2iii) Overwrite previous inferCNV heatmap with a heatmap showing reference barcodes clustered as a seperate group
reference_annotations <- read.table(file.path(out_dir_noRef, "final_annotations_benign_noRef.tsv"), sep = "\t")
reference_annotations[reference_annotations$V1 %in% ref_barc,"V2"] <- paste0("Pt", patient_name, "_Benign_Reference")
write.table(reference_annotations, file.path(out_dir_noRef, "final_reference_annotations_benign_noRef.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

run_infercnv_pipeline(
  raw_counts_matrix_path = file.path(out_dir_noRef, "final_counts_benign_noRef.tsv"),
  annotations_path       = file.path(out_dir_noRef, "final_reference_annotations_benign_noRef.tsv"),
  out_dir                = out_dir_noRef,
  cluster_by_groups      = TRUE,
  resume_mode            = TRUE)
```
![inferCNV heatmap showing the reference barcodes selected](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_inferCNV_ref_MB_11June26.png)


---

# Step 3 — Cluster epithelial barcodes using inferCNV leiden clustering


## Step 3A) First we add the reference into the seurat object and filter for the barcodes we want to input into inferCNV (Cancer & Benign) 
```r
seurat_iCNV_object <- readRDS(paste0(path, "/seurat_object.RDS"))

epithelial_cell_types = c("Benign", "GG1", "GG2", "GG3", "GG4", "GG5", "Metastatic") # select the Histology types that you want to include in the clones (e.g. epithelial benign & cancer)

## Add reference barcodes into the metadata with reference columns, and into the Histology column
reference <- ifelse(colnames(seurat_iCNV_object) %in% ref_barc, "Ref", "No")
seurat_iCNV_object <- AddMetaData(seurat_iCNV_object, metadata = reference, col.name = "reference")
seurat_iCNV_object$Histology[colnames(seurat_iCNV_object) %in% ref_barc] <- paste0("Pt", patient_name, "_Benign_Reference")
saveRDS(seurat_iCNV_object, paste0(path, "/seurat_object.RDS"))

## Subset the seurat object to include only the barcodes that we want to run with
seurat_iCNV_object <- subset(seurat_iCNV_object, subset = Histology %in% epithelial_cell_types)
saveRDS(seurat_iCNV_object, paste0(path, "/seurat_iCNV_object.RDS"))
```


## Step 3B) Run inferCNV with leiden clustering
Now we run inferCNV again on all of the epithelial barcodes with analysis mode now set to subcluster, and using the in-built leiden clustering to cluster the barcodes based on the inferCNV output data
```r
data.table::fwrite(as.matrix(seurat_iCNV_object[["Spatial"]]$counts), file.path(out_dir, "final_counts_withRef.tsv"), sep = "\t", quote = TRUE, row.names = TRUE)
data.table::fwrite(as.matrix(seurat_iCNV_object@meta.data[,c("Barcode","Histology")]), file.path(out_dir, "final_annotations_withRef.tsv"), sep = "\t", quote = TRUE, row.names = FALSE, col.names = FALSE)

message("Beginnining leiden infercnv run")
set.seed(365)
table(seurat_iCNV_object$Histology)
inferCNV_object <- infercnv::CreateInfercnvObject(
    raw_counts_matrix = file.path(out_dir, "final_counts_withRef.tsv"),
    annotations = file.path(out_dir, "final_annotations_withRef.tsv"),
    gene_order_file = gene_order_file_path,
    delim = "\t",
    ref_group_names = paste0("Pt", patient_name, "_Benign_Reference"),
    chr_exclude = c("chrM", "chrY")
    )
try(inferCNV_object <- infercnv::run(
    infercnv_obj = inferCNV_object,
    cutoff = 0.1,
    out_dir = out_dir,
    num_threads = 10,
    plot_chr_scale = FALSE,
    write_phylo = TRUE,
    save_rds = FALSE,
    save_final_rds = FALSE,
    denoise = FALSE,
    output_format = NA,
    useRaster = FALSE,
    resume_mode = FALSE,
    cluster_by_groups = FALSE,
    plot_probabilities=FALSE,
    no_plot = TRUE,
    inspect_subclusters = FALSE,
    
    ## Leiden Parameters
    analysis_mode = "subclusters",
    tumor_subcluster_partition_method = "leiden",
    hclust_method = "ward.D2",
    leiden_method = "PCA",
    leiden_function = "CPM",
    leiden_resolution = "auto",
    k_nn=80,
    up_to_step = 15 # change to 99 if inferCNV heatmaps are needed, will crash if samples are too large
    ))
```
![inferCNV heatmap with leiden clustering](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_leiden_clustering_MB_12June26.png)



## Step 3C) Extract the initial_clone_groupings
Once inferCNV has completed, we can now extract the barcode clusterings and these will form the initial_clone_groupings which can then be refined into the final clone calls.
Additionally, any clusters which have <10 barcodes are combined into the 'sgl' category and will be excluded
```r
leiden_clustering = inferCNV_object@tumor_subclusters[["subclusters"]][["all_observations"]]
Barcode = colnames(inferCNV_object@expr.data)[unlist(leiden_clustering, use.names = FALSE)]
section = sub("^[^_]*_", "", sub("_[^_]*$", "", Barcode)) #when running with multiple spatial sections, ensure this is changed to correctly pick out the section name from the Barcode

clone_groupings <- data.frame(Barcode = Barcode,
                              Dendrogram.Group = sub("^all_observations\\.", "", rep.int(names(leiden_clustering), lengths(leiden_clustering))),
                              section = section,
                              stringsAsFactors = FALSE)

## Merge clusters of less than 10 barcodes - optional but recomended step to remove anomalies and reduce clutter
tab <- table(clone_groupings$Dendrogram.Group)
clone_groupings[clone_groupings$Dendrogram.Group %in% names(tab[tab < 10]), "Dendrogram.Group"] <- "singles_combined"

## Rename clusters according to size
clust_sizes <- sort(table(clone_groupings$Dendrogram.Group), decreasing = TRUE)
mapping <- setNames(seq_along(clust_sizes), names(clust_sizes))
clone_groupings$initial_clone <- mapping[clone_groupings$Dendrogram.Group]
clone_groupings[nchar(clone_groupings$initial_clone)==1, "initial_clone"] <- paste0("0",clone_groupings[nchar(clone_groupings$initial_clone)==1, "initial_clone"])
clone_groupings$initial_clone <- paste0("c", clone_groupings$initial_clone)
clone_groupings[clone_groupings$Dendrogram.Group == "singles_combined", "initial_clone"] <- "sgl"

write.table(clone_groupings, paste0(out_dir, "/initial_clone_groupings.txt"))
```




## Step 3D) Generate plots
Final plots showing distribution of initial_clone across different sections, and generating a sampled inferCNV heatmap showing CNV signal per initial_clone
```r
seurat_iCNV_object <- readRDS(paste0(path, "/seurat_iCNV_object.RDS"))
clone_groupings <- read.table(paste0(out_dir, "/initial_clone_groupings.txt"))

clones <- unique(clone_groupings$initial_clone)
rownames(clone_groupings) <- clone_groupings$Barcode
seurat_iCNV_object$initial_clone <- clone_groupings[colnames(seurat_iCNV_object),"initial_clone"]
seurat_iCNV_object$initial_clone[is.na(seurat_iCNV_object$initial_clone)] <- "Other"

# -------------------------------------------------------------------------------------------------

## PLOT 3i) Plotting number of barcodes from each initial_clone on each section
count_table <- as.data.frame(table(clone_groupings$section, clone_groupings$initial_clone))
count_table <- count_table %>% rename(section = Var1, initial_clone = Var2, count = Freq)

count_table <- count_table %>% group_by(initial_clone, section) %>% summarise(count = sum(count), .groups = "drop")

count_table <- count_table %>% group_by(initial_clone) %>% mutate(share = 100 * count / sum(count)) %>% ungroup()

count_table$initial_clone <- factor(count_table$initial_clone, levels = sort(unique(count_table$initial_clone)))
count_table$section <- factor(count_table$section, levels = sort(unique(count_table$section)))

totals <- rbind(
  data.frame(initial_clone = "Total", section = unique(count_table$section),
             count = NA_integer_, share = 0),
  data.frame(initial_clone = unique(count_table$initial_clone), section = "Total",
             count = NA_integer_, share = 0))
for (q in section_names){totals[totals$section==q, "count"] <- sum(count_table[count_table$section==q, "count"])}
for (q in unique(count_table$initial_clone)){totals[totals$initial_clone==q, "count"] <- sum(count_table[count_table$initial_clone==q, "count"])}
count_table <- rbind(count_table, totals)

png(paste0(out_dir_clonal, "/initial_clones_per_section.png"), width = 15, height = 8, units = "in", res = 300)
ggplot(count_table, aes(x = initial_clone, y = section, fill = share)) +
  geom_tile(color = "white") +
  geom_text(aes(label = count, color = share < 20)) +
  scale_fill_gradient(low = "#f7fbff", high = "#08306b", name = "initial_clone Share (%)") +
  scale_color_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
  ylim(c(section_names, "Total")) + xlim(c(clones, "Total")) +
  labs(x = "initial_clone", y = "Section", title = "Number of spots per initial_clone in each section", subtitle = "No exclusion") +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1))
dev.off()
```
![initial_clones per section](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_initial_clone_per_section_12June26.png)

```r
## PLOT 3ii) Re-Run inferCNV to cluster by initial_clones

# For each initial_clone, adjust barcode numbers to the size of the smallest initial_clone (minimum 50 barcodes) + 10% of the size of the original initial_clone
n_smallest_clone = min(table(clone_groupings$initial_clone))
if (n_smallest_clone<50) {n_smallest_clone=50}
clone_groupings_split <- split(clone_groupings, f=clone_groupings$initial_clone)
clone_groupings_adjusted <- data.frame(Barcode = character(), Dendrogram.Group = character(), section = character(), initial_clone = character(), stringsAsFactors = FALSE)

for (q in seq_along(unique(clone_groupings$initial_clone))) {
  clone_groupings_clone <- clone_groupings_split[[q]]
  if (nrow(clone_groupings_clone)>n_smallest_clone){
    clone_groupings_clone <-
      clone_groupings_clone[clone_groupings_clone$Barcode %in% sample(clone_groupings_clone$Barcode,(n_smallest_clone+round((nrow(clone_groupings_clone)-n_smallest_clone)*0.1))),]}
  clone_groupings_adjusted <- rbind(clone_groupings_adjusted, clone_groupings_clone)}

ref_barc <- colnames(seurat_iCNV_object)[seurat_iCNV_object@meta.data[,"reference"]=="Ref"]
seurat_iCNV_object$initial_clone[colnames(seurat_iCNV_object) %in% ref_barc] <- paste0("Pt", patient_name, "_Benign_Reference")
seurat_iCNV_clonal <- subset(seurat_iCNV_object, cells = c(clone_groupings_adjusted$Barcode, ref_barc))

clonal_annotations <- seurat_iCNV_clonal@meta.data[,c("Barcode","initial_clone")]
colnames(clonal_annotations) <- c("Barcode", "Histology")

data.table::fwrite(as.matrix(seurat_iCNV_clonal[["Spatial"]]$counts), file.path(out_dir_clonal, "initial_clone_sampled/final_counts_clonal.tsv"), sep = "\t", quote = TRUE, row.names = TRUE)
write.table(clonal_annotations, file.path(out_dir_clonal, "initial_clone_sampled/final_clonal_annotations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

table(seurat_iCNV_clonal$initial_clone)
run_infercnv_pipeline(
  raw_counts_matrix_path = file.path(out_dir_clonal, "initial_clone_sampled/final_counts_clonal.tsv"),
  annotations_path       = file.path(out_dir_clonal, "initial_clone_sampled/final_clonal_annotations.tsv"),
  out_dir                = file.path(out_dir_clonal, "initial_clone_sampled"),
  ref_group_names        = paste0("Pt", patient_name, "_Benign_Reference"),
  cluster_by_groups      = TRUE,
  resume_mode            = FALSE
)
```)
![Sampled inferCNV heatmap of initial_clones](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_initial_clone_sampled_MB_12June26.png)

```r
## PLOT 3iii) Re-Run inferCNV on all epithelial barcodes without leiden clustering (instead grouped by Histology)
run_infercnv_pipeline(
  raw_counts_matrix_path = file.path(out_dir, "final_counts_withRef.tsv"),
  annotations_path       = file.path(out_dir, "final_annotations_withRef.tsv"),
  out_dir                = out_dir,
  ref_group_names        = paste0("Pt", patient_name, "_Benign_Reference"),
  cluster_by_groups      = TRUE,
  resume_mode            = TRUE
)
```
![inferCNV heatmap of histology](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_histology_heatmap_MB_12June26.png)
We reccomend re-plotting these heatmaps using ComplexHeatmap (described at the end of this guide)



# Step 4 - Refinement of clone calls
In this step, we take the initial_clone_groupings as determined by inferCNV leiden clustering and iteratively refine them to ensure each clone has a unqiue CNV profile and spatial location

We will begin with a fresh script, assuming that Step 0 (paths & packages) has been run as before


## Step 4A) Re-import patient data & histology
```r
## Import histology
histology_annotations <- read.csv(file.path(path, "annotations_combined.csv"))
histology_annotations <- histology_annotations[,-1]
rownames(histology_annotations) <- histology_annotations$Barcode

## Import main seurat object
seurat_iCNV_object <- readRDS(paste0(path, "/seurat_iCNV_object.RDS"))

## Import each visium section into a list
seurat_visium_list <- list()
for (sn in seq_along(section_names)){
  message(section_names[sn])
  count_matrix <- Read10X_h5(file.path(data_input_path, file_location[sn], "filtered_feature_bc_matrix.h5"), use.names = FALSE)
  colnames(count_matrix) <- paste0(patient_name, "_", section_names[sn], "_", colnames(count_matrix))
  colnames(count_matrix) <- gsub("-", ".", colnames(count_matrix))
  
  seurat_visium_image <- Read10X_Image(
    file.path(data_input_path, file_location[sn], "spatial"), image.name = "tissue_lowres_image.png",
    assay = "Spatial", slice = "slice1",
    filter.matrix = TRUE, image.type = "VisiumV2")
  seurat_visium <- Load10X_Spatial(
    file.path(data_input_path, file_location[sn]), filename = "filtered_feature_bc_matrix.h5",
    assay = "Spatial", slice = "slice1", filter.matrix = TRUE, to.upper = FALSE,
    image=seurat_visium_image)
  seurat_visium <- RenameCells(seurat_visium, new.names = paste0(patient_name, "_", section_names[sn], "_", colnames(seurat_visium)))
  seurat_visium <- RenameCells(seurat_visium, new.names = gsub("-", ".", colnames(seurat_visium)))
  seurat_visium_list[[sn]] <- seurat_visium
}
names(seurat_visium_list) <- section_names

## Importing initial_clone_groupings
ref_barc <- colnames(seurat_iCNV_object)[seurat_iCNV_object@meta.data[,"reference"]=="Ref"]
clone_groupings <- read.table(paste0(out_dir, "/initial_clone_groupings.txt"))
clone_groupings$clone <- clone_groupings$initial_clone
clone_groupings$clone_V1 <- clone_groupings$initial_clone
rownames(clone_groupings) <- clone_groupings$Barcode
```


## Step 4B) Determine preliminary clonal annotations
Assess the inital_clone inferCNV sampled heatmap and determine which clones should be merged based on having the same signal
Also check the inital_clones per section plot to determine which clones are in the Lymph Nodes and can be termed an X-clone

Exclude means these barcodes are excluded from all downstream analysis. Other refers to the non-epithelial barcodes (e.g. Stroma) which do not belong to any clone.

By first looking at the initial_clone heatmap again, we can start annotating some of the clones, such as Clone 0
![First annotation of initial_clones](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_initial_clone_sampled_annotated_MB_12June26.png)

By checking which initial_clones are in the Lymph Nodes, we can determine which initial_clones are Xclones
![initial_clone per section](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_initial_clone_per_section_annotated_12June26.png)

```r
# The current clone calls at this stage
clone_groupings[clone_groupings$clone=="c01", "clone"] <- "0"
clone_groupings[clone_groupings$clone=="c02", "clone"] <- "XA"
clone_groupings[clone_groupings$clone=="c03", "clone"] <- "0"
clone_groupings[clone_groupings$clone=="c04", "clone"] <- "XB"
clone_groupings[clone_groupings$clone=="c05", "clone"] <- "XC"
clone_groupings[clone_groupings$clone=="c06", "clone"] <- "c06"
clone_groupings[clone_groupings$clone=="c07", "clone"] <- "XD"
clone_groupings[clone_groupings$clone=="c08", "clone"] <- "c08"
clone_groupings[clone_groupings$clone=="c09", "clone"] <- "Included in sgl" #this small cluster has no sections with more than 10 barcodes and so has been absorbed into the sgl category
clone_groupings[clone_groupings$clone=="c10", "clone"] <- "c10"
clone_groupings[clone_groupings$clone=="sgl", "clone"] <- "Exclude"

clone_groupings[ref_barc, "clone"] <- "0" # add in the reference barcodes as Clone 0

## Add clones into the seurat_iCNV_object object
rownames(clone_groupings) <- clone_groupings$Barcode
for (clone_meta in c("clone", "clone_V1")) {
  seurat_iCNV_object[[clone_meta]] <- clone_groupings[colnames(seurat_iCNV_object), clone_meta]
  seurat_iCNV_object[[clone_meta]][is.na(seurat_iCNV_object[[clone_meta]])] <- "Other"}

table(seurat_iCNV_object$section, seurat_iCNV_object$clone)
table(seurat_iCNV_object$clone, seurat_iCNV_object$clone_V1)
table(seurat_iCNV_object$Histology, seurat_iCNV_object$clone)
```


## Step 4C) Choose colour palette
To plot these clones onto the spatial images and determine what changes need to be made, we first need a good colour palette to be generated for each clone
```r
## Set universal colours for each clone and histology annotation
clones <- unique(clone_groupings[!clone_groupings$clone %in% c("0", "Other", "Exclude"),"clone"])
clones <- clones[order(clones)]

# If no X-clone is listed, then set a basic pallete
if (!any(grepl("X", clones, fixed = TRUE))){ # basic clone colouring
  clone_colours <- c(viridis(length(clones), option = "turbo"))
  for (z in c(1:length(clone_colours))){names(clone_colours)[z] <- clones[z]}
}

# If X-clones are present, then use a red-pallete for X-clones and non-red for other clones
if (any(grepl("X", clones, fixed = TRUE))){
  clone_colours_input <- c("#80FFDB", "#00B4D8", "#01497C", "chartreuse", "darkgreen","darkgoldenrod","yellow1","yellow3","bisque3","darkorange4","#51392b","black", "whitesmoke")
  cloneX_colours_input <- c("red1","red4","violetred1","tomato1","#A24CCD","#5A189A","hotpink4","tomato3","violetred3")

  # If insufficient colours are listed above, then expand the pallete using colorRampPalette
  if ((length(clones[!(grepl("X", clones, fixed = TRUE))])) > length(clone_colours_input)){
    clone_colours_input <- colorRampPalette(clone_colours_input)(length(clones[!(grepl("X", clones, fixed = TRUE))]))} else {clone_colours_input <- clone_colours_input[c(1:(length(clones[!(grepl("X", clones, fixed = TRUE))])))]}
  if ((length(clones[(grepl("X", clones, fixed = TRUE))])) > length(cloneX_colours_input)){
    cloneX_colours_input <- colorRampPalette(cloneX_colours_input)(length(clones[(grepl("X", clones, fixed = TRUE))]))} else {cloneX_colours_input <- cloneX_colours_input[c(1:(length(clones[(grepl("X", clones, fixed = TRUE))])))]}
  names(clone_colours_input) <- clones[!(grepl("X", clones, fixed = TRUE))]
  names(cloneX_colours_input) <- clones[(grepl("X", clones, fixed = TRUE))]
  clone_colours <- c(clone_colours_input, cloneX_colours_input)
}
clone_colours <- c("0"="#CAF0F8", clone_colours, "Other" = "gray80", "Exclude"="gray50")

histology_cols=c("Stroma"="#F4C0BA","Benign"="#0077B6", "GG1"="#d15c52","GG2"="#ff6d6a","GG3"="#fc4403","GG4"="#e00b00","GG5"="#a90800","Metastatic"="#640500")
```


## Step 4D) Analyse each section
Now we loop through each section, generating the necessary sections before combining these into a single plot
- During this step, we also filter out all spots which have no direct neighbouring spots of the same clone (through a nearest neighbours approach). This serves to remove anomalies and simplify downstream analyses.
- Additionally, in a situation where any clone has <10 barcodes on a single section, those <10 barcodes are excluded. This is because having at least 10 barcodes in one location is a prerequisite for the annotation of a clone, alongside having a unique CNV profile

### Additonal function needed
This function enables us to remove any spots which have no direct neighbouring spots of the same clone 
```r
neighbour_barcodes <- function(df, focal_barcodes, radius = 650L,
                                   id_col = "Barcode",
                                   x_col = "imagecol",
                                   y_col = "imagerow",
                                   meta_col = "Histology") {
  stopifnot(all(c(id_col, x_col, y_col, meta_col) %in% names(df)))
  
  if (!is.character(focal_barcodes)) {focal_barcodes <- as.character(focal_barcodes)}
  
  coords <- as.matrix(df[, c(x_col, y_col)])
  coords[, 1] <- as.numeric(coords[, 1])
  coords[, 2] <- as.numeric(coords[, 2])
  
  if (anyNA(coords)) {stop("Coordinate columns contain NA or non-numeric values.")}
  
  R2 <- radius * radius
  
  # Match input barcodes to rows
  focal_idx <- match(focal_barcodes, df[[id_col]])
  missing_barcodes <- focal_barcodes[is.na(focal_idx)]
  
  if (all(is.na(focal_idx))) {stop("None of the input barcodes were found in df[[id_col]].")}
  
  focal_barcodes_found <- focal_barcodes[!is.na(focal_idx)]
  focal_idx <- focal_idx[!is.na(focal_idx)]
  
  ## Find neighbours for each focal barcode
  out_list <- vector("list", length(focal_idx))
  
  for (j in seq_along(focal_idx)) {
    i <- focal_idx[j]
    this_id <- df[[id_col]][i]
    this_coords <- coords[i, ]
    
    dx <- as.numeric(coords[, 1]) - as.numeric(this_coords[1])
    dy <- as.numeric(coords[, 2]) - as.numeric(this_coords[2])
    d2 <- dx * dx + dy * dy
    
    ## Within radius, excluding self
    nb_idx <- which(d2 > 0 & d2 <= R2)
    
    out_list[[j]] <- data.frame(
      focal_barcode = character(0),
      neighbour_barcode = character(0),
      focal_x = numeric(0),
      focal_y = numeric(0),
      neighbour_x = numeric(0),
      neighbour_y = numeric(0),
      neighbour_histology = character(0),
      neighbour_clone = character(0),
      distance = numeric(0),
      stringsAsFactors = FALSE
    )
    if (length(nb_idx) != 0L) {
      out_list[[j]] <- data.frame(
        focal_barcode = this_id,
        neighbour_barcode = as.character(df[[id_col]][nb_idx]),
        focal_x = this_coords[1],
        focal_y = this_coords[2],
        neighbour_x = coords[nb_idx, 1],
        neighbour_y = coords[nb_idx, 2],
        neighbour_histology = as.character(df[[meta_col]][nb_idx]),
        neighbour_clone = as.character(df[["clone"]][nb_idx]),
        distance = sqrt(d2[nb_idx]),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out_list)
}
```

## Loop through each section and generate plots
```r
message("Seurat section-by-section start")
## Loop, importing single section seurat object generated in Step A, processing, importing metadata and producing graphs
multisection_plot <- list()
multisection_labelled <- list()
multisection_histology <- list()
for (v in seq_along(seurat_visium_list)){
  dir.create(file.path(out_dir_seurat, "clone", section_names[v]), recursive = TRUE, showWarnings = FALSE)
  message(section_names[v])
  seurat_visium_section <- seurat_visium_list[[v]]
  
  ## Adding Histology
  histology_annotations_section <- histology_annotations[(grepl(section_names[v], histology_annotations$Barcode, fixed = TRUE)),]
  seurat_visium_section@meta.data$Histology <- histology_annotations_section[match(colnames(seurat_visium_section), histology_annotations_section$Barcode), "Histology"]
  seurat_visium_section@meta.data$Barcode <- colnames(seurat_visium_section)
  
  ## Adding clonal annotations
  seurat_visium_section$imagerow = seurat_visium_section@images[["slice1"]]@coordinates$imagerow
  seurat_visium_section$imagecol = seurat_visium_section@images[["slice1"]]@coordinates$imagecol
  clone_groupings_section <- clone_groupings[(grepl(section_names[v], clone_groupings$Barcode, fixed = TRUE)),]
  clone_groupings_section <- merge(clone_groupings_section, as.matrix(seurat_visium_section@meta.data), by="Barcode")
  clone_groupings_section$clone_noexclude <- clone_groupings_section$clone
  
  ### Filtering out all spots with no directly neighbouring spots of the same clone
  coords <- clone_groupings_section[, c("imagecol", "imagerow")]
  spot_dist <- as.matrix(dist(coords))
  diag(spot_dist) <- Inf
  spot_dist <- apply(spot_dist, 1, min, na.rm = TRUE)
  spot_dist <- median(spot_dist, na.rm = TRUE)
  for (sect_clone in unique(clone_groupings_section[!clone_groupings_section$clone %in% c("0", "Exclude", "Other"), "clone"])){
    message(sect_clone)
    barcodes_to_keep <- neighbour_barcodes(
      df = clone_groupings_section,
      focal_barcodes = clone_groupings_section[clone_groupings_section$clone==sect_clone,"Barcode"],
      radius = ceiling(spot_dist * 1.1)
    )
    for (b in clone_groupings_section[clone_groupings_section$clone==sect_clone,"Barcode"]){
      barcode_i <- barcodes_to_keep[barcodes_to_keep$focal_barcode==b,]
      if (all(barcode_i$neighbour_clone != sect_clone)) {
        clone_groupings_section[clone_groupings_section$Barcode == b,"clone"] <- "Exclude"}
    }
  }
  
  ### Filtering out if <10 spots on section
  obs_counts <- as.data.frame(table(clone_groupings_section$clone)) ## Label clone with less than 10 barcodes in this section as Exclude
  if (!((section_names[v] == "ROI1") & (patient_name == "18"))) {
    clone_groupings_section[clone_groupings_section$clone %in% obs_counts[obs_counts$Freq<10,"Var1"], "clone"] <- "Exclude"}
  clone_groupings_section[(clone_groupings_section$Barcode %in% (histology_annotations_section[histology_annotations_section$Histology %in% c("Mixed", "low_QC"), "Barcode"])), "clone"] <- "Exclude"
  
  rownames(clone_groupings_section) <- clone_groupings_section$Barcode
  seurat_visium_section$clone <- clone_groupings[colnames(seurat_visium_section), "clone"]
  seurat_visium_section$clone[is.na(seurat_visium_section$clone)] <- "Other"
  
  UMAPspatial_section=as.data.frame(seurat_visium_section@meta.data)
  UMAPspatial_section$Barcode=rownames(UMAPspatial_section)
  
  # ## This section is not neccessary to run this basic pipeline but is required for plotting gene expression and generating section-by-section UMAPs etc.
  # seurat_visium_section <- SCTransform(seurat_visium_section, method = "glmGamPoi", assay = "Spatial", verbose = F, conserve.memory=FALSE, do.scale=TRUE)
  # seurat_visium_section <- RunPCA(seurat_visium_section, assay = "SCT", verbose = FALSE)
  # seurat_visium_section <- FindNeighbors(seurat_visium_section, reduction = "pca", dims = 1:30)
  # seurat_visium_section <- FindClusters(seurat_visium_section, verbose = FALSE)
  # seurat_visium_section <- RunUMAP(seurat_visium_section, reduction = "pca", dims = 1:30)
  # Idents(seurat_visium_section) <- "seurat_clusters"
  # seurat_visium_section@meta.data[["percent.mt"]] <- PercentageFeatureSet(seurat_visium_section, pattern = "^MT-")
  # SpatialPlot(subset(seurat_visium_section, cells=colnames(counts)[counts["EPCAM",]>0]), features = "EPCAM", min.cutoff = 0.01, crop=TRUE) + ggtitle(section_label) + NoLegend()
  
  ## Spatial Plots -------------------------------------------------------------------------------------------------
  section_label <- paste0(patient_name, " ", section_names[v])
  pt_size_scaling_factor <- 0.011 * (1 / seurat_visium_section@images[["slice1"]]@spot.radius)
  if (pt_size_scaling_factor < 1.4) pt_size_scaling_factor <- 1.4
  
  pdf(paste0(out_dir_seurat, "/clone/", section_names[v], "/Spatial_plots_", patient_name, "_", section_names[v], ".pdf"), width=20, height=10)
  p1 <- SpatialDimPlot(seurat_visium_section, group.by = "clone", stroke = NA, pt.size.factor = pt_size_scaling_factor, label = FALSE, repel = FALSE, cols = clone_colours) + ggtitle(section_label)
  p2 <- SpatialDimPlot(seurat_visium_section, group.by = "Histology", stroke = NA, pt.size.factor = pt_size_scaling_factor, label = FALSE, repel = FALSE, cols = clone_colours) + ggtitle(section_label)
  print(p1 + p2)
  
  dev.off()
  pdf(paste0(out_dir_seurat, "/clone/", section_names[v], "/Spatial_labelled_plots_", patient_name, "_", section_names[v], ".pdf"), width=20, height=10)
  p1 <- SpatialDimPlot(seurat_visium_section, group.by = "clone", stroke = NA, pt.size.factor = pt_size_scaling_factor, label = TRUE, repel = TRUE, cols = clone_colours) + ggtitle(section_label)
  p2 <- SpatialDimPlot(seurat_visium_section, group.by = "Histology", stroke = NA, pt.size.factor = pt_size_scaling_factor, label = TRUE, repel = TRUE, cols = clone_colours) + ggtitle(section_label)
  print(p1 + p2)
  dev.off()
  
  ## Composite plots
  seurat_visium_section$clone <- factor(seurat_visium_section$clone, levels = c("0", clones, "Other", "Exclude"))
  multisection_plot[[v]] <- SpatialDimPlot(seurat_visium_section, group.by = "clone", stroke = NA, pt.size.factor = pt_size_scaling_factor,crop=TRUE, label = FALSE, cols = clone_colours) + ggtitle(section_label) + NoLegend()
  multisection_labelled[[v]] <- SpatialDimPlot(seurat_visium_section, group.by = "clone", stroke = NA, pt.size.factor = pt_size_scaling_factor,crop=TRUE, label = TRUE, repel=TRUE, cols = clone_colours) + ggtitle(section_label) + NoLegend()
  multisection_histology[[v]] <- SpatialDimPlot(seurat_visium_section, group.by = "Histology", stroke = NA, pt.size.factor = pt_size_scaling_factor,crop=TRUE, label = FALSE, cols = histology_cols) + ggtitle(section_label) + NoLegend()
  
  clone_groupings[clone_groupings_section[clone_groupings_section$clone=="Exclude","Barcode"], "clone"] <- "Exclude"
  histology_annotations[clone_groupings_section[clone_groupings_section$clone=="Exclude","Barcode"], "Histology"] <- "Mixed"
}
write.csv(clone_groupings, paste0(out_dir_seurat, "/clone/clone_groupings_", patient_name, ".csv"))
write.csv(histology_annotations[!is.na(histology_annotations$Barcode),], paste0(out_dir_seurat, "/clone/histology_annotations_", patient_name, ".csv"))

## Generate a single pdf for each of the three lists of spatial plots, showing a single legened in each plot 
legend_plot <- ggplot(data.frame(clone = factor(c("0", clones, "Other", "Exclude"), levels = c("0", clones, "Other", "Exclude"))),
                      aes(x = 1, y = seq_along(c("0", clones, "Other", "Exclude")), colour = clone)) + geom_point() +
  scale_colour_manual(name = "Clone", values = clone_colours, limits = c("0", clones, "Other", "Exclude"), drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 6))) + theme(legend.text = element_text(size = 16), legend.title = element_text(size = 16))

histology_types_present=names(histology_cols)[names(histology_cols) %in% histology_annotations$Histology]
histology_legend_plot <- ggplot(data.frame(Histology = factor(histology_types_present, levels = histology_types_present)),
                                aes(x = 1, y = seq_along(histology_types_present), colour = Histology)) + geom_point() +
  scale_colour_manual(name = "Histology", values = histology_cols, limits = histology_types_present, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(size = 6))) + theme(legend.text = element_text(size = 16), legend.title = element_text(size = 16))

multisection_plot <- Reduce(`+`, multisection_plot) + cowplot::get_legend(legend_plot) + patchwork::plot_layout(ncol = 3)
ggsave(paste0(out_dir_seurat, "/clone/Spatial_", patient_name, ".pdf"), multisection_plot, width = 15, height = (ceiling((length(section_names)+1)/3))*5)
multisection_labelled <- Reduce(`+`, multisection_labelled) + cowplot::get_legend(legend_plot) + patchwork::plot_layout(ncol = 3)
ggsave(paste0(out_dir_seurat, "/clone/Spatial_labelled_", patient_name, ".pdf"), multisection_labelled, width = 15, height = (ceiling((length(section_names)+1)/3))*5)
multisection_histology <- Reduce(`+`, multisection_histology) + cowplot::get_legend(histology_legend_plot) + patchwork::plot_layout(ncol = 3)
ggsave(paste0(out_dir_seurat, "/clone/Spatial_histology_", patient_name, ".pdf"), multisection_histology, width = 15, height = (ceiling((length(section_names)+1)/3))*5)

## You can use Seurat subsetting to remove certain clones from the spatial images (subsetted data will appear blank with SpatialDimPlot)
subset(seurat_visium_section, subset = clone %in% c("0", "A"))
```


## Step 4E) Run the sampled inferCNV plot
Re-run the spatial plots and run sampled inferCNV on these clones to assess further changes
The code below shows how to generate a sampling inferCNV heatmap of the clones. Sampling is done to ensure small clones are still visible on the heatmap, and has the additional benefit of being faster to run (and can usually be run locally)
```r
# For each clone, adjust barcode numbers to the size of the smallest clone + 10% of the size of the original clone
n_smallest_clone = min(table(clone_groupings$clone))
if (n_smallest_clone<50) {n_smallest_clone=50}
clone_groupings_split <- split(clone_groupings, f=clone_groupings$clone)
clone_groupings_adjusted <- data.frame(Barcode = character(), section = character(), clone = character(), stringsAsFactors = FALSE)

for (q in seq_along(unique(clone_groupings$clone))) {
  clone_groupings_clone <- clone_groupings_split[[q]]
  if (nrow(clone_groupings_clone)>n_smallest_clone){
    clone_groupings_clone <-
      clone_groupings_clone[sample(clone_groupings_clone$Barcode,(n_smallest_clone+round((nrow(clone_groupings_clone)-n_smallest_clone)*0.1))),]}
  clone_groupings_adjusted <- rbind(clone_groupings_adjusted, clone_groupings_clone)}
clone_groupings_adjusted <- clone_groupings_adjusted[clone_groupings_adjusted$clone != "Exclude",]

ref_barc <- colnames(seurat_iCNV_object)[seurat_iCNV_object@meta.data[,"reference"]=="Ref"]
seurat_iCNV_object$clone[colnames(seurat_iCNV_object) %in% ref_barc] <- paste0("Pt", patient_name, "_Benign_Reference")
seurat_iCNV_clonal <- subset(seurat_iCNV_object, cells = c(clone_groupings_adjusted$Barcode, ref_barc))

clonal_annotations <- seurat_iCNV_clonal@meta.data[,c("Barcode","clone")]
colnames(clonal_annotations) <- c("Barcode", "Histology")
data.table::fwrite(as.matrix(seurat_iCNV_clonal[["Spatial"]]$counts), file.path(out_dir_clonal, "clone_sampled/final_counts_clonal.tsv"), sep = "\t", quote = TRUE, row.names = TRUE)
write.table(clonal_annotations, file.path(out_dir_clonal, "clone_sampled", "final_clonal_annotations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

table(seurat_iCNV_clonal$clone)
inferCNV_object_clonal <- run_infercnv_pipeline(
  raw_counts_matrix_path = file.path(out_dir_clonal, "clone_sampled/final_counts_clonal.tsv"),
  annotations_path       = file.path(out_dir_clonal, "clone_sampled/final_clonal_annotations.tsv"),
  out_dir                = file.path(out_dir_clonal, "clone_sampled"),
  ref_group_names        = paste0("Pt", patient_name, "_Benign_Reference"),
  resume_mode            = FALSE,
  cluster_by_groups      = TRUE,
  k_obs_groups = 1
)
```


## Step 4F) Splitting initial_clones
You may decide that an initial_clone actually contains multiple clones and you need to further divide. There are multiple ways to do this but the method we thought best was to divide only based on further heircahical clustering
```r
## The clone calls for this patient now look like this
clone_groupings[clone_groupings$clone=="c01", "clone"] <- "0"
clone_groupings[clone_groupings$clone=="c02", "clone"] <- "X1_X2_split"
clone_groupings[clone_groupings$clone=="c03", "clone"] <- "0-E_split"
clone_groupings[clone_groupings$clone=="c04", "clone"] <- "X1"
clone_groupings[clone_groupings$clone=="c05", "clone"] <- "X1"
clone_groupings[clone_groupings$clone=="c06", "clone"] <- "F"
clone_groupings[clone_groupings$clone=="c07", "clone"] <- "X1"
clone_groupings[clone_groupings$clone=="c08", "clone"] <- "H"
clone_groupings[clone_groupings$clone=="c09", "clone"] <- "Included in sgl" 
clone_groupings[clone_groupings$clone=="c10", "clone"] <- "Exclude"
clone_groupings[clone_groupings$clone=="sgl", "clone"] <- "Exclude"

clone_groupings_adjusted <- clone_groupings[clone_groupings$clone_V1 %in% c("c02"),] ## This means inferCNV only runs on the initial_clone c02

ref_barc <- colnames(seurat_iCNV_object)[seurat_iCNV_object@meta.data[,"reference"]=="Ref"]
seurat_iCNV_object$clone[colnames(seurat_iCNV_object) %in% ref_barc] <- paste0("Pt", patient_name, "_Benign_Reference")
seurat_iCNV_clonal <- subset(seurat_iCNV_object, cells = c(clone_groupings_adjusted$Barcode, ref_barc))
clonal_annotations <- seurat_iCNV_clonal@meta.data[,c("Barcode","clone")]
colnames(clonal_annotations) <- c("Barcode", "Histology")
data.table::fwrite(as.matrix(seurat_iCNV_clonal[["Spatial"]]$counts), file.path(out_dir_clonal, "clone_sampled/final_counts_clonal.tsv"), sep = "\t", quote = TRUE, row.names = TRUE)
write.table(clonal_annotations, file.path(out_dir_clonal, "clone_sampled", "final_clonal_annotations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

inferCNV_object_clonal <- run_infercnv_pipeline(
  raw_counts_matrix_path = file.path(out_dir_clonal, "clone_sampled/final_counts_clonal.tsv"),
  annotations_path       = file.path(out_dir_clonal, "clone_sampled/final_clonal_annotations.tsv"),
  out_dir                = file.path(out_dir_clonal, "clone_sampled"),
  ref_group_names        = paste0("Pt", patient_name, "_Benign_Reference"),
  resume_mode            = FALSE,
  cluster_by_groups      = FALSE,
  k_obs_groups = 3 # this determines the number of clusters and will need to be adapted for each instance
)

## By taking the observation_groupings.txt file which is outputted, we can use this clone splitting
clone_split <- read.table(paste0(inputs_dir, "/clone_splits/infercnv.observation_groupings_c02_k3.txt"))
clone_split[clone_split$Dendrogram.Group==1, "clone"] <- "c02.1"
clone_split[clone_split$Dendrogram.Group==2, "clone"] <- "c02.2"
clone_split[clone_split$Dendrogram.Group==3, "clone"] <- "c02.3"
clone_groupings[rownames(clone_split), "clone"] <- clone_split$clone

## This can be done multiple times to produce the final clone calls for this patient
```
By then checking the location of these divided clones spatially, and checking the signal on the heatmap, we can determine if the split is indeed required, and what to now name these clones
![inferCNV heatmap for c02 clone split](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_clone_split_heatmap_12June26.png)
![Spatial images for c02 clone split](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_clone_split_spatial_12June26.png)
In section P2, we can see c02.3 has it's own spatial location, and in the heatmap we see a unique gain on chr18p.
Therefore, in this situation, c02.1 & c02.2 can be combined, whereas c02.3 is its own clone. So they are seperate X-clones (c02.1-2=X1 & c02.3=X2)

As a reminder:
- Each clone must have a unique CNV profile
- Each region of cancer must be >10 barcodes

A further split was conducted on c03, now the final clone calls for this patient are:
```r
clone_groupings[clone_groupings$clone=="c01", "clone"] <- "0"
clone_groupings[clone_groupings$clone=="c02", "clone"] <- "X1_X2_split"
clone_groupings[clone_groupings$clone=="c03", "clone"] <- "0-E_split"
clone_groupings[clone_groupings$clone=="c04", "clone"] <- "X1"
clone_groupings[clone_groupings$clone=="c05", "clone"] <- "X1"
clone_groupings[clone_groupings$clone=="c06", "clone"] <- "F"
clone_groupings[clone_groupings$clone=="c07", "clone"] <- "X1"
clone_groupings[clone_groupings$clone=="c08", "clone"] <- "H"
clone_groupings[clone_groupings$clone=="c09", "clone"] <- "Included in sgl" 
clone_groupings[clone_groupings$clone=="c10", "clone"] <- "Exclude"
clone_groupings[clone_groupings$clone=="sgl", "clone"] <- "Exclude"

clone_split <- read.table(paste0(inputs_dir, "/clone_splits/Pt20_infercnv.observation_groupings_c02_k3_12Mar26.txt"))
clone_split[clone_split$Dendrogram.Group==1, "clone"] <- "X1"
clone_split[clone_split$Dendrogram.Group==2, "clone"] <- "X1"
clone_split[clone_split$Dendrogram.Group==3, "clone"] <- "X2"
clone_groupings[rownames(clone_split), "clone"] <- clone_split$clone

clone_split <- read.table(paste0(inputs_dir, "/clone_splits/Pt20_infercnv.observation_groupings_c03_k11_13Mar26.txt"))
clone_split[clone_split$Dendrogram.Group==1, "clone"] <- "0"
clone_split[clone_split$Dendrogram.Group==2, "clone"] <- "0"
clone_split[clone_split$Dendrogram.Group==3, "clone"] <- "0"
clone_split[clone_split$Dendrogram.Group==4, "clone"] <- "Exclude"
clone_split[clone_split$Dendrogram.Group==5, "clone"] <- "0"
clone_split[clone_split$Dendrogram.Group==6, "clone"] <- "C"
clone_split[clone_split$Dendrogram.Group==7, "clone"] <- "0"
clone_split[clone_split$Dendrogram.Group==8, "clone"] <- "A"
clone_split[clone_split$Dendrogram.Group==9, "clone"] <- "B"
clone_split[clone_split$Dendrogram.Group==10, "clone"] <- "D"
clone_split[clone_split$Dendrogram.Group==11, "clone"] <- "E"
clone_groupings[rownames(clone_split), "clone"] <- clone_split$clone
```

---

# Step 5) Visualise the clones


## Step 5a) Spatial and inferCNV plots
Now we have the final clone calls, we can regenerate the spatial images, the inferCNV heatmap and do some further analysis on the whole-patient

To regenerate the spatial images & the inferCNV heatmap, use the same code as above. 

The final spatial images for this patient are:
![Final spatial plots](https://github.com/SPACEgroupX/SPACEmapX/blob/main/Guide_Figures/SPACEmapX_github_final_spatial_12June26.png)

The final inferCNV heatmap is:
![Final inferCNV heatmap](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_final_heatmap_12June26.png)


## Step 5b) Whole-patient plots
Below we will run through some initial analyses that can be done on the whole patient
```r
seurat_visium <- readRDS(file.path(path, "seurat_object.RDS"))

clone_groupings <- read.csv(paste0(out_dir_seurat, "/clone/clone_groupings_", patient_name, ".csv"))
rownames(clone_groupings) <- clone_groupings$Barcode
histology_annotations <- read.csv(paste0(out_dir_seurat, "/clone/histology_annotations_", patient_name, ".csv"))
rownames(histology_annotations) <- histology_annotations$Barcode

for (clone_meta in c("clone", "clone_V1")) {
  seurat_visium[[clone_meta]] <- clone_groupings[colnames(seurat_visium), clone_meta]
  seurat_visium[[clone_meta]][is.na(seurat_visium[[clone_meta]])] <- "Other"}
seurat_visium@meta.data$Histology <- histology_annotations[colnames(seurat_visium), "Histology"]

seurat_visium <- subset(seurat_visium, subset = !clone %in% c("Exclude"))
seurat_visium <- SCTransform(seurat_visium, method = "glmGamPoi", assay = "Spatial", verbose = F, conserve.memory=TRUE, do.scale=TRUE)
seurat_visium <- RunPCA(seurat_visium, assay = "SCT", verbose = FALSE)
seurat_visium <- FindNeighbors(seurat_visium, reduction = "pca", dims = 1:30)
seurat_visium <- FindClusters(seurat_visium, verbose = FALSE)
seurat_visium <- RunUMAP(seurat_visium, reduction = "pca", dims = 1:30)
seurat_visium@meta.data$percent.mt <- PercentageFeatureSet(seurat_visium, pattern = "^MT-")

UMAPspatial=as.data.frame(seurat_visium@reductions[["umap"]]@cell.embeddings)
UMAPspatial$Barcode=rownames(UMAPspatial)
UMAPspatial <- merge(UMAPspatial, as.matrix(seurat_visium@meta.data), by="Barcode", all=TRUE)

## PLOT 5i) 
pdf(paste0(out_dir_seurat, "/clone/patient_analysis/UMAP_annotation_plots_", patient_name, ".pdf"), width=10, height=10)
DimPlot(seurat_visium, group.by = "Histology", reduction = "umap", label = TRUE, repel=TRUE, label.box = TRUE, label.color="white", cols = histology_cols) + ggtitle(paste0("Histology on UMAP in ", patient_name))
DimPlot(seurat_visium, group.by = "clone", reduction = "umap", label = TRUE, repel=TRUE,label.box = TRUE, label.color="white", cols = clone_colours) + ggtitle(paste0("Clones on UMAP in ", patient_name))
dev.off()

## PLOT 5ii) -  Show % of each clone is which Histology
df_percent <- UMAPspatial %>%
  group_by(clone, Histology) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(percent = (n / sum(n)) * 100) %>%
  ungroup() %>%
  complete(clone, Histology, fill = list(n = 0, percent = 0))
pdf(paste0(out_dir_seurat, "/clone/patient_analysis", "/histology_per_clone_", patient_name, ".pdf"), width=8, height=4)
ggplot() +
  geom_col(data=df_percent, aes(x=clone, y=percent, fill=as.factor(Histology)), position=position_dodge(), colour="black") +
  labs(x="Clone", y="%", title=paste0("% of each Histology Per Clone in ", patient_name)) +
  theme_light() + ylim(0,100) +
  scale_fill_manual(values = histology_cols, name="Histology") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
dev.off()
```

Examples of the additional whole-patient plots:
![Whole-patient plots](https://github.com/SPACEgroupX/SPACEmapX/blob/main/Guide_Figures/SPACEmapX_github_whole_patient_plots_12June26.png)



## Step 5C) Visualise the clones as a cross-section
In order to generate a cross-section plot, we use the list of spatial images generated above (multisection_plot). 
The design parameter then determines the layout (where A = section_names[1], B = section_names[2], and so on)

```r
## Per-patient whole-prostate composite image parameters
wp_layouts <- list(
  pt20 = list(
    design =
      "GF
       #E
       DC
       BA")
)
wp_layouts <- lapply(wp_layouts, function(x) {
  lines <- trimws(strsplit(x$design, "\n")[[1]])
  x$lines     <- lines
  x$height    <- length(lines) * 2
  x$width_div <- max(nchar(lines)) * 2
  x
})

get_design_letters <- function(design) {
  chars   <- unlist(strsplit(design, ""))
  letters <- unique(chars[grepl("[A-Z]", chars)])
  sort(letters)
}
make_cross_section_plot <- function(plots, wp_layout, section_names) {
  names(plots) <- section_names
  letters_used <- get_design_letters(wp_layout$design)
  
  plot_list <- setNames(lapply(section_names, function(s) plots[[s]]), letters_used)
  names(plot_list) <- letters_used
  
  do.call(
    patchwork::wrap_plots,
    c(plot_list, list(design = wp_layout$design))
  ) & theme(plot.margin = unit(rep(0, 4), "pt"), panel.spacing = unit(0, "pt"), plot.title = element_blank())
}

## Generating the plot
wp_layout <- wp_layouts[["pt20"]]
prostate <- make_cross_section_plot(plots = multisection_plot, wp_layout = wp_layout, section_names = section_names)
ggsave(file.path(out_dir_seurat, "clone", paste0("Spatial_cross_section_", patient_name, ".pdf")),
       prostate, width  = wp_layout$width_div, height = wp_layout$height)
```
Cross-section plot:
![Spatial cross-section combined plot](https://github.com/SPACEgroupX/SPACEmapX/blob/main/Guide_Figures/SPACEmapX_github_cross_section_12June26.png)



## Step 5D) ComplexHeatmap plotting of inferCNV outputs

By applying the function presented here:
https://github.com/spatial-research/OncoClonifyST/blob/main/R/infercnv_heatmap_visualization.R

```r
## Sampled clonal heatmap ----------------------------------------------------------------------------------------
inferCNV_object_clonal <- readRDS(file.path(out_dir_clonal, "clone_sampled/run.final.infercnv_obj"))

histology_annotations <- read.table(file.path(out_dir, "final_annotations_withRef.tsv"), sep = "\t")
colnames(histology_annotations) <- c("Barcode", "Histology")
histology_annotations <- histology_annotations[histology_annotations$Barcode %in% colnames(inferCNV_object_clonal@expr.data), ]
rownames(histology_annotations) <- histology_annotations$Barcode

histology_annotations$Histology <- gsub(paste0("Pt", patient_name, "_Benign_Reference"), "Benign", histology_annotations$Histology)
histology_cols <- c(histology_cols, "Benign"="#CAF0F8")

section_names_order <- gsub("\\-", "\\.", section_names)
section_names_order = section_names_order[section_names_order %in% str_remove(str_remove(colnames(inferCNV_object_clonal@expr.data), "_[^_]*$"), "^[^_]*_")]

complex_heatmap_unordered(
  infercnv_obj = inferCNV_object_clonal,
  output_dir = paste0(out_dir_clonal, "/clone_sampled"),
  heatmap_thresholds_file = paste0(out_dir_clonal, "/clone_sampled/infercnv.heatmap_thresholds.txt"),
  obs_class = "Clone",
  annotation_name = "Histology",
  output_name = "complex_heatmap_clonal",
  annotation_df = histology_annotations,
  class_cols = clone_colours,
  anno_cols = histology_cols,
  sample_order=section_names_order,
  clone_order = clone_heatmap_order
)
```
We can then generate these improved ComplexHeatmap plots:
![ComplexHeatmap](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_ComplexHeatmap_12June26.png)


Within each clone, these can be plotted with either heirachical clustering or randomly ordered.
Heirachical clustering is ideal for determining if clones need further splitting, however randomly ordered is better for final visualisations
We can then generate these improved ComplexHeatmap plots:
![Comparison of the two choices for ComplexHeatmap ordering](https://github.com/SPACEgroupX/SPACEmapX/blob/main/Guide_Figures/SPACEmapX_github_hClust_randClust_heatmap_comparison_12June26.png)



# Step 6 - Generate a clonal tree
Unfortunately this step could not be accurately and consistently automated.
Instead, manual selection of notable CNVs is required.

In order to produce the clonal 'phylogenetic' tree of clonal progression, we recommend using the randomly-ordered & sampled version of the ComplexHeatmap of clones.
Then, we suggest ignoring any CNV signals that are very thin, very weak, or are present in Clone 0

For this example patient, the key CNVs have been highlighted here:
![Major CNVs present](https://github.com/SPACEgroupX/SPACEmapX/blob/a53e987a054c7e7e39d59df0043493aa7006b05b/Guide_Figures/SPACEmapX_github_CNVs_onHeatmap_12June26.png)

- Gains or Losses could be smaller regions, whole chromsome arms, or whole chromosomes.
- We also made these decisions based on the assumption that a double loss could not be re-gained.
- In certain rare situations, it was important to determine which chromatid the gains/lossses occured. In these situations of gains/losses of whole chromatid (or arms), we determined that these could occur on either the chromatid that was carrying the single losses and gains that had already occured in previous clones (ipsilateral), or on the normal unaltered arm (contralateral) if this was still present.

By then determining the logic ordering of these CNVs, we can determine the clonal tree.

Finally, in the clone trees, the line lengths are determined by the number of major CNA. While the circle sizes are determined by the number of barcodes in that clone. The code below generates these sizes (in cm) normalised to 10,000 barcodes to enable comparison between patients
```r
clone_freq <- as.data.frame(table(clone_groupings$clone))
min_freq      <- min(clone_freq$Freq, na.rm = TRUE)
sampled       <- round((clone_freq$Freq - min_freq) * 0.1, 0) + min_freq
scale_factor_unsampled  <- clone_freq$Freq / max(clone_freq$Freq, na.rm = TRUE)
scale_factor_10k <- sampled / 1000
max_size=10 #cm

result_df <- data.frame(
  "Clone"       = clone_freq$Var1,
  "Sampled #"   = sampled,
  "Total spots" = clone_freq$Freq,
  "Scale factor"= round(scale_factor_unsampled, 2),
  "Area (cm^2)" = round((max_size * scale_factor_unsampled), 2),
  "Diameter"    = round(2*sqrt((max_size*scale_factor_unsampled) / pi), 2),
  "Scale factor 10k"= round(scale_factor_10k, 2),
  "Area (cm^2) 10k" = round((max_size * scale_factor_10k), 2),
  "Diameter 10k"    = round(2*sqrt((max_size*scale_factor_10k) / pi), 2),
  check.names   = FALSE)
write.csv(result_df, paste0(out_dir, "/phylo_tree_clonal_freq_circle_size_", patient_name,".csv")) 
```

![Final Clonal Tree](https://github.com/SPACEgroupX/SPACEmapX/blob/092e4f46c70eca722970c9f9d937c3a407c6aff7/Guide_Figures/SPACEmapX_github_clonal_tree_12June26.png)






