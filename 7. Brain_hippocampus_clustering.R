library(Matrix)
library(patchwork)
library(cowplot)
library(harmony)
library(Seurat)
library(ggplot2)
library(tidyr)
library(dplyr)
library(scDblFinder)
library(SCP)

#PRJNA1182356
sample_paths <- list.dirs(brain_hippocampus_raw_10x_folder)[-1]
names(sample_paths) <- basename(sample_paths)
seurat_list <- lapply(tmp, function(path) {
  CreateSeuratObject(counts = Read10X(path),
                     min.cells = 3, 
                     min.features = 200, 
                     project = basename(path))
})
merged_seurat <- merge(seurat_list[[1]], 
                       y = seurat_list[-1], 
                       add.cell.ids = names(seurat_list))

##calculate mitochondrial gene expression percentage
mito_genes <- rownames(merged_seurat)[grep("^MT-", rownames(merged_seurat),ignore.case = T)]
merged_seurat <- PercentageFeatureSet(merged_seurat, features = mito_genes, col.name = "percent_mito")
##calculate hemoglobin gene expression percentage
HB_genes <- c("HBB","HBD","HBG2","HBZ","HBA2","HBA1","HBM","HBQ1","HBG1","HBE1")
merged_seurat <- PercentageFeatureSet(merged_seurat,  features = HB_genes,col.name = "percent_hb")

#QC
seurat_list <- SplitObject(merged_seurat, split.by = "orig.ident")






































