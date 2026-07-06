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

sample_paths <- list.dirs(raw_10x_folder)[-1]
names(sample_paths) <- basename(sample_paths)
seurat_list <- lapply(sample_paths, function(path) {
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

##quality control
seurat_list <- SplitObject(merged_seurat, split.by = "orig.ident")
mark_doublets <- function(seurat_obj) {
  seurat_obj <- subset(seurat_obj, 
                       subset = 
                         nCount_RNA > 1000 &
                         nCount_RNA < 25000 & 
                         nFeature_RNA > 500 & 
                         nFeature_RNA < 6000 & 
                         percent_mito < 10 &
                         percent_hb < 1)
  sce <- as.SingleCellExperiment(seurat_obj)
  sce <- scDblFinder(sce, dbr = 0.1, dbr.sd = 0.2)
  seurat_obj$scDblFinder.score <- sce$scDblFinder.score
  seurat_obj$scDblFinder.class <- sce$scDblFinder.class
  print(table(seurat_obj$scDblFinder.class))
  return(seurat_obj)
}
for (i in seq_along(seurat_list)) { 
  tryCatch({
    seurat_list[[i]] <- mark_doublets(seurat_list[[i]])
    cat(paste0("successfully carried out ", i, " seurat object\n"))
  }, error = function(e) {
    cat(paste0("error in ", i, " seurat object: ", conditionMessage(e), "\n"))
  })
}
merged_sce <- merge(seurat_list[[1]], 
                    y = seurat_list[-1])

#remove scDblFinder-predicted doublets
merged_sce <- subset(merged_sce, subset = scDblFinder.class %in% c("singlet"))

merged_sce$drug <- ifelse(merged_sce$orig.ident %in% c("Patient1_Lecane","Patient2_Lecane","Patient3_Lecane","Patient4_Lecane","Patient5_Lecane","Patient6_Lecane"), "Lecanemab", "SHR-1707")

merged_sce <- Seurat::NormalizeData(merged_sce, verbose = FALSE)
merged_sce <- FindVariableFeatures(merged_sce, selection.method = "vst", nfeatures = 3000)
variable_features <- VariableFeatures(merged_sce)
mito_genes <- rownames(merged_sce)[grep("^MT-", rownames(merged_sce), ignore.case = T)]
ribo_genes <- rownames(merged_sce)[grep("^Rp[sl]", rownames(merged_sce), ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(merged_sce) <- variable_features_filtered
merged_sce <- ScaleData(merged_sce, verbose = FALSE)
merged_sce <- RunPCA(merged_sce, verbose = FALSE)
merged_sce <- RunHarmony(merged_sce, group.by.vars = c("orig.ident", "drug"))
DimPlot(merged_sce, reduction = "harmony", raster = F, pt.size = .1, group.by = "drug")
ElbowPlot(merged_sce, ndims = 50)
merged_sce <- RunUMAP(merged_sce, reduction = "harmony", dims = 1:25)
merged_sce <- FindNeighbors(merged_sce, reduction = "harmony", dims = 1:25)
merged_sce <- FindClusters(merged_sce, resolution = 0.1)
CellDimPlot(merged_sce, reduction = "umap", group.by = "seurat_clusters", label = F, raster = FALSE, pt.size = .1)
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate major cell populations (Omitted).
CellDimPlot(merged_sce, reduction = "umap", group.by = "bigcelltype", label = F, raster = FALSE, pt.size = .1) #UMAP visualization of PBMCs, dot colored by major cell types
CellDimPlot(merged_sce, reduction = "umap", group.by = "drug", label = F, raster = FALSE, pt.size = .1) #UMAP visualization of PBMCs, dot colored by distinct cohorts
markers_refined <- c("CD3D","CD4","CD8A","TRDC","NKG7","CD79A","CST3","FCER1A","CD34","PPBP")
cluster_order <- c("CD4T","CD8T","ydT","NK","B","Monocyte","DC","Progenitor","Platelet")
DotPlot(merged_sce, 
              features = markers_refined, 
              group.by = "bigcelltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) + 
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
