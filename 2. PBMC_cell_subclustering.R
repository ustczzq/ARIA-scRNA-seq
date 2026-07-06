library(Matrix)
library(patchwork)
library(cowplot)
library(harmony)
library(Seurat)
library(ggplot2)
library(tidyr)
library(dplyr)
library(SCP)

#CD4
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_CD4 <- subset(merged_sce, subset = bigcelltype %in% c("CD4T"))

sce_CD4$celltype <- factor(sce_CD4$celltype,
                           levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg"))

sce_CD4 <- Seurat::NormalizeData(sce_CD4, verbose = FALSE)
sce_CD4 <- FindVariableFeatures(sce_CD4, selection.method = "vst", nfeatures = 3000)
variable_features <- VariableFeatures(sce_CD4)
mito_genes <- rownames(sce_CD4)[grep("^MT-", rownames(sce_CD4),ignore.case = T)]
ribo_genes <- rownames(sce_CD4)[grep("^Rp[sl]", rownames(sce_CD4),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_CD4) <- variable_features_filtered
sce_CD4 <- ScaleData(sce_CD4, vars.to.regress = "nCount_RNA", verbose = FALSE)
sce_CD4 <- RunPCA(sce_CD4, verbose = FALSE)
VariableFeaturePlot(sce_CD4)
sce_CD4 <- RunHarmony(sce_CD4, group.by.vars = c("orig.ident", "drug"))
DimPlot(sce_CD4, reduction = "harmony", raster = F, pt.size = .1, group.by = "drug")
ElbowPlot(sce_CD4, ndims = 50)
sce_CD4 <- RunUMAP(sce_CD4, reduction = "harmony", dims = 1:15)

CellDimPlot(sce_CD4, group.by = "celltype", reduction = "umap")

markers_refined <- c("CCR7","SELL","TCF7","GZMK","GZMA","PRF1","GZMB","CCR4","GATA3","CCR6","RORC","FOXP3","CTLA4")
cluster_order <- c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg")
DotPlot(sce_CD4, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) +
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_CD4, "sce_CD4.rds")

#CD8
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_CD8 <- subset(merged_sce, subset = bigcelltype %in% c("CD8T"))

sce_CD8$celltype <- factor(sce_CD8$celltype,
                           levels = c("CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT"))

sce_CD8 <- Seurat::NormalizeData(sce_CD8, verbose = FALSE)
sce_CD8 <- FindVariableFeatures(sce_CD8, selection.method = "vst", nfeatures = 3000)
variable_features <- VariableFeatures(sce_CD8)
mito_genes <- rownames(sce_CD8)[grep("^MT-", rownames(sce_CD8),ignore.case = T)]
ribo_genes <- rownames(sce_CD8)[grep("^Rp[sl]", rownames(sce_CD8),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_CD8) <- variable_features_filtered
sce_CD8 <- ScaleData(sce_CD8, verbose = FALSE)
sce_CD8 <- RunPCA(sce_CD8, verbose = FALSE)
VariableFeaturePlot(sce_CD8)
sce_CD8 <- RunHarmony(sce_CD8, group.by.vars = c("orig.ident", "drug"))
DimPlot(sce_CD8, reduction = "harmony", raster = F, pt.size = .1, group.by = "drug")
ElbowPlot(sce_CD8, ndims = 50)
sce_CD8 <- RunUMAP(sce_CD8, reduction = "harmony", dims = 1:20)

CellDimPlot(sce_CD8, group.by = "celltype", reduction = "umap")

markers_refined <- c("CCR7","SELL","TCF7","GZMK","GZMB","PRF1","SLAMF6","CXCR5","TOX","IKZF1","TYROBP","KLRC2","MKI67","PCNA","TRAV1-2","KLRB1")
cluster_order <- c("CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT")
DotPlot(sce_CD8, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) +  
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_CD8, "sce_CD8.rds")

#ydT+NK
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_NKydT <- subset(merged_sce, subset = bigcelltype %in% c("ydT","NK"))

sce_NKydT$celltype <- factor(sce_NKydT$celltype,
                             levels = c("ydT-TRDV1","ydT-TRDV2","NK-CD56bright","NK-CD56dim"))

sce_NKydT <- Seurat::NormalizeData(sce_NKydT, verbose = FALSE)
sce_NKydT <- FindVariableFeatures(sce_NKydT, selection.method = "vst", nfeatures = 3000)
variable_features <- VariableFeatures(sce_NKydT)
mito_genes <- rownames(sce_NKydT)[grep("^MT-", rownames(sce_NKydT),ignore.case = T)]
ribo_genes <- rownames(sce_NKydT)[grep("^Rp[sl]", rownames(sce_NKydT),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_NKydT) <- variable_features_filtered
sce_NKydT <- ScaleData(sce_NKydT, verbose = FALSE)
sce_NKydT <- RunPCA(sce_NKydT, verbose = FALSE)
VariableFeaturePlot(sce_NKydT)
sce_NKydT <- RunHarmony(sce_NKydT, group.by.vars = c("orig.ident", "drug"))
DimPlot(sce_NKydT, reduction = "harmony", raster = F, pt.size = .1, group.by = "drug")
ElbowPlot(sce_NKydT, ndims = 50)
sce_NKydT <- RunUMAP(sce_NKydT, reduction = "harmony", dims = 1:6)

CellDimPlot(sce_NKydT, group.by = "celltype", reduction = "umap")

markers_refined <- c("TRDV1","TRGV3","TRDV2","TRGV9","NCAM1","FCGR3A","FGFBP2","GZMB","PRF1")
cluster_order <- c("ydT-TRDV1","ydT-TRDV2","NK-CD56bright","NK-CD56dim")
DotPlot(sce_NKydT, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) + 
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_NKydT, "sce_NKydT.rds")

#B
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_B <- subset(merged_sce, subset = bigcelltype %in% c("B"))

sce_B$celltype <- factor(sce_B$celltype,
                         levels = c("B-naive","B-activated","B-memory","B-plasma"))

sce_B <- Seurat::NormalizeData(sce_B)
sce_B <- FindVariableFeatures(sce_B, selection.method = "vst", nfeatures = 3000)
variable_features <- VariableFeatures(sce_B)
mito_genes <- rownames(sce_B)[grep("^MT-", rownames(sce_B),ignore.case = T)]
ribo_genes <- rownames(sce_B)[grep("^Rp[sl]", rownames(sce_B),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_B) <- variable_features_filtered
sce_B <- ScaleData(sce_B, vars.to.regress = "nCount_RNA", verbose = FALSE)
sce_B <- RunPCA(sce_B, verbose = FALSE)
VariableFeaturePlot(sce_B)
sce_B <- RunHarmony(sce_B, group.by.vars = c("orig.ident","drug"))
DimPlot(sce_B, reduction = "harmony", raster = F, pt.size = .1, group.by = "drug")
ElbowPlot(sce_B,ndims = 50)
sce_B <- RunUMAP(sce_B, reduction = "harmony", dims = 1:12)

CellDimPlot(sce_B, group.by = "celltype", reduction = "umap")

markers_refined <- c("IL4R","IGHD","TCL1A","FCER2","FOS","JUN","CD69","AIM2","CRIP2","TNFRSF13B","CD27","JCHAIN","CD38","MZB1")
cluster_order <- c("B-naive","B-activated","B-memory","B-plasma")
DotPlot(sce_B, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) + 
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_B, "sce_B.rds")

#Myeloid
#Manually remove doublets and debris using gene expression data. Re-cluster and annotate cell subpopulations (Omitted).
sce_Myeloid <- subset(merged_sce, subset = bigcelltype %in% c("Monocyte", "DC"))

sce_Myeloid$celltype <- factor(sce_Myeloid$celltype, levels = c("CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                                "cDC1","cDC2","pDC"))

sce_Myeloid <- Seurat::NormalizeData(sce_Myeloid, verbose = FALSE)
variable_features <- VariableFeatures(sce_Myeloid)
mito_genes <- rownames(sce_Myeloid)[grep("^MT-", rownames(sce_Myeloid),ignore.case = T)]
ribo_genes <- rownames(sce_Myeloid)[grep("^Rp[sl]", rownames(sce_Myeloid),ignore.case = T)]
variable_features_filtered <- setdiff(variable_features, c(mito_genes, ribo_genes))
VariableFeatures(sce_Myeloid) <- variable_features_filtered
sce_Myeloid <- ScaleData(sce_Myeloid, verbose = FALSE)
sce_Myeloid <- RunPCA(sce_Myeloid, verbose = FALSE)
VariableFeaturePlot(sce_Myeloid)
sce_Myeloid <- RunHarmony(sce_Myeloid, group.by.vars = c("orig.ident","drug"))
DimPlot(sce_Myeloid, reduction = "harmony", raster = F, pt.size = .1, group.by = "drug")
ElbowPlot(sce_Myeloid,ndims = 50)
sce_Myeloid <- RunUMAP(sce_Myeloid, reduction = "harmony", dims = 1:19)

CellDimPlot(sce_Myeloid, group.by = "celltype", reduction = "umap")

markers_refined <- c("FCGR3A","CX3CR1","CD14","VCAN","S100A10","LGALS2","IL1B","CXCL8","LRRK2","SORL1","CLEC9A","XCR1","CLEC10A","CD1C","CLEC4C","LILRA4")
cluster_order <- c("CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2","cDC1","cDC2","pDC")
DotPlot(sce_Myeloid, 
              features = markers_refined, 
              group.by = "celltype") + 
  RotatedAxis() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
        axis.text.y = element_text(size = 12, color = "black")) +
  scale_y_discrete(limits = rev(cluster_order)) + 
  scale_color_gradient2(low = "lightgrey", mid = "pink", high = "red")
saveRDS(sce_Myeloid, "sce_Myeloid.rds")

merged_sce <- merge(sce_CD8, y = c(sce_CD4, sce_NKydT, sce_Platelet, sce_B, sce_Myeloid, sce_Progenitor),
                    project = "Combined_CellTypes")
merged_sce$celltype <- factor(merged_sce$celltype, levels = c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                                              "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT",
                                                              "ydT-TRDV1","ydT-TRDV2",
                                                              "NK-CD56bright","NK-CD56dim",
                                                              "B-naive","B-activated","B-memory","B-plasma",
                                                              "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                                              "cDC1","cDC2","pDC",
                                                              "Progenitor",
                                                              "Platelet"))
saveRDS(merged_sce, "PBMC_merged_sce.rds")

#ROGUE cell purity
library(ROGUE)
library(tidyverse)
library(SeuratData)
library(Seurat)
library(ggplot2)
library(patchwork)
library(harmony)
library(reshape2)
library(ggpubr)

merged_sce <- readRDS("PBMC_merged_sce.rds")

colors <- c('#4b6aa8','#3ca0cf','#c376a7','#ad98c3','#cea5c7',
            '#53738c','#a5a9b0','#a78982','#696a6c','#92699e',
            '#d69971','#df5734','#6c408e','#ac6894','#d4c2db',
            '#537eb7','#83ab8e','#ece399','#405993','#cc7f73',
            '#b95055','#d5bb72','#bc9a7f','#e0cfda','#d8a0c0',
            '#e6b884','#b05545','#d69a55','#64a776','#cbdaa9',
            '#efd2c9','#da6f6d','#ebb1a4','#a44e89','#a9c2cb',
            '#b85292','#6d6fa0','#8d689d','#c8c7e1','#d25774',
            '#c49abc','#927c9a','#3674a2','#9f8d89','#72567a',
            '#63a3b8','#c4daec','#61bada','#b7deea','#e29eaf',
            '#4490c4','#e6e2a3','#de8b36','#c4612f','#9a70a8',
            '#76a2be','#408444','#c6adb0','#9d3b62','#2d3462')

expr <- GetAssayData(merged_sce, assay = 'RNA',layer = 'counts') 
expr=as.matrix(expr)
meta <- merged_sce@meta.data
expr <- matr.filter(expr, min.cells = 10, min.genes = 10)
ent.res <- SE_fun(expr)
head(ent.res)
SEplot(ent.res)
rogue.value <- CalculateRogue(ent.res, platform = "UMI")
rogue.res.sample <- rogue(
  expr,
  labels = as.character(meta$celltype),
  samples = as.character(meta$orig.ident),
  platform = "UMI",
  span = 0.5
)

table(meta$celltype)
rogue.res_melted_data <- melt(rogue.res.sample)
df = rogue.res_melted_data
table(rogue.res_melted_data$variable)
df$variable <- factor(df$variable, levels=c("CD4-Tnaive","CD4-Tcm","CD4-Tem","CD4-CTL","CD4-Th2","CD4-Th17","CD4-Treg",
                                            "CD8-Tnaive","CD8-Tcm","CD8-Tem","CD8-CTL","CD8-Tpex","CD8-Tex","NKT-like","T-proliferating","MAIT",
                                            "ydT-TRDV1","ydT-TRDV2",
                                            "NK-CD56bright","NK-CD56dim",
                                            "B-naive","B-activated","B-memory","B-plasma",
                                            "CD16-MC","Intermed-MC","CD14-MC-S100A10","CD14-MC-IL1B","CD14-MC-LRRK2",
                                            "cDC1","cDC2","pDC",
                                            "Progenitor",
                                            "Platelet"))
ggboxplot(df, x = "variable", y = "value",
                color = "variable", palette = colors,
                add = "jitter",
                add.params = list(size = 0.5)) + 
  scale_y_continuous(
    limits = c(0, 1),          
    breaks = seq(0, 1, 0.2),   
    expand = c(0, 0.05)        
  ) +
  ggtitle(paste0('')) + 
  theme(
    legend.position = "null",
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5
    ),
    text = element_text(size = 10),
    plot.margin = unit(c(1, 1, 1, 1), "char"),
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1, color = "black", face = "plain"),
    axis.text.y = element_text(size = 12, color = "black", face = "plain"),
    axis.title = element_text(size = 15)
  )+xlab("")+ ylab("ROGUE index")+
  coord_cartesian(clip = "off") + 
  theme(
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )
























