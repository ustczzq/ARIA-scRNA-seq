library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

##Differential gene analysis
merged_sce <- readRDS("PBMC_merged_sce.rds")

####"Baseline_ARIA" vs "ARIA"
cell_types <- unique(merged_sce$celltype)
diff_genes_list <- list()
for(current_celltype in cell_types) {
  sce_subset <- subset(merged_sce, celltype == current_celltype)
  diff_genes <- tryCatch({FindMarkers(sce_subset,
                                      ident.1 = "ARIA",
                                      ident.2 = "Baseline_ARIA",
                                      test.use = "MAST",
                                      group.by = "group", 
                                      min.pct = 0.05,     
                                      logfc.threshold = 0) 
  }, error = function(e) {
    message("Skipping ", current_celltype, ": ", e$message)
    return(NULL)
  })
  if(is.null(diff_genes)) next
  diff_genes$gene <- rownames(diff_genes)
  diff_genes$celltype <- current_celltype
  diff_genes$p_val_FDR <- p.adjust(diff_genes$p_val, method = "fdr")
  diff_genes$significant <- ifelse(diff_genes$p_val_FDR < 0.001 & abs(diff_genes$avg_log2FC) > 0.4, 
                                   "significant", "not_significant")
  diff_genes_list[[current_celltype]] <- diff_genes
}
all_diff_genes <- do.call(rbind, diff_genes_list)
write.csv(all_diff_genes, "ARIA vs Baseline_ARIA celltype DEGs.csv", row.names = FALSE)

####"Baseline_ARIA" vs "Remission"
cell_types <- unique(merged_sce$celltype)
diff_genes_list <- list()
for(current_celltype in cell_types) {
  sce_subset <- subset(merged_sce, celltype == current_celltype)
  
  diff_genes <- tryCatch({FindMarkers(sce_subset,
                                      ident.1 = "Remission",
                                      ident.2 = "Baseline_ARIA",
                                      test.use = "MAST",
                                      group.by = "group", 
                                      min.pct = 0.05,     
                                      logfc.threshold = 0) 
  }, error = function(e) {
    message("Skipping ", current_celltype, ": ", e$message)
    return(NULL)
  })
  if(is.null(diff_genes)) next
  diff_genes$gene <- rownames(diff_genes)
  diff_genes$celltype <- current_celltype
  diff_genes$p_val_FDR <- p.adjust(diff_genes$p_val, method = "fdr")
  diff_genes$significant <- ifelse(diff_genes$p_val_FDR < 0.001 & abs(diff_genes$avg_log2FC) > 0.4, 
                                   "significant", "not_significant")
  diff_genes_list[[current_celltype]] <- diff_genes
}
all_diff_genes <- do.call(rbind, diff_genes_list)
write.csv(all_diff_genes, "Remission vs Baseline_ARIA celltype DEGs.csv", row.names = FALSE)

####"Baseline_nonARIA" vs "nonARIA"
cell_types <- unique(merged_sce$celltype)
diff_genes_list <- list()
for(current_celltype in cell_types) {
  sce_subset <- subset(merged_sce, celltype == current_celltype)
  diff_genes <- tryCatch({FindMarkers(sce_subset,
                                      ident.1 = "nonARIA",
                                      ident.2 = "Baseline_nonARIA",
                                      test.use = "MAST",
                                      group.by = "group", 
                                      min.pct = 0.05,     
                                      logfc.threshold = 0) 
  }, error = function(e) {
    message("Skipping ", current_celltype, ": ", e$message)
    return(NULL)
  })
  if(is.null(diff_genes)) next
  diff_genes$gene <- rownames(diff_genes)
  diff_genes$celltype <- current_celltype
  diff_genes$p_val_FDR <- p.adjust(diff_genes$p_val, method = "fdr")
  diff_genes$significant <- ifelse(diff_genes$p_val_FDR < 0.001 & abs(diff_genes$avg_log2FC) > 0.4, 
                                   "significant", "not_significant")
  diff_genes_list[[current_celltype]] <- diff_genes
}
all_diff_genes <- do.call(rbind, diff_genes_list)
write.csv(all_diff_genes, "nonARIA vs Baseline_nonARIA celltype DEGs.csv", row.names = FALSE)
