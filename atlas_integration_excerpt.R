# Provenance: Historical transcript, original archive: messages_with_attachments_extract.txt, lines 153–197 and 258–339
# Status: Recovered excerpt / not rerun
# Note: Starts from previously QC-filtered merged_raw_QC.rds. Superseded historical stage/tissue assignments omitted; original doublet removal and annotation code unavailable.
# ============================================================
# 从头开始：数据清洗 + 整合 + Figure 1 + Figure 2
# 第一段：数据加载、清洗、采样、标准化、PCA
# ============================================================
library(Seurat)
library(tidyverse)

base_dir <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
rds_dir  <- file.path(base_dir, "分析结果/RData")
fig_main <- file.path(base_dir, "分析结果/Figure/Main")
fig_supp <- file.path(base_dir, "分析结果/Figure/Supplementary")
dir.create(fig_main, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_supp, recursive = TRUE, showWarnings = FALSE)

# ===== 1. 加载原始QC后数据 =====
cat("加载原始数据...\n")
merged <- readRDS(file.path(rds_dir, "merged_raw_QC.rds"))
cat("原始:", ncol(merged), "cells\n")
print(table(merged$dataset))

# ===== 2. 移除GSE221561（异质性太大）=====
cat("\n移除GSE221561...\n")
merged <- subset(merged, dataset != "GSE221561")
cat("移除后:", ncol(merged), "cells\n")

# ===== 3. 移除GSE199654（只有上皮细胞，对TME分析无意义）=====
cat("移除GSE199654...\n")
merged <- subset(merged, dataset != "GSE199654")
cat("移除后:", ncol(merged), "cells\n")

# ===== 4. GSE188900: 只保留Heso原代组织样本，排除organoid =====
cat("\nGSE188900 group分布:\n")
print(table(merged$group[merged$dataset == "GSE188900"]))

# 保留Heso开头的样本（原代组织），排除organoid（数字编号如296C等）
gse188900_cells <- colnames(merged)[merged$dataset == "GSE188900"]
gse188900_groups <- merged$group[merged$dataset == "GSE188900"]
heso_cells <- gse188900_cells[grepl("^Heso", gse188900_groups)]
non188_cells <- colnames(merged)[merged$dataset != "GSE188900"]
keep_cells <- c(non188_cells, heso_cells)
merged <- subset(merged, cells = keep_cells)
cat("GSE188900清洗后（仅Heso原代组织）:\n")
print(table(merged$dataset))
cat("总细胞:", ncol(merged), "\n")

# Historical tissue/stage annotation omitted: corrected separately in revision.
# ===== 7. 均衡下采样 =====
cat("\n均衡下采样...\n")
set.seed(42)

# 目标: 每个数据集尽量均衡, 小数据集全保留
# GSE145370: 112769 → 50000
# GSE160269: 208659 → 70000
# GSE188900: ~3146 → 全保留
# GSE196756: 31776 → 全保留
# GSE203115: 12014 → 全保留

max_cells <- c(
  "GSE145370" = 50000,
  "GSE160269" = 70000,
  "GSE188900" = 99999,  # 全保留
  "GSE196756" = 99999,
  "GSE203115" = 99999
)

keep_idx <- c()
for (ds in unique(merged$dataset)) {
  ds_idx <- which(merged$dataset == ds)
  n_max <- min(max_cells[ds], length(ds_idx))
  keep_idx <- c(keep_idx, sample(ds_idx, n_max))
}

merged <- merged[, sort(keep_idx)]
cat("下采样后:\n")
print(table(merged$dataset))
cat("总细胞:", ncol(merged), "\n")
gc()

# ===== 8. 标准化 + HVG + Scale + PCA =====
cat("\n标准化...\n")
merged <- NormalizeData(merged, verbose = FALSE)
merged <- FindVariableFeatures(merged, nfeatures = 2000, verbose = FALSE)
merged <- ScaleData(merged, features = VariableFeatures(merged), verbose = FALSE)
merged <- RunPCA(merged, npcs = 30, verbose = FALSE)
cat("PCA完成\n")

# ===== 9. JoinLayers =====
merged <- JoinLayers(merged)
cat("JoinLayers完成\n")

# ===== 10. FastMNN =====
cat("FastMNN...\n")
library(batchelor)

hvg <- VariableFeatures(merged)
expr_mat <- GetAssayData(merged, layer = "data")[hvg, ]
batch_list <- split(seq_len(ncol(expr_mat)), merged$dataset)
mat_list <- lapply(batch_list, function(idx) as.matrix(expr_mat[, idx]))
cat("各batch:", sapply(mat_list, ncol), "\n")

mnn_out <- do.call(batchelor::fastMNN, c(mat_list, list(d = 30)))
cat("FastMNN完成\n")

mnn_emb <- SingleCellExperiment::reducedDim(mnn_out, "corrected")
cell_order <- unlist(batch_list)
mnn_emb_ordered <- mnn_emb[order(cell_order), ]
rownames(mnn_emb_ordered) <- colnames(merged)
colnames(mnn_emb_ordered) <- paste0("MNN_", 1:30)

merged[["mnn"]] <- CreateDimReducObject(
  embeddings = mnn_emb_ordered, key = "MNN_", assay = "RNA")

rm(expr_mat, mat_list, mnn_out, mnn_emb, mnn_emb_ordered)
gc()

# ===== 11. UMAP + 聚类 =====
cat("UMAP + 聚类...\n")
merged <- RunUMAP(merged, reduction = "mnn", dims = 1:30, verbose = FALSE)
merged <- FindNeighbors(merged, reduction = "mnn", dims = 1:30, verbose = FALSE)
merged <- FindClusters(merged, resolution = 0.1, verbose = FALSE)
cat("聚类完成, cluster数:", length(unique(merged$seurat_clusters)), "\n")

# ===== 12. 保存 =====
saveRDS(merged, file.path(rds_dir, "merged_v2_clean.rds"))
cat("\n===== 第一段完成: merged_v2_clean.rds 已保存 =====\n")
cat("总细胞:", ncol(merged), "\n")
print(table(merged$seurat_clusters))
gc()
