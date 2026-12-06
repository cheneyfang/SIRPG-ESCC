# Provenance: Previously uploaded console transcript: 03B_metadata_fix.R
# Status: Console-recovered fragment / not rerun
# Note: May require objects created in a preceding session. Check against final checkpoint; not standalone.
# Recovered from an R console transcript; NOT a verified standalone script.
# May depend on earlier session objects; verify against the final local script before release.

# ============================================================
# SIRPG | Biology-4753288
# Step 03B-Fix：全细胞 Metadata 核查
# 不作图、不删除细胞、不修改原始对象
# ============================================================

options(stringsAsFactors = FALSE, width = 200)

suppressPackageStartupMessages({
    library(SeuratObject)
    library(Matrix)
    library(dplyr)
    library(tidyr)
})

future::plan(future::sequential)

D1 <- "GSE145370"
D2 <- "GSE196756"
disc <- c(D1, D2)

gc()

# ============================================================
# 1. 读取全细胞对象
# ============================================================

cat("\n========== 1. LOAD ATLAS ==========\n")

atlas_path <- file.path(
    RD,
    "merged_v2_annotated.rds"
)

stopifnot(file.exists(atlas_path))

# 若已成功加载，则不重复读取
if (!exists("atlas03", inherits = FALSE)) {
    
    atlas03 <- readRDS(atlas_path)
    
}

cat("Atlas dimension:\n")
print(dim(atlas03))

cat("\nAtlas memory size:\n")
print(object.size(atlas03), units = "GB")

cat("\nRNA layers:\n")
print(Layers(atlas03[["RNA"]]))

stopifnot(ncol(atlas03) == 174946L)

# ============================================================
# 2. 提取 Metadata
# ============================================================

cat("\n========== 2. METADATA COLUMNS ==========\n")

ma03 <- atlas03[[]]

ma03$cell <- rownames(ma03)

print(colnames(ma03))

stopifnot(
    identical(ma03$cell, colnames(atlas03)),
    !anyDuplicated(ma03$cell),
    all(
        c("dataset", "sample_id", "celltype") %in%
            names(ma03)
    )
)

ma03$dataset <- as.character(ma03$dataset)
ma03$sample_id <- as.character(ma03$sample_id)
ma03$ct <- as.character(ma03$celltype)

is_missing <- function(x) {
    
    is.na(x) | trimws(as.character(x)) == ""
    
}

cat("\nDataset distribution:\n")

print(table(ma03$dataset, useNA = "ifany"))

cat("\nCelltype distribution:\n")

print(table(ma03$ct, useNA = "ifany"))

# ============================================================
# 3. 按数据集检查 Metadata 缺失
# ============================================================

cat("\n========== 3. MISSING VALUE AUDIT ==========\n")

metadata_missing <- ma03 |>
    group_by(dataset) |>
    summarise(
        
        total_cells = n(),
        
        missing_sample_id =
            sum(is_missing(sample_id)),
        
        valid_sample_id =
            sum(!is_missing(sample_id)),
        
        missing_celltype =
            sum(is_missing(ct)),
        
        valid_celltype =
            sum(!is_missing(ct)),
        
        missing_sample_percent =
            100 * missing_sample_id / total_cells,
        
        .groups = "drop"
    )

print(
    as.data.frame(metadata_missing),
    row.names = FALSE
)

cat("\nMissing dataset labels:")
print(sum(is_missing(ma03$dataset)))

# ============================================================
# 4. 逐个数据集核查已有样本编号
# ============================================================

cat("\n========== 4. SAMPLE ID BY DATASET ==========\n")

for (ds in unique(na.omit(ma03$dataset))) {
    
    cat("\n------------------------------------\n")
    cat("Dataset:", ds, "\n")
    
    ii <- which(ma03$dataset == ds)
    
    cat("Total cells:", length(ii), "\n")
    
    cat(
        "Missing sample_id:",
        sum(is_missing(ma03$sample_id[ii])),
        "\n"
    )
    
    cat("Sample IDs:\n")
    
    print(
        table(
            ma03$sample_id[ii],
            useNA = "ifany"
        )
    )
}

# ============================================================
# 5. 检查主要细胞类型名称
# ============================================================

cat("\n========== 5. CELLTYPE DISTRIBUTION ==========\n")

print(
    table(
        ma03$dataset,
        ma03$ct,
        useNA = "ifany"
    )
)

# ============================================================
# 6. 专门检查两个发现队列
# ============================================================

cat("\n========== 6. DISCOVERY COHORT CHECK ==========\n")

idisc03 <- which(
    ma03$dataset %in% disc
)

ma_disc03 <- ma03[
    idisc03,
    ,
    drop = FALSE
]

discovery_missing <- ma_disc03 |>
    group_by(dataset) |>
    summarise(
        
        cells = n(),
        
        samples = n_distinct(
            sample_id[!is_missing(sample_id)]
        ),
        
        missing_sample_id =
            sum(is_missing(sample_id)),
        
        missing_celltype =
            sum(is_missing(ct)),
        
        .groups = "drop"
    )

print(
    as.data.frame(discovery_missing),
    row.names = FALSE
)

cat("\nDiscovery sample-celltype distribution:\n")

print(
    with(
        ma_disc03,
        table(sample_id, ct, useNA = "ifany")
    )
)

# ============================================================
# 7. 与已经确认的 CD8 样本编号交叉核查
# ============================================================

cat("\n========== 7. SAMPLE ID CROSS-CHECK ==========\n")

expected_samples03 <- unique(
    md8[, c("dataset", "sample_id")]
)

expected_keys03 <- paste(
    expected_samples03$dataset,
    expected_samples03$sample_id,
    sep = "__"
)

actual_samples03 <- unique(
    ma_disc03[
        !is_missing(ma_disc03$sample_id),
        c("dataset", "sample_id"),
        drop = FALSE
    ]
)

actual_keys03 <- paste(
    actual_samples03$dataset,
    actual_samples03$sample_id,
    sep = "__"
)

cat("\nExpected discovery samples:\n")
print(sort(expected_keys03))

cat("\nActual discovery samples:\n")
print(sort(actual_keys03))

cat("\nMissing expected samples:\n")

print(
    setdiff(expected_keys03, actual_keys03)
)

cat("\nUnexpected samples:\n")

print(
    setdiff(actual_keys03, expected_keys03)
)

# 检查 CD8 细胞能否对应全细胞图谱
match_cd8_atlas03 <- match(
    md8$cell,
    ma03$cell
)

matched03 <- !is.na(match_cd8_atlas03)

cat("\nCD8 barcode matching:\n")

print(c(
    
    CD8_total = nrow(md8),
    
    matched = sum(matched03),
    
    unmatched = sum(!matched03)
))

cat("\nSample ID agreement among matched CD8 cells:\n")

print(
    table(
        md8$sample_id[matched03] ==
            ma03$sample_id[
                match_cd8_atlas03[matched03]
            ],
        useNA = "ifany"
    )
)

# ============================================================
# 8. 查看存在缺失值的细胞
# 仅输出部分 Metadata，不进行修复
# ============================================================

cat("\n========== 8. MISSING METADATA DETAILS ==========\n")

inspect_columns03 <- intersect(
    
    c(
        "cell",
        "dataset",
        "sample_id",
        "orig.ident",
        "Donor",
        "patient",
        "sample",
        "organ",
        "cell_source",
        "tissue_type",
        "celltype",
        "new_anno",
        "new_anno2",
        "new_anno3"
    ),
    
    names(ma03)
)

missing_idx03 <- which(
    
    is_missing(ma03$dataset) |
        is_missing(ma03$sample_id) |
        is_missing(ma03$ct)
)

cat("Total cells with missing metadata:",
    length(missing_idx03), "\n")

if (length(missing_idx03) > 0L) {
    
    print(
        
        head(
            
            ma03[
                missing_idx03,
                inspect_columns03,
                drop = FALSE
            ],
            
            30
        )
    )
}

cat("\nMissing metadata within discovery cohorts:\n")

missing_disc03 <- which(
    
    ma03$dataset %in% disc &
        
        (
            is_missing(ma03$sample_id) |
                is_missing(ma03$ct)
        )
)

cat(
    "Discovery cells requiring metadata repair:",
    length(missing_disc03),
    "\n"
)

if (length(missing_disc03) > 0L) {
    
    print(
        
        head(
            
            ma03[
                missing_disc03,
                inspect_columns03,
                drop = FALSE
            ],
            
            30
        )
    )
}

# ============================================================
# 9. 判断能否继续 Figure 4 分析
# ============================================================

cat("\n========== 9. DISCOVERY READINESS ==========\n")

readiness03 <- c(
    
    correct_atlas_cell_number =
        ncol(atlas03) == 174946L,
    
    discovery_sample_id_complete =
        !any(is_missing(ma_disc03$sample_id)),
    
    discovery_celltype_complete =
        !any(is_missing(ma_disc03$ct)),
    
    GSE145370_14_samples =
        sum(actual_samples03$dataset == D1) == 14L,
    
    GSE196756_6_samples =
        sum(actual_samples03$dataset == D2) == 6L,
    
    discovery_sample_ids_consistent =
        setequal(expected_keys03, actual_keys03),
    
    all_CD8_cells_matched =
        all(matched03),
    
    all_CD8_sample_ids_consistent =
        all(matched03) &&
        isTRUE(all(
            md8$sample_id ==
                ma03$sample_id[match_cd8_atlas03]
        )),
    
    TNK_celltype_available =
        "T/NK cells" %in% ma_disc03$ct
)

print(readiness03)

cat("\nReady for next analysis:",
    all(readiness03), "\n")

# ============================================================
# 10. 保留对象及内存检查
# ============================================================

cat("\n========== 10. MEMORY CHECK ==========\n")

print(
    data.frame(
        
        object = c(
            "atlas03",
            "ma03",
            "ma_disc03",
            "C8",
            "md8"
        ),
        
        size_MB = c(
            as.numeric(object.size(atlas03)),
            as.numeric(object.size(ma03)),
            as.numeric(object.size(ma_disc03)),
            as.numeric(object.size(C8)),
            as.numeric(object.size(md8))
        ) / 1024^2
        
    ),
    row.names = FALSE
)

gc()

cat("\n========== STEP 03B FIX FINISHED ==========\n")
