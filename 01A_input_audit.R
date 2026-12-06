# Provenance: Previously uploaded console transcript: 01A_input_audit.R
# Status: Console-recovered fragment / not rerun
# Note: May require objects created in a preceding session. Check against final checkpoint; not standalone.
# Recovered from an R console transcript; NOT a verified standalone script.
# May depend on earlier session objects; verify against the final local script before release.
# ============================================================
# 1. 核查原始文件路径
# ============================================================

cat("\n========== 1. 原始文件路径 ==========\n")

if (!exists("RD")) {
    stop("当前会话中没有 RD 路径变量，请反馈此信息。")
}

cat("ROOT:", ROOT, "\n")
cat("RD:", RD, "\n")

files <- c(
    "T_NK_v2_annotated.rds",
    "CD8_trajectory.rds",
    "merged_v2_annotated.rds",
    "stage_changing.rds",
    "volcano_data.rds",
    "concordant_genes.rds"
)

paths <- file.path(RD, files)

file_check <- data.frame(
    file = files,
    exists = file.exists(paths),
    size_GB = round(file.info(paths)$size / 1024^3, 3)
)

print(file_check, row.names = FALSE)

stopifnot(all(file.exists(paths[1:2])))

gc()

# ============================================================
# 2. 读取 T/NK 对象
# ============================================================

cat("\n========== 2. T/NK 对象 ==========\n")

tnk <- readRDS(paths[1])

cat("对象类型：\n")
print(class(tnk))

cat("对象维度：\n")
print(dim(tnk))

cat("对象内存占用：\n")
print(object.size(tnk), units = "GB")

cat("Assays：\n")
print(Assays(tnk))

cat("RNA layers：\n")
print(Layers(tnk[["RNA"]]))

m <- tnk[[]]

m$cell <- rownames(m)

cat("Metadata 字段：\n")
print(colnames(m))

required_columns <- c(
    "dataset",
    "sample_id",
    "tnk_subtype",
    "nCount_RNA"
)

stopifnot(all(required_columns %in% colnames(m)))
stopifnot(identical(m$cell, colnames(tnk)))
stopifnot(!anyDuplicated(m$cell))

m$dataset <- as.character(m$dataset)
m$sample_id <- as.character(m$sample_id)
m$tnk_subtype <- as.character(m$tnk_subtype)

cat("\n各数据集 T/NK 细胞数量：\n")
print(table(m$dataset, useNA = "ifany"))

cat("\n各数据集 T/NK 亚群数量：\n")
print(table(m$tnk_subtype, m$dataset))

cat("\n历史记录 T/NK 数量：63169\n")
cat("当前实际 T/NK 数量：", nrow(m), "\n")

# ============================================================
# 3. RNA 原始 counts 检查
# ============================================================

cat("\n========== 3. RNA counts ==========\n")

rna_layers <- Layers(tnk[["RNA"]])

if (!"counts" %in% rna_layers) {
    stop("未发现单一 counts layer，请反馈 RNA layers 结果。")
}

C <- LayerData(
    tnk,
    assay = "RNA",
    layer = "counts"
)

cat("Counts 矩阵类型：\n")
print(class(C))

cat("Counts 矩阵维度：\n")
print(dim(C))

cat("Counts 内存占用：\n")
print(object.size(C), units = "GB")

stopifnot(identical(colnames(C), m$cell))
stopifnot(!anyDuplicated(rownames(C)))

if (!inherits(C, "sparseMatrix")) {
    stop("Counts 不是稀疏矩阵，暂停后续分析。")
}

if (!"x" %in% slotNames(C)) {
    stop("Counts 矩阵没有数值槽，需要检查矩阵格式。")
}

count_check <- c(
    finite = all(is.finite(C@x)),
    nonnegative = all(C@x >= 0),
    integer = all(C@x == floor(C@x)),
    SIRPG_present = "SIRPG" %in% rownames(C)
)

print(count_check)

stopifnot(all(count_check))

cat("\nSIRPG 非零表达细胞数量：\n")
print(sum(C["SIRPG", ] > 0))

# ============================================================
# 4. 恢复发现队列患者信息
# ============================================================

cat("\n========== 4. 患者编号及分期 ==========\n")

D1 <- "GSE145370"
D2 <- "GSE196756"

disc <- c(D1, D2)

# 根据原始论文 Supplementary Table 1 更正
stage_map <- c(
    S133 = "IIIB",
    S134 = "IIIA",
    S135 = "IIA",
    S149 = "IIA",
    S150 = "IIIB",
    S158 = "IIB",
    S159 = "IIIB"
)

# 保留两个发现队列
md <- m[m$dataset %in% disc, , drop = FALSE]

md$sample_clean <- sub(
    "^GSM[0-9]+_",
    "",
    md$sample_id
)

i <- md$dataset == D1
j <- md$dataset == D2

cat("\nGSE145370 样本原始名称：\n")
print(sort(unique(md$sample_id[i])))

cat("\nGSE196756 样本原始名称：\n")
print(sort(unique(md$sample_id[j])))

stopifnot(
    all(grepl("^S[0-9]+[AB]$", md$sample_clean[i])),
    all(grepl("^[123][TN]$", md$sample_clean[j]))
)

md$patient <- sub(
    "[ABTN]$",
    "",
    md$sample_clean
)

md$tissue <- ifelse(
    grepl("[AT]$", md$sample_clean),
    "Tumor",
    "Adjacent"
)

md$unit <- paste(
    md$dataset,
    md$patient,
    sep = "_"
)

stopifnot(all(md$patient[i] %in% names(stage_map)))

md$clinical_stage <- NA_character_

md$clinical_stage[i] <- unname(
    stage_map[md$patient[i]]
)

md$stage <- ifelse(
    i & md$tissue == "Tumor",
    sub("[AB]$", "", md$clinical_stage),
    NA_character_
)

md$CD8 <- md$tnk_subtype %in% c(
    "CD8_Tem",
    "CD8_Tex"
)

cat("\n更正后的分期映射：\n")

print(
    unique(
        md[i & md$tissue == "Tumor",
           c("patient", "clinical_stage", "stage")]
    ) |>
        arrange(patient),
    row.names = FALSE
)

# ============================================================
# 5. 每个样本 T/NK、CD8 数量
# ============================================================

cat("\n========== 5. 样本细胞数量 ==========\n")

sample_audit <- md |>
    group_by(
        dataset,
        patient,
        sample_id,
        tissue,
        clinical_stage,
        stage
    ) |>
    summarise(
        TNK_n = n(),
        CD8_n = sum(CD8),
        CD8_Tem_n = sum(tnk_subtype == "CD8_Tem"),
        CD8_Tex_n = sum(tnk_subtype == "CD8_Tex"),
        .groups = "drop"
    ) |>
    arrange(dataset, patient, tissue)

print(as.data.frame(sample_audit), row.names = FALSE)

cat("\n各数据集样本数量：\n")

print(
    sample_audit |>
        count(dataset, tissue)
)

cat("\n各发现队列 CD8 细胞总数：\n")

print(
    md |>
        group_by(dataset) |>
        summarise(
            TNK_n = n(),
            CD8_n = sum(CD8),
            .groups = "drop"
        )
)

# ============================================================
# 6. 肿瘤 vs 癌旁：患者配对覆盖率
# ============================================================

cat("\n========== 6. CD8 患者配对覆盖率 ==========\n")

tissue_coverage <- md |>
    group_by(dataset, patient, unit, tissue) |>
    summarise(
        CD8_n = sum(CD8),
        .groups = "drop"
    ) |>
    pivot_wider(
        names_from = tissue,
        values_from = CD8_n,
        values_fill = 0
    ) |>
    mutate(
        eligible = Adjacent >= 20 & Tumor >= 20
    ) |>
    arrange(dataset, patient)

print(as.data.frame(tissue_coverage), row.names = FALSE)

cat("\n满足纳入条件的患者配对数量：\n")

print(
    tissue_coverage |>
        group_by(dataset) |>
        summarise(
            total_patients = n(),
            eligible_pairs = sum(eligible),
            .groups = "drop"
        )
)

# ============================================================
# 7. 更正分期后的 CD8 细胞数量
# ============================================================

cat("\n========== 7. 正确分期 CD8 数量 ==========\n")

stage_coverage <- sample_audit |>
    filter(
        dataset == D1,
        tissue == "Tumor"
    ) |>
    select(
        patient,
        clinical_stage,
        stage,
        TNK_n,
        CD8_n
    ) |>
    mutate(eligible = CD8_n >= 20) |>
    arrange(stage, patient)

print(as.data.frame(stage_coverage), row.names = FALSE)

cat("\nII vs III 分期纳入数量：\n")

print(
    stage_coverage |>
        group_by(stage) |>
        summarise(
            patients = n_distinct(patient),
            eligible_patients = sum(eligible),
            TNK_total = sum(TNK_n),
            CD8_total = sum(CD8_n),
            .groups = "drop"
        )
)

# ============================================================
# 8. 保留发现队列 CD8 counts，释放大型 T/NK 对象
# ============================================================

cat("\n========== 8. 提取发现队列 CD8 ==========\n")

md8 <- md[md$CD8, , drop = FALSE]

cell_index <- match(md8$cell, colnames(C))

stopifnot(!anyNA(cell_index))

C8 <- C[, cell_index, drop = FALSE]

stopifnot(identical(colnames(C8), md8$cell))

cat("CD8 counts 维度：\n")
print(dim(C8))

cat("CD8 counts 内存占用：\n")
print(object.size(C8), units = "MB")

rm(tnk, C, m, md, cell_index)

gc()

# ============================================================
# 9. 读取 CD8 轨迹对象
# ============================================================

cat("\n========== 9. CD8 轨迹对象 ==========\n")

traj <- readRDS(paths[2])

cat("轨迹对象维度：\n")
print(dim(traj))

cat("轨迹对象内存占用：\n")
print(object.size(traj), units = "GB")

mt <- traj[[]]
mt$cell <- rownames(mt)

cat("轨迹对象 Metadata 字段：\n")
print(colnames(mt))

stopifnot("cd8_state" %in% colnames(mt))
stopifnot(!anyDuplicated(mt$cell))

mt$state <- as.character(mt$cd8_state)

cat("\n轨迹对象中的状态分布：\n")
print(table(mt$state, useNA = "ifany"))

state_index <- match(md8$cell, mt$cell)

md8$state <- mt$state[state_index]

cat("\n发现队列 CD8 状态匹配情况：\n")

print(c(
    total_CD8 = nrow(md8),
    matched = sum(!is.na(state_index)),
    unmatched = sum(is.na(state_index)),
    missing_state = sum(is.na(md8$state))
))

cat("\n原始亚群与 CD8 状态对应关系：\n")

print(
    table(
        md8$tnk_subtype,
        md8$state,
        useNA = "ifany"
    )
)

rm(traj, mt, state_index)

gc()

# ============================================================
# 10. 耗竭状态的患者配对覆盖率
# ============================================================

cat("\n========== 10. Tex vs Teff/Tem ==========\n")

states <- c("Teff/Tem", "Tpex", "Tex")

cat("\n各数据集、组织和状态的细胞数量：\n")

print(
    with(
        md8,
        table(dataset, tissue, state, useNA = "ifany")
    )
)

tumor_units <- unique(
    md8[md8$tissue == "Tumor",
        c("dataset", "patient", "unit")]
)

state_grid <- merge(
    tumor_units,
    data.frame(state = states)
)

state_n <- md8 |>
    filter(
        tissue == "Tumor",
        state %in% states
    ) |>
    count(
        dataset,
        patient,
        unit,
        state,
        name = "cells"
    )

state_coverage <- state_grid |>
    left_join(
        state_n,
        by = c("dataset", "patient", "unit", "state")
    ) |>
    mutate(cells = coalesce(cells, 0L)) |>
    pivot_wider(
        names_from = state,
        values_from = cells,
        values_fill = 0
    ) |>
    mutate(
        eligible = `Teff/Tem` >= 20 & Tex >= 20
    ) |>
    arrange(dataset, patient)

print(as.data.frame(state_coverage), row.names = FALSE)

cat("\n满足 Tex vs Teff/Tem 纳入标准的患者数量：\n")

print(
    state_coverage |>
        group_by(dataset) |>
        summarise(
            total_patients = n(),
            eligible_pairs = sum(eligible),
            .groups = "drop"
        )
)

# ============================================================
# 11. 最终检查汇总
# ============================================================

cat("\n========== 11. FINAL CHECK ==========\n")

checks <- c(
    counts_metadata_aligned =
        identical(colnames(C8), md8$cell),
    
    GSE145370_seven_patients =
        n_distinct(md8$patient[md8$dataset == D1]) == 7,
    
    GSE196756_three_patients =
        n_distinct(md8$patient[md8$dataset == D2]) == 3,
    
    stage_II_three_patients =
        sum(stage_coverage$stage == "II") == 3,
    
    stage_III_four_patients =
        sum(stage_coverage$stage == "III") == 4,
    
    all_CD8_states_matched =
        !anyNA(md8$state),
    
    all_CD8_states_valid =
        all(md8$state %in% states),
    
    SIRPG_present =
        "SIRPG" %in% rownames(C8)
)

print(checks)

cat("\n当前保留的分析对象：\n")

print(
    data.frame(
        object = c("C8", "md8"),
        size_MB = c(
            as.numeric(object.size(C8)) / 1024^2,
            as.numeric(object.size(md8)) / 1024^2
        )
    )
)

gc()

cat("\n========== STEP 01A FINISHED ==========\n")
