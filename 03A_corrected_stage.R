# Provenance: Previously uploaded console transcript: 03A_corrected_stage.R
# Status: Console-recovered fragment / not rerun
# Note: May require objects created in a preceding session. Check against final checkpoint; not standalone.
# Recovered from an R console transcript; NOT a verified standalone script.
# May depend on earlier session objects; verify against the final local script before release.

# ============================================================
# SIRPG | Biology-4753288
# Step 03A：更正分期后的 CD8 pseudobulk DEG
# Stage III vs Stage II
# 不作图、不修改原始数据、不重新加载大型对象
# ============================================================

options(stringsAsFactors = FALSE, width = 180)

suppressPackageStartupMessages({
    library(Matrix)
    library(edgeR)
    library(limma)
    library(dplyr)
    library(tidyr)
    library(statmod)
})

FDR_CUTOFF <- 0.05
LFC_CUTOFF <- 0.25
MIN_CELLS <- 20L

# ============================================================
# 1. 输入对象检查
# ============================================================

cat("\n========== 1. INPUT CHECK ==========\n")

stopifnot(
    exists("PB145"),
    exists("candidate_A"),
    exists("candidate_B"),
    exists("genes_B"),
    exists("md8"),
    exists("C8"),
    exists("res145"),
    exists("res196"),
    exists("res_state"),
    length(genes_B) == 134L,
    identical(colnames(C8), md8$cell)
)

stage_map_corrected <- c(
    S133 = "IIIB",
    S134 = "IIIA",
    S135 = "IIA",
    S149 = "IIA",
    S150 = "IIIB",
    S158 = "IIB",
    S159 = "IIIB"
)

print(stage_map_corrected)

# ============================================================
# 2. 提取 GSE145370 的肿瘤 CD8 pseudobulk
# ============================================================

cat("\n========== 2. STAGE SAMPLE INFORMATION ==========\n")

idx_stage <- which(
    PB145$samples$tissue == "Tumor"
)

PB_STAGE_CD8 <- PB145$counts[
    ,
    idx_stage,
    drop = FALSE
]

stage_samples_cd8 <- PB145$samples[
    idx_stage,
    ,
    drop = FALSE
]

stage_samples_cd8$patient <- as.character(
    stage_samples_cd8$patient
)

stage_samples_cd8$clinical_stage <- unname(
    stage_map_corrected[
        stage_samples_cd8$patient
    ]
)

stage_samples_cd8$stage <- factor(
    sub(
        "[AB]$",
        "",
        stage_samples_cd8$clinical_stage
    ),
    levels = c("II", "III")
)

stopifnot(
    identical(
        colnames(PB_STAGE_CD8),
        rownames(stage_samples_cd8)
    ),
    
    !anyNA(stage_samples_cd8$stage),
    
    !anyDuplicated(stage_samples_cd8$patient),
    
    ncol(PB_STAGE_CD8) == 7L,
    
    sum(stage_samples_cd8$stage == "II") == 3L,
    
    sum(stage_samples_cd8$stage == "III") == 4L,
    
    all(stage_samples_cd8$n_cells >= MIN_CELLS),
    
    all(stage_samples_cd8$tissue == "Tumor"),
    
    sum(stage_samples_cd8$n_cells) == 10302L
)

print(
    stage_samples_cd8[
        order(stage_samples_cd8$stage),
        ,
        drop = FALSE
    ]
)

cat("\nStage coverage:\n")

print(
    stage_samples_cd8 |>
        group_by(stage) |>
        summarise(
            patients = n(),
            CD8_cells = sum(n_cells),
            raw_library_size = sum(library_size),
            .groups = "drop"
        )
)

cat("\nPseudobulk dimension:\n")
print(dim(PB_STAGE_CD8))

# ============================================================
# 3. 构建非配对设计矩阵
# ============================================================

cat("\n========== 3. DESIGN MATRIX ==========\n")

design_stage_cd8 <- model.matrix(
    ~ stage,
    data = stage_samples_cd8
)

print(design_stage_cd8)

stopifnot(
    qr(design_stage_cd8)$rank ==
        ncol(design_stage_cd8),
    
    "stageIII" %in%
        colnames(design_stage_cd8)
)

cat(
    "\nResidual degrees of freedom:",
    nrow(design_stage_cd8) -
        ncol(design_stage_cd8),
    "\n"
)

# 正 logFC = Stage III 表达升高
# 负 logFC = Stage II 表达更高

# ============================================================
# 4. 低表达过滤与 TMM 标准化
# ============================================================

cat("\n========== 4. FILTERING AND NORMALIZATION ==========\n")

y_stage_cd8 <- edgeR::DGEList(
    counts = PB_STAGE_CD8,
    samples = stage_samples_cd8,
    group = stage_samples_cd8$stage
)

keep_stage_cd8 <- edgeR::filterByExpr(
    y_stage_cd8,
    group = stage_samples_cd8$stage,
    min.count = 10,
    min.total.count = 15
)

cat("Original genes:", nrow(y_stage_cd8), "\n")
cat("Retained genes:", sum(keep_stage_cd8), "\n")
cat("Removed genes:", sum(!keep_stage_cd8), "\n")

cat(
    "SIRPG retained:",
    keep_stage_cd8[
        match("SIRPG", rownames(y_stage_cd8))
    ],
    "\n"
)

stopifnot(sum(keep_stage_cd8) > 0)

y_stage_cd8 <- y_stage_cd8[
    keep_stage_cd8,
    ,
    keep.lib.sizes = FALSE
]

y_stage_cd8 <- edgeR::calcNormFactors(
    y_stage_cd8,
    method = "TMM"
)

print(
    y_stage_cd8$samples[, c(
        "patient",
        "clinical_stage",
        "stage",
        "n_cells",
        "lib.size",
        "norm.factors"
    )]
)

# ============================================================
# 5. edgeR QL 差异分析
# ============================================================

cat("\n========== 5. STAGE DEG ==========\n")

y_stage_cd8 <- edgeR::estimateDisp(
    y_stage_cd8,
    design = design_stage_cd8,
    robust = TRUE
)

cat("Common dispersion:\n")
print(y_stage_cd8$common.dispersion)

fit_stage_cd8 <- edgeR::glmQLFit(
    y_stage_cd8,
    design = design_stage_cd8,
    robust = TRUE
)

test_stage_cd8 <- edgeR::glmQLFTest(
    fit_stage_cd8,
    coef = "stageIII"
)

res_stage_cd8 <- edgeR::topTags(
    test_stage_cd8,
    n = Inf,
    sort.by = "PValue"
)$table

res_stage_cd8$gene <- rownames(res_stage_cd8)

res_stage_cd8 <- res_stage_cd8[, c(
    "gene",
    "logFC",
    "logCPM",
    "F",
    "PValue",
    "FDR"
)]

rownames(res_stage_cd8) <- NULL

stopifnot(
    !anyDuplicated(res_stage_cd8$gene),
    all(is.finite(res_stage_cd8$logFC)),
    all(is.finite(res_stage_cd8$FDR))
)

# ============================================================
# 6. 分期差异基因汇总
# ============================================================

cat("\n========== 6. STAGE DEG SUMMARY ==========\n")

stage_up_cd8 <- res_stage_cd8 |>
    filter(
        FDR < FDR_CUTOFF,
        logFC >= LFC_CUTOFF
    )

stage_down_cd8 <- res_stage_cd8 |>
    filter(
        FDR < FDR_CUTOFF,
        logFC <= -LFC_CUTOFF
    )

stage_deg_summary <- data.frame(
    category = c(
        "Original genes",
        "Tested genes",
        "FDR < 0.05",
        "Stage III upregulated",
        "Stage III downregulated",
        "Total significant stage DEG"
    ),
    
    n = c(
        nrow(PB_STAGE_CD8),
        nrow(res_stage_cd8),
        sum(res_stage_cd8$FDR < FDR_CUTOFF),
        nrow(stage_up_cd8),
        nrow(stage_down_cd8),
        nrow(stage_up_cd8) +
            nrow(stage_down_cd8)
    )
)

print(
    stage_deg_summary,
    row.names = FALSE
)

cat("\nTop 20 upregulated genes:\n")

print(
    head(stage_up_cd8, 20),
    row.names = FALSE
)

cat("\nTop 20 downregulated genes:\n")

print(
    head(stage_down_cd8, 20),
    row.names = FALSE
)

# ============================================================
# 7. SIRPG 分期差异
# ============================================================

cat("\n========== 7. SIRPG STAGE RESULT ==========\n")

sirpg_stage_cd8 <- res_stage_cd8[
    res_stage_cd8$gene == "SIRPG",
    ,
    drop = FALSE
]

print(
    sirpg_stage_cd8,
    row.names = FALSE
)

if (nrow(sirpg_stage_cd8) == 1L) {
    
    cat(
        "\nStage III / Stage II fold change:",
        2^sirpg_stage_cd8$logFC,
        "\n"
    )
    
    cat(
        "Significant stage association:",
        sirpg_stage_cd8$FDR < FDR_CUTOFF &
            abs(sirpg_stage_cd8$logFC) >= LFC_CUTOFF,
        "\n"
    )
    
} else {
    
    cat("SIRPG was removed during filtering.\n")
    
}

# ============================================================
# 8. 患者级 SIRPG 表达
# ============================================================

cat("\n========== 8. PATIENT-LEVEL STAGE EXPRESSION ==========\n")

logCPM_stage_cd8 <- edgeR::cpm(
    y_stage_cd8,
    log = TRUE,
    prior.count = 2
)

sirpg_stage_patient <- NULL

if ("SIRPG" %in% rownames(logCPM_stage_cd8)) {
    
    sirpg_stage_patient <- data.frame(
        patient = stage_samples_cd8$patient,
        
        clinical_stage =
            stage_samples_cd8$clinical_stage,
        
        stage = stage_samples_cd8$stage,
        
        n_cells = stage_samples_cd8$n_cells,
        
        raw_counts = as.numeric(
            PB_STAGE_CD8["SIRPG", ]
        ),
        
        logCPM = as.numeric(
            logCPM_stage_cd8["SIRPG", ]
        )
    )
    
    sirpg_stage_patient <-
        sirpg_stage_patient |>
        arrange(stage, patient)
    
    print(
        sirpg_stage_patient,
        row.names = FALSE
    )
    
    cat("\nStage-level expression summary:\n")
    
    print(
        sirpg_stage_patient |>
            group_by(stage) |>
            summarise(
                patients = n(),
                mean_logCPM = mean(logCPM),
                median_logCPM = median(logCPM),
                SD = sd(logCPM),
                SEM = sd(logCPM) / sqrt(n()),
                .groups = "drop"
            )
    )
    
}

# ============================================================
# 9. 与之前134个候选基因比较
# 不改变原始候选基因筛选门槛
# ============================================================

cat("\n========== 9. STAGE AND CANDIDATE OVERLAP ==========\n")

stage_tag <- res_stage_cd8

names(stage_tag)[-1] <- paste0(
    names(stage_tag)[-1],
    "_stage"
)

candidate_stage_audit <- merge(
    candidate_B,
    stage_tag,
    by = "gene",
    all.x = TRUE
)

candidate_stage_audit$stage_tested <-
    !is.na(candidate_stage_audit$logFC_stage)

candidate_stage_audit$stage_up <- with(
    candidate_stage_audit,
    stage_tested &
        !is.na(FDR_stage) &
        FDR_stage < FDR_CUTOFF &
        logFC_stage >= LFC_CUTOFF
)

candidate_stage_audit$stage_down <- with(
    candidate_stage_audit,
    stage_tested &
        !is.na(FDR_stage) &
        FDR_stage < FDR_CUTOFF &
        logFC_stage <= -LFC_CUTOFF
)

cat("\nOverlap summary:\n")

print(c(
    previous_candidates =
        nrow(candidate_B),
    
    tested_in_stage_analysis =
        sum(candidate_stage_audit$stage_tested),
    
    significant_stage_up =
        sum(candidate_stage_audit$stage_up),
    
    significant_stage_down =
        sum(candidate_stage_audit$stage_down),
    
    positive_stage_logFC =
        sum(
            candidate_stage_audit$logFC_stage > 0,
            na.rm = TRUE
        )
))

cat("\nStage III upregulated candidates:\n")

print(
    candidate_stage_audit[
        candidate_stage_audit$stage_up,
        c(
            "gene",
            "logFC_145370",
            "FDR_145370",
            "logFC_196756",
            "logFC_Tex",
            "FDR_Tex",
            "logFC_stage",
            "PValue_stage",
            "FDR_stage"
        ),
        drop = FALSE
    ],
    row.names = FALSE
)

# ============================================================
# 10. SIRPG 所有已完成分析的汇总
# ============================================================

cat("\n========== 10. COMPLETE SIRPG SUMMARY ==========\n")

get_sirpg_row <- function(x, analysis_name) {
    
    z <- x[
        x$gene == "SIRPG",
        c("gene", "logFC", "PValue", "FDR"),
        drop = FALSE
    ]
    
    if (!nrow(z)) {
        
        z <- data.frame(
            gene = "SIRPG",
            logFC = NA_real_,
            PValue = NA_real_,
            FDR = NA_real_
        )
        
    }
    
    data.frame(
        analysis = analysis_name,
        z,
        fold_change = 2^z$logFC,
        significant = z$FDR < 0.05,
        row.names = NULL
    )
}

sirpg_all_results <- rbind(
    get_sirpg_row(
        res145,
        "GSE145370 Tumor vs Adjacent"
    ),
    
    get_sirpg_row(
        res196,
        "GSE196756 Tumor vs Adjacent"
    ),
    
    get_sirpg_row(
        res_state,
        "Combined Tex vs Teff/Tem"
    ),
    
    get_sirpg_row(
        res_state145,
        "GSE145370 Tex vs Teff/Tem"
    ),
    
    get_sirpg_row(
        res_stage_cd8,
        "GSE145370 Stage III vs II"
    )
)

print(
    sirpg_all_results,
    row.names = FALSE
)

# ============================================================
# 11. 初步检查细胞周期覆盖情况
# 仅检查，不删除任何细胞
# ============================================================

cat("\n========== 11. CELL CYCLE AUDIT ==========\n")

cycle_coverage <- NULL
cycle_G1_coverage <- NULL

if ("Phase" %in% colnames(md8)) {
    
    cycle_md <- md8[
        md8$tissue == "Tumor" &
            md8$state %in% c("Teff/Tem", "Tex"),
        ,
        drop = FALSE
    ]
    
    cycle_md$Phase <- as.character(
        cycle_md$Phase
    )
    
    cat("\nAvailable cell cycle labels:\n")
    
    print(
        table(cycle_md$Phase, useNA = "ifany")
    )
    
    cycle_coverage <- cycle_md |>
        count(
            dataset,
            state,
            Phase,
            name = "cells"
        ) |>
        group_by(dataset, state) |>
        mutate(
            percent = 100 * cells / sum(cells)
        ) |>
        ungroup()
    
    cat("\nCell cycle distribution:\n")
    
    print(
        as.data.frame(cycle_coverage),
        row.names = FALSE
    )
    
    cycle_G1_coverage <- cycle_md |>
        group_by(dataset, patient, unit, state) |>
        summarise(
            total_cells = n(),
            
            G1_cells = sum(
                Phase == "G1",
                na.rm = TRUE
            ),
            
            G1_percent =
                100 * G1_cells / total_cells,
            
            missing_Phase =
                sum(is.na(Phase)),
            
            .groups = "drop"
        )
    
    cat("\nPatient-level G1 coverage:\n")
    
    print(
        as.data.frame(cycle_G1_coverage),
        row.names = FALSE
    )
    
    cycle_G1_pairs <- cycle_G1_coverage |>
        select(
            dataset,
            patient,
            unit,
            state,
            G1_cells
        ) |>
        pivot_wider(
            names_from = state,
            values_from = G1_cells,
            values_fill = 0
        ) |>
        mutate(
            eligible_G1 =
                `Teff/Tem` >= MIN_CELLS &
                Tex >= MIN_CELLS
        )
    
    cat("\nPotential G1 sensitivity analysis pairs:\n")
    
    print(
        as.data.frame(cycle_G1_pairs),
        row.names = FALSE
    )
    
    print(
        cycle_G1_pairs |>
            group_by(dataset) |>
            summarise(
                total_patients = n(),
                eligible_G1_pairs = sum(eligible_G1),
                .groups = "drop"
            )
    )
    
    rm(cycle_md)
    
} else {
    
    cat(
        "No historical Phase column available.",
        "Cell cycle audit deferred.\n"
    )
    
}

# ============================================================
# 12. 最终检查
# ============================================================

cat("\n========== 12. FINAL CHECK ==========\n")

final_check_stage <- c(
    seven_independent_patients =
        ncol(PB_STAGE_CD8) == 7L,
    
    three_stage_II =
        sum(stage_samples_cd8$stage == "II") == 3L,
    
    four_stage_III =
        sum(stage_samples_cd8$stage == "III") == 4L,
    
    correct_total_CD8 =
        sum(stage_samples_cd8$n_cells) == 10302L,
    
    no_stage_I =
        !any(stage_samples_cd8$stage == "I"),
    
    strict_candidates_preserved =
        length(genes_B) == 134L,
    
    all_candidates_retained_in_audit =
        nrow(candidate_stage_audit) == 134L,
    
    counts_metadata_aligned =
        identical(colnames(C8), md8$cell)
)

print(final_check_stage)

stopifnot(all(final_check_stage))

cat("\n========== KEY RESULTS ==========\n")

print(stage_deg_summary, row.names = FALSE)

cat("\nSIRPG stage result:\n")

print(
    sirpg_stage_cd8,
    row.names = FALSE
)

cat("\nStrict candidate count remains:",
    length(genes_B), "\n")

gc()

cat("\n========== STEP 03A FINISHED ==========\n")
