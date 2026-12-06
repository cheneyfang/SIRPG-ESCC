# Provenance: Previously uploaded console transcript: 02B_state_pseudobulk.R
# Status: Console-recovered fragment / not rerun
# Note: May require objects created in a preceding session. Check against final checkpoint; not standalone.
# Recovered from an R console transcript; NOT a verified standalone script.
# May depend on earlier session objects; verify against the final local script before release.

stopifnot(
    exists("C8"),
    exists("md8"),
    exists("candidate_A"),
    exists("genes_A"),
    exists("state_coverage"),
    exists("screen_all"),
    identical(colnames(C8), md8$cell),
    !anyDuplicated(md8$cell),
    !anyNA(md8$state),
    length(genes_A) == 207L
)

cat("Original counts dimension:\n")
print(dim(C8))

cat("\nPrevious candidate genes:", length(genes_A), "\n")

cat("\nOriginal state distribution:\n")

print(
    with(
        md8,
        table(dataset, tissue, state)
    )
)

# 核查历史组织字段，仅输出，不修改
if ("tissue_type" %in% colnames(md8)) {
    
    cat("\nHistorical tissue annotation comparison:\n")
    
    print(
        with(
            md8,
            table(dataset, tissue, tissue_type,
                  useNA = "ifany")
        )
    )
}

# ============================================================
# 2. 确定纳入的患者
# ============================================================

cat("\n========== 2. ELIGIBLE PATIENTS ==========\n")

eligible_state <- state_coverage |>
    filter(
        `Teff/Tem` >= MIN_CELLS,
        Tex >= MIN_CELLS
    )

excluded_state <- state_coverage |>
    filter(
        `Teff/Tem` < MIN_CELLS |
            Tex < MIN_CELLS
    )

cat("Included patients:\n")

print(
    as.data.frame(eligible_state),
    row.names = FALSE
)

cat("\nExcluded patients:\n")

print(
    as.data.frame(excluded_state),
    row.names = FALSE
)

stopifnot(
    nrow(eligible_state) == 9L,
    sum(eligible_state$dataset == D1) == 7L,
    sum(eligible_state$dataset == D2) == 2L
)

# ============================================================
# 3. 提取肿瘤内 Teff/Tem 和 Tex
# ============================================================

cat("\n========== 3. EXTRACT TUMOR CD8 STATES ==========\n")

idx_state <- which(
    md8$tissue == "Tumor" &
        md8$unit %in% eligible_state$unit &
        md8$state %in% c("Teff/Tem", "Tex")
)

ms <- md8[
    idx_state,
    ,
    drop = FALSE
]

ms$state <- factor(
    ms$state,
    levels = c("Teff/Tem", "Tex")
)

ms$pb_id <- paste(
    ms$unit,
    as.character(ms$state),
    sep = "__"
)

cat("Included cells:", nrow(ms), "\n")

cat("\nCells by dataset and state:\n")

print(
    table(ms$dataset, ms$state)
)

cat("\nCells by patient and state:\n")

print(
    table(ms$unit, ms$state)
)

stopifnot(
    nrow(ms) == 10360L,
    all(ms$tissue == "Tumor"),
    all(table(ms$unit, ms$state) >= MIN_CELLS)
)

# ============================================================
# 4. 构建患者级 pseudobulk counts
# ============================================================

cat("\n========== 4. BUILD STATE PSEUDOBULK ==========\n")

state_samples <- unique(
    ms[, c(
        "dataset",
        "patient",
        "unit",
        "state",
        "pb_id"
    )]
)

state_samples <- state_samples[
    order(
        state_samples$dataset,
        state_samples$patient,
        state_samples$state
    ),
    ,
    drop = FALSE
]

rownames(state_samples) <- state_samples$pb_id

group_idx <- match(
    ms$pb_id,
    state_samples$pb_id
)

stopifnot(!anyNA(group_idx))

AGG_STATE <- Matrix::sparseMatrix(
    i = seq_len(nrow(ms)),
    j = group_idx,
    x = 1,
    dims = c(
        nrow(ms),
        nrow(state_samples)
    )
)

PB_STATE_COUNTS <- C8[, idx_state, drop = FALSE] %*%
    AGG_STATE

colnames(PB_STATE_COUNTS) <- state_samples$pb_id

state_samples$n_cells <- tabulate(
    group_idx,
    nbins = nrow(state_samples)
)

state_samples$library_size <- as.numeric(
    Matrix::colSums(PB_STATE_COUNTS)
)

# 聚合后才转为普通矩阵
PB_STATE_COUNTS <- as.matrix(PB_STATE_COUNTS)

stopifnot(
    identical(
        colnames(PB_STATE_COUNTS),
        rownames(state_samples)
    ),
    
    ncol(PB_STATE_COUNTS) == 18L,
    
    all(state_samples$n_cells >= MIN_CELLS),
    
    all(table(
        state_samples$unit,
        state_samples$state
    ) == 1L),
    
    all(state_samples$library_size > 0),
    
    sum(state_samples$n_cells) == nrow(ms),
    
    all(is.finite(PB_STATE_COUNTS)),
    
    all(PB_STATE_COUNTS >= 0),
    
    all(
        PB_STATE_COUNTS ==
            floor(PB_STATE_COUNTS)
    )
)

cat("Pseudobulk dimension:\n")

print(dim(PB_STATE_COUNTS))

cat("\nPseudobulk sample information:\n")

print(state_samples)

rm(AGG_STATE, group_idx, idx_state)

gc()

# ============================================================
# 5. 定义耗竭状态 edgeR 分析函数
# ============================================================

run_state_edger <- function(
        counts,
        samples,
        analysis_name
) {
    
    samples$unit <- factor(
        samples$unit
    )
    
    samples$state <- factor(
        samples$state,
        levels = c("Teff/Tem", "Tex")
    )
    
    stopifnot(
        identical(
            colnames(counts),
            rownames(samples)
        ),
        all(table(
            samples$unit,
            samples$state
        ) == 1L)
    )
    
    # 患者固定效应 + 耗竭状态
    # 正 logFC = Tex 表达升高
    
    design <- model.matrix(
        ~ unit + state,
        data = samples
    )
    
    stopifnot(
        qr(design)$rank == ncol(design),
        nrow(design) > ncol(design),
        "stateTex" %in% colnames(design)
    )
    
    cat("\n====================================\n")
    
    cat("Analysis:", analysis_name, "\n")
    
    cat("Patient pairs:",
        nlevels(samples$unit), "\n")
    
    cat("Residual degrees of freedom:",
        nrow(design) - ncol(design), "\n")
    
    cat("\nDesign matrix:\n")
    
    print(design)
    
    # 原始 counts
    y <- edgeR::DGEList(
        counts = counts,
        samples = samples,
        group = samples$state
    )
    
    # 沿用 Step 02A 的低表达过滤参数
    keep <- edgeR::filterByExpr(
        y,
        group = samples$state,
        min.count = 10,
        min.total.count = 15
    )
    
    cat("\nGene filtering:\n")
    
    print(c(
        original_genes = nrow(y),
        retained_genes = sum(keep),
        removed_genes = sum(!keep)
    ))
    
    cat(
        "\nSIRPG retained:",
        keep[match("SIRPG", rownames(y))],
        "\n"
    )
    
    stopifnot(sum(keep) > 0)
    
    y <- y[
        keep,
        ,
        keep.lib.sizes = FALSE
    ]
    
    # TMM 标准化
    y <- edgeR::calcNormFactors(
        y,
        method = "TMM"
    )
    
    cat("\nTMM normalization factors:\n")
    
    print(
        y$samples[, c(
            "dataset",
            "patient",
            "state",
            "n_cells",
            "lib.size",
            "norm.factors"
        )]
    )
    
    # 离散度估计
    y <- edgeR::estimateDisp(
        y,
        design,
        robust = TRUE
    )
    
    cat("\nCommon dispersion:\n")
    
    print(y$common.dispersion)
    
    # Quasi-likelihood GLM
    fit <- edgeR::glmQLFit(
        y,
        design,
        robust = TRUE
    )
    
    qlf <- edgeR::glmQLFTest(
        fit,
        coef = "stateTex"
    )
    
    res <- edgeR::topTags(
        qlf,
        n = Inf,
        sort.by = "PValue"
    )$table
    
    res$gene <- rownames(res)
    
    res <- res[, c(
        "gene",
        "logFC",
        "logCPM",
        "F",
        "PValue",
        "FDR"
    )]
    
    rownames(res) <- NULL
    
    stopifnot(
        !anyDuplicated(res$gene),
        all(is.finite(res$logFC)),
        all(is.finite(res$FDR))
    )
    
    logCPM <- edgeR::cpm(
        y,
        log = TRUE,
        prior.count = 2
    )
    
    cat("\nDifferential expression summary:\n")
    
    print(c(
        tested_genes = nrow(res),
        
        significant_genes =
            sum(res$FDR < FDR_CUTOFF),
        
        Tex_upregulated =
            sum(
                res$FDR < FDR_CUTOFF &
                    res$logFC > 0
            ),
        
        Tex_downregulated =
            sum(
                res$FDR < FDR_CUTOFF &
                    res$logFC < 0
            )
    ))
    
    cat("\nSIRPG result:\n")
    
    print(
        res[res$gene == "SIRPG", ],
        row.names = FALSE
    )
    
    return(list(
        result = res,
        counts = counts,
        samples = samples,
        design = design,
        logCPM = logCPM,
        dge = y,
        fit = fit,
        test = qlf
    ))
}

# ============================================================
# 6. 主分析：两个队列合并
# ============================================================

cat("\n========== 6. COMBINED STATE DEG ==========\n")

DE_STATE <- run_state_edger(
    counts = PB_STATE_COUNTS,
    samples = state_samples,
    analysis_name = "Combined discovery cohorts"
)

res_state <- DE_STATE$result

# ============================================================
# 7. 敏感性分析：GSE145370 单独计算
# ============================================================

cat("\n========== 7. GSE145370 STATE DEG ==========\n")

i145 <- state_samples$dataset == D1

DE_STATE145 <- run_state_edger(
    counts = PB_STATE_COUNTS[, i145, drop = FALSE],
    
    samples = state_samples[
        i145,
        ,
        drop = FALSE
    ],
    
    analysis_name = D1
)

res_state145 <- DE_STATE145$result

# GSE196756 仅剩 2 对患者
# 本轮不单独开展全基因显著性检验
# 后面输出两位患者的表达变化

# ============================================================
# 8. 耗竭状态显著上调基因
# ============================================================

cat("\n========== 8. TEX UPREGULATED GENES ==========\n")

up_state <- res_state |>
    filter(
        FDR < FDR_CUTOFF,
        logFC > 0
    )

genes_state <- up_state$gene

cat("Tex upregulated genes:",
    length(genes_state), "\n")

cat("\nTop 30 Tex-associated genes:\n")

print(
    head(up_state, 30),
    row.names = FALSE
)

# ============================================================
# 9. 与第一轮207个候选基因取交集
# ============================================================

cat("\n========== 9. CANDIDATE INTERSECTION ==========\n")

# 重命名状态分析结果列
state_table <- res_state

colnames(state_table)[
    colnames(state_table) != "gene"
] <- paste0(
    colnames(state_table)[
        colnames(state_table) != "gene"
    ],
    "_Tex"
)

screen_B <- merge(
    candidate_A,
    state_table,
    by = "gene",
    all.x = TRUE
)

screen_B$tested_Tex <- !is.na(
    screen_B$logFC_Tex
)

screen_B$pass_Tex <- with(
    screen_B,
    tested_Tex &
        !is.na(FDR_Tex) &
        FDR_Tex < FDR_CUTOFF &
        logFC_Tex > 0
)

candidate_B <- screen_B[
    screen_B$pass_Tex,
    ,
    drop = FALSE
]

candidate_B <- candidate_B[
    order(
        candidate_B$FDR_Tex,
        -candidate_B$logFC_Tex
    ),
    ,
    drop = FALSE
]

rownames(candidate_B) <- NULL

genes_B <- candidate_B$gene

summary_B <- data.frame(
    
    step = c(
        "Original genes",
        "Tumor-upregulated candidates",
        "Genes tested in state analysis",
        "Tex significant upregulated genes",
        "Tumor candidates tested in state analysis",
        "Final intersection before tau"
    ),
    
    n = c(
        nrow(C8),
        length(genes_A),
        nrow(res_state),
        length(genes_state),
        sum(screen_B$tested_Tex),
        length(genes_B)
    )
)

print(
    summary_B,
    row.names = FALSE
)

cat("\nCandidate genes before tau ranking:\n")

print(genes_B)

cat("\nCandidate statistics:\n")

print(
    candidate_B[, c(
        "gene",
        "logFC_145370",
        "FDR_145370",
        "logFC_196756",
        "FDR_196756",
        "logFC_Tex",
        "PValue_Tex",
        "FDR_Tex"
    )],
    row.names = FALSE
)

# ============================================================
# 10. SIRPG 单独复核
# ============================================================

cat("\n========== 10. SIRPG REASSESSMENT ==========\n")

sirpg_state <- rbind(
    
    data.frame(
        analysis = "Combined cohorts",
        res_state[
            res_state$gene == "SIRPG",
            ,
            drop = FALSE
        ]
    ),
    
    data.frame(
        analysis = D1,
        res_state145[
            res_state145$gene == "SIRPG",
            ,
            drop = FALSE
        ]
    )
)

print(
    sirpg_state,
    row.names = FALSE
)

cat(
    "\nSIRPG passed tumor screening:",
    "SIRPG" %in% genes_A,
    "\n"
)

cat(
    "SIRPG passed Tex screening:",
    "SIRPG" %in% genes_state,
    "\n"
)

cat(
    "SIRPG passed complete intersection:",
    "SIRPG" %in% genes_B,
    "\n"
)

# ============================================================
# 11. SIRPG 患者级表达变化
# ============================================================

cat("\n========== 11. PATIENT-LEVEL SIRPG ==========\n")

sirpg_state_paired <- NULL

if ("SIRPG" %in% rownames(DE_STATE$logCPM)) {
    
    sirpg_state_expression <- data.frame(
        dataset = DE_STATE$samples$dataset,
        patient = DE_STATE$samples$patient,
        unit = as.character(DE_STATE$samples$unit),
        state = as.character(DE_STATE$samples$state),
        
        n_cells = DE_STATE$samples$n_cells,
        
        raw_counts = as.numeric(
            DE_STATE$counts["SIRPG", ]
        ),
        
        logCPM = as.numeric(
            DE_STATE$logCPM["SIRPG", ]
        )
    )
    
    print(
        sirpg_state_expression,
        row.names = FALSE
    )
    
    sirpg_state_paired <- sirpg_state_expression |>
        select(
            dataset,
            patient,
            unit,
            state,
            logCPM
        ) |>
        pivot_wider(
            names_from = state,
            values_from = logCPM
        ) |>
        mutate(
            delta_logCPM = Tex - `Teff/Tem`,
            
            direction = case_when(
                delta_logCPM > 0 ~ "Up",
                delta_logCPM < 0 ~ "Down",
                TRUE ~ "Unchanged"
            )
        ) |>
        arrange(dataset, patient)
    
    cat("\nPaired SIRPG changes:\n")
    
    print(
        as.data.frame(sirpg_state_paired),
        row.names = FALSE
    )
    
    cat("\nPatient-level summary:\n")
    
    print(
        sirpg_state_paired |>
            group_by(dataset) |>
            summarise(
                patients = n(),
                up = sum(direction == "Up"),
                down = sum(direction == "Down"),
                unchanged = sum(direction == "Unchanged"),
                median_delta = median(delta_logCPM),
                .groups = "drop"
            )
    )
    
    cat("\nOverall direction summary:\n")
    
    print(
        sirpg_state_paired |>
            summarise(
                patients = n(),
                up = sum(direction == "Up"),
                down = sum(direction == "Down"),
                median_delta = median(delta_logCPM)
            )
    )
    
} else {
    
    cat("SIRPG was removed by expression filtering.\n")
    
}

# ============================================================
# 12. 已知耗竭标志基因核查
# ============================================================

cat("\n========== 12. EXHAUSTION MARKER CHECK ==========\n")

marker_genes <- c(
    "PDCD1",
    "HAVCR2",
    "LAG3",
    "TIGIT",
    "TOX",
    "ENTPD1",
    "CXCL13",
    "CTLA4",
    "BATF",
    "TCF7",
    "IL7R",
    "GZMB",
    "PRF1",
    "IFNG",
    "SIRPG"
)

marker_check <- merge(
    
    data.frame(gene = marker_genes),
    
    res_state[, c(
        "gene",
        "logFC",
        "PValue",
        "FDR"
    )],
    
    by = "gene",
    all.x = TRUE
)

marker_check <- marker_check[
    match(
        marker_genes,
        marker_check$gene
    ),
    ,
    drop = FALSE
]

print(
    marker_check,
    row.names = FALSE
)

# ============================================================
# 13. 最终检查
# ============================================================

cat("\n========== 13. FINAL CHECK ==========\n")

final_check_B <- c(
    
    nine_paired_patients =
        length(unique(state_samples$unit)) == 9L,
    
    eighteen_pseudobulk_samples =
        ncol(PB_STATE_COUNTS) == 18L,
    
    correct_total_cells =
        sum(state_samples$n_cells) == 10360L,
    
    tumor_only =
        all(ms$tissue == "Tumor"),
    
    no_Tpex =
        !any(ms$state == "Tpex"),
    
    all_pairs_eligible =
        all(state_samples$n_cells >= MIN_CELLS),
    
    original_candidate_count =
        length(genes_A) == 207L,
    
    all_candidates_from_stage_A =
        all(genes_B %in% genes_A),
    
    all_candidates_pass_Tex_FDR =
        all(candidate_B$FDR_Tex < FDR_CUTOFF),
    
    all_candidates_pass_Tex_logFC =
        all(candidate_B$logFC_Tex > 0),
    
    original_counts_aligned =
        identical(colnames(C8), md8$cell)
)

print(final_check_B)

stopifnot(all(final_check_B))

cat("\n========== KEY RESULTS ==========\n")

cat(
    "Stage A candidate genes:",
    length(genes_A),
    "\n"
)

cat(
    "Tex-upregulated genes:",
    length(genes_state),
    "\n"
)

cat(
    "Intersection before tau:",
    length(genes_B),
    "\n"
)

cat(
    "SIRPG in Tex-upregulated genes:",
    "SIRPG" %in% genes_state,
    "\n"
)

cat(
    "SIRPG in final intersection:",
    "SIRPG" %in% genes_B,
    "\n"
)

cat("\nRetained objects:\n")

print(c(
    "C8",
    "md8",
    "candidate_A",
    "genes_A",
    "PB_STATE_COUNTS",
    "state_samples",
    "DE_STATE",
    "DE_STATE145",
    "res_state",
    "res_state145",
    "candidate_B",
    "genes_B",
    "sirpg_state",
    "sirpg_state_paired",
    "marker_check"
))

gc()

cat("\n========== STEP 02B FINISHED ==========\n")
