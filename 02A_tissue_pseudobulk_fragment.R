# Provenance: Previously uploaded console transcript: 02A_tissue_pseudobulk_fragment.R
# Status: Console-recovered fragment / not rerun
# Note: May require objects created in a preceding session. Check against final checkpoint; not standalone.
# Recovered from an R console transcript; NOT a verified standalone script.
# May depend on earlier session objects; verify against the final local script before release.

PB145 <- make_pseudobulk(
    counts = C8,
    metadata = md8,
    dataset_name = D1,
    min_cells = MIN_CELLS
)

PB196 <- make_pseudobulk(
    counts = C8,
    metadata = md8,
    dataset_name = D2,
    min_cells = MIN_CELLS
)

stopifnot(
    ncol(PB145$counts) == 14L,
    ncol(PB196$counts) == 6L
)

gc()

# ============================================================
# 4. 定义 edgeR 配对差异分析函数
# ============================================================

run_paired_edger <- function(pb) {
    
    samples <- pb$samples
    
    samples$patient <- factor(
        samples$patient
    )
    
    samples$tissue <- factor(
        samples$tissue,
        levels = c("Adjacent", "Tumor")
    )
    
    stopifnot(
        identical(
            colnames(pb$counts),
            rownames(samples)
        )
    )
    
    # Adjacent 为参考水平
    # 正 logFC 表示 Tumor 中上调
    design <- model.matrix(
        ~ patient + tissue,
        data = samples
    )
    
    cat("\n====================================\n")
    cat("Dataset:", pb$dataset, "\n")
    
    cat("\nDesign matrix:\n")
    print(design)
    
    stopifnot(
        qr(design)$rank == ncol(design),
        nrow(design) > ncol(design),
        "tissueTumor" %in% colnames(design)
    )
    
    cat("\nResidual degrees of freedom:",
        nrow(design) - ncol(design), "\n")
    
    y <- edgeR::DGEList(
        counts = pb$counts,
        samples = samples,
        group = samples$tissue
    )
    
    # ----------------------------------------------------------
    # 低表达基因过滤
    # 以组织组别确定表达覆盖要求
    # ----------------------------------------------------------
    
    keep <- edgeR::filterByExpr(
        y,
        group = samples$tissue,
        min.count = 10,
        min.total.count = 15
    )
    
    cat("\nGene filtering:\n")
    
    print(c(
        original_genes = nrow(y),
        retained_genes = sum(keep),
        removed_genes = sum(!keep)
    ))
    
    cat("\nSIRPG retained after filtering:",
        keep[match("SIRPG", rownames(y))], "\n")
    
    stopifnot(sum(keep) > 0)
    
    y <- y[
        keep,
        ,
        keep.lib.sizes = FALSE
    ]
    
    # TMM normalization
    y <- edgeR::calcNormFactors(
        y,
        method = "TMM"
    )
    
    cat("\nTMM normalization factors:\n")
    
    print(
        y$samples[, c(
            "patient",
            "tissue",
            "n_cells",
            "lib.size",
            "norm.factors"
        )]
    )
    
    # 离散度估计
    y <- edgeR::estimateDisp(
        y,
        design = design,
        robust = TRUE
    )
    
    cat("\nCommon dispersion:\n")
    print(y$common.dispersion)
    
    # Quasi-likelihood GLM
    fit <- edgeR::glmQLFit(
        y,
        design = design,
        robust = TRUE
    )
    
    # Tumor vs Adjacent
    qlf <- edgeR::glmQLFTest(
        fit,
        coef = "tissueTumor"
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
    
    # 患者级标准化表达
    log_cpm <- edgeR::cpm(
        y,
        log = TRUE,
        prior.count = 2
    )
    
    cat("\nSIRPG differential expression:\n")
    
    print(
        res[res$gene == "SIRPG", ],
        row.names = FALSE
    )
    
    cat("\nDEG summary:\n")
    
    print(c(
        tested_genes = nrow(res),
        
        FDR_lt_005 = sum(
            res$FDR < FDR_CUTOFF
        ),
        
        upregulated = sum(
            res$FDR < FDR_CUTOFF &
                res$logFC >= LFC_CUTOFF
        ),
        
        downregulated = sum(
            res$FDR < FDR_CUTOFF &
                res$logFC <= -LFC_CUTOFF
        ),
        
        positive_logFC = sum(
            res$logFC > 0
        )
    ))
    
    return(list(
        result = res,
        logCPM = log_cpm,
        samples = samples,
        design = design,
        dge = y,
        fit = fit,
        test = qlf
    ))
}

# ============================================================
# 5. GSE145370：主发现队列
# ============================================================

cat("\n========== 5. GSE145370 ==========\n")

DE145 <- run_paired_edger(PB145)

res145 <- DE145$result

# ============================================================
# 6. GSE196756：方向一致性筛选队列
# ============================================================

cat("\n========== 6. GSE196756 ==========\n")

DE196 <- run_paired_edger(PB196)

res196 <- DE196$result

# ============================================================
# 7. 第一轮候选基因筛选
# ============================================================

cat("\n========== 7. CANDIDATE SCREENING ==========\n")

# GSE145370：显著上调
up145 <- res145 |>
    filter(
        FDR < FDR_CUTOFF,
        logFC >= LFC_CUTOFF
    )

# GSE196756：正向变化
# 这里只要求方向一致，不要求达到显著性
up196_direction <- res196 |>
    filter(logFC > 0)

# GSE196756：显著上调，单独记录但不作为额外门槛
up196_sig <- res196 |>
    filter(
        FDR < FDR_CUTOFF,
        logFC >= LFC_CUTOFF
    )

# 合并两个数据集的差异结果
screen_all <- merge(
    res145,
    res196,
    by = "gene",
    all = TRUE,
    suffixes = c("_145370", "_196756")
)

screen_all$tested_145370 <- !is.na(
    screen_all$logFC_145370
)

screen_all$tested_196756 <- !is.na(
    screen_all$logFC_196756
)

screen_all$pass_145370 <- with(
    screen_all,
    tested_145370 &
        !is.na(FDR_145370) &
        FDR_145370 < FDR_CUTOFF &
        logFC_145370 >= LFC_CUTOFF
)

screen_all$pass_196756 <- with(
    screen_all,
    tested_196756 &
        logFC_196756 > 0
)

screen_all$pass_both <- with(
    screen_all,
    pass_145370 & pass_196756
)

# 第一轮候选基因
candidate_A <- screen_all[
    screen_all$pass_both,
    ,
    drop = FALSE
]

candidate_A <- candidate_A[
    order(
        candidate_A$FDR_145370,
        -candidate_A$logFC_145370
    ),
    ,
    drop = FALSE
]

rownames(candidate_A) <- NULL

genes_A <- candidate_A$gene

# ============================================================
# 8. 筛选数量汇总
# ============================================================

cat("\n========== 8. SCREENING SUMMARY ==========\n")

screen_summary <- data.frame(
    step = c(
        "Original genes",
        "GSE145370 tested genes",
        "GSE196756 tested genes",
        "Tested in both datasets",
        "GSE145370 significant upregulated",
        "GSE196756 positive logFC",
        "GSE196756 significant upregulated",
        "GSE145370 upregulated and tested in GSE196756",
        "Concordant tumor-upregulated candidates",
        "Significantly upregulated in both datasets"
    ),
    
    n = c(
        nrow(C8),
        
        nrow(res145),
        
        nrow(res196),
        
        sum(
            screen_all$tested_145370 &
                screen_all$tested_196756
        ),
        
        nrow(up145),
        
        nrow(up196_direction),
        
        nrow(up196_sig),
        
        sum(
            screen_all$pass_145370 &
                screen_all$tested_196756
        ),
        
        nrow(candidate_A),
        
        length(
            intersect(
                up145$gene,
                up196_sig$gene
            )
        )
    )
)

print(screen_summary, row.names = FALSE)

# ============================================================
# 9. 专门核查 SIRPG
# ============================================================

cat("\n========== 9. SIRPG CHECK ==========\n")

sirpg_A <- screen_all[
    screen_all$gene == "SIRPG",
    ,
    drop = FALSE
]

if (nrow(sirpg_A) == 0L) {
    
    cat("SIRPG was filtered out in both datasets.\n")
    
} else {
    
    print(
        sirpg_A,
        row.names = FALSE
    )
    
    cat("\nSIRPG passed GSE145370:",
        sirpg_A$pass_145370, "\n")
    
    cat("SIRPG passed GSE196756:",
        sirpg_A$pass_196756, "\n")
    
    cat("SIRPG passed first-round screening:",
        sirpg_A$pass_both, "\n")
}

# ============================================================
# 10. 检查每位患者的 SIRPG 表达变化
# ============================================================

get_patient_expression <- function(
        de,
        pb,
        gene = "SIRPG"
) {
    
    if (!gene %in% rownames(de$logCPM)) {
        
        cat(gene, "was not retained after filtering.\n")
        return(NULL)
        
    }
    
    out <- data.frame(
        dataset = pb$dataset,
        patient = as.character(de$samples$patient),
        tissue = as.character(de$samples$tissue),
        cells = de$samples$n_cells,
        raw_counts = as.numeric(
            pb$counts[gene, ]
        ),
        logCPM = as.numeric(
            de$logCPM[gene, ]
        )
    )
    
    return(out)
}

sirpg_expression <- rbind(
    get_patient_expression(DE145, PB145),
    get_patient_expression(DE196, PB196)
)

cat("\n========== 10. PATIENT-LEVEL SIRPG ==========\n")

sirpg_paired <- NULL

if (!is.null(sirpg_expression) &&
    nrow(sirpg_expression) > 0) {
    
    print(
        sirpg_expression,
        row.names = FALSE
    )
    
    sirpg_paired <- sirpg_expression |>
        select(
            dataset,
            patient,
            tissue,
            logCPM
        ) |>
        tidyr::pivot_wider(
            names_from = tissue,
            values_from = logCPM
        ) |>
        mutate(
            delta_logCPM = Tumor - Adjacent,
            direction = ifelse(
                delta_logCPM > 0,
                "Up",
                ifelse(
                    delta_logCPM < 0,
                    "Down",
                    "Unchanged"
                )
            )
        ) |>
        arrange(dataset, patient)
    
    cat("\nPaired SIRPG expression changes:\n")
    
    print(
        as.data.frame(sirpg_paired),
        row.names = FALSE
    )
    
    cat("\nPatient-level direction summary:\n")
    
    print(
        sirpg_paired |>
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
    
}

# ============================================================
# 11. 候选基因前30名
# ============================================================

cat("\n========== 11. TOP 30 CANDIDATES ==========\n")

cat("Ordered by GSE145370 FDR, not tau.\n")

print(
    head(
        candidate_A[, c(
            "gene",
            "logFC_145370",
            "FDR_145370",
            "logFC_196756",
            "FDR_196756"
        )],
        30
    ),
    row.names = FALSE
)

# ============================================================
# 12. 最终检查
# ============================================================

cat("\n========== 12. FINAL CHECK ==========\n")

final_check_A <- c(
    
    GSE145370_7_pairs =
        ncol(PB145$counts) == 14,
    
    GSE196756_3_pairs =
        ncol(PB196$counts) == 6,
    
    GSE145370_all_cells_retained =
        sum(PB145$samples$n_cells) == 14347,
    
    GSE196756_all_cells_retained =
        sum(PB196$samples$n_cells) == 4082,
    
    all_candidates_pass_primary_FDR =
        all(candidate_A$FDR_145370 < FDR_CUTOFF),
    
    all_candidates_pass_primary_logFC =
        all(candidate_A$logFC_145370 >= LFC_CUTOFF),
    
    all_candidates_pass_replication_direction =
        all(candidate_A$logFC_196756 > 0),
    
    candidate_list_unique =
        !anyDuplicated(genes_A),
    
    original_counts_unchanged =
        identical(colnames(C8), md8$cell)
    
)

print(final_check_A)

stopifnot(all(final_check_A))

cat("\nCandidate count:", length(genes_A), "\n")

cat("SIRPG in candidate list:",
    "SIRPG" %in% genes_A, "\n")

cat("\nObjects retained for next step:\n")

print(c(
    "C8",
    "md8",
    "PB145",
    "PB196",
    "DE145",
    "DE196",
    "res145",
    "res196",
    "screen_all",
    "candidate_A",
    "genes_A",
    "sirpg_paired"
))

gc()
