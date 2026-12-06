# Provenance: Previously uploaded console transcript: 04A_cellcycle.R
# Status: Console-recovered fragment / not rerun
# Note: May require objects created in a preceding session. Check against final checkpoint; not standalone.
# Recovered from an R console transcript; NOT a verified standalone script.
# May depend on earlier session objects; verify against the final local script before release.

stopifnot(
    exists("C8"),
    exists("md8"),
    exists("DE_STATE"),
    exists("PB_STATE_COUNTS"),
    exists("state_samples"),
    exists("candidate_B"),
    exists("tnk18_reference"),
    exists("run_state_edger"),
    exists("make_pb_recovery"),
    all(recovery_checks),
    identical(colnames(C8), md8$cell),
    ncol(C8) == 18429L,
    length(genes_B) == 134L,
    length(tnk18_reference) == 18L
)

if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Seurat 完整包无法加载，请反馈报错，暂不安装新包。")
}

cat("Seurat version:",
    as.character(packageVersion("Seurat")), "\n")

D1 <- "GSE145370"
D2 <- "GSE196756"
disc <- c(D1, D2)

MIN_CELLS <- 20L
FDR_CUTOFF <- 0.05
SEED_CC <- 4753288L

gc()

# ============================================================
# 2. 获取细胞周期基因集
# ============================================================

cat("\n========== 2. CELL CYCLE GENES ==========\n")

cc04 <- Seurat::cc.genes.updated.2019

expressed04 <- lapply(disc, function(ds) {
    
    ii <- which(md8$dataset == ds)
    
    rownames(C8)[
        Matrix::rowSums(
            C8[, ii, drop = FALSE]
        ) > 0
    ]
})

common_genes04 <- Reduce(
    intersect,
    expressed04
)

s_genes04 <- setdiff(
    intersect(cc04$s.genes, common_genes04),
    "SIRPG"
)

g2m_genes04 <- setdiff(
    intersect(cc04$g2m.genes, common_genes04),
    "SIRPG"
)

cycle_gene_audit04 <- data.frame(
    signature = c("S", "G2M"),
    
    original_genes = c(
        length(cc04$s.genes),
        length(cc04$g2m.genes)
    ),
    
    available_genes = c(
        length(s_genes04),
        length(g2m_genes04)
    )
)

print(cycle_gene_audit04)

stopifnot(
    length(s_genes04) >= 10L,
    length(g2m_genes04) >= 10L,
    !"SIRPG" %in% c(s_genes04, g2m_genes04)
)

# ============================================================
# 3. 分别计算两个队列的细胞周期
# ============================================================

cat("\n========== 3. CELL CYCLE SCORING ==========\n")

score_cycle04 <- function(ds) {
    
    ii <- which(md8$dataset == ds)
    
    b <- C8[, ii, drop = FALSE]
    
    stopifnot(
        all(Matrix::colSums(b) > 0)
    )
    
    b <- b[
        Matrix::rowSums(b) > 0,
        ,
        drop = FALSE
    ]
    
    cat("\nDataset:", ds, "\n")
    cat("Genes:", nrow(b), "\n")
    cat("Cells:", ncol(b), "\n")
    
    obj <- SeuratObject::CreateSeuratObject(
        counts = b,
        assay = "RNA",
        project = ds,
        min.cells = 0,
        min.features = 0
    )
    
    rm(b)
    gc(verbose = FALSE)
    
    obj <- Seurat::NormalizeData(
        obj,
        normalization.method = "LogNormalize",
        scale.factor = 10000,
        verbose = FALSE
    )
    
    # SIRPG 不参与评分基因或背景基因选择
    
    pool04 <- setdiff(
        rownames(obj),
        "SIRPG"
    )
    
    stopifnot(
        all(s_genes04 %in% pool04),
        all(g2m_genes04 %in% pool04)
    )
    
    set.seed(SEED_CC)
    
    obj <- Seurat::CellCycleScoring(
        obj,
        s.features = s_genes04,
        g2m.features = g2m_genes04,
        ctrl = min(
            length(s_genes04),
            length(g2m_genes04)
        ),
        set.ident = FALSE,
        pool = pool04,
        nbin = 24,
        seed = SEED_CC
    )
    
    mm <- obj[[]]
    
    out <- data.frame(
        cell = rownames(mm),
        dataset = ds,
        S.Score_new = mm$S.Score,
        G2M.Score_new = mm$G2M.Score,
        Phase_new = as.character(mm$Phase)
    )
    
    stopifnot(
        setequal(out$cell, md8$cell[ii]),
        !anyNA(out$Phase_new),
        all(is.finite(out$S.Score_new)),
        all(is.finite(out$G2M.Score_new))
    )
    
    print(table(
        out$Phase_new,
        useNA = "ifany"
    ))
    
    rm(obj, mm)
    gc(verbose = FALSE)
    
    out
}

cycle_scores04 <- do.call(
    rbind,
    lapply(disc, score_cycle04)
)

stopifnot(
    nrow(cycle_scores04) == 18429L,
    !anyDuplicated(cycle_scores04$cell)
)

# ============================================================
# 4. 匹配 Metadata
# 不修改原始 md8
# ============================================================

cat("\n========== 4. METADATA MATCH ==========\n")

mi04 <- match(
    md8$cell,
    cycle_scores04$cell
)

stopifnot(
    !anyNA(mi04),
    identical(
        md8$dataset,
        cycle_scores04$dataset[mi04]
    )
)

md8_cycle <- md8

md8_cycle$S.Score_new <-
    cycle_scores04$S.Score_new[mi04]

md8_cycle$G2M.Score_new <-
    cycle_scores04$G2M.Score_new[mi04]

md8_cycle$Phase_new <-
    cycle_scores04$Phase_new[mi04]

stopifnot(
    identical(colnames(C8), md8_cycle$cell),
    all(
        md8_cycle$Phase_new %in%
            c("G1", "S", "G2M")
    )
)

print(table(
    md8_cycle$dataset,
    md8_cycle$Phase_new
))

# 先保存细胞周期评分
# 即使后续差异分析报错，也不需要重新评分

CHECKPOINT_DIR <- file.path(
    ROOT,
    "分析结果",
    "Biology_revision",
    "checkpoints"
)

dir.create(
    CHECKPOINT_DIR,
    recursive = TRUE,
    showWarnings = FALSE
)

cycle_score_file <- file.path(
    CHECKPOINT_DIR,
    paste0(
        "SIRPG_cycle_scores_",
        format(Sys.time(), "%Y%m%d_%H%M%S"),
        ".rds"
    )
)

stopifnot(!file.exists(cycle_score_file))

saveRDS(
    list(
        scores = cycle_scores04,
        S_genes = s_genes04,
        G2M_genes = g2m_genes04,
        seed = SEED_CC,
        seurat_version = as.character(
            packageVersion("Seurat")
        )
    ),
    cycle_score_file
)

cat("\nCell cycle score checkpoint:\n")
cat(cycle_score_file, "\n")

# ============================================================
# 5. 各 CD8 状态的细胞周期比例
# ============================================================

cat("\n========== 5. CELL CYCLE DISTRIBUTION ==========\n")

tumor_cycle04 <- md8_cycle |>
    filter(
        tissue == "Tumor",
        state %in% c("Teff/Tem", "Tpex", "Tex")
    )

cycle_state_summary04 <- tumor_cycle04 |>
    group_by(dataset, state) |>
    summarise(
        total_cells = n(),
        
        G1_cells =
            sum(Phase_new == "G1"),
        
        S_cells =
            sum(Phase_new == "S"),
        
        G2M_cells =
            sum(Phase_new == "G2M"),
        
        G1_percent =
            100 * G1_cells / total_cells,
        
        SG2M_percent =
            100 * (S_cells + G2M_cells) /
            total_cells,
        
        .groups = "drop"
    )

print(
    as.data.frame(cycle_state_summary04),
    row.names = FALSE
)

# ============================================================
# 6. 患者级细胞周期覆盖情况
# ============================================================

cat("\n========== 6. PATIENT-LEVEL COVERAGE ==========\n")

cycle_patient04 <- tumor_cycle04 |>
    filter(state %in% c("Teff/Tem", "Tex")) |>
    group_by(dataset, patient, unit, state) |>
    summarise(
        total_cells = n(),
        
        G1_cells =
            sum(Phase_new == "G1"),
        
        SG2M_cells =
            sum(Phase_new %in% c("S", "G2M")),
        
        SG2M_percent =
            100 * SG2M_cells / total_cells,
        
        .groups = "drop"
    )

print(
    as.data.frame(cycle_patient04),
    row.names = FALSE
)

cycle_patient_paired04 <- cycle_patient04 |>
    select(
        dataset,
        patient,
        unit,
        state,
        SG2M_percent
    ) |>
    pivot_wider(
        names_from = state,
        values_from = SG2M_percent
    ) |>
    mutate(
        delta_SG2M = Tex - `Teff/Tem`
    )

cat("\nPaired S/G2M proportions:\n")

print(
    as.data.frame(cycle_patient_paired04),
    row.names = FALSE
)

# G1 配对覆盖率

g1_coverage04 <- cycle_patient04 |>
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
        original_eligible =
            unit %in% state_samples$unit,
        
        eligible_G1 =
            original_eligible &
            `Teff/Tem` >= MIN_CELLS &
            Tex >= MIN_CELLS
    )

cat("\nG1 pair coverage:\n")

print(
    as.data.frame(g1_coverage04),
    row.names = FALSE
)

eligible_G1_units04 <- g1_coverage04$unit[
    g1_coverage04$eligible_G1
]

cat("\nEligible G1 pairs:",
    length(eligible_G1_units04), "\n")

print(
    g1_coverage04 |>
        group_by(dataset) |>
        summarise(
            original_pairs =
                sum(original_eligible),
            
            G1_pairs =
                sum(eligible_G1),
            
            .groups = "drop"
        )
)

# ============================================================
# 7. G1 pseudobulk 及患者配对分析
# ============================================================

cat("\n========== 7. G1 PSEUDOBULK ==========\n")

DE_G1 <- NULL
DE_MATCHED04 <- NULL
res_G1 <- NULL
cycle_sensitivity04 <- NULL
sirpg_G1_paired <- NULL
marker_compare04 <- NULL
candidate_G1_audit <- NULL

if (length(eligible_G1_units04) >= 3L) {
    
    idx_G1 <- which(
        
        md8_cycle$tissue == "Tumor" &
            
            md8_cycle$Phase_new == "G1" &
            
            md8_cycle$state %in%
            c("Teff/Tem", "Tex") &
            
            md8_cycle$unit %in%
            eligible_G1_units04
    )
    
    # 直接使用恢复时已经验证过的聚合函数
    
    PB_G1_object <- make_pb_recovery(
        metadata = md8_cycle,
        counts = C8,
        idx = idx_G1,
        comparison = "state",
        min_cells = MIN_CELLS
    )
    
    PB_G1 <- PB_G1_object$counts
    g1_samples <- PB_G1_object$samples
    
    stopifnot(
        setequal(
            unique(g1_samples$unit),
            eligible_G1_units04
        ),
        ncol(PB_G1) ==
            2L * length(eligible_G1_units04)
    )
    
    print(g1_samples)
    print(dim(PB_G1))
    
    # ==========================================================
    # 8. G1-only Tex vs Teff/Tem
    # ==========================================================
    
    cat("\n========== 8. G1 STATE DEG ==========\n")
    
    DE_G1 <- run_state_edger(
        counts = PB_G1,
        samples = g1_samples,
        analysis_name = "G1-only Tex vs Teff/Tem"
    )
    
    res_G1 <- DE_G1$result
    
    cat("\nG1 DEG summary:\n")
    
    print(c(
        tested_genes = nrow(res_G1),
        
        significant = sum(
            res_G1$FDR < 0.05
        ),
        
        Tex_upregulated = sum(
            res_G1$FDR < 0.05 &
                res_G1$logFC > 0
        ),
        
        Tex_downregulated = sum(
            res_G1$FDR < 0.05 &
                res_G1$logFC < 0
        )
    ))
    
    # ==========================================================
    # 9. 同一批患者的全部周期细胞分析
    # ==========================================================
    
    cat("\n========== 9. MATCHED ALL-PHASE DEG ==========\n")
    
    i_matched04 <- state_samples$unit %in%
        eligible_G1_units04
    
    DE_MATCHED04 <- run_state_edger(
        
        counts = PB_STATE_COUNTS[
            ,
            i_matched04,
            drop = FALSE
        ],
        
        samples = state_samples[
            i_matched04,
            ,
            drop = FALSE
        ],
        
        analysis_name =
            "All phases, matched G1-eligible patients"
    )
    
    # ==========================================================
    # 10. SIRPG 三种分析结果直接比较
    # ==========================================================
    
    cat("\n========== 10. SIRPG SENSITIVITY ==========\n")
    
    get_gene04 <- function(
        res, gene, label, n_pairs
    ) {
        
        j <- match(gene, res$gene)
        
        data.frame(
            analysis = label,
            patient_pairs = n_pairs,
            gene = gene,
            logFC = res$logFC[j],
            PValue = res$PValue[j],
            FDR = res$FDR[j],
            fold_change = 2^res$logFC[j]
        )
    }
    
    nG1 <- length(eligible_G1_units04)
    
    cycle_sensitivity04 <- rbind(
        
        get_gene04(
            DE_STATE$result,
            "SIRPG",
            "All phases, original patients",
            length(unique(state_samples$unit))
        ),
        
        get_gene04(
            DE_MATCHED04$result,
            "SIRPG",
            "All phases, matched patients",
            nG1
        ),
        
        get_gene04(
            res_G1,
            "SIRPG",
            "G1 only, matched patients",
            nG1
        )
    )
    
    print(
        cycle_sensitivity04,
        row.names = FALSE
    )
    
    # ==========================================================
    # 11. G1 内患者级 SIRPG 表达
    # ==========================================================
    
    cat("\n========== 11. G1 PATIENT-LEVEL SIRPG ==========\n")
    
    if ("SIRPG" %in% rownames(DE_G1$logCPM)) {
        
        sirpg_G1_expression <- data.frame(
            dataset = g1_samples$dataset,
            patient = g1_samples$patient,
            unit = g1_samples$unit,
            state = as.character(g1_samples$state),
            n_cells = g1_samples$n_cells,
            
            raw_counts =
                as.numeric(PB_G1["SIRPG", ]),
            
            logCPM =
                as.numeric(
                    DE_G1$logCPM[
                        "SIRPG",
                        rownames(g1_samples)
                    ]
                )
        )
        
        print(
            sirpg_G1_expression,
            row.names = FALSE
        )
        
        sirpg_G1_paired <- sirpg_G1_expression |>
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
            )
        
        print(
            as.data.frame(sirpg_G1_paired),
            row.names = FALSE
        )
        
        print(
            sirpg_G1_paired |>
                group_by(dataset) |>
                summarise(
                    patients = n(),
                    up = sum(direction == "Up"),
                    down = sum(direction == "Down"),
                    median_delta = median(delta_logCPM),
                    .groups = "drop"
                )
        )
    }
    
    # ==========================================================
    # 12. 增殖及耗竭标志基因敏感性分析
    # ==========================================================
    
    cat("\n========== 12. MARKER SENSITIVITY ==========\n")
    
    genes_check04 <- c(
        "SIRPG",
        "MKI67", "TOP2A", "AURKB", "PLK1",
        "CCNB2", "CDK1", "UBE2C",
        "PDCD1", "HAVCR2", "LAG3", "TIGIT",
        "TOX", "TOX2", "ENTPD1", "CXCL13",
        "CTLA4", "BATF", "GZMB", "TCF7", "IL7R"
    )
    
    marker_compare04 <- data.frame(
        gene = genes_check04
    )
    
    result_list04 <- list(
        original = DE_STATE$result,
        matched = DE_MATCHED04$result,
        G1 = res_G1
    )
    
    for (nm in names(result_list04)) {
        
        rr <- result_list04[[nm]]
        
        jj <- match(
            marker_compare04$gene,
            rr$gene
        )
        
        marker_compare04[[
            paste0("logFC_", nm)
        ]] <- rr$logFC[jj]
        
        marker_compare04[[
            paste0("FDR_", nm)
        ]] <- rr$FDR[jj]
    }
    
    print(
        marker_compare04,
        row.names = FALSE
    )
    
    # ==========================================================
    # 13. 18个 T/NK 峰值基因敏感性复核
    # 使用重启前确认的名单
    # 不依赖已丢失的完整 tau 对象
    # ==========================================================
    
    cat("\n========== 13. CANDIDATE SENSITIVITY ==========\n")
    
    candidate_G1_audit <- data.frame(
        gene = tnk18_reference
    )
    
    j_original <- match(
        tnk18_reference,
        res_state$gene
    )
    
    j_matched <- match(
        tnk18_reference,
        DE_MATCHED04$result$gene
    )
    
    j_G1 <- match(
        tnk18_reference,
        res_G1$gene
    )
    
    candidate_G1_audit$original_logFC <-
        res_state$logFC[j_original]
    
    candidate_G1_audit$original_FDR <-
        res_state$FDR[j_original]
    
    candidate_G1_audit$matched_logFC <-
        DE_MATCHED04$result$logFC[j_matched]
    
    candidate_G1_audit$matched_FDR <-
        DE_MATCHED04$result$FDR[j_matched]
    
    candidate_G1_audit$G1_logFC <-
        res_G1$logFC[j_G1]
    
    candidate_G1_audit$G1_FDR <-
        res_G1$FDR[j_G1]
    
    candidate_G1_audit$G1_significant_up <- with(
        candidate_G1_audit,
        !is.na(G1_FDR) &
            G1_FDR < 0.05 &
            G1_logFC > 0
    )
    
    print(
        candidate_G1_audit,
        row.names = FALSE
    )
    
    cat(
        "\nT/NK candidates significantly upregulated in G1:",
        sum(candidate_G1_audit$G1_significant_up),
        "\n"
    )
    
} else {
    
    cat(
        "\nFewer than three eligible G1 patient pairs.\n",
        "Formal G1 differential analysis not performed.\n",
        "The 20-cell threshold remains unchanged.\n"
    )
}

# ============================================================
# 14. 最终检查
# ============================================================

cat("\n========== 14. FINAL CHECK ==========\n")

final_check04 <- c(
    
    all_CD8_preserved =
        nrow(md8_cycle) == 18429L,
    
    counts_aligned =
        identical(
            colnames(C8),
            md8_cycle$cell
        ),
    
    phase_complete =
        !anyNA(md8_cycle$Phase_new),
    
    original_metadata_preserved =
        identical(
            md8_cycle[, names(md8), drop = FALSE],
            md8
        ),
    
    SIRPG_not_in_cycle_signature =
        !"SIRPG" %in%
        c(s_genes04, g2m_genes04),
    
    original_pairs_preserved =
        length(unique(state_samples$unit)) == 9L,
    
    strict_candidates_preserved =
        length(genes_B) == 134L,
    
    TNK_reference_preserved =
        length(tnk18_reference) == 18L,
    
    original_SIRPG_result_preserved =
        abs(
            res_state$logFC[
                res_state$gene == "SIRPG"
            ] - 0.9696434
        ) < 1e-5
)

print(final_check04)

stopifnot(all(final_check04))

cat("\nG1 differential analysis performed:",
    !is.null(DE_G1), "\n")

# ============================================================
# 15. 保存新分析检查点
# 不覆盖之前的恢复文件
# ============================================================

cat("\n========== 15. SAVE CHECKPOINT ==========\n")

save_objects04 <- unique(c(
    
    # 恢复环境核心对象
    
    "ROOT", "RD", "D1", "D2", "disc",
    "MIN_CELLS", "FDR_CUTOFF", "LFC_CUTOFF",
    "stage_map_corrected",
    "C8", "md8",
    "PB145", "PB196",
    "DE145", "DE196",
    "res145", "res196",
    "screen_all",
    "candidate_A", "genes_A",
    "PB_STATE_COUNTS", "state_samples",
    "DE_STATE", "DE_STATE145",
    "res_state", "res_state145",
    "candidate_B", "genes_B",
    "res_stage_cd8",
    "PB_STAGE_CD8", "stage_samples_cd8",
    "sirpg_recovery",
    "tnk18_reference",
    "recovery_checks",
    "run_edger_recovery",
    "run_state_edger",
    "make_pb_recovery",
    
    # 本轮新增对象
    
    "SEED_CC",
    "s_genes04", "g2m_genes04",
    "cycle_gene_audit04",
    "cycle_scores04",
    "md8_cycle",
    "cycle_state_summary04",
    "cycle_patient04",
    "cycle_patient_paired04",
    "g1_coverage04",
    "eligible_G1_units04",
    "PB_G1", "g1_samples",
    "DE_G1", "DE_MATCHED04",
    "res_G1",
    "cycle_sensitivity04",
    "sirpg_G1_paired",
    "marker_compare04",
    "candidate_G1_audit",
    "final_check04"
))

save_objects04 <- save_objects04[
    vapply(
        save_objects04,
        exists,
        logical(1),
        envir = .GlobalEnv,
        inherits = FALSE
    )
]

checkpoint04 <- file.path(
    CHECKPOINT_DIR,
    paste0(
        "SIRPG_Step04A_",
        format(Sys.time(), "%Y%m%d_%H%M%S"),
        ".RData"
    )
)

stopifnot(!file.exists(checkpoint04))

# 先保存临时文件，成功后再重命名

temp04 <- paste0(checkpoint04, ".tmp")

save(
    list = save_objects04,
    file = temp04,
    envir = .GlobalEnv,
    compress = FALSE
)

stopifnot(
    file.exists(temp04),
    file.info(temp04)$size > 0
)

stopifnot(
    file.rename(temp04, checkpoint04)
)

cat("Checkpoint saved:\n")
cat(checkpoint04, "\n")

cat(
    "Checkpoint size MB:",
    round(
        file.info(checkpoint04)$size / 1024^2,
        2
    ),
    "\n"
)

cat("\n========== KEY RESULTS ==========\n")

cat(
    "Eligible G1 patient pairs:",
    length(eligible_G1_units04),
    "\n"
)

print(cycle_sensitivity04)

gc()

cat("\n========== STEP 04A FINISHED ==========\n")
