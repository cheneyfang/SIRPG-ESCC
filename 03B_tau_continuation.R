# Provenance: Previously uploaded console transcript: 03B_tau_continuation.R
# Status: Console-recovered fragment / not rerun
# Note: May require objects created in a preceding session. Check against final checkpoint; not standalone.
# Recovered from an R console transcript; NOT a verified standalone script.
# May depend on earlier session objects; verify against the final local script before release.
cat("\n========== 1. INPUT CHECK ==========\n")

stopifnot(
    exists("atlas03"),
    exists("ma03"),
    exists("ma_disc03"),
    exists("readiness03"),
    exists("candidate_B"),
    exists("genes_B"),
    exists("sirpg_all_results"),
    all(readiness03),
    length(genes_B) == 134L,
    ncol(atlas03) == 174946L,
    nrow(ma_disc03) == 81605L,
    identical(colnames(atlas03), ma03$cell),
    identical(colnames(C8), md8$cell)
)

ct_levels <- c(
    "B cells",
    "Endothelial cells",
    "Epithelial cells",
    "Fibroblasts",
    "Mast cells",
    "Myeloid cells",
    "Plasma cells",
    "Plasmablasts",
    "T/NK cells"
)

stopifnot(
    setequal(unique(ma_disc03$ct), ct_levels)
)

cat("Atlas already loaded.\n")
cat("Discovery cells:", nrow(ma_disc03), "\n")

gc()

# ============================================================
# 2. 恢复发现队列样本及分期
# ============================================================

cat("\n========== 2. SAMPLE MAPPING ==========\n")

ma_use <- ma_disc03

ma_use$sample_clean <- sub(
    "^GSM[0-9]+_",
    "",
    ma_use$sample_id
)

stopifnot(
    all(grepl(
        "^S[0-9]+[AB]$",
        ma_use$sample_clean[ma_use$dataset == D1]
    )),
    
    all(grepl(
        "^[123][TN]$",
        ma_use$sample_clean[ma_use$dataset == D2]
    ))
)

ma_use$patient <- sub(
    "[ABTN]$",
    "",
    ma_use$sample_clean
)

ma_use$tissue <- ifelse(
    grepl("[AT]$", ma_use$sample_clean),
    "Tumor",
    "Adjacent"
)

ma_use$unit <- paste(
    ma_use$dataset,
    ma_use$patient,
    sep = "_"
)

ma_use$sample_key <- paste(
    ma_use$dataset,
    ma_use$sample_id,
    sep = "__"
)

ma_use$clinical_stage <- NA_character_

i145 <- ma_use$dataset == D1

ma_use$clinical_stage[i145] <- unname(
    stage_map_corrected[ma_use$patient[i145]]
)

ma_use$stage <- ifelse(
    ma_use$dataset == D1 &
        ma_use$tissue == "Tumor",
    
    sub("[AB]$", "", ma_use$clinical_stage),
    
    NA_character_
)

ma_use$atlas_index <- match(
    ma_use$cell,
    ma03$cell
)

stopifnot(
    !anyNA(ma_use$atlas_index),
    !anyNA(ma_use$clinical_stage[i145]),
    !anyDuplicated(ma_use$cell)
)

if ("tissue_type" %in% names(ma_use)) {
    
    cat("Historical tissue agreement:\n")
    
    print(table(
        ma_use$tissue,
        ma_use$tissue_type,
        useNA = "ifany"
    ))
    
    stopifnot(
        isTRUE(all(
            ma_use$tissue ==
                as.character(ma_use$tissue_type)
        ))
    )
}

sample_info_all <- ma_use |>
    group_by(
        dataset,
        patient,
        unit,
        sample_id,
        sample_key,
        tissue,
        clinical_stage,
        stage
    ) |>
    summarise(
        n_cells = n(),
        .groups = "drop"
    ) |>
    as.data.frame()

rownames(sample_info_all) <-
    sample_info_all$sample_key

print(sample_info_all, row.names = FALSE)

stopifnot(
    nrow(sample_info_all) == 20L,
    sum(sample_info_all$dataset == D1) == 14L,
    sum(sample_info_all$dataset == D2) == 6L,
    sum(sample_info_all$n_cells) == 81605L
)

# ============================================================
# 3. 从现有 atlas 提取 counts
# ============================================================

cat("\n========== 3. EXTRACT RAW COUNTS ==========\n")

raw03 <- LayerData(
    atlas03,
    assay = "RNA",
    layer = "counts"
)

stopifnot(
    inherits(raw03, "dgCMatrix"),
    identical(colnames(raw03), ma03$cell),
    !anyDuplicated(rownames(raw03)),
    "SIRPG" %in% rownames(raw03)
)

cat("Counts dimension:\n")
print(dim(raw03))

# ============================================================
# 4. 核查原始 counts 与历史 data 标准化的一致性
# ============================================================

cat("\n========== 4. NORMALIZATION AUDIT ==========\n")

normalization_audit03 <- local({
    
    Y <- LayerData(
        atlas03,
        assay = "RNA",
        layer = "data"
    )
    
    stopifnot(
        inherits(Y, "dgCMatrix"),
        identical(dimnames(Y), dimnames(raw03))
    )
    
    set.seed(4753288)
    
    result <- lapply(disc, function(ds) {
        
        ii <- ma_use$atlas_index[
            ma_use$dataset == ds
        ]
        
        ii <- sample(ii, 100L)
        
        b <- raw03[, ii, drop = FALSE]
        
        lib <- Matrix::colSums(b)
        
        stopifnot(all(lib > 0))
        
        # 根据 counts 独立重建 log-normalized data
        
        expected <- b %*% Matrix::Diagonal(
            x = 10000 / lib
        )
        
        expected@x <- log1p(expected@x)
        
        observed <- Y[, ii, drop = FALSE]
        
        max_difference <- max(
            abs(expected - observed)
        )
        
        linear_observed <- observed
        
        linear_observed@x <- expm1(
            linear_observed@x
        )
        
        observed_sum <- Matrix::colSums(
            linear_observed
        )
        
        data.frame(
            dataset = ds,
            
            tested_cells = length(ii),
            
            median_historical_linear_sum =
                median(observed_sum),
            
            min_historical_linear_sum =
                min(observed_sum),
            
            max_historical_linear_sum =
                max(observed_sum),
            
            max_log_expression_difference =
                max_difference,
            
            matches_logNormalize_10000 =
                max_difference < 1e-6
        )
    })
    
    do.call(rbind, result)
})

print(
    normalization_audit03,
    row.names = FALSE
)

cat(
    "\nTau calculation will use",
    "linear expression reconstructed from raw counts.\n"
)

gc()

# ============================================================
# 5. 构建全细胞 pseudobulk
# ============================================================

cat("\n========== 5. ALL-CELL PSEUDOBULK ==========\n")

groups_pb03 <- split(
    ma_use$atlas_index,
    ma_use$sample_key
)

sample_info_all <- sample_info_all[
    names(groups_pb03),
    ,
    drop = FALSE
]

PB_ALL20 <- matrix(
    0,
    nrow = nrow(raw03),
    ncol = length(groups_pb03),
    
    dimnames = list(
        rownames(raw03),
        names(groups_pb03)
    )
)

for (k in seq_along(groups_pb03)) {
    
    ii <- groups_pb03[[k]]
    
    b <- raw03[, ii, drop = FALSE]
    
    stopifnot(
        all(is.finite(b@x)),
        all(b@x >= 0),
        all(b@x == floor(b@x))
    )
    
    PB_ALL20[, k] <- Matrix::rowSums(b)
    
    cat(
        "Aggregated:",
        k,
        "/",
        length(groups_pb03),
        names(groups_pb03)[k],
        "cells =", length(ii), "\n"
    )
    
    rm(b)
    
    gc(verbose = FALSE)
}

sample_info_all$library_size <- colSums(
    PB_ALL20
)

stopifnot(
    identical(
        colnames(PB_ALL20),
        rownames(sample_info_all)
    ),
    
    ncol(PB_ALL20) == 20L,
    
    all(sample_info_all$library_size > 0)
)

# 原筛选逻辑所需的13个样本

i_bridge <- which(
    (
        sample_info_all$dataset == D1 &
            sample_info_all$tissue == "Tumor"
    ) |
        sample_info_all$dataset == D2
)

PB_BRIDGE <- PB_ALL20[
    ,
    i_bridge,
    drop = FALSE
]

bridge_samples <- sample_info_all[
    i_bridge,
    ,
    drop = FALSE
]

stopifnot(ncol(PB_BRIDGE) == 13L)

print(dim(PB_BRIDGE))

print(
    bridge_samples,
    row.names = FALSE
)

# ============================================================
# 6. tau 分析的样本覆盖率
# ============================================================

cat("\n========== 6. TAU COVERAGE ==========\n")

key_tau03 <- interaction(
    ma_use$sample_key,
    factor(ma_use$ct, levels = ct_levels),
    drop = TRUE
)

groups_tau_all03 <- split(
    ma_use$atlas_index,
    key_tau03
)

groups_tau03 <- groups_tau_all03[
    lengths(groups_tau_all03) >= MIN_CELLS
]

first_tau03 <- vapply(
    groups_tau03,
    function(k) k[1],
    integer(1)
)

first_meta03 <- match(
    first_tau03,
    ma_use$atlas_index
)

stopifnot(!anyNA(first_meta03))

tau_coverage <- data.frame(
    dataset = ma_use$dataset[first_meta03],
    patient = ma_use$patient[first_meta03],
    sample_id = ma_use$sample_id[first_meta03],
    sample_key = ma_use$sample_key[first_meta03],
    tissue = ma_use$tissue[first_meta03],
    celltype = ma_use$ct[first_meta03],
    n_cells = lengths(groups_tau03),
    row.names = names(groups_tau03)
)

cat("All observed sample-celltype combinations:",
    length(groups_tau_all03), "\n")

cat("Eligible combinations:",
    length(groups_tau03), "\n")

cat("Excluded low-cell combinations:",
    length(groups_tau_all03) -
        length(groups_tau03), "\n")

cat("\nEligible sample counts by cell type:\n")

print(table(
    
    factor(
        tau_coverage$dataset,
        levels = disc
    ),
    
    factor(
        tau_coverage$celltype,
        levels = ct_levels
    )
))

cat("\nEligible combinations by tissue:\n")

print(
    tau_coverage |>
        group_by(dataset, tissue, celltype) |>
        summarise(
            samples = n_distinct(sample_key),
            cells = sum(n_cells),
            .groups = "drop"
        ) |>
        as.data.frame(),
    
    row.names = FALSE
)

# ============================================================
# 7. 从 raw counts 计算样本内线性标准化表达
#
# 每个细胞：
# normalized expression = counts / library_size * 10000
#
# 每个样本、每种细胞类型：
# 对所有符合条件的细胞取均值
# ============================================================

cat("\n========== 7. SAMPLE-LEVEL EXPRESSION ==========\n")

tau_sample_means <- matrix(
    
    NA_real_,
    
    nrow = nrow(raw03),
    
    ncol = length(groups_tau03),
    
    dimnames = list(
        rownames(raw03),
        names(groups_tau03)
    )
)

for (k in seq_along(groups_tau03)) {
    
    ii <- groups_tau03[[k]]
    
    b <- raw03[, ii, drop = FALSE]
    
    lib <- Matrix::colSums(b)
    
    stopifnot(
        all(lib > 0),
        ncol(b) >= MIN_CELLS
    )
    
    # 稀疏矩阵与权重向量相乘
    # 避免构建完整 dense 表达矩阵
    
    tau_sample_means[, k] <- as.numeric(
        b %*% (10000 / lib)
    ) / ncol(b)
    
    rm(b, lib)
    
    if (
        k %% 10L == 0L ||
        k == length(groups_tau03)
    ) {
        
        cat(
            "Processed:",
            k,
            "/",
            length(groups_tau03),
            "\n"
        )
        
        gc(verbose = FALSE)
    }
}

stopifnot(
    identical(
        colnames(tau_sample_means),
        rownames(tau_coverage)
    ),
    
    all(is.finite(tau_sample_means)),
    
    all(tau_sample_means >= 0),
    
    max(abs(
        colSums(tau_sample_means) - 10000
    )) < 1e-4
)

# ============================================================
# 8. 样本等权重计算9种细胞类型的平均表达
# ============================================================

cat("\n========== 8. CELLTYPE MEANS ==========\n")

make_tau_means <- function(
        datasets,
        expression_matrix,
        coverage,
        celltypes
) {
    
    out <- matrix(
        NA_real_,
        
        nrow = nrow(expression_matrix),
        
        ncol = length(celltypes),
        
        dimnames = list(
            rownames(expression_matrix),
            celltypes
        )
    )
    
    coverage_n <- setNames(
        integer(length(celltypes)),
        celltypes
    )
    
    for (ct in celltypes) {
        
        j <- which(
            coverage$dataset %in% datasets &
                coverage$celltype == ct
        )
        
        coverage_n[ct] <- length(j)
        
        if (length(j) > 0L) {
            
            out[, ct] <- rowMeans(
                expression_matrix[, j, drop = FALSE]
            )
        }
    }
    
    list(
        means = out,
        sample_n = coverage_n
    )
}

TAU_MEANS_MAIN <- make_tau_means(
    datasets = disc,
    expression_matrix = tau_sample_means,
    coverage = tau_coverage,
    celltypes = ct_levels
)

TAU_MEANS_196 <- make_tau_means(
    datasets = D2,
    expression_matrix = tau_sample_means,
    coverage = tau_coverage,
    celltypes = ct_levels
)

tauMeans <- TAU_MEANS_MAIN$means

tauMeans196 <- TAU_MEANS_196$means

cat("Combined cohort sample coverage:\n")
print(TAU_MEANS_MAIN$sample_n)

cat("\nGSE196756 sample coverage:\n")
print(TAU_MEANS_196$sample_n)

stopifnot(
    all(TAU_MEANS_MAIN$sample_n > 0),
    
    all(TAU_MEANS_196$sample_n > 0),
    
    ncol(tauMeans) == 9L,
    
    ncol(tauMeans196) == 9L,
    
    all(is.finite(tauMeans)),
    
    all(is.finite(tauMeans196))
)

sirpg_celltype_means <- data.frame(
    celltype = ct_levels,
    
    combined_mean =
        as.numeric(tauMeans["SIRPG", ]),
    
    GSE196756_mean =
        as.numeric(tauMeans196["SIRPG", ]),
    
    combined_samples =
        as.numeric(TAU_MEANS_MAIN$sample_n),
    
    GSE196756_samples =
        as.numeric(TAU_MEANS_196$sample_n)
)

sirpg_celltype_means <-
    sirpg_celltype_means |>
    arrange(desc(combined_mean))

cat("\nSIRPG celltype expression:\n")

print(
    sirpg_celltype_means,
    row.names = FALSE
)

# ============================================================
# 9. 释放大型 atlas
# 后续仅保留已经提取的小型表达矩阵
# ============================================================

cat("\n========== 9. RELEASE LARGE OBJECT ==========\n")

rm(
    raw03,
    atlas03,
    groups_pb03,
    groups_tau03,
    groups_tau_all03,
    key_tau03
)

gc()

cat("Large atlas released.\n")

# ============================================================
# 10. 定义全细胞 edgeR 分析函数
# ============================================================

run_bridge_edger <- function(
        counts,
        samples,
        variable,
        ref,
        alt,
        paired,
        label
) {
    
    stopifnot(
        identical(
            colnames(counts),
            rownames(samples)
        )
    )
    
    samples$g <- factor(
        samples[[variable]],
        levels = c(ref, alt)
    )
    
    samples$pid <- factor(
        samples$unit
    )
    
    stopifnot(
        !anyNA(samples$g),
        all(table(samples$g) >= 2L)
    )
    
    if (paired) {
        
        stopifnot(
            all(table(
                samples$pid,
                samples$g
            ) == 1L)
        )
        
        design <- model.matrix(
            ~ pid + g,
            data = samples
        )
        
    } else {
        
        design <- model.matrix(
            ~ g,
            data = samples
        )
    }
    
    stopifnot(
        qr(design)$rank == ncol(design),
        
        nrow(design) > ncol(design)
    )
    
    cat("\n------------------------------------\n")
    
    cat("Analysis:", label, "\n")
    
    print(table(samples$g))
    print(design)
    
    y <- edgeR::DGEList(
        counts = counts,
        group = samples$g
    )
    
    keep <- edgeR::filterByExpr(
        y,
        group = samples$g,
        min.count = 10,
        min.total.count = 15
    )
    
    stopifnot(sum(keep) > 0)
    
    y <- y[
        keep,
        ,
        keep.lib.sizes = FALSE
    ]
    
    y <- edgeR::calcNormFactors(
        y,
        method = "TMM"
    )
    
    y <- edgeR::estimateDisp(
        y,
        design,
        robust = TRUE
    )
    
    fit <- edgeR::glmQLFit(
        y,
        design,
        robust = TRUE
    )
    
    qlf <- edgeR::glmQLFTest(
        fit,
        coef = ncol(design)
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
    
    cat("\nDEG summary:\n")
    
    print(c(
        
        tested_genes = nrow(res),
        
        significant = sum(res$FDR < 0.05),
        
        upregulated = sum(
            res$FDR < 0.05 &
                res$logFC >= 0.25
        ),
        
        downregulated = sum(
            res$FDR < 0.05 &
                res$logFC <= -0.25
        )
    ))
    
    cat("\nSIRPG:\n")
    
    print(
        res[res$gene == "SIRPG", ],
        row.names = FALSE
    )
    
    list(
        result = res,
        samples = samples,
        design = design,
        
        logCPM = edgeR::cpm(
            y,
            log = TRUE,
            prior.count = 2
        )
    )
}

# ============================================================
# 11. GSE145370 全细胞 III vs II
# ============================================================

cat("\n========== 11. ALL-CELL STAGE DEG ==========\n")

i_stage_all <- bridge_samples$dataset == D1

stopifnot(
    sum(i_stage_all) == 7L,
    
    sum(
        bridge_samples$stage == "II",
        na.rm = TRUE
    ) == 3L,
    
    sum(
        bridge_samples$stage == "III",
        na.rm = TRUE
    ) == 4L
)

DE_STAGE_ALL <- run_bridge_edger(
    
    counts = PB_BRIDGE[
        ,
        i_stage_all,
        drop = FALSE
    ],
    
    samples = bridge_samples[
        i_stage_all,
        ,
        drop = FALSE
    ],
    
    variable = "stage",
    ref = "II",
    alt = "III",
    paired = FALSE,
    
    label = "GSE145370 all-cell Stage III vs II"
)

res_stage_all <- DE_STAGE_ALL$result

# ============================================================
# 12. GSE196756 全细胞 Tumor vs Adjacent
# ============================================================

cat("\n========== 12. ALL-CELL TISSUE DEG ==========\n")

i_tissue_all <- bridge_samples$dataset == D2

stopifnot(sum(i_tissue_all) == 6L)

DE_TISSUE_ALL <- run_bridge_edger(
    
    counts = PB_BRIDGE[
        ,
        i_tissue_all,
        drop = FALSE
    ],
    
    samples = bridge_samples[
        i_tissue_all,
        ,
        drop = FALSE
    ],
    
    variable = "tissue",
    ref = "Adjacent",
    alt = "Tumor",
    paired = TRUE,
    
    label = "GSE196756 all-cell Tumor vs Adjacent"
)

res_tissue_all <- DE_TISSUE_ALL$result

# ============================================================
# 13. 复核原 Figure 4 候选基因交集
# ============================================================

cat("\n========== 13. HISTORICAL SCREENING AUDIT ==========\n")

bridge_result <- merge(
    res_stage_all,
    res_tissue_all,
    by = "gene",
    all = TRUE,
    suffixes = c("_stage", "_tissue")
)

bridge_result$pass_stage <- with(
    bridge_result,
    
    !is.na(FDR_stage) &
        FDR_stage < FDR_CUTOFF &
        abs(logFC_stage) >= LFC_CUTOFF
)

bridge_result$pass_tissue <- with(
    bridge_result,
    
    !is.na(FDR_tissue) &
        FDR_tissue < FDR_CUTOFF &
        abs(logFC_tissue) >= LFC_CUTOFF
)

bridge_result$concordant <- with(
    bridge_result,
    
    pass_stage &
        pass_tissue &
        logFC_stage * logFC_tissue > 0
)

bridge_candidates <- bridge_result[
    bridge_result$concordant %in% TRUE,
    ,
    drop = FALSE
]

cat("Corrected historical screening summary:\n")

print(c(
    
    stage_DEG =
        sum(bridge_result$pass_stage),
    
    tissue_DEG =
        sum(bridge_result$pass_tissue),
    
    intersection =
        sum(
            bridge_result$pass_stage &
                bridge_result$pass_tissue
        ),
    
    concordant_genes =
        nrow(bridge_candidates),
    
    concordant_up =
        sum(bridge_candidates$logFC_stage > 0),
    
    concordant_down =
        sum(bridge_candidates$logFC_stage < 0)
))

cat("\nCorrected historical candidate genes:\n")

print(bridge_candidates$gene)

cat("\nSIRPG historical screening result:\n")

print(
    bridge_result[
        bridge_result$gene == "SIRPG",
        ,
        drop = FALSE
    ],
    
    row.names = FALSE
)

# ============================================================
# 14. 定义 tau 计算函数
# ============================================================

cat("\n========== 14. TAU CALCULATION ==========\n")

calculate_tau03 <- function(M) {
    
    stopifnot(
        ncol(M) == 9L,
        all(is.finite(M)),
        all(M >= 0)
    )
    
    K <- ncol(M)
    
    mx <- apply(M, 1, max)
    
    valid <- mx > 0
    
    tau <- rep(NA_real_, nrow(M))
    
    tau[valid] <- rowSums(
        
        1 - sweep(
            
            M[valid, , drop = FALSE],
            
            1,
            
            mx[valid],
            
            "/"
        )
        
    ) / (K - 1)
    
    peak <- colnames(M)[
        max.col(M, ties.method = "first")
    ]
    
    peak[!valid] <- NA_character_
    
    ties <- rowSums(M == mx)
    
    out <- data.frame(
        gene = rownames(M),
        tau = tau,
        peak = peak,
        ties = ties,
        max_expression = mx
    )
    
    out$TNK_unique <- with(
        out,
        
        !is.na(peak) &
            peak == "T/NK cells" &
            ties == 1L
    )
    
    out$rank_global <- rank(
        -out$tau,
        ties.method = "min",
        na.last = "keep"
    )
    
    out$rank_global_TNK <- rank(
        
        -ifelse(
            out$TNK_unique,
            out$tau,
            NA_real_
        ),
        
        ties.method = "min",
        na.last = "keep"
    )
    
    stopifnot(
        all(tau[valid] >= -1e-10),
        
        all(tau[valid] <= 1 + 1e-10)
    )
    
    out
}

tau_all <- calculate_tau03(tauMeans)

tau_all196 <- calculate_tau03(tauMeans196)

cat("Combined tau summary:\n")

print(c(
    genes = nrow(tau_all),
    
    calculable =
        sum(is.finite(tau_all$tau)),
    
    TNK_unique =
        sum(tau_all$TNK_unique)
))

cat("\nGSE196756 tau summary:\n")

print(c(
    genes = nrow(tau_all196),
    
    calculable =
        sum(is.finite(tau_all196$tau)),
    
    TNK_unique =
        sum(tau_all196$TNK_unique)
))

# ============================================================
# 15. 134个严格候选基因的 tau 排名
# ============================================================

cat("\n========== 15. STRICT CANDIDATE RANKING ==========\n")

candidate_tau <- merge(
    
    candidate_B,
    
    tau_all,
    
    by = "gene",
    
    all.x = TRUE
)

stopifnot(
    nrow(candidate_tau) == 134L,
    setequal(candidate_tau$gene, genes_B)
)

tau_sensitivity <- tau_all196[, c(
    "gene",
    "tau",
    "peak",
    "TNK_unique"
)]

names(tau_sensitivity)[-1] <- c(
    "tau_196",
    "peak_196",
    "TNK_unique_196"
)

candidate_tau <- merge(
    
    candidate_tau,
    
    tau_sensitivity,
    
    by = "gene",
    
    all.x = TRUE
)

candidate_tau$rank_candidate <- rank(
    
    -candidate_tau$tau,
    
    ties.method = "min",
    
    na.last = "keep"
)

candidate_tau$rank_candidate_TNK <- rank(
    
    -ifelse(
        
        candidate_tau$TNK_unique %in% TRUE,
        
        candidate_tau$tau,
        
        NA_real_
    ),
    
    ties.method = "min",
    
    na.last = "keep"
)

candidate_tau <- candidate_tau[
    order(
        candidate_tau$rank_candidate,
        candidate_tau$gene
    ),
    ,
    drop = FALSE
]

candidate_tau_TNK <- candidate_tau[
    candidate_tau$TNK_unique %in% TRUE,
    ,
    drop = FALSE
]

candidate_tau_TNK <- candidate_tau_TNK[
    order(
        candidate_tau_TNK$rank_candidate_TNK,
        candidate_tau_TNK$gene
    ),
    ,
    drop = FALSE
]

cat("Strict candidate summary:\n")

print(c(
    
    strict_candidates =
        nrow(candidate_tau),
    
    calculable_tau =
        sum(is.finite(candidate_tau$tau)),
    
    TNK_unique_peak =
        nrow(candidate_tau_TNK),
    
    TNK_unique_in_both_analyses =
        sum(
            candidate_tau$TNK_unique %in% TRUE &
                candidate_tau$TNK_unique_196 %in% TRUE
        )
))

cat("\nTop 30 strict candidates by tau:\n")

print(
    
    head(
        
        candidate_tau[, c(
            "gene",
            "tau",
            "peak",
            "tau_196",
            "peak_196",
            "rank_candidate",
            "logFC_145370",
            "FDR_145370",
            "logFC_Tex",
            "FDR_Tex"
        )],
        
        30
    ),
    
    row.names = FALSE
)

cat("\nAll T/NK unique-peak strict candidates:\n")

print(
    
    candidate_tau_TNK[, c(
        "gene",
        "tau",
        "tau_196",
        "peak_196",
        "rank_candidate_TNK",
        "logFC_145370",
        "FDR_145370",
        "logFC_196756",
        "logFC_Tex",
        "FDR_Tex"
    )],
    
    row.names = FALSE
)

# ============================================================
# 16. SIRPG 单独进行 tau 复核
# ============================================================

cat("\n========== 16. SIRPG TAU RESULT ==========\n")

sirpg_tau <- tau_all[
    tau_all$gene == "SIRPG",
    ,
    drop = FALSE
]

sirpg_tau196 <- tau_all196[
    tau_all196$gene == "SIRPG",
    ,
    drop = FALSE
]

stopifnot(
    nrow(sirpg_tau) == 1L,
    nrow(sirpg_tau196) == 1L
)

sirpg_tau_summary <- rbind(
    
    data.frame(
        analysis = "Combined discovery cohorts",
        sirpg_tau
    ),
    
    data.frame(
        analysis = "GSE196756 sensitivity",
        sirpg_tau196
    )
)

print(
    sirpg_tau_summary,
    row.names = FALSE
)

cat("\nHistorical tau: 0.990535\n")

cat("SIRPG expression across cell types:\n")

print(
    sirpg_celltype_means,
    row.names = FALSE
)

# T/NK 与其他最高表达细胞类型的比值

sirpg_specificity_ratio <- function(M) {
    
    tnk <- M["SIRPG", "T/NK cells"]
    
    others <- M[
        "SIRPG",
        colnames(M) != "T/NK cells"
    ]
    
    data.frame(
        
        TNK_expression = tnk,
        
        highest_other_celltype =
            names(which.max(others)),
        
        highest_other_expression =
            max(others),
        
        TNK_to_highest_other_ratio =
            if (max(others) > 0) {
                
                tnk / max(others)
                
            } else {
                
                Inf
                
            }
    )
}

cat("\nCombined cohort specificity ratio:\n")

print(
    sirpg_specificity_ratio(tauMeans)
)

cat("\nGSE196756 specificity ratio:\n")

print(
    sirpg_specificity_ratio(tauMeans196)
)

# ============================================================
# 17. SIRPG 与134个严格候选基因描述性比较
# 不改变候选基因资格
# ============================================================

cat("\n========== 17. DESCRIPTIVE COMPARISON ==========\n")

tau_comparison <- rbind(
    
    data.frame(
        
        gene = candidate_tau$gene,
        
        tau = candidate_tau$tau,
        
        peak = candidate_tau$peak,
        
        tau_196 = candidate_tau$tau_196,
        
        strict_candidate = TRUE
    ),
    
    data.frame(
        
        gene = "SIRPG",
        
        tau = sirpg_tau$tau,
        
        peak = sirpg_tau$peak,
        
        tau_196 = sirpg_tau196$tau,
        
        strict_candidate = FALSE
    )
)

tau_comparison <- tau_comparison[
    order(
        -tau_comparison$tau,
        tau_comparison$gene
    ),
    ,
    drop = FALSE
]

print(
    head(tau_comparison, 30),
    row.names = FALSE
)

cat("\nStrict candidates with higher tau than SIRPG:\n")

print(
    sum(
        candidate_tau$tau > sirpg_tau$tau,
        na.rm = TRUE
    )
)

cat("\nT/NK strict candidates with higher tau than SIRPG:\n")

print(
    sum(
        candidate_tau_TNK$tau > sirpg_tau$tau,
        na.rm = TRUE
    )
)

# ============================================================
# 18. 汇总 SIRPG 所有差异分析结果
# ============================================================

cat("\n========== 18. COMPLETE SIRPG SUMMARY ==========\n")

get_sirpg_row03 <- function(x, label) {
    
    z <- x[
        x$gene == "SIRPG",
        c("gene", "logFC", "PValue", "FDR"),
        drop = FALSE
    ]
    
    if (nrow(z) == 0L) {
        
        z <- data.frame(
            gene = "SIRPG",
            logFC = NA_real_,
            PValue = NA_real_,
            FDR = NA_real_
        )
    }
    
    data.frame(
        
        analysis = label,
        
        z,
        
        fold_change = 2^z$logFC,
        
        significant = z$FDR < 0.05,
        
        row.names = NULL
    )
}

sirpg_complete <- rbind(
    
    sirpg_all_results,
    
    get_sirpg_row03(
        res_stage_all,
        "GSE145370 all-cell Stage III vs II"
    ),
    
    get_sirpg_row03(
        res_tissue_all,
        "GSE196756 all-cell Tumor vs Adjacent"
    )
)

print(
    sirpg_complete,
    row.names = FALSE
)

print(
    sirpg_tau_summary,
    row.names = FALSE
)

# ============================================================
# 19. 最终检查
# ============================================================

cat("\n========== 19. FINAL CHECK ==========\n")

final_check_tau <- c(
    
    all_20_samples =
        ncol(PB_ALL20) == 20L,
    
    all_81605_cells =
        sum(sample_info_all$n_cells) == 81605L,
    
    bridge_13_samples =
        ncol(PB_BRIDGE) == 13L,
    
    discovery_cohorts_only =
        all(tau_coverage$dataset %in% disc),
    
    minimum_20_cells =
        all(tau_coverage$n_cells >= MIN_CELLS),
    
    nine_celltypes_main =
        ncol(tauMeans) == 9L,
    
    nine_celltypes_sensitivity =
        ncol(tauMeans196) == 9L,
    
    SIRPG_tau_available =
        is.finite(sirpg_tau$tau),
    
    SIRPG_tau196_available =
        is.finite(sirpg_tau196$tau),
    
    strict_candidates_unchanged =
        setequal(candidate_tau$gene, genes_B) &
        nrow(candidate_tau) == 134L,
    
    SIRPG_not_forced_into_candidates =
        !"SIRPG" %in% candidate_tau$gene,
    
    CD8_counts_preserved =
        identical(colnames(C8), md8$cell)
)

print(final_check_tau)

stopifnot(all(final_check_tau))

cat("\n========== KEY RESULTS ==========\n")

cat(
    "Corrected historical candidates:",
    nrow(bridge_candidates),
    "\n"
)

cat(
    "Strict candidates:",
    nrow(candidate_tau),
    "\n"
)

cat(
    "T/NK unique-peak strict candidates:",
    nrow(candidate_tau_TNK),
    "\n"
)

cat(
    "SIRPG combined tau:",
    sirpg_tau$tau,
    "\n"
)

cat(
    "SIRPG GSE196756 tau:",
    sirpg_tau196$tau,
    "\n"
)

cat(
    "SIRPG combined peak:",
    sirpg_tau$peak,
    "\n"
)

cat(
    "SIRPG GSE196756 peak:",
    sirpg_tau196$peak,
    "\n"
)

gc()

cat("\n========== STEP 03B COMPLETED ==========\n")
