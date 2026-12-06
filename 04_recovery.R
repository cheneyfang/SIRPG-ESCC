# Provenance: Previously uploaded console transcript: 04_recovery.R
# Status: Console-recovered fragment / not rerun
# Note: May require objects created in a preceding session. Check against final checkpoint; not standalone.
# Recovered from an R console transcript; NOT a verified standalone script.
# May depend on earlier session objects; verify against the final local script before release.

# ============================================================
# SIRPG | Biology-4753288
# Recovery：RStudio 重启后的分析环境恢复
# 不作图、不修改原始数据、不重新读取全细胞图谱
# ============================================================

options(stringsAsFactors = FALSE, width = 200)

# ============================================================
# 1. 恢复路径及 R 包
# ============================================================

cat("\n========== 1. ENVIRONMENT ==========\n")

ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)

RD <- file.path(ROOT, "分析结果", "RData")

stopifnot(dir.exists(ROOT), dir.exists(RD))

lib_paths <- unique(c(
    .libPaths(),
    file.path(ROOT, "R_library")
))

.libPaths(lib_paths[dir.exists(lib_paths)])

packages <- c(
    "Matrix",
    "SeuratObject",
    "edgeR",
    "limma",
    "statmod",
    "dplyr",
    "tidyr",
    "future"
)

pkg_ok <- vapply(
    packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
)

print(pkg_ok)

stopifnot(all(pkg_ok))

suppressPackageStartupMessages({
    library(Matrix)
    library(SeuratObject)
    library(edgeR)
    library(limma)
    library(dplyr)
    library(tidyr)
    library(statmod)
})

future::plan(future::sequential)

D1 <- "GSE145370"
D2 <- "GSE196756"
disc <- c(D1, D2)

MIN_CELLS <- 20L
FDR_CUTOFF <- 0.05
LFC_CUTOFF <- 0.25

stage_map_corrected <- c(
    S133 = "IIIB",
    S134 = "IIIA",
    S135 = "IIA",
    S149 = "IIA",
    S150 = "IIIB",
    S158 = "IIB",
    S159 = "IIIB"
)

# ============================================================
# 2. 检查现存对象
# ============================================================

cat("\n========== 2. EXISTING OBJECTS ==========\n")

required_objects <- c(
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
    "PB_STATE_COUNTS",
    "state_samples",
    "DE_STATE",
    "DE_STATE145",
    "res_state",
    "res_state145",
    "candidate_B",
    "genes_B"
)

object_status <- vapply(
    required_objects,
    exists,
    logical(1),
    envir = .GlobalEnv,
    inherits = FALSE
)

print(object_status)

# ============================================================
# 3. 定义患者级 pseudobulk 函数
# ============================================================

make_pb_recovery <- function(
        metadata,
        counts,
        idx,
        comparison = c("tissue", "state"),
        min_cells = 20L
) {
    
    comparison <- match.arg(comparison)
    
    mm <- metadata[idx, , drop = FALSE]
    
    lev <- if (comparison == "tissue") {
        c("Adjacent", "Tumor")
    } else {
        c("Teff/Tem", "Tex")
    }
    
    mm$g <- factor(
        mm[[comparison]],
        levels = lev
    )
    
    stopifnot(!anyNA(mm$g))
    
    tab <- table(mm$unit, mm$g)
    
    eligible <- rownames(tab)[
        apply(tab, 1, min) >= min_cells
    ]
    
    cat("\nComparison:", comparison, "\n")
    print(tab)
    
    cat("\nEligible patients:\n")
    print(eligible)
    
    keep <- mm$unit %in% eligible
    
    idx <- idx[keep]
    mm <- mm[keep, , drop = FALSE]
    
    stopifnot(length(eligible) >= 3L)
    
    if (comparison == "tissue") {
        
        mm$pb_id <- paste(
            mm$patient, mm$g, sep = "__"
        )
        
    } else {
        
        mm$pb_id <- paste(
            mm$unit, mm$g, sep = "__"
        )
    }
    
    samples <- unique(
        mm[, c(
            "dataset",
            "patient",
            "unit",
            "g",
            "pb_id"
        )]
    )
    
    samples <- samples[
        order(
            samples$dataset,
            samples$patient,
            samples$g
        ),
        ,
        drop = FALSE
    ]
    
    samples[[comparison]] <- samples$g
    samples$g <- NULL
    
    rownames(samples) <- samples$pb_id
    
    gi <- match(
        mm$pb_id,
        samples$pb_id
    )
    
    stopifnot(!anyNA(gi))
    
    A <- Matrix::sparseMatrix(
        i = seq_len(nrow(mm)),
        j = gi,
        x = 1,
        dims = c(nrow(mm), nrow(samples))
    )
    
    pb <- as.matrix(
        counts[, idx, drop = FALSE] %*% A
    )
    
    colnames(pb) <- samples$pb_id
    
    samples$n_cells <- tabulate(
        gi,
        nbins = nrow(samples)
    )
    
    samples$library_size <- colSums(pb)
    
    stopifnot(
        identical(colnames(pb), rownames(samples)),
        all(samples$n_cells >= min_cells),
        all(samples$library_size > 0),
        all(table(
            samples$unit,
            samples[[comparison]]
        ) == 1L)
    )
    
    list(
        counts = pb,
        samples = samples
    )
}

# ============================================================
# 4. 定义与之前一致的 edgeR 统计方法
# ============================================================

run_edger_recovery <- function(
        counts,
        samples,
        comparison,
        ref,
        alt,
        paired = TRUE,
        analysis_name = ""
) {
    
    stopifnot(
        identical(colnames(counts), rownames(samples))
    )
    
    samples$g <- factor(
        samples[[comparison]],
        levels = c(ref, alt)
    )
    
    samples$pid <- factor(samples$unit)
    
    stopifnot(!anyNA(samples$g))
    
    if (paired) {
        
        stopifnot(
            all(table(samples$pid, samples$g) == 1L)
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
    
    y <- edgeR::DGEList(
        counts = counts,
        samples = samples,
        group = samples$g
    )
    
    keep <- edgeR::filterByExpr(
        y,
        group = samples$g,
        min.count = 10,
        min.total.count = 15
    )
    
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
    
    cat("\nAnalysis:", analysis_name, "\n")
    cat("Tested genes:", nrow(res), "\n")
    
    print(
        res[res$gene == "SIRPG", ],
        row.names = FALSE
    )
    
    list(
        result = res,
        counts = counts,
        samples = samples,
        design = design,
        logCPM = edgeR::cpm(
            y,
            log = TRUE,
            prior.count = 2
        ),
        dge = y,
        fit = fit,
        test = qlf
    )
}

# 恢复 Step 04A 所需函数

run_state_edger <- function(
        counts,
        samples,
        analysis_name
) {
    
    run_edger_recovery(
        counts = counts,
        samples = samples,
        comparison = "state",
        ref = "Teff/Tem",
        alt = "Tex",
        paired = TRUE,
        analysis_name = analysis_name
    )
}

# ============================================================
# 5. 必要时恢复 CD8 对象及之前的差异分析
# ============================================================

if (!all(object_status)) {
    
    cat("\n========== 5. RECOVER CD8 OBJECT ==========\n")
    
    tnk_path <- file.path(
        RD, "T_NK_v2_annotated.rds"
    )
    
    trajectory_path <- file.path(
        RD, "CD8_trajectory.rds"
    )
    
    stopifnot(
        file.exists(tnk_path),
        file.exists(trajectory_path)
    )
    
    cd8_recovery <- local({
        
        x <- readRDS(tnk_path)
        
        m <- x[[]]
        m$cell <- rownames(m)
        
        m$dataset <- as.character(m$dataset)
        m$sample_id <- as.character(m$sample_id)
        m$tnk_subtype <- as.character(m$tnk_subtype)
        
        stopifnot(ncol(x) == 63169L)
        
        idx <- which(
            m$dataset %in% disc &
                m$tnk_subtype %in%
                c("CD8_Tem", "CD8_Tex")
        )
        
        mm <- m[idx, , drop = FALSE]
        
        raw <- LayerData(
            x,
            assay = "RNA",
            layer = "counts"
        )
        
        stopifnot(
            identical(colnames(raw), m$cell)
        )
        
        counts <- raw[, idx, drop = FALSE]
        
        rm(x, raw, m)
        gc()
        
        list(
            counts = counts,
            metadata = mm
        )
    })
    
    C8 <- cd8_recovery$counts
    md8 <- cd8_recovery$metadata
    
    rm(cd8_recovery)
    
    md8$sample_clean <- sub(
        "^GSM[0-9]+_",
        "",
        md8$sample_id
    )
    
    stopifnot(
        all(grepl(
            "^S[0-9]+[AB]$",
            md8$sample_clean[md8$dataset == D1]
        )),
        all(grepl(
            "^[123][TN]$",
            md8$sample_clean[md8$dataset == D2]
        ))
    )
    
    md8$patient <- sub(
        "[ABTN]$",
        "",
        md8$sample_clean
    )
    
    md8$tissue <- ifelse(
        grepl("[AT]$", md8$sample_clean),
        "Tumor",
        "Adjacent"
    )
    
    md8$unit <- paste(
        md8$dataset,
        md8$patient,
        sep = "_"
    )
    
    md8$clinical_stage <- NA_character_
    
    i145 <- md8$dataset == D1
    
    md8$clinical_stage[i145] <- unname(
        stage_map_corrected[md8$patient[i145]]
    )
    
    md8$stage <- ifelse(
        i145 & md8$tissue == "Tumor",
        sub("[AB]$", "", md8$clinical_stage),
        NA_character_
    )
    
    md8$CD8 <- TRUE
    
    # 恢复原有轨迹状态
    
    state_recovery <- local({
        
        x <- readRDS(trajectory_path)
        
        m <- x[[]]
        
        stopifnot("cd8_state" %in% names(m))
        
        out <- setNames(
            as.character(m$cd8_state),
            rownames(m)
        )
        
        rm(x, m)
        gc()
        
        out
    })
    
    md8$state <- unname(
        state_recovery[md8$cell]
    )
    
    rm(state_recovery)
    
    stopifnot(
        nrow(C8) == 34327L,
        ncol(C8) == 18429L,
        identical(colnames(C8), md8$cell),
        !anyNA(md8$state),
        all(md8$state %in%
                c("Teff/Tem", "Tpex", "Tex"))
    )
    
    cat("\nCD8 counts dimension:\n")
    print(dim(C8))
    
    print(table(
        md8$dataset,
        md8$tissue,
        md8$state
    ))
    
    gc()
    
    # ==========================================================
    # 6. 恢复 Step 02A
    # ==========================================================
    
    cat("\n========== 6. RECOVER STEP 02A ==========\n")
    
    PB145 <- make_pb_recovery(
        metadata = md8,
        counts = C8,
        idx = which(md8$dataset == D1),
        comparison = "tissue"
    )
    
    PB196 <- make_pb_recovery(
        metadata = md8,
        counts = C8,
        idx = which(md8$dataset == D2),
        comparison = "tissue"
    )
    
    PB145$dataset <- D1
    PB196$dataset <- D2
    
    DE145 <- run_edger_recovery(
        PB145$counts,
        PB145$samples,
        comparison = "tissue",
        ref = "Adjacent",
        alt = "Tumor",
        analysis_name = D1
    )
    
    DE196 <- run_edger_recovery(
        PB196$counts,
        PB196$samples,
        comparison = "tissue",
        ref = "Adjacent",
        alt = "Tumor",
        analysis_name = D2
    )
    
    res145 <- DE145$result
    res196 <- DE196$result
    
    screen_all <- merge(
        res145,
        res196,
        by = "gene",
        all = TRUE,
        suffixes = c("_145370", "_196756")
    )
    
    screen_all$tested_145370 <-
        !is.na(screen_all$logFC_145370)
    
    screen_all$tested_196756 <-
        !is.na(screen_all$logFC_196756)
    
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
    
    candidate_A <- screen_all[
        screen_all$pass_both %in% TRUE,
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
    
    genes_A <- candidate_A$gene
    
    cat("\nStage A candidates:",
        length(genes_A), "\n")
    
    # ==========================================================
    # 7. 恢复 Step 02B
    # ==========================================================
    
    cat("\n========== 7. RECOVER STEP 02B ==========\n")
    
    PB_state_recovery <- make_pb_recovery(
        metadata = md8,
        counts = C8,
        idx = which(
            md8$tissue == "Tumor" &
                md8$state %in% c("Teff/Tem", "Tex")
        ),
        comparison = "state"
    )
    
    PB_STATE_COUNTS <- PB_state_recovery$counts
    
    state_samples <- PB_state_recovery$samples
    
    stopifnot(
        ncol(PB_STATE_COUNTS) == 18L,
        sum(state_samples$n_cells) == 10360L
    )
    
    DE_STATE <- run_state_edger(
        PB_STATE_COUNTS,
        state_samples,
        "Combined discovery cohorts"
    )
    
    res_state <- DE_STATE$result
    
    i145 <- state_samples$dataset == D1
    
    DE_STATE145 <- run_state_edger(
        PB_STATE_COUNTS[, i145, drop = FALSE],
        state_samples[i145, , drop = FALSE],
        D1
    )
    
    res_state145 <- DE_STATE145$result
    
    up_state <- res_state |>
        filter(FDR < 0.05, logFC > 0)
    
    genes_state <- up_state$gene
    
    state_table <- res_state
    
    names(state_table)[-1] <- paste0(
        names(state_table)[-1],
        "_Tex"
    )
    
    screen_B <- merge(
        candidate_A,
        state_table,
        by = "gene",
        all.x = TRUE
    )
    
    screen_B$tested_Tex <-
        !is.na(screen_B$logFC_Tex)
    
    screen_B$pass_Tex <- with(
        screen_B,
        tested_Tex &
            !is.na(FDR_Tex) &
            FDR_Tex < 0.05 &
            logFC_Tex > 0
    )
    
    candidate_B <- screen_B[
        screen_B$pass_Tex %in% TRUE,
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
    
    genes_B <- candidate_B$gene
    
    cat("\nTex-upregulated genes:",
        length(genes_state), "\n")
    
    cat("Stage B candidates:",
        length(genes_B), "\n")
    
} else {
    
    cat(
        "\nRequired objects already exist.",
        "Recomputation skipped.\n"
    )
}

# ============================================================
# 8. 恢复轻量级临床分期分析
# ============================================================

cat("\n========== 8. RECOVER STAGE ANALYSIS ==========\n")

if (!exists("res_stage_cd8")) {
    
    i_stage <- PB145$samples$tissue == "Tumor"
    
    PB_STAGE_CD8 <- PB145$counts[
        ,
        i_stage,
        drop = FALSE
    ]
    
    stage_samples_cd8 <- PB145$samples[
        i_stage,
        ,
        drop = FALSE
    ]
    
    stage_samples_cd8$unit <- paste(
        D1,
        stage_samples_cd8$patient,
        sep = "_"
    )
    
    stage_samples_cd8$clinical_stage <- unname(
        stage_map_corrected[
            as.character(stage_samples_cd8$patient)
        ]
    )
    
    stage_samples_cd8$stage <- factor(
        sub(
            "[AB]$", "",
            stage_samples_cd8$clinical_stage
        ),
        levels = c("II", "III")
    )
    
    DE_STAGE_CD8_REC <- run_edger_recovery(
        PB_STAGE_CD8,
        stage_samples_cd8,
        comparison = "stage",
        ref = "II",
        alt = "III",
        paired = FALSE,
        analysis_name = "CD8 Stage III vs II"
    )
    
    res_stage_cd8 <- DE_STAGE_CD8_REC$result
}

# ============================================================
# 9. 恢复已确认的18个 T/NK 候选基因名单
# 名单来自此前实际运行记录
# 不伪造原始 tau 矩阵
# ============================================================

cat("\n========== 9. TNK CANDIDATE REFERENCE ==========\n")

tnk18_reference <- c(
    "CTLA4",
    "GZMB",
    "KRT86",
    "TNFSF4",
    "MYO7A",
    "IL2RA",
    "SRGAP3",
    "BATF",
    "TOX2",
    "SLC27A2",
    "RAB27A",
    "HERC5",
    "USP18",
    "TIAM1",
    "DNPH1",
    "EPSTI1",
    "NAB1",
    "PI4K2B"
)

stopifnot(
    length(tnk18_reference) == 18L,
    all(tnk18_reference %in% genes_B)
)

print(tnk18_reference)

# ============================================================
# 10. 与重启前的真实结果交叉核对
# ============================================================

cat("\n========== 10. REPRODUCIBILITY CHECK ==========\n")

sirpg_recovery <- do.call(
    
    rbind,
    
    lapply(
        
        list(
            Tumor_145370 = res145,
            Tumor_196756 = res196,
            Tex_combined = res_state,
            Tex_145370 = res_state145,
            Stage_CD8 = res_stage_cd8
        ),
        
        function(z) {
            z[z$gene == "SIRPG",
              c("gene", "logFC", "PValue", "FDR"),
              drop = FALSE]
        }
    )
)

print(sirpg_recovery)

recovery_checks <- c(
    
    CD8_cells =
        ncol(C8) == 18429L,
    
    genes =
        nrow(C8) == 34327L,
    
    counts_aligned =
        identical(colnames(C8), md8$cell),
    
    state_labels_complete =
        !anyNA(md8$state),
    
    first_candidates =
        length(genes_A) == 207L,
    
    Tex_upregulated =
        sum(
            res_state$FDR < 0.05 &
                res_state$logFC > 0
        ) == 1120L,
    
    strict_candidates =
        length(genes_B) == 134L,
    
    state_patient_pairs =
        length(unique(state_samples$unit)) == 9L,
    
    TNK_reference =
        all(tnk18_reference %in% genes_B),
    
    SIRPG_Tex_logFC =
        abs(
            res_state$logFC[
                res_state$gene == "SIRPG"
            ] - 0.9696434
        ) < 1e-5,
    
    SIRPG_Tex_FDR =
        abs(
            res_state$FDR[
                res_state$gene == "SIRPG"
            ] - 0.001678988
        ) < 1e-5,
    
    stage_no_significant_DEG =
        sum(res_stage_cd8$FDR < 0.05) == 0L
)

print(recovery_checks)

stopifnot(all(recovery_checks))

# ============================================================
# 11. 建立永久检查点
# ============================================================

cat("\n========== 11. SAVE CHECKPOINT ==========\n")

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

checkpoint_objects <- unique(c(
    
    required_objects,
    
    "ROOT",
    "RD",
    "D1",
    "D2",
    "disc",
    "MIN_CELLS",
    "FDR_CUTOFF",
    "LFC_CUTOFF",
    "stage_map_corrected",
    
    "run_edger_recovery",
    "run_state_edger",
    "make_pb_recovery",
    
    "res_stage_cd8",
    "PB_STAGE_CD8",
    "stage_samples_cd8",
    "sirpg_recovery",
    "tnk18_reference",
    "recovery_checks",
    
    # 若重启时已自动恢复这些对象，则一并保存
    "tauMeans",
    "tauMeans196",
    "tau_all",
    "tau_all196",
    "tau_coverage",
    "tau_sample_means",
    "candidate_tau",
    "candidate_tau_TNK",
    "sirpg_tau",
    "sirpg_tau196",
    "sirpg_complete",
    "res_stage_all",
    "res_tissue_all",
    "bridge_candidates",
    "PB_ALL20",
    "PB_BRIDGE",
    "bridge_samples"
))

checkpoint_objects <- checkpoint_objects[
    vapply(
        checkpoint_objects,
        exists,
        logical(1),
        envir = .GlobalEnv,
        inherits = FALSE
    )
]

checkpoint_file <- file.path(
    CHECKPOINT_DIR,
    paste0(
        "SIRPG_recovery_",
        format(Sys.time(), "%Y%m%d_%H%M%S"),
        ".RData"
    )
)

stopifnot(!file.exists(checkpoint_file))

save(
    list = checkpoint_objects,
    file = checkpoint_file,
    envir = .GlobalEnv,
    compress = FALSE
)

stopifnot(
    file.exists(checkpoint_file),
    file.info(checkpoint_file)$size > 0
)

cat("Checkpoint saved:\n")
cat(checkpoint_file, "\n")

cat(
    "Checkpoint size MB:",
    round(
        file.info(checkpoint_file)$size / 1024^2,
        2
    ),
    "\n"
)

cat("\nSaved objects:\n")
print(checkpoint_objects)

gc()

cat("\n========== RECOVERY FINISHED ==========\n")
