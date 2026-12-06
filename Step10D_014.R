# Provenance: RStudio history: Step10D_014.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Bulk scoring and immune-signature recovery; use final Fix3 checkpoint. Earlier signature attempts are not final.
# SIRPG | Step 10D-Fix3
# Complete Figure 7 immune signature analysis
# 使用本地24种免疫细胞签名
# 不下载、不安装、不重跑已完成分析
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT <- file.path(
REV, "Source_Data",
paste0("Step10D_Fix3_", STAMP)
)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# ============================================================
# 1. 恢复已完成的分析
# ============================================================
B10 <- readRDS(file.path(
CP, "SIRPG_Step10B_20261206_131636.rds"
))
D10 <- readRDS(file.path(
CP, "SIRPG_Step10D_20261206_133100.rds"
))
REF10 <- readRDS(file.path(
CP, "SIRPG_Step10D_Fix2_20261206_134243.rds"
))
stopifnot(
all(B10$checks),
all(D10$checks)
)
X <- as.matrix(B10$TCGA_expression)
stopifnot(
nrow(X) == 36127L,
ncol(X) == 94L,
identical(colnames(X), colnames(D10$scores)),
identical(colnames(X), D10$TCGA_patients$sample)
)
SIRPG <- as.numeric(X["SIRPG", ])
rv <- apply(X, 1, var)
Xscore <- X[
rownames(X) != "SIRPG" &
is.finite(rv) & rv > 0,
,
drop = FALSE
]
stopifnot(nrow(Xscore) == 34935L)
# ============================================================
# 2. 正确读取横向基因集表格
# 第一行：标题
# 第2-25行：24种细胞签名
# 第一列：细胞名称
# 第2-78列：基因
# ============================================================
M <- as.matrix(REF10$workbook[["Sheet1"]])
stopifnot(
nrow(M) == 25L,
ncol(M) == 78L,
grepl(
"Supplementary Table 7",
M[1, 1],
fixed = TRUE
)
)
M <- M[-1, , drop = FALSE]
raw_labels <- trimws(M[, 1])
labels <- gsub(
".", " ", raw_labels,
fixed = TRUE
)
labels <- trimws(labels)
stopifnot(
length(labels) == 24L,
!anyNA(labels),
!anyDuplicated(labels)
)
RAW_SETS <- setNames(
lapply(seq_len(nrow(M)), function(i) {
g <- trimws(as.character(M[i, -1]))
g <- g[!is.na(g) & nzchar(g)]
g
}),
labels
)
raw_memberships <- sum(lengths(RAW_SETS))
stopifnot(raw_memberships == 643L)
# 核对Activated CD8签名
# 对照TCIA官方定义及本地Excel内容
CD8_REFERENCE <- c(
"ADRM1", "AHSA1", "C1GALT1C1",
"CCT6B", "CD37", "CD3D", "CD3E",
"CD3G", "CD69", "CD8A", "CETN3",
"CSE1L", "GEMIN6", "GNLY", "GPT2",
"GZMA", "GZMH", "GZMK", "IL2RB",
"LCK", "MPZL1", "NKG7", "PIK3IP1",
"PTRH2", "TIMM13", "ZAP70"
)
stopifnot(
"Activated CD8 T cell" %in% names(RAW_SETS),
"Regulatory T cell" %in% names(RAW_SETS),
setequal(
RAW_SETS[["Activated CD8 T cell"]],
CD8_REFERENCE
)
)
# 保留原始细胞名称，不将M1/M2合并，
# 不添加表格中不存在的细胞签名
RAW_SETS <- lapply(RAW_SETS, unique)
cat("\nRecovered signature sizes:\n")
print(lengths(RAW_SETS))
# ============================================================
# 3. 排除SIRPG及检查基因覆盖率
# ============================================================
CLEAN_SETS <- lapply(
RAW_SETS,
setdiff,
y = "SIRPG"
)
MATCHED_SETS <- lapply(
CLEAN_SETS,
intersect,
y = rownames(Xscore)
)
coverage <- data.frame(
signature = names(RAW_SETS),
original_genes = lengths(RAW_SETS),
SIRPG_removed = vapply(
RAW_SETS,
function(g) as.integer("SIRPG" %in% g),
integer(1)
),
matched_genes = lengths(MATCHED_SETS),
coverage_percent =
100 * lengths(MATCHED_SETS) /
lengths(CLEAN_SETS),
row.names = NULL
)
coverage$eligible <-
coverage$matched_genes >= 5L &
coverage$coverage_percent >= 70
SETS <- MATCHED_SETS[
coverage$signature[coverage$eligible]
]
stopifnot(
all(c(
"Activated CD8 T cell",
"Regulatory T cell"
) %in% names(SETS))
)
print(coverage, row.names = FALSE)
# 保存未匹配的基因
# 不自动修改历史基因名称
unmatched_genes <- do.call(
rbind,
lapply(names(CLEAN_SETS), function(nm) {
g <- setdiff(
CLEAN_SETS[[nm]],
rownames(Xscore)
)
data.frame(
signature = rep(nm, length(g)),
gene = g
)
})
)
# ============================================================
# 4. 与Step10D一致的秩积分评分
# alpha = 0.25
# average ties
# unnormalized
# ============================================================
R <- apply(
Xscore,
2,
rank,
ties.method = "average"
)
dimnames(R) <- dimnames(Xscore)
rank_total <- colSums(R)
score_one <- function(genes) {
genes <- unique(genes)
stopifnot(
length(genes) > 0L,
length(genes) < nrow(R),
all(genes %in% rownames(R))
)
r <- R[genes, , drop = FALSE]
w <- r^0.25
colSums(r * w) / colSums(w) -
(rank_total - colSums(r)) /
(nrow(R) - nrow(r))
}
# 首先验证评分实现与上一轮完全一致
EXH <- D10$signature_members$gene[
D10$signature_members$signature == "Exhaustion" &
D10$signature_members$used
]
stopifnot(
length(EXH) == 8L,
!"SIRPG" %in% EXH
)
EXH_recomputed <- score_one(EXH)
score_difference <- max(abs(
EXH_recomputed -
D10$scores["Exhaustion", ]
))
stopifnot(score_difference < 1e-8)
# 计算新免疫细胞评分
immune_scores <- t(vapply(
SETS,
score_one,
numeric(ncol(Xscore))
))
colnames(immune_scores) <- colnames(Xscore)
scores <- rbind(
D10$scores,
immune_scores
)
stopifnot(
!anyDuplicated(rownames(scores)),
all(is.finite(scores)),
identical(colnames(scores), colnames(X))
)
# ============================================================
# 5. Figure 7B
# 所有合格免疫签名 + 耗竭评分
# 不根据显著性筛选展示对象
# ============================================================
cor_one <- function(y) {
fit <- suppressWarnings(
cor.test(
SIRPG,
as.numeric(y),
method = "spearman",
exact = FALSE
)
)
data.frame(
n = length(y),
rho = unname(fit$estimate),
PValue = fit$p.value
)
}
main7B <- c(
names(SETS),
"Exhaustion"
)
statB <- do.call(
rbind,
lapply(main7B, function(nm) {
cbind(
celltype = nm,
cor_one(scores[nm, ])
)
})
)
statB$FDR <- p.adjust(
statB$PValue,
method = "BH"
)
statB <- statB[
order(-statB$rho),
]
rownames(statB) <- NULL
# ============================================================
# 6. Figure 7C
# Activated CD8签名校正
# ============================================================
partial_rank <- function(y, control, label) {
d <- data.frame(
x = rank(SIRPG),
y = rank(as.numeric(y)),
z = rank(as.numeric(control))
)
fx <- lm(x ~ z, data = d)
fy <- lm(y ~ z, data = d)
rx <- residuals(fx)
ry <- residuals(fy)
r <- cor(rx, ry)
df <- nrow(d) - fx$rank - 1L
p <- 2 * pt(
abs(r) * sqrt(df / (1 - r^2)),
df = df,
lower.tail = FALSE
)
list(
result = data.frame(
n = nrow(d),
controls = label,
rho = r,
df = df,
PValue = p
),
residuals = data.frame(
sample = colnames(X),
SIRPG_residual = rx,
Exhaustion_residual = ry
)
)
}
active_genes <- SETS[["Activated CD8 T cell"]]
overlap <- intersect(
active_genes, EXH
)
active_nonoverlap <- setdiff(
active_genes, EXH
)
partial_models <- D10$Figure7C$partial_models
partial_models$Activated_CD8 <- partial_rank(
scores["Exhaustion", ],
scores["Activated CD8 T cell", ],
"Activated_CD8"
)
# 只有存在重叠基因时才增加敏感性模型
# 避免将完全相同的分析重复纳入多重检验
if (length(overlap) > 0L) {
stopifnot(length(active_nonoverlap) >= 5L)
active_clean_score <- score_one(
active_nonoverlap
)
partial_models$Activated_CD8_no_overlap <-
partial_rank(
scores["Exhaustion", ],
active_clean_score,
"Activated_CD8_no_overlap"
)
} else {
active_clean_score <-
scores["Activated CD8 T cell", ]
}
partial_stats <- do.call(
rbind,
lapply(names(partial_models), function(nm) {
cbind(
model = nm,
partial_models[[nm]]$result
)
})
)
rownames(partial_stats) <- NULL
partial_stats$FDR <- p.adjust(
partial_stats$PValue,
method = "BH"
)
# ============================================================
# 7. Figure 7E
# 保留原稿的三种评分比较
# 继承原来固定的中位数分组
# ============================================================
GROUP <- D10$TCGA_patients$group
stopifnot(
sum(GROUP == "Low") == 47L,
sum(GROUP == "High") == 47L
)
statE <- do.call(
rbind,
lapply(
c(
"Activated CD8 T cell",
"Exhaustion",
"Regulatory T cell"
),
function(nm) {
lo <- scores[nm, GROUP == "Low"]
hi <- scores[nm, GROUP == "High"]
w <- wilcox.test(
hi, lo,
exact = FALSE,
correct = TRUE
)
data.frame(
signature = nm,
low_n = length(lo),
high_n = length(hi),
low_mean = mean(lo),
high_mean = mean(hi),
low_median = median(lo),
high_median = median(hi),
median_difference = median(hi) - median(lo),
PValue = w$p.value
)
}
)
)
statE$FDR <- p.adjust(
statE$PValue,
method = "BH"
)
# ============================================================
# 8. 原始基因集及重叠审计
# ============================================================
members <- do.call(
rbind,
lapply(names(RAW_SETS), function(nm) {
g <- RAW_SETS[[nm]]
data.frame(
signature = nm,
gene = g,
source = "Aging 2023 DOI:10.18632/aging.204802 Table S7",
removed_SIRPG = g == "SIRPG",
in_expression_background =
g %in% rownames(Xscore),
used = g %in% SETS[[nm]]
)
})
)
overlaps <- do.call(
rbind,
lapply(names(SETS), function(nm) {
g <- intersect(SETS[[nm]], EXH)
data.frame(
signature = nm,
signature_size = length(SETS[[nm]]),
exhaustion_overlap = length(g),
overlapping_genes = paste(g, collapse = ";"),
contains_SIRPG = "SIRPG" %in% SETS[[nm]]
)
})
)
# ============================================================
# 9. 更新最终统计检查点
# 不修改原始Step10D文件
# ============================================================
RESULT10DF3 <- D10
RESULT10DF3$scores <- scores
for (nm in rownames(immune_scores)) {
RESULT10DF3$TCGA_patients[[nm]] <-
as.numeric(immune_scores[nm, ])
}
RESULT10DF3$TCGA_patients$Activated_CD8_no_overlap <-
as.numeric(active_clean_score)
RESULT10DF3$immune_reference <- list(
reference = "Aging 2023 Supplementary Table 7",
DOI = "10.18632/aging.204802",
original_reference_DOI =
"10.1016/j.celrep.2016.12.019",
workbook = REF10$source,
md5 = REF10$md5,
raw_memberships = raw_memberships,
raw_signatures = 24L,
eligible_signatures = length(SETS),
activated_CD8_verified = TRUE,
exact_original_28_signature_set = FALSE,
gene_sets = RAW_SETS
)
RESULT10DF3$immune_reference_error <- NULL
RESULT10DF3$immune_ready <- TRUE
RESULT10DF3$signature_coverage <- rbind(
D10$signature_coverage,
coverage
)
RESULT10DF3$signature_members <- rbind(
D10$signature_members,
members
)
RESULT10DF3$signature_overlap <- rbind(
D10$signature_overlap,
overlaps
)
RESULT10DF3$Figure7B$statistics <-
statB[statB$celltype != "Exhaustion", ]
RESULT10DF3$Figure7B$main_statistics <- statB
RESULT10DF3$Figure7C$partial_models <-
partial_models
RESULT10DF3$Figure7C$partial_statistics <-
partial_stats
RESULT10DF3$Figure7C$activated_CD8_overlap <-
overlap
RESULT10DF3$Figure7C$activated_CD8_nonoverlap_genes <-
active_nonoverlap
RESULT10DF3$Figure7E$statistics <- statE
RESULT10DF3$source_data <- OUT
# ============================================================
# 10. 完整性检查
# ============================================================
checks10DF3 <- c(
D10$checks,
reference_24_signatures =
length(RAW_SETS) == 24L,
reference_643_raw_memberships =
raw_memberships == 643L,
activated_CD8_reference_matched =
setequal(
RAW_SETS[["Activated CD8 T cell"]],
CD8_REFERENCE
),
scoring_consistency =
score_difference < 1e-8,
all_eligible_signatures_included =
nrow(statB) == length(SETS) + 1L,
three_group_comparisons =
nrow(statE) == 3L,
activated_CD8_partial_available =
"Activated_CD8" %in% partial_stats$model,
no_SIRPG_in_scores =
!any(RESULT10DF3$signature_members$used &
RESULT10DF3$signature_members$gene == "SIRPG"),
original_scores_preserved =
identical(
scores[rownames(D10$scores), , drop = FALSE],
D10$scores
),
Figure7A_preserved =
identical(
RESULT10DF3$Figure7A,
D10$Figure7A
),
Figure7D_preserved =
identical(
RESULT10DF3$Figure7D,
D10$Figure7D
),
stage_analysis_preserved =
identical(
RESULT10DF3$Figure7F,
D10$Figure7F
),
TCGA_patients_preserved =
nrow(RESULT10DF3$TCGA_patients) == 94L,
median_groups_preserved =
identical(
RESULT10DF3$TCGA_patients$group,
D10$TCGA_patients$group
),
all_scores_finite =
all(is.finite(scores))
)
print(checks10DF3)
stopifnot(all(checks10DF3))
RESULT10DF3$checks <- checks10DF3
# ============================================================
# 11. 保存Source Data
# ============================================================
tables <- list(
Immune_signature_coverage = coverage,
Unmatched_genes = unmatched_genes,
Complete_signature_members =
RESULT10DF3$signature_members,
Complete_signature_overlap =
RESULT10DF3$signature_overlap,
Fig7A_checkpoint_correlations =
RESULT10DF3$Figure7A$statistics,
Fig7B_all_signatures = statB,
Fig7C_partial_correlations = partial_stats,
Fig7C_unadjusted =
RESULT10DF3$Figure7C$unadjusted,
Fig7D_functional_programs =
RESULT10DF3$Figure7D,
Fig7E_group_comparisons = statE,
Supplementary_stage_detection =
RESULT10DF3$Figure7F$patient_data,
Supplementary_stage_statistics =
RESULT10DF3$Figure7F$statistics,
TCGA_patient_scores =
RESULT10DF3$TCGA_patients,
Activated_CD8_genes = data.frame(
gene = active_genes
)
)
for (nm in names(tables)) {
write.csv(
tables[[nm]],
file.path(OUT, paste0(nm, ".csv")),
row.names = FALSE,
na = "NA"
)
}
write.csv(
scores,
file.path(OUT, "TCGA_all_signature_scores.csv")
)
# ============================================================
# 12. 保存最终Figure 7统计检查点
# ============================================================
checkpoint10DF3 <- file.path(
CP,
paste0("SIRPG_Step10D_Fix3_", STAMP, ".rds")
)
saveRDS(
RESULT10DF3,
checkpoint10DF3
)
# ============================================================
# 13. RESULT SUMMARY
# 运行结束只复制以下汇总
# ============================================================
summary10DF3 <- capture.output({
cat("========================================\n")
cat("STEP 10D-FIX3 | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Reference recovery\n")
cat("Reference: Aging 2023 Table S7\n")
cat("Raw signatures:", length(RAW_SETS), "\n")
cat("Raw gene memberships:", raw_memberships, "\n")
cat(
"Unique gene memberships:",
sum(lengths(RAW_SETS)), "\n"
)
cat(
"Eligible immune signatures:",
length(SETS), "\n"
)
cat("Activated CD8 verified: TRUE\n")
cat(
"Original 28-signature collection: FALSE\n"
)
cat(
"Previous score max difference:",
score_difference, "\n"
)
cat("\n[2] Signature coverage\n")
print(
coverage,
row.names = FALSE,
digits = 4
)
cat("\n[3] Figure 7B: immune correlations\n")
print(
statB,
row.names = FALSE,
digits = 5
)
cat("\n[4] Figure 7C: partial Spearman\n")
print(
partial_stats,
row.names = FALSE,
digits = 6
)
cat(
"\nActivated CD8 / exhaustion overlapping genes:",
length(overlap), "\n"
)
print(overlap)
cat("\n[5] Figure 7E: group comparisons\n")
print(
statE,
row.names = FALSE,
digits = 5
)
cat("\n[6] Preserved panels\n")
print(c(
Figure7A = identical(
RESULT10DF3$Figure7A, D10$Figure7A
),
Figure7D = identical(
RESULT10DF3$Figure7D, D10$Figure7D
),
Stage_analysis = identical(
RESULT10DF3$Figure7F, D10$Figure7F
)
))
cat("\n[7] Final checks\n")
cat(
"Passed:",
sum(checks10DF3), "/",
length(checks10DF3), "\n"
)
cat(
"Figure 7 revised statistics complete:",
all(checks10DF3), "\n"
)
cat("\n[8] Saved files\n")
cat("Checkpoint:", checkpoint10DF3, "\n")
cat("Source Data:", OUT, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary10DF3,
file.path(OUT, "RESULT_SUMMARY.txt")
)
cat(
paste(summary10DF3, collapse = "\n"),
"\n"
)
rm(R, Xscore)
gc(verbose = FALSE)
# ============================================================
