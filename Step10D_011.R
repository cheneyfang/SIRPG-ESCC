# Provenance: RStudio history: Step10D_011.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Bulk scoring and immune-signature recovery; use final Fix3 checkpoint. Earlier signature attempts are not final.
# SIRPG | Step 10D
# Figure 7A-F: bulk immune associations
# Corrected TCGA-ESCC cohort
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
RD <- file.path(ROOT, "分析结果", "RData")
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
SD10D <- file.path(
REV, "Source_Data", paste0("Step10D_", STAMP)
)
dir.create(
SD10D,
recursive = TRUE,
showWarnings = FALSE
)
# ============================================================
# 1. 恢复已核实的临床队列
# ============================================================
B10 <- readRDS(file.path(
CP, "SIRPG_Step10B_20261206_131636.rds"
))
C10 <- readRDS(file.path(
CP, "SIRPG_Step10C_20261206_132230.rds"
))
stopifnot(
all(B10$checks),
all(C10$checks),
C10$TCGA_scale_audit$scale ==
"Log2(TPM+1) supported"
)
X10D <- as.matrix(B10$TCGA_expression)
stopifnot(
ncol(X10D) == 94L,
!anyDuplicated(rownames(X10D)),
!anyDuplicated(colnames(X10D)),
all(is.finite(X10D)),
all(X10D >= 0),
"SIRPG" %in% rownames(X10D),
all(substr(colnames(X10D), 14, 15) == "01"),
!anyDuplicated(substr(colnames(X10D), 1, 12))
)
SIRPG10D <- as.numeric(X10D["SIRPG", ])
names(SIRPG10D) <- colnames(X10D)
cat("TCGA expression matrix:\n")
print(dim(X10D))
# 不再进行log转换
# ============================================================
# 2. Figure 7A
# 免疫检查点相关性
# ============================================================
CHECKPOINT_GENES <- c(
"PDCD1", "CD274", "PDCD1LG2",
"CTLA4", "LAG3", "TIGIT",
"HAVCR2", "BTLA", "CD160",
"CD244", "CD27", "CD28",
"ICOS", "TNFRSF9",
"ENTPD1", "TOX",
"CD47", "SIRPA"
)
cor_test10D <- function(x, y) {
ok <- is.finite(x) & is.finite(y)
x <- x[ok]
y <- y[ok]
if (
length(x) < 4L ||
length(unique(x)) < 2L ||
length(unique(y)) < 2L
) {
return(data.frame(
n = length(x),
rho = NA_real_,
PValue = NA_real_
))
}
z <- suppressWarnings(
cor.test(
x, y,
method = "spearman",
exact = FALSE
)
)
data.frame(
n = length(x),
rho = unname(z$estimate),
PValue = z$p.value
)
}
available_checkpoints <- intersect(
CHECKPOINT_GENES,
rownames(X10D)
)
missing_checkpoints <- setdiff(
CHECKPOINT_GENES,
rownames(X10D)
)
stats7A <- do.call(rbind, lapply(
available_checkpoints,
function(g) {
cbind(
gene = g,
cor_test10D(SIRPG10D, X10D[g, ])
)
}
))
stats7A$FDR <- p.adjust(
stats7A$PValue,
method = "BH"
)
stats7A <- stats7A[
order(-stats7A$rho),
]
# 完整相关性矩阵及P值矩阵
heat_genes7A <- c(
"SIRPG", available_checkpoints
)
cor_matrix7A <- cor(
t(X10D[heat_genes7A, , drop = FALSE]),
method = "spearman"
)
p_matrix7A <- matrix(
NA_real_,
length(heat_genes7A),
length(heat_genes7A),
dimnames = list(heat_genes7A, heat_genes7A)
)
for (i in seq_along(heat_genes7A)) {
for (j in seq_along(heat_genes7A)) {
if (i != j) {
p_matrix7A[i, j] <- cor_test10D(
X10D[heat_genes7A[i], ],
X10D[heat_genes7A[j], ]
)$PValue
}
}
}
fdr_matrix7A <- p_matrix7A
upper <- upper.tri(p_matrix7A)
fdr_matrix7A[upper] <- p.adjust(
p_matrix7A[upper],
method = "BH"
)
fdr_matrix7A[lower.tri(fdr_matrix7A)] <-
t(fdr_matrix7A)[lower.tri(fdr_matrix7A)]
# ============================================================
# 3. 恢复Charoentong原始Table S6
#
# PMID: 28052254
# DOI: 10.1016/j.celrep.2016.12.019
#
# 优先使用本地缓存。
# 如不存在，仅尝试下载作者提供的补充表PDF。
# ============================================================
signature_cache <- file.path(
CP, "Charoentong_TableS6_verified.rds"
)
signature_pdf <- file.path(
CP, "Charoentong_SupplementaryTables.pdf"
)
signature_url <- paste0(
"https://icbi.i-med.ac.at/",
"TCIA/SupplementaryTables.pdf"
)
signature_error10D <- NULL
immune_reference10D <- tryCatch({
if (file.exists(signature_cache)) {
readRDS(signature_cache)
} else {
if (!file.exists(signature_pdf)) {
cat("\nDownloading original Table S6 source...\n")
old_timeout <- getOption("timeout")
options(timeout = 120)
tmp_pdf <- paste0(signature_pdf, ".tmp")
tryCatch({
status <- download.file(
signature_url,
destfile = tmp_pdf,
mode = "wb",
quiet = TRUE
)
stopifnot(
status == 0,
file.exists(tmp_pdf),
file.info(tmp_pdf)$size > 10000
)
stopifnot(file.rename(tmp_pdf, signature_pdf))
}, finally = {
options(timeout = old_timeout)
if (file.exists(tmp_pdf)) {
unlink(tmp_pdf)
}
})
}
# 检查PDF文件头
con <- file(signature_pdf, "rb")
magic <- tryCatch(
readChar(con, nchars = 4L),
finally = close(con)
)
stopifnot(identical(magic, "%PDF"))
# 优先使用pdftools
# 也支持本地已安装的pdftotext
if (requireNamespace("pdftools", quietly = TRUE)) {
pdf_text10D <- pdftools::pdf_text(
signature_pdf
)
lines10D <- unlist(strsplit(
pdf_text10D, "\n", fixed = TRUE
))
} else if (nzchar(Sys.which("pdftotext"))) {
txt_file <- tempfile(fileext = ".txt")
status <- system2(
Sys.which("pdftotext"),
args = c(
"-layout",
shQuote(signature_pdf),
shQuote(txt_file)
)
)
stopifnot(
status == 0,
file.exists(txt_file)
)
lines10D <- readLines(
txt_file,
warn = FALSE
)
unlink(txt_file)
} else {
stop(
"Neither pdftools nor pdftotext is available."
)
}
# 从Table 6起始位置提取三列表格：
# Metagene / Cell type / Immunity
table_start <- grep(
"Table\\s+6\\s+List of Pancancer immune metagenes",
lines10D,
ignore.case = TRUE
)
if (!length(table_start)) {
table_start <- grep(
"^\\s*Metagene\\s+Cell type\\s+Immunity",
lines10D,
ignore.case = TRUE
)
}
stopifnot(length(table_start) >= 1L)
table_lines <- lines10D[
seq(min(table_start), length(lines10D))
]
pattern <- paste0(
"^\\s*",
"([A-Za-z0-9][A-Za-z0-9._-]*)",
"\\s+(.+?)\\s+",
"(Adaptive|Innate)\\s*$"
)
hits <- regmatches(
table_lines,
regexec(pattern, table_lines, perl = TRUE)
)
hits <- hits[lengths(hits) == 4L]
stopifnot(length(hits) > 0L)
tab <- do.call(rbind, lapply(
hits,
function(z) {
data.frame(
gene = z[2],
celltype = trimws(z[3]),
immunity = z[4]
)
}
))
# 修正原始补充表中的拼写错误
# 不修改基因成员
tab$celltype <- gsub(
"memeory", "memory",
tab$celltype,
fixed = TRUE
)
tab <- unique(tab)
rownames(tab) <- NULL
cat("\nTable S6 extracted membership counts:\n")
print(table(tab$celltype))
# 严格核查已知原始表的结构
# 不接受部分提取成功的基因表
stopifnot(
nrow(tab) == 782L,
length(unique(tab$celltype)) == 28L,
sum(tab$celltype == "Activated CD8 T cell") == 26L,
any(
tab$gene == "SIRPG" &
tab$celltype == "Central memory CD4 T cell"
)
)
write.csv(
tab,
file.path(SD10D, "Charoentong_TableS6.csv"),
row.names = FALSE
)
ref <- list(
table = tab,
source = signature_url,
PMID = "28052254",
DOI = "10.1016/j.celrep.2016.12.019",
pdf_md5 = unname(tools::md5sum(signature_pdf))
)
saveRDS(ref, signature_cache)
ref
}
}, error = function(e) {
signature_error10D <<- conditionMessage(e)
cat(
"\nImmune signature recovery deferred:",
signature_error10D,
"\n"
)
NULL
})
# ============================================================
# 4. 固定功能评分基因集
#
# Exhaustion继承Step04C的8基因定义
# 其余为此次明确指定的marker-based programs
#
# 不将这些新定义冒充历史评分基因集
# ============================================================
EXH10D <- c(
"PDCD1", "HAVCR2", "LAG3",
"TIGIT", "CTLA4", "TOX",
"ENTPD1", "CXCL13"
)
FUNCTION_SETS <- list(
Exhaustion = EXH10D,
Cytotoxicity = c(
"PRF1", "GZMA", "GZMB",
"GZMH", "GNLY", "NKG7", "FASLG"
),
Antigen_presentation = c(
"HLA-A", "HLA-B", "HLA-C",
"B2M", "TAP1", "TAP2",
"TAPBP", "NLRC5"
),
Proliferation = c(
"MKI67", "PCNA", "TOP2A",
"CDK1", "CCNB1", "CCNB2",
"MCM2", "MCM4", "MCM6", "UBE2C"
)
)
# CD8标记代理：用于偏相关敏感性分析
# 不是经过实验验证的CD8细胞绝对丰度
PROXY_SETS <- list(
CD8_marker = c("CD8A", "CD8B"),
Pan_T_marker = c(
"CD3D", "CD3E", "CD3G", "TRAC"
)
)
# ============================================================
# 5. 构建全部免疫及功能评分基因集
# ============================================================
immune_sets10D <- list()
if (!is.null(immune_reference10D)) {
ref_table <- immune_reference10D$table
stopifnot(
nrow(ref_table) == 782L,
length(unique(ref_table$celltype)) == 28L
)
immune_sets10D <- split(
ref_table$gene,
ref_table$celltype
)
immune_sets10D <- lapply(
immune_sets10D, unique
)
}
ALL_SETS_RAW <- c(
immune_sets10D,
FUNCTION_SETS,
PROXY_SETS
)
# 全部基因集去除SIRPG
# 任何评分都不直接使用SIRPG表达量
ALL_SETS_CLEAN <- lapply(
ALL_SETS_RAW,
function(x) {
setdiff(unique(x), "SIRPG")
}
)
# 用于富集评分的背景矩阵
# 同时从整个背景矩阵排除SIRPG
row_var10D <- apply(
X10D, 1, var
)
Xscore10D <- X10D[
rownames(X10D) != "SIRPG" &
is.finite(row_var10D) &
row_var10D > 0,
,
drop = FALSE
]
ALL_SETS <- lapply(
ALL_SETS_CLEAN,
intersect,
y = rownames(Xscore10D)
)
coverage10D <- data.frame(
signature = names(ALL_SETS),
original_genes = lengths(ALL_SETS_RAW),
SIRPG_removed = vapply(
ALL_SETS_RAW,
function(g) as.integer("SIRPG" %in% g),
integer(1)
),
matched_genes = lengths(ALL_SETS),
stringsAsFactors = FALSE
)
coverage10D$coverage_percent <-
100 * coverage10D$matched_genes /
lengths(ALL_SETS_CLEAN)
coverage10D$eligible <-
coverage10D$matched_genes >= 5L &
coverage10D$coverage_percent >= 70
# 两个简化marker代理分别只有2和4个基因
# 要求完整匹配
is_proxy <- coverage10D$signature %in%
names(PROXY_SETS)
coverage10D$eligible[is_proxy] <-
coverage10D$coverage_percent[is_proxy] == 100
stopifnot(
all(coverage10D$eligible[
coverage10D$signature %in%
c(names(FUNCTION_SETS), names(PROXY_SETS))
]),
!any(vapply(
ALL_SETS,
function(x) "SIRPG" %in% x,
logical(1)
))
)
eligible_sets <- coverage10D$signature[
coverage10D$eligible
]
ALL_SETS <- ALL_SETS[eligible_sets]
# ============================================================
# 6. ssGSEA富集评分
#
# 使用加权ECDF面积差的等价公式
# alpha = 0.25
# 表达相同的基因采用平均秩
#
# 不需要GSVA包，不宣称使用GSVA v2.4.8
# 保留未经全局范围归一化的原始评分
# ============================================================
ssgsea_rank10D <- function(M, sets, alpha = 0.25) {
stopifnot(
is.matrix(M),
all(is.finite(M)),
!anyDuplicated(rownames(M))
)
N <- nrow(M)
R <- apply(
M,
2,
rank,
ties.method = "average"
)
dimnames(R) <- dimnames(M)
out <- matrix(
NA_real_,
nrow = length(sets),
ncol = ncol(M),
dimnames = list(
names(sets),
colnames(M)
)
)
total_rank <- colSums(R)
for (i in seq_along(sets)) {
ii <- match(
sets[[i]],
rownames(M)
)
stopifnot(
!anyNA(ii),
length(ii) > 0L,
length(ii) < N
)
r <- R[ii, , drop = FALSE]
w <- r^alpha
hit_mean <- colSums(r * w) /
colSums(w)
miss_mean <- (
total_rank - colSums(r)
) / (N - length(ii))
out[i, ] <- hit_mean - miss_mean
}
out
}
# 官方GSVA可用时采用官方结果；
# 否则使用上述透明、可复现的秩积分实现
score_method10D <- paste0(
"Rank-integrated ssGSEA, ",
"alpha=0.25, average ties, unnormalized"
)
score_error10D <- NULL
SCORE_BASE10D <- ssgsea_rank10D(
Xscore10D,
ALL_SETS,
alpha = 0.25
)
SCORES10D <- SCORE_BASE10D
GSVA_comparison10D <- data.frame()
if (requireNamespace("GSVA", quietly = TRUE)) {
gsva_result <- tryCatch({
if ("ssgseaParam" %in%
getNamespaceExports("GSVA")) {
param <- GSVA::ssgseaParam(
Xscore10D,
ALL_SETS,
minSize = 2,
alpha = 0.25,
normalize = FALSE
)
GSVA::gsva(
param,
verbose = FALSE
)
} else {
GSVA::gsva(
Xscore10D,
ALL_SETS,
method = "ssgsea",
tau = 0.25,
ssgsea.norm = FALSE,
min.sz = 2,
verbose = FALSE
)
}
}, error = function(e) {
score_error10D <<- conditionMessage(e)
NULL
})
if (!is.null(gsva_result)) {
stopifnot(
setequal(
rownames(gsva_result),
rownames(SCORE_BASE10D)
),
setequal(
colnames(gsva_result),
colnames(SCORE_BASE10D)
)
)
gsva_result <- gsva_result[
rownames(SCORE_BASE10D),
colnames(SCORE_BASE10D),
drop = FALSE
]
GSVA_comparison10D <- data.frame(
signature = rownames(gsva_result),
spearman = vapply(
rownames(gsva_result),
function(nm) {
cor(
gsva_result[nm, ],
SCORE_BASE10D[nm, ],
method = "spearman"
)
},
numeric(1)
)
)
SCORES10D <- gsva_result
score_method10D <- paste(
"GSVA",
packageVersion("GSVA"),
"ssGSEA, alpha=0.25, unnormalized"
)
}
}
stopifnot(
identical(colnames(SCORES10D), colnames(X10D)),
all(is.finite(SCORES10D))
)
# ============================================================
# 7. Figure 7B
# SIRPG与免疫细胞签名富集评分
# ============================================================
immune_names <- intersect(
names(immune_sets10D),
rownames(SCORES10D)
)
stats7B <- data.frame()
if (length(immune_names)) {
stats7B <- do.call(rbind, lapply(
immune_names,
function(nm) {
cbind(
celltype = nm,
cor_test10D(
SIRPG10D,
SCORES10D[nm, ]
)
)
}
))
stats7B$FDR <- p.adjust(
stats7B$PValue,
method = "BH"
)
stats7B <- stats7B[
order(-stats7B$rho),
]
}
# 历史免疫评分仅用于敏感性核查
# 不将其作为已排除SIRPG的正式结果
Iold <- B10$TCGA_historical_immune_scores
old_samples <- intersect(
colnames(Iold),
colnames(X10D)
)
historical7B <- do.call(rbind, lapply(
rownames(Iold),
function(nm) {
cbind(
historical_signature = nm,
cor_test10D(
SIRPG10D[old_samples],
as.numeric(Iold[nm, old_samples])
)
)
}
))
historical7B$FDR <- p.adjust(
historical7B$PValue,
method = "BH"
)
# ============================================================
# 8. Figure 7C
# SIRPG与耗竭相关评分的偏相关
#
# 先转换为秩，再分别回归控制变量
# 计算残差Pearson相关即偏Spearman
# ============================================================
partial_spearman10D <- function(x, y, controls) {
controls <- as.data.frame(controls)
d <- data.frame(
x = as.numeric(x),
y = as.numeric(y),
controls
)
d <- d[complete.cases(d), , drop = FALSE]
n <- nrow(d)
k <- ncol(d) - 2L
stopifnot(
n > k + 2L,
k >= 1L
)
d_rank <- as.data.frame(
lapply(d, rank, ties.method = "average")
)
names(d_rank) <- make.names(
names(d_rank),
unique = TRUE
)
control_names <- names(d_rank)[
-(1:2)
]
fit_x <- lm(
reformulate(control_names, response = "x"),
data = d_rank
)
fit_y <- lm(
reformulate(control_names, response = "y"),
data = d_rank
)
rx <- residuals(fit_x)
ry <- residuals(fit_y)
r <- cor(rx, ry)
df <- n - fit_x$rank - 1L
statistic <- r * sqrt(
df / (1 - r^2)
)
P <- 2 * pt(
abs(statistic),
df = df,
lower.tail = FALSE
)
list(
result = data.frame(
n = n,
controls = paste(
names(controls),
collapse = " + "
),
rho = r,
df = df,
PValue = P
),
residuals = data.frame(
SIRPG_residual = rx,
Exhaustion_residual = ry
)
)
}
EXH_SCORE <- as.numeric(
SCORES10D["Exhaustion", ]
)
CD8_SCORE <- as.numeric(
SCORES10D["CD8_marker", ]
)
T_SCORE <- as.numeric(
SCORES10D["Pan_T_marker", ]
)
primary_cor7C <- cor_test10D(
SIRPG10D,
EXH_SCORE
)
partial_models10D <- list()
# 预先固定简化CD8标记代理
# 作为明确的CD8相关表达调整
partial_models10D$CD8_marker <- partial_spearman10D(
SIRPG10D,
EXH_SCORE,
data.frame(
CD8_marker = CD8_SCORE
)
)
partial_models10D$Pan_T_marker <- partial_spearman10D(
SIRPG10D,
EXH_SCORE,
data.frame(
Pan_T_marker = T_SCORE
)
)
partial_models10D$CD8_and_Pan_T <- partial_spearman10D(
SIRPG10D,
EXH_SCORE,
data.frame(
CD8_marker = CD8_SCORE,
Pan_T_marker = T_SCORE
)
)
# 原稿更接近的Activated CD8 signature
# 仅在完整原始基因集恢复后计算
if ("Activated CD8 T cell" %in%
rownames(SCORES10D)) {
ACT_CD8 <- as.numeric(
SCORES10D["Activated CD8 T cell", ]
)
partial_models10D$Activated_CD8 <-
partial_spearman10D(
SIRPG10D,
EXH_SCORE,
data.frame(
Activated_CD8 = ACT_CD8
)
)
}
# 所有偏相关结果，不挑选最显著模型
partial_stats7C <- do.call(
rbind,
lapply(
names(partial_models10D),
function(nm) {
cbind(
model = nm,
partial_models10D[[nm]]$result
)
}
)
)
partial_stats7C$FDR <- p.adjust(
partial_stats7C$PValue,
method = "BH"
)
# 直接平均表达的敏感性分析
# 不使用ssGSEA背景排名
mean_exh <- colMeans(
X10D[EXH10D, , drop = FALSE]
)
mean_cd8 <- colMeans(
X10D[c("CD8A", "CD8B"), , drop = FALSE]
)
partial_mean10D <- partial_spearman10D(
SIRPG10D,
mean_exh,
data.frame(
CD8_mean_expression = mean_cd8
)
)
# ============================================================
# 9. 基因集之间的重叠审计
# ============================================================
set_overlap10D <- do.call(rbind, lapply(
names(ALL_SETS),
function(nm) {
overlap <- intersect(
ALL_SETS[[nm]],
ALL_SETS$Exhaustion
)
data.frame(
signature = nm,
signature_size =
length(ALL_SETS[[nm]]),
exhaustion_overlap =
length(overlap),
overlapping_genes =
paste(overlap, collapse = ";"),
contains_SIRPG =
"SIRPG" %in% ALL_SETS[[nm]]
)
}
))
# ============================================================
# 10. Figure 7D
# 增殖、细胞毒性、抗原提呈程序
# ============================================================
program_names <- c(
"Proliferation",
"Cytotoxicity",
"Antigen_presentation"
)
predictors10D <- list(
SIRPG = SIRPG10D,
Exhaustion = EXH_SCORE
)
stats7D <- do.call(rbind, lapply(
names(predictors10D),
function(p) {
do.call(rbind, lapply(
program_names,
function(nm) {
cbind(
predictor = p,
program = nm,
cor_test10D(
predictors10D[[p]],
SCORES10D[nm, ]
)
)
}
))
}
))
stats7D$FDR <- p.adjust(
stats7D$PValue,
method = "BH"
)
# ============================================================
# 11. Figure 7E
# SIRPG表达中位数分组
#
# 94例用于bulk相关性
# 93例用于生存分析，两者不混用
# ============================================================
cutoff10D <- median(SIRPG10D)
bulk_group10D <- factor(
ifelse(
SIRPG10D > cutoff10D,
"High",
"Low"
),
levels = c("Low", "High")
)
names(bulk_group10D) <- colnames(X10D)
# 预先确定Figure7E评分展示范围
programs7E <- intersect(
c(
"Activated CD8 T cell",
"Exhaustion",
"Regulatory T cell"
),
rownames(SCORES10D)
)
stats7E <- do.call(rbind, lapply(
programs7E,
function(nm) {
score <- SCORES10D[nm, ]
lo <- score[bulk_group10D == "Low"]
hi <- score[bulk_group10D == "High"]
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
median_difference =
median(hi) - median(lo),
PValue = w$p.value
)
}
))
stats7E$FDR <- p.adjust(
stats7E$PValue,
method = "BH"
)
bulk_patient10D <- data.frame(
sample = colnames(X10D),
patient = substr(colnames(X10D), 1, 12),
SIRPG = SIRPG10D,
group = bulk_group10D,
t(SCORES10D),
check.names = FALSE,
row.names = NULL
)
# ============================================================
# 12. Figure 7F
# 更正分期后的CD8 SIRPG检出率
#
# 原稿使用T细胞，返修主分析统一为CD8
# 不再声称Stage I-II-III递增
# ============================================================
D10 <- new.env()
load(
file.path(
CP,
"SIRPG_Step04C_20261205_234211.RData"
),
envir = D10
)
stopifnot(
exists("C8", envir = D10, inherits = FALSE),
exists("md8", envir = D10, inherits = FALSE)
)
cd8_meta10D <- D10$md8
stopifnot(
identical(
colnames(D10$C8),
cd8_meta10D$cell
),
"SIRPG" %in% rownames(D10$C8)
)
i_stage <- which(
cd8_meta10D$dataset == "GSE145370" &
cd8_meta10D$tissue == "Tumor"
)
stage_map10D <- c(
S133 = "III",
S134 = "III",
S135 = "II",
S149 = "II",
S150 = "III",
S158 = "II",
S159 = "III"
)
stage_cell10D <- data.frame(
patient =
cd8_meta10D$patient[i_stage],
SIRPG_detected =
as.numeric(
D10$C8["SIRPG", i_stage]
) > 0
)
stage_cell10D$stage <- unname(
stage_map10D[stage_cell10D$patient]
)
stopifnot(
nrow(stage_cell10D) == 10302L,
!anyNA(stage_cell10D$stage)
)
stage_patient10D <- do.call(rbind, lapply(
split(
stage_cell10D,
stage_cell10D$patient
),
function(d) {
data.frame(
patient = d$patient[1],
stage = d$stage[1],
CD8_cells = nrow(d),
SIRPG_positive = sum(d$SIRPG_detected),
SIRPG_negative = sum(!d$SIRPG_detected),
positive_percent =
100 * mean(d$SIRPG_detected)
)
}
))
rownames(stage_patient10D) <- NULL
stopifnot(
nrow(stage_patient10D) == 7L,
sum(stage_patient10D$stage == "II") == 3L,
sum(stage_patient10D$stage == "III") == 4L
)
# 精确置换秩和检验
exact_stage10D <- function(a, b) {
r <- rank(
c(a, b),
ties.method = "average"
)
n_a <- length(a)
expected <- n_a * (length(r) + 1) / 2
observed <- abs(
sum(r[seq_len(n_a)]) - expected
)
perm <- combn(
seq_along(r),
n_a
)
all_statistics <- apply(
perm, 2,
function(i) abs(sum(r[i]) - expected)
)
mean(all_statistics >= observed - 1e-10)
}
vII <- stage_patient10D$positive_percent[
stage_patient10D$stage == "II"
]
vIII <- stage_patient10D$positive_percent[
stage_patient10D$stage == "III"
]
stats7F <- data.frame(
denominator = "CD8 T cells",
n_II = length(vII),
n_III = length(vIII),
mean_II = mean(vII),
mean_III = mean(vIII),
median_II = median(vII),
median_III = median(vIII),
median_difference =
median(vIII) - median(vII),
PValue = exact_stage10D(vII, vIII)
)
rm(D10, cd8_meta10D)
gc(verbose = FALSE)
# ============================================================
# 13. 保存全部基因集定义
# ============================================================
signature_members10D <- do.call(
rbind,
lapply(
names(ALL_SETS_RAW),
function(nm) {
g <- unique(ALL_SETS_RAW[[nm]])
data.frame(
signature = nm,
gene = g,
source = if (
nm %in% names(immune_sets10D)
) {
"Charoentong 2017 Table S6"
} else {
"Revision-defined marker program"
},
removed_SIRPG = g == "SIRPG",
in_expression_background =
g %in% rownames(Xscore10D),
used = g %in% ALL_SETS[[nm]]
)
}
)
)
# ============================================================
# 14. 保存Source Data
# ============================================================
tables10D <- list(
Fig7A_checkpoint_correlations = stats7A,
Fig7B_immune_correlations = stats7B,
Fig7B_historical_sensitivity = historical7B,
Fig7C_unadjusted = primary_cor7C,
Fig7C_partial_correlations = partial_stats7C,
Fig7C_mean_expression_sensitivity =
partial_mean10D$result,
Fig7D_program_correlations = stats7D,
Fig7E_group_comparisons = stats7E,
Fig7F_patient_detection = stage_patient10D,
Fig7F_statistics = stats7F,
TCGA_patient_expression_and_scores =
bulk_patient10D,
Signature_coverage = coverage10D,
Signature_members = signature_members10D,
Signature_overlap = set_overlap10D,
GSVA_method_comparison = GSVA_comparison10D
)
for (nm in names(tables10D)) {
write.csv(
tables10D[[nm]],
file.path(SD10D, paste0(nm, ".csv")),
row.names = FALSE,
na = "NA"
)
}
write.csv(
SCORES10D,
file.path(SD10D, "TCGA_all_signature_scores.csv")
)
write.csv(
cor_matrix7A,
file.path(SD10D, "Fig7A_correlation_matrix.csv")
)
write.csv(
p_matrix7A,
file.path(SD10D, "Fig7A_P_matrix.csv")
)
write.csv(
fdr_matrix7A,
file.path(SD10D, "Fig7A_FDR_matrix.csv")
)
# ============================================================
# 15. 完整性检查
# ============================================================
checks10D <- c(
TCGA_94_patients =
nrow(bulk_patient10D) == 94L,
unique_patients =
!anyDuplicated(bulk_patient10D$patient),
primary_tumors_only =
all(substr(bulk_patient10D$sample, 14, 15) == "01"),
original_expression_scale =
C10$TCGA_scale_audit$scale ==
"Log2(TPM+1) supported",
SIRPG_excluded_from_background =
!"SIRPG" %in% rownames(Xscore10D),
SIRPG_excluded_from_all_signatures =
!any(signature_members10D$used &
signature_members10D$gene == "SIRPG"),
exhaustion_eight_genes =
length(ALL_SETS$Exhaustion) == 8L,
all_scores_finite =
all(is.finite(SCORES10D)),
scores_aligned =
identical(
colnames(SCORES10D),
colnames(X10D)
),
four_function_programs =
all(names(FUNCTION_SETS) %in% rownames(SCORES10D)),
partial_models_available =
nrow(partial_stats7C) >= 3L,
six_program_correlations =
nrow(stats7D) == 6L,
median_split_complete =
sum(table(bulk_group10D)) == 94L,
seven_stage_patients =
nrow(stage_patient10D) == 7L,
corrected_stage_counts =
sum(stage_patient10D$stage == "II") == 3L &&
sum(stage_patient10D$stage == "III") == 4L,
original_survival_preserved =
all(C10$checks)
)
stopifnot(all(checks10D))
immune_ready10D <-
!is.null(immune_reference10D) &&
length(immune_names) == 28L
# ============================================================
# 16. 保存检查点
# ============================================================
checkpoint10D <- file.path(
CP,
paste0("SIRPG_Step10D_", STAMP, ".rds")
)
saveRDS(
list(
TCGA_patients = bulk_patient10D,
scores = SCORES10D,
score_method = score_method10D,
GSVA_comparison = GSVA_comparison10D,
GSVA_error = score_error10D,
immune_reference = immune_reference10D,
immune_reference_error = signature_error10D,
immune_ready = immune_ready10D,
signature_coverage = coverage10D,
signature_members = signature_members10D,
signature_overlap = set_overlap10D,
Figure7A = list(
statistics = stats7A,
correlation_matrix = cor_matrix7A,
FDR_matrix = fdr_matrix7A
),
Figure7B = list(
statistics = stats7B,
historical_sensitivity = historical7B
),
Figure7C = list(
unadjusted = primary_cor7C,
partial_models = partial_models10D,
partial_statistics = partial_stats7C,
mean_expression_sensitivity = partial_mean10D
),
Figure7D = stats7D,
Figure7E = list(
statistics = stats7E,
cutoff = cutoff10D
),
Figure7F = list(
patient_data = stage_patient10D,
statistics = stats7F
),
checks = checks10D,
source_data = SD10D,
session = sessionInfo()
),
checkpoint10D
)
# ============================================================
# 17. RESULT SUMMARY
# ============================================================
summary10D <- capture.output({
cat("========================================\n")
cat("STEP 10D | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] TCGA expression cohort\n")
cat("Patients:", ncol(X10D), "\n")
cat("Genes:", nrow(X10D), "\n")
cat("Score background:", nrow(Xscore10D), "\n")
cat("Expression scale: log2(TPM+1)\n")
cat("\n[2] Signature recovery\n")
cat("Recovered:", !is.null(immune_reference10D), "\n")
cat("Eligible immune signatures:", length(immune_names), "\n")
cat("Full immune analysis ready:", immune_ready10D, "\n")
if (!is.null(signature_error10D)) {
cat("Recovery error:", signature_error10D, "\n")
}
cat("Scoring method:", score_method10D, "\n")
if (!is.null(score_error10D)) {
cat("GSVA error:", score_error10D, "\n")
}
print(
coverage10D,
row.names = FALSE,
digits = 4
)
cat("\n[3] Figure 7A: checkpoint correlations\n")
print(
stats7A,
row.names = FALSE,
digits = 5
)
cat("\n[4] Figure 7B: immune signatures\n")
if (nrow(stats7B)) {
print(
stats7B,
row.names = FALSE,
digits = 5
)
} else {
cat("New immune signatures not recovered.\n")
}
cat("\nHistorical scores (sensitivity only):\n")
print(
historical7B,
row.names = FALSE,
digits = 4
)
cat("\n[5] Figure 7C: exhaustion association\n")
cat("Unadjusted:\n")
print(primary_cor7C, row.names = FALSE)
cat("\nPartial Spearman:\n")
print(
partial_stats7C,
row.names = FALSE,
digits = 6
)
cat("\nMean expression sensitivity:\n")
print(
partial_mean10D$result,
row.names = FALSE,
digits = 6
)
cat("\n[6] Signature overlap\n")
print(
set_overlap10D[
set_overlap10D$signature %in% c(
"Activated CD8 T cell",
"CD8_marker",
"Pan_T_marker",
"Cytotoxicity",
"Antigen_presentation",
"Proliferation"
),
],
row.names = FALSE
)
cat("\n[7] Figure 7D: functional programs\n")
print(
stats7D,
row.names = FALSE,
digits = 5
)
cat("\n[8] Figure 7E: median split\n")
cat("Cutoff:", cutoff10D, "\n")
print(table(bulk_group10D))
print(
stats7E,
row.names = FALSE,
digits = 5
)
cat("\n[9] Figure 7F: corrected stage\n")
print(
stage_patient10D,
row.names = FALSE,
digits = 5
)
print(
stats7F,
row.names = FALSE,
digits = 5
)
cat("\n[10] Final checks\n")
cat(
"Passed:",
sum(checks10D), "/",
length(checks10D), "\n"
)
cat(
"Figure 7 immune statistics complete:",
immune_ready10D, "\n"
)
cat("\n[11] Saved files\n")
cat("Checkpoint:", checkpoint10D, "\n")
cat("Source Data:", SD10D, "\n")
cat(
"CSV files:",
length(list.files(
SD10D,
pattern = "\\.csv$"
)),
"\n"
)
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary10D,
file.path(SD10D, "RESULT_SUMMARY.txt")
)
cat(
paste(summary10D, collapse = "\n"),
"\n"
)
gc(verbose = FALSE)
# ============================================================
