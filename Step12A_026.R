# Provenance: RStudio history: Step12A_026.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Supplementary workbook export. Verify workbook audit; existence alone does not establish completeness.
# SIRPG | Step 12A
# Supplementary Tables S1-S4
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
SD <- file.path(REV, "Source_Data")
OUT <- file.path(REV, "Supplementary_Tables")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
# ============================================================
# 1. Excel导出工具
# ============================================================
pkgs <- c("openxlsx", "readxl")
missing <- pkgs[!vapply(
pkgs, requireNamespace,
quietly = TRUE,
FUN.VALUE = logical(1)
)]
if (length(missing)) {
install.packages(
missing,
repos = "https://cloud.r-project.org",
type = "binary"
)
}
stopifnot(all(vapply(
pkgs, requireNamespace,
quietly = TRUE,
FUN.VALUE = logical(1)
)))
# ============================================================
# 2. 读取已锁定的分析检查点
# ============================================================
A9 <- readRDS(file.path(
CP, "SIRPG_Step09B_20261206_120902.rds"
))
TNK <- readRDS(file.path(
CP, "Step09A_TNK_metadata.rds"
))
C6 <- readRDS(file.path(
CP, "SIRPG_Step06C_20261206_001623.rds"
))
H9 <- readRDS(file.path(
CP, "Step09D_Hallmark_four_sets.rds"
))
J9 <- readRDS(file.path(
CP, "SIRPG_Step09D_20261206_123837.rds"
))
D7 <- readRDS(file.path(
CP, "SIRPG_Step10D_Fix3_20261206_134746.rds"
))
V5 <- readRDS(file.path(
CP, "SIRPG_Step05C_20261205_235417.rds"
))
E4 <- new.env(parent = globalenv())
load(
file.path(
CP, "SIRPG_Step04C_20261205_234211.RData"
),
envir = E4
)
# ============================================================
# 3. 通用数据提取工具
# ============================================================
ISSUES <- character()
record_issue <- function(x) {
ISSUES <<- unique(c(ISSUES, x))
}
norm <- function(x) {
gsub("[^a-z0-9]", "", tolower(x))
}
# 从RDS内部提取实际存在的数据表
get_tables <- function(x, prefix = "root", depth = 0L) {
if (is.data.frame(x)) {
return(setNames(list(as.data.frame(x)), prefix))
}
if (
depth >= 5L ||
!is.list(x) ||
isS4(x) ||
inherits(x, c("ggplot", "coxph", "gam", "glm"))
) {
return(list())
}
out <- list()
nm <- names(x)
if (is.null(nm)) {
nm <- as.character(seq_along(x))
}
for (i in seq_along(x)) {
out <- c(out, get_tables(
x[[i]],
paste(prefix, nm[i], sep = "/"),
depth + 1L
))
}
out
}
read_csv_tables <- function(directory) {
if (!dir.exists(directory)) return(list())
ff <- list.files(
directory,
pattern = "\\.csv$",
full.names = TRUE,
recursive = TRUE
)
ff <- ff[file.info(ff)$size < 30 * 1024^2]
out <- lapply(ff, function(p) {
tryCatch(
read.csv(p, check.names = FALSE),
error = function(e) NULL
)
})
names(out) <- ff
Filter(Negate(is.null), out)
}
get_col <- function(d, choices) {
j <- match(
norm(choices),
norm(names(d))
)
j <- j[!is.na(j)]
if (!length(j)) return(NULL)
d[[j[1]]]
}
# ============================================================
# TABLE S1
# Clinical characteristics and sample annotations
# ============================================================
make_S1 <- function() {
disc <- c("GSE145370", "GSE196756")
clean_sample <- function(x) {
sub("^GSM[0-9]+_", "", as.character(x))
}
tnk <- as.data.frame(TNK)
tnk <- tnk[
tnk$dataset %in% disc,
, drop = FALSE
]
cd8 <- as.data.frame(A9$origin)
cd8 <- cd8[
cd8$dataset %in% disc,
, drop = FALSE
]
tnk$sample_clean <- clean_sample(tnk$sample_id)
cd8$sample_clean <- clean_sample(cd8$sample_id)
tnk_count <- aggregate(
rep(1L, nrow(tnk)),
list(
Dataset = tnk$dataset,
Sample = tnk$sample_clean
),
sum
)
names(tnk_count)[3] <- "TNK_cells"
cd8_count <- aggregate(
rep(1L, nrow(cd8)),
list(
Dataset = cd8$dataset,
Sample = cd8$sample_clean
),
sum
)
names(cd8_count)[3] <- "CD8_T_cells"
S1 <- merge(
tnk_count,
cd8_count,
by = c("Dataset", "Sample"),
all.x = TRUE
)
stopifnot(
nrow(S1) == 20L,
!anyNA(S1$CD8_T_cells),
sum(S1$TNK_cells) == 35170L,
sum(S1$CD8_T_cells) == 18429L
)
# 根据已核实的原始样本命名恢复组织来源
d1 <- S1$Dataset == "GSE145370"
d2 <- S1$Dataset == "GSE196756"
stopifnot(
all(grepl("^S[0-9]+[AB]$", S1$Sample[d1])),
all(grepl("^[123][TN]$", S1$Sample[d2]))
)
S1$Patient <- sub("[ABTN]$", "", S1$Sample)
S1$Tissue <- ifelse(
grepl("[AT]$", S1$Sample),
"Tumor",
"Adjacent"
)
S1$Patient_ID <- paste(
S1$Dataset, S1$Patient, sep = "_"
)
# 原始文献Supplementary Table 1确认的临床分期
stage_map <- c(
S133 = "IIIB",
S134 = "IIIA",
S135 = "IIA",
S149 = "IIA",
S150 = "IIIB",
S158 = "IIB",
S159 = "IIIB"
)
S1$Clinical_stage <- NA_character_
i <- d1 & S1$Tissue == "Tumor"
S1$Clinical_stage[i] <-
unname(stage_map[S1$Patient[i]])
S1$Stage_group <- ifelse(
is.na(S1$Clinical_stage),
NA_character_,
ifelse(
grepl("^III", S1$Clinical_stage),
"III",
"II"
)
)
paired <- table(S1$Patient_ID, S1$Tissue)
stopifnot(
nrow(paired) == 10L,
all(paired == 1L),
sum(S1$Stage_group == "II", na.rm = TRUE) == 3L,
sum(S1$Stage_group == "III", na.rm = TRUE) == 4L
)
S1 <- S1[order(
S1$Dataset,
S1$Patient,
match(S1$Tissue, c("Adjacent", "Tumor"))
), ]
S1 <- S1[, c(
"Dataset",
"Patient_ID",
"Patient",
"Sample",
"Tissue",
"Clinical_stage",
"Stage_group",
"TNK_cells",
"CD8_T_cells"
)]
rownames(S1) <- NULL
S1
}
S1 <- tryCatch(
make_S1(),
error = function(e) {
record_issue(paste("Table S1:", conditionMessage(e)))
NULL
}
)
# ============================================================
# TABLE S2
# 72 exhaustion-associated candidate genes
# ============================================================
make_S2 <- function() {
T2 <- get_tables(C6, "Step06C")
extra <- file.path(
REV,
"Step06D_Figure4_Data_20261206_002705",
"Figure4_new_data.rds"
)
if (file.exists(extra)) {
T2 <- c(
T2,
get_tables(readRDS(extra), "Step06D")
)
}
T2 <- c(
T2,
read_csv_tables(file.path(
SD, "Step06C_20261206_001623"
)),
read_csv_tables(file.path(
REV, "Step06D_Figure4_Data_20261206_002705"
))
)
# 自动识别基因名称列
get_gene <- function(d) {
g <- get_col(
d,
c("gene", "gene_symbol", "symbol", "genes", "feature")
)
if (is.null(g)) {
rn <- rownames(d)
if (
!is.null(rn) &&
!identical(rn, as.character(seq_len(nrow(d))))
) {
g <- rn
}
}
as.character(g)
}
candidate_tables <- Filter(function(d) {
g <- get_gene(d)
nrow(d) == 72L &&
length(unique(g)) == 72L &&
all(c("SIRPG", "TIGIT") %in% g)
}, T2)
stopifnot(length(candidate_tables) >= 1L)
genes <- get_gene(candidate_tables[[1]])
stopifnot(all(vapply(
candidate_tables,
function(d) setequal(get_gene(d), genes),
logical(1)
)))
# 通过SIRPG已确认的统计量定位最终结果列
# 不使用历史134基因筛选结果
extract_metric <- function(pattern, expected) {
for (d in T2) {
g <- get_gene(d)
if (
!length(g) ||
anyDuplicated(g) ||
!all(genes %in% g)
) next
j <- which(grepl(pattern, norm(names(d))))
for (k in j) {
v <- suppressWarnings(
as.numeric(as.character(d[[k]]))
)
val <- v[match("SIRPG", g)]
tol <- max(abs(expected) * 0.005, 1e-9)
if (
length(val) == 1L &&
is.finite(val) &&
abs(val - expected) < tol
) {
ans <- v[match(genes, g)]
if (all(is.finite(ans))) return(ans)
}
}
}
stop("Verified metric unavailable: ", pattern)
}
S2 <- data.frame(
Gene = genes,
log2FC_Tex_vs_TeffTem = extract_metric(
"logfc|log2fc|logfoldchange",
0.9696434
),
P_value = extract_metric(
"pvalue|^p$",
0.0002157102
),
FDR = extract_metric(
"fdr|padj",
0.001678988
),
Tau = extract_metric(
"tau",
0.9553462
),
Peak_cell_type = "T/NK cells"
)
S2 <- S2[order(
-S2$Tau, S2$Gene
), ]
S2$Rank <- seq_len(nrow(S2))
S2 <- S2[, c(
"Rank",
"Gene",
"log2FC_Tex_vs_TeffTem",
"P_value",
"FDR",
"Tau",
"Peak_cell_type"
)]
rownames(S2) <- NULL
stopifnot(
nrow(S2) == 72L,
all(S2$FDR < 0.05),
all(S2$log2FC_Tex_vs_TeffTem > 0),
S2$Gene[1] == "TIGIT",
S2$Gene[2] == "SIRPG"
)
S2
}
S2 <- tryCatch(
make_S2(),
error = function(e) {
record_issue(paste("Table S2:", conditionMessage(e)))
NULL
}
)
# ============================================================
# TABLE S3
# Marker genes and functional signatures
# ============================================================
S3 <- data.frame(
Category = character(),
Signature = character(),
Gene = character(),
Source = character(),
Status = character()
)
add_genes <- function(category, signature, genes,
source, status = "Included") {
genes <- unique(as.character(genes))
genes <- genes[
!is.na(genes) & nzchar(trimws(genes))
]
if (!length(genes)) return(invisible(NULL))
S3 <<- rbind(
S3,
data.frame(
Category = category,
Signature = signature,
Gene = genes,
Source = source,
Status = status
)
)
}
# 3.1 原始R/00_start.R中已核实的marker列表
# 这些是原始可视化marker，而不是重新推定的注释规则
atlas_markers <- c(
"CD3D", "CD3E", "NKG7",
"EPCAM", "KRT14", "TP63",
"CD68", "CD14", "LYZ",
"DCN", "COL1A1",
"MS4A1", "CD79A",
"TPSB2", "CPA3",
"PECAM1", "VWF",
"MZB1", "JCHAIN", "DERL3"
)
tnk_markers <- c(
"CCR7", "SELL", "TCF7",
"CD4", "IL7R",
"FOXP3", "IL2RA", "CTLA4",
"CD8A", "CD8B", "GZMK",
"PDCD1", "HAVCR2",
"NKG7", "GNLY", "KLRD1",
"TRDC", "TRGC1", "CD3D"
)
add_genes(
"Cell-type markers",
"Major cell populations",
atlas_markers,
"Original R/00_start.R",
"Markers used for visualization"
)
add_genes(
"Cell-type markers",
"T/NK subsets",
tnk_markers,
"Original R/00_start.R",
"Markers used for visualization"
)
# 3.2 单细胞耗竭评分
exhaustion_genes <- c(
"PDCD1", "HAVCR2", "LAG3", "TIGIT",
"CTLA4", "TOX", "ENTPD1", "CXCL13"
)
add_genes(
"Single-cell functional signature",
"Exhaustion",
exhaustion_genes,
"Step04C and Step05C"
)
# 3.3 Seurat细胞周期基因集
for (item in c("s_genes04", "g2m_genes04")) {
if (exists(item, envir = E4, inherits = FALSE)) {
add_genes(
"Cell-cycle signature",
if (item == "s_genes04") "S phase" else "G2/M phase",
get(item, envir = E4),
"Seurat cc.genes.updated.2019"
)
} else {
record_issue(paste("Table S3: missing", item))
}
}
# 3.4 自动恢复RDS中实际保存的基因集
find_sets <- function(x, depth = 0L) {
if (depth > 6L || isS4(x)) return(list())
if (is.data.frame(x)) {
g <- get_col(
x,
c("gene", "gene_symbol", "symbol", "genes")
)
s <- get_col(
x,
c("signature", "pathway", "gene_set", "celltype", "set")
)
if (!is.null(g) && !is.null(s)) {
return(split(as.character(g), as.character(s)))
}
return(list())
}
if (!is.list(x)) return(list())
out <- list()
nm <- names(x)
if (is.null(nm)) nm <- as.character(seq_along(x))
for (i in seq_along(x)) {
a <- x[[i]]
if (
is.character(a) &&
length(a) >= 2L &&
length(a) <= 1000L
) {
out <- c(
out,
setNames(list(unique(a)), nm[i])
)
} else if (is.list(a)) {
out <- c(out, find_sets(a, depth + 1L))
}
}
out
}
pick_set <- function(sets, signature, expected) {
hits <- which(
norm(names(sets)) == norm(signature)
)
for (i in hits) {
g <- unique(as.character(sets[[i]]))
g <- g[!is.na(g) & nzchar(g)]
if (length(g) %in% expected) return(g)
}
NULL
}
# 3.5 Hallmark实际基因集
HSETS <- c(
find_sets(J9$Hallmark),
find_sets(H9)
)
hallmark_expected <- list(
HALLMARK_GLYCOLYSIS = c(198L, 200L),
HALLMARK_OXIDATIVE_PHOSPHORYLATION = 200L,
HALLMARK_INTERFERON_GAMMA_RESPONSE = c(196L, 200L),
HALLMARK_FATTY_ACID_METABOLISM = c(155L, 158L)
)
for (nm in names(hallmark_expected)) {
g <- pick_set(
HSETS,
nm,
hallmark_expected[[nm]]
)
if (is.null(g)) {
record_issue(paste("Table S3: missing", nm))
} else {
add_genes(
"Hallmark",
nm,
g,
"MSigDB 2026.1.Hs; Step09D",
"Stored gene-set membership"
)
}
}
# 3.6 Bulk功能程序及T细胞协变量基因集
DSETS <- find_sets(D7)
CSV7 <- c(
read_csv_tables(file.path(
SD, "Step10D_Fix3_20261206_134746"
)),
read_csv_tables(file.path(
SD, "Step10D_20261206_133100"
))
)
for (d in CSV7) {
DSETS <- c(DSETS, find_sets(d))
}
bulk_expected <- c(
Exhaustion = 8L,
Cytotoxicity = 7L,
Antigen_presentation = 8L,
Proliferation = 10L,
CD8_marker = 2L,
Pan_T_marker = 4L
)
for (nm in names(bulk_expected)) {
g <- pick_set(
DSETS,
nm,
bulk_expected[[nm]]
)
if (nm == "Exhaustion" && is.null(g)) {
g <- exhaustion_genes
}
if (is.null(g)) {
record_issue(paste("Table S3: missing bulk", nm))
} else {
stopifnot(!"SIRPG" %in% g)
add_genes(
"Bulk functional signature",
nm,
g,
"Step10D"
)
}
}
# 3.7 原始公开免疫细胞签名Table S7
REF <- file.path(
CP,
"Immune_reference",
"Aging_204802_TableS7.xlsx"
)
if (file.exists(REF)) {
M <- readxl::read_excel(
REF,
col_names = FALSE,
col_types = "text",
.name_repair = "minimal"
)
stopifnot(nrow(M) == 25L)
memberships <- 0L
for (i in 2:nrow(M)) {
nm <- as.character(M[[1]][i])
g <- unlist(
M[i, -1],
use.names = FALSE
)
g <- unique(trimws(
as.character(g[!is.na(g)])
))
g <- g[nzchar(g)]
memberships <- memberships + length(g)
status <- if (nm == "Macrophages M1") {
"Excluded: fewer than five matched genes"
} else {
"Eligible reference signature"
}
add_genes(
"Bulk immune-cell signature",
gsub(".", " ", nm, fixed = TRUE),
g,
"Aging 2023, doi:10.18632/aging.204802, Table S7",
status
)
}
stopifnot(memberships == 643L)
} else {
record_issue("Table S3: original immune signature workbook missing")
}
S3 <- unique(S3)
# ============================================================
# TABLE S4
# Patient-level sensitivity analyses
# ============================================================
# 提取Step04C中的实际统计结果表
# 不提取大型表达矩阵或历史候选筛选结果
E4_NAMES <- ls(E4)
KEEP4 <- E4_NAMES[
grepl(
"04C|sirpg_G1_paired|cycle_sensitivity04",
E4_NAMES,
ignore.case = TRUE
)
]
T4D <- list()
for (nm in KEEP4) {
x <- get(nm, envir = E4)
T4D <- c(
T4D,
get_tables(x, paste0("Discovery/", nm))
)
}
T4V <- get_tables(
V5, "Cross-cohort"
)
T4V <- c(
T4V,
read_csv_tables(file.path(
SD, "Step05C_20261205_235417"
))
)
is_stat_table <- function(d) {
if (
!is.data.frame(d) ||
nrow(d) == 0L ||
nrow(d) > 2000L
) return(FALSE)
nm <- norm(names(d))
has_stat <- any(grepl(
"pvalue|fdr|padj|beta|coefficient|logfc|estimate",
nm
))
has_stat
}
S4D <- Filter(is_stat_table, T4D)
S4V <- Filter(is_stat_table, T4V)
# 核对发现队列与验证队列的关键统计结果
contains_value <- function(tables, target, tol = 1e-5) {
any(vapply(tables, function(d) {
nn <- vapply(d, is.numeric, logical(1))
if (!any(nn)) return(FALSE)
v <- unlist(d[, nn, drop = FALSE])
any(abs(v - target) < tol, na.rm = TRUE)
}, logical(1)))
}
DISC_VERIFIED <- contains_value(
S4D, 0.255726
)
VALID_VERIFIED <- contains_value(
S4V, 0.337161
)
if (!DISC_VERIFIED) {
record_issue("Table S4: primary discovery regression not verified")
}
if (!VALID_VERIFIED) {
record_issue("Table S4: primary validation regression not verified")
}
# 保留非重复结果表
S4 <- c(S4D, S4V)
if (length(S4) > 1L) {
keep <- rep(TRUE, length(S4))
for (i in 2:length(S4)) {
keep[i] <- !any(vapply(
S4[seq_len(i - 1L)],
function(d) identical(d, S4[[i]]),
logical(1)
))
}
S4 <- S4[keep]
}
# ============================================================
# 4. 创建正式Excel工作簿
# ============================================================
WB <- openxlsx::createWorkbook()
titleStyle <- openxlsx::createStyle(
fontName = "Arial",
fontSize = 12,
fontColour = "#17365D",
textDecoration = "bold",
wrapText = TRUE
)
headerStyle <- openxlsx::createStyle(
fontName = "Arial",
fontSize = 10,
fontColour = "#FFFFFF",
fgFill = "#365F91",
textDecoration = "bold",
wrapText = TRUE,
valign = "center"
)
bodyStyle <- openxlsx::createStyle(
fontName = "Arial",
fontSize = 10,
valign = "top"
)
sectionStyle <- openxlsx::createStyle(
fontName = "Arial",
fontSize = 10,
textDecoration = "bold",
fgFill = "#DCE6F1"
)
scientificStyle <- openxlsx::createStyle(
numFmt = "0.000E+00"
)
numericStyle <- openxlsx::createStyle(
numFmt = "0.000000"
)
titles <- c(
"Table S1. Clinical characteristics and sample annotations of the discovery cohorts",
"Table S2. Patient-level differential expression and prioritization of exhaustion-associated candidate genes",
"Table S3. Marker genes and functional signatures used in the analyses",
"Table S4. Patient-level sensitivity analyses of SIRPG-associated exhaustion features"
)
for (i in 1:4) {
sh <- paste("Table S", i, sep = "")
openxlsx::addWorksheet(
WB,
sh,
gridLines = FALSE
)
openxlsx::writeData(
WB, sh, titles[i],
startRow = 1
)
openxlsx::mergeCells(
WB, sh,
cols = 1:8,
rows = 1:2
)
openxlsx::addStyle(
WB, sh, titleStyle,
rows = 1:2,
cols = 1:8,
gridExpand = TRUE
)
}
write_block <- function(sheet, d, row = 4L) {
if (is.null(d)) {
openxlsx::writeData(
WB, sheet,
"Source extraction incomplete; see export audit.",
startRow = row
)
return(row + 3L)
}
d <- as.data.frame(d)
for (j in seq_along(d)) {
if (is.factor(d[[j]])) {
d[[j]] <- as.character(d[[j]])
}
if (is.list(d[[j]])) {
d[[j]] <- vapply(
d[[j]],
function(x) paste(x, collapse = "; "),
character(1)
)
}
}
openxlsx::writeData(
WB, sheet, d,
startRow = row,
headerStyle = headerStyle,
keepNA = TRUE,
na.string = "NA"
)
if (nrow(d)) {
rr <- seq.int(
row + 1L,
row + nrow(d)
)
openxlsx::addStyle(
WB, sheet, bodyStyle,
rows = rr,
cols = seq_len(ncol(d)),
gridExpand = TRUE,
stack = TRUE
)
pcols <- which(grepl(
"pvalue|fdr|padj",
norm(names(d))
))
if (length(pcols)) {
openxlsx::addStyle(
WB, sheet, scientificStyle,
rows = rr,
cols = pcols,
gridExpand = TRUE,
stack = TRUE
)
}
nc <- which(vapply(
d, is.numeric, logical(1)
))
nc <- setdiff(nc, pcols)
nc <- nc[vapply(
d[nc],
function(x) any(
abs(x - round(x)) > 1e-8,
na.rm = TRUE
),
logical(1)
)]
if (length(nc)) {
openxlsx::addStyle(
WB, sheet, numericStyle,
rows = rr,
cols = nc,
gridExpand = TRUE,
stack = TRUE
)
}
}
openxlsx::setColWidths(
WB, sheet,
cols = seq_len(ncol(d)),
widths = pmin(
45,
pmax(13, nchar(names(d)) + 3)
)
)
openxlsx::setRowHeights(
WB, sheet, rows = row, heights = 30
)
row + nrow(d) + 3L
}
# 写入Table S1-S3
write_block("Table S1", S1)
write_block("Table S2", S2)
write_block("Table S3", S3)
openxlsx::setColWidths(
WB, "Table S3",
cols = 1:5,
widths = c(32, 46, 16, 60, 42)
)
for (sh in c("Table S1", "Table S2", "Table S3")) {
openxlsx::freezePane(
WB, sh, firstActiveRow = 5
)
}
# Table S4包含多个敏感性分析结果区块
row4 <- 4L
if (length(S4)) {
for (i in seq_along(S4)) {
openxlsx::writeData(
WB, "Table S4",
paste0("Analysis ", i, ": ", names(S4)[i]),
startRow = row4
)
openxlsx::addStyle(
WB, "Table S4",
sectionStyle,
rows = row4,
cols = 1:8,
gridExpand = TRUE
)
row4 <- write_block(
"Table S4",
S4[[i]],
row = row4 + 1L
)
}
} else {
record_issue("Table S4: no statistical tables recovered")
}
# ============================================================
# 5. 完整性审核
# ============================================================
checks <- c(
S1_20_samples =
!is.null(S1) && nrow(S1) == 20L,
S1_10_patients =
!is.null(S1) &&
length(unique(S1$Patient_ID)) == 10L,
S2_72_genes =
!is.null(S2) && nrow(S2) == 72L,
S2_SIRPG_rank2 =
!is.null(S2) && S2$Gene[2] == "SIRPG",
S3_8_exhaustion_genes =
sum(
S3$Category == "Single-cell functional signature" &
S3$Signature == "Exhaustion"
) == 8L,
S3_4_Hallmark_sets =
length(unique(
S3$Signature[S3$Category == "Hallmark"]
)) == 4L,
S3_6_bulk_functional_sets =
length(unique(
S3$Signature[S3$Category == "Bulk functional signature"]
)) == 6L,
S3_24_reference_immune_sets =
length(unique(
S3$Signature[S3$Category == "Bulk immune-cell signature"]
)) == 24L,
S4_discovery_verified =
DISC_VERIFIED,
S4_validation_verified =
VALID_VERIFIED
)
COMPLETE <- all(checks) && length(ISSUES) == 0L
# ============================================================
# 6. 保存到指定投稿目录
# 不覆盖既有投稿文件
# ============================================================
OUTPUT <- file.path(
OUT,
if (COMPLETE) {
"Supplementary_Tables.xlsx"
} else {
paste0("Supplementary_Tables_INCOMPLETE_", STAMP, ".xlsx")
}
)
if (file.exists(OUTPUT)) {
OUTPUT <- sub(
"\\.xlsx$",
paste0("_", STAMP, ".xlsx"),
OUTPUT
)
}
openxlsx::saveWorkbook(
WB,
OUTPUT,
overwrite = FALSE
)
stopifnot(
file.exists(OUTPUT),
file.info(OUTPUT)$size > 0,
length(openxlsx::getSheetNames(OUTPUT)) == 4L
)
# ============================================================
# 7. RESULT SUMMARY
# ============================================================
SUMMARY <- capture.output({
cat("========================================\n")
cat("STEP 12A | SUPPLEMENTARY TABLES\n")
cat("========================================\n")
cat("\n[1] Table S1\n")
if (!is.null(S1)) {
cat("Patients:", length(unique(S1$Patient_ID)), "\n")
cat("Samples:", nrow(S1), "\n")
cat("T/NK cells:", sum(S1$TNK_cells), "\n")
cat("CD8 T cells:", sum(S1$CD8_T_cells), "\n")
}
cat("\n[2] Table S2\n")
if (!is.null(S2)) {
cat("Candidates:", nrow(S2), "\n")
print(head(S2, 5), row.names = FALSE)
}
cat("\n[3] Table S3\n")
print(table(S3$Category))
cat("\nGene-set membership counts:\n")
print(aggregate(
Gene ~ Category + Signature,
data = S3,
FUN = length
), row.names = FALSE)
cat("\n[4] Table S4\n")
cat("Statistical tables:", length(S4), "\n")
cat("Discovery regression verified:", DISC_VERIFIED, "\n")
cat("Validation regression verified:", VALID_VERIFIED, "\n")
if (length(S4)) {
print(data.frame(
Analysis = names(S4),
Rows = vapply(S4, nrow, integer(1))
), row.names = FALSE)
}
cat("\n[5] Final checks\n")
print(checks)
cat(
"Passed:",
sum(checks), "/", length(checks), "\n"
)
cat("\n[6] Outstanding issues\n")
if (length(ISSUES)) {
cat(ISSUES, sep = "\n")
} else {
cat("None\n")
}
cat("\n[7] Final output\n")
cat("Complete:", COMPLETE, "\n")
cat("Excel workbook:", OUTPUT, "\n")
cat("New statistical analyses: FALSE\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
SUMMARY,
file.path(
OUT,
paste0("Supplementary_Tables_Audit_", STAMP, ".txt")
)
)
cat(paste(SUMMARY, collapse = "\n"), "\n")
gc(verbose = FALSE)
shell.exec(normalizePath(OUT))
# ============================================================
