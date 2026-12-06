# Provenance: RStudio history: Step10A_007.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Historical bulk input audit.
# SIRPG | Step 10A
# Bulk transcriptome and clinical data audit
# Figure 7 and survival analysis
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
RD <- file.path(ROOT, "分析结果", "RData")
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
SD10A <- file.path(
REV, "Source_Data", paste0("Step10A_", STAMP)
)
dir.create(SD10A, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(ROOT), dir.exists(RD))
# ============================================================
# 1. 查找历史Bulk及临床数据
# ============================================================
cat("Scanning historical data files...\n")
all_files10A <- list.files(
ROOT,
recursive = TRUE,
full.names = TRUE,
all.files = FALSE
)
all_files10A <- gsub("\\\\", "/", all_files10A)
all_files10A <- all_files10A[
!grepl(
"/(Biology_revision|R_temp|R_library|R_packages|renv|nichenetr-master|\\.git)/",
all_files10A,
ignore.case = TRUE
)
]
data_pattern10A <- paste(
"TCGA|GSE53625|ssGSEA|GSVA",
"survival|clinical|bulk|phenotype",
"prognos|immune.?score|infiltration",
"signature|xCell|CIBERSORT",
"生存|临床|浸润|表达谱|预后",
sep = "|"
)
data_ext10A <- paste0(
"\\.(rds|rdata|rda|csv|tsv|txt|",
"gmt|xlsx|xls|json|maf|soft|gct|gz|zip)$"
)
bulk_files10A <- all_files10A[
grepl(
data_pattern10A,
all_files10A,
ignore.case = TRUE
) &
grepl(
data_ext10A,
all_files10A,
ignore.case = TRUE
)
]
bulk_files10A <- unique(bulk_files10A)
bulk_inventory10A <- data.frame(
file = bulk_files10A,
filename = basename(bulk_files10A),
size_MB = round(
file.info(bulk_files10A)$size / 1024^2,
3
),
stringsAsFactors = FALSE
)
bulk_inventory10A$cohort <- ifelse(
grepl("TCGA", bulk_files10A, ignore.case = TRUE),
"TCGA",
ifelse(
grepl("GSE53625", bulk_files10A, ignore.case = TRUE),
"GSE53625",
"Other"
)
)
# ============================================================
# 2. 检查RData目录中的历史分析对象
# ============================================================
rdata_files10A <- list.files(
RD,
recursive = TRUE,
full.names = TRUE,
pattern = "\\.(rds|rda|rdata)$",
ignore.case = TRUE
)
rdata_inventory10A <- data.frame(
file = rdata_files10A,
filename = basename(rdata_files10A),
size_MB = round(
file.info(rdata_files10A)$size / 1024^2,
3
)
)
cat("\nHistorical RData objects:\n")
print(
rdata_inventory10A[, c("filename", "size_MB")],
row.names = FALSE
)
# ============================================================
# 3. 读取候选R对象结构
#
# 每次只读取一个对象
# 不覆盖Global Environment中的变量
# 不读取大型单细胞对象
# ============================================================
describe_object10A <- function(x, object_name, depth = 0L) {
cat("\nOBJECT:", object_name, "\n")
cat("Class:", paste(class(x), collapse = "/"), "\n")
if (!is.null(dim(x))) {
cat("Dimensions:", paste(dim(x), collapse = " x "), "\n")
cat("Row names:\n")
print(head(rownames(x), 8))
cat("Column names:\n")
print(head(colnames(x), 30))
cat("SIRPG in row names:",
"SIRPG" %in% rownames(x), "\n")
cat("SIRPG in column names:",
"SIRPG" %in% colnames(x), "\n")
cat("Duplicated row names:",
sum(duplicated(rownames(x))), "\n")
cat("Duplicated column names:",
sum(duplicated(colnames(x))), "\n")
}
if (is.data.frame(x)) {
cat("Column classes:\n")
print(head(vapply(
x,
function(z) paste(class(z), collapse = "/"),
character(1)
), 40))
clinical_cols <- grep(
paste(
"patient|sample|barcode|histolog|stage",
"survival|status|event|death|follow",
"OS|DFS|DSS|PFS|PFI|age|gender|sex",
"CD8|exhaust|SIRPG",
sep = "|"
),
names(x),
value = TRUE,
ignore.case = TRUE
)
cat("Relevant clinical/expression columns:\n")
print(head(clinical_cols, 50))
if (length(clinical_cols) > 0L) {
preview_cols <- head(clinical_cols, 12)
print(utils::head(
x[, preview_cols, drop = FALSE],
3
))
}
} else if (
is.matrix(x) &&
is.numeric(x)
) {
z <- x[
seq_len(min(100L, nrow(x))),
seq_len(min(20L, ncol(x))),
drop = FALSE
]
z <- z[is.finite(z)]
if (length(z) > 0L) {
cat("Example numeric quantiles:\n")
print(stats::quantile(
z,
c(0, 0.25, 0.5, 0.75, 1)
))
}
if ("SIRPG" %in% rownames(x)) {
cat("SIRPG example expression:\n")
print(head(x["SIRPG", ], 8))
}
} else if (
is.list(x) &&
depth < 1L &&
!inherits(x, "Seurat")
) {
cat("List names:\n")
print(head(names(x), 40))
for (i in seq_len(min(length(x), 15L))) {
nm <- if (
!is.null(names(x)) &&
nzchar(names(x)[i])
) {
names(x)[i]
} else {
paste0("Element_", i)
}
describe_object10A(
x[[i]],
nm,
depth = depth + 1L
)
}
} else {
utils::str(
x,
max.level = 1,
list.len = 6,
vec.len = 5
)
}
}
candidate_r10A <- bulk_inventory10A[
grepl(
"\\.(rds|rda|rdata)$",
bulk_inventory10A$file,
ignore.case = TRUE
),
,
drop = FALSE
]
# 限制单个对象的压缩文件大小
# 大于150 MB的文件仅记录路径，下一步单独读取
inspect_r10A <- candidate_r10A[
is.finite(candidate_r10A$size_MB) &
candidate_r10A$size_MB <= 150,
,
drop = FALSE
]
inspect_r10A <- inspect_r10A[
order(
inspect_r10A$cohort == "Other",
inspect_r10A$size_MB
),
,
drop = FALSE
]
inspect_r10A <- head(inspect_r10A, 20)
audit_one_R10A <- function(path) {
capture.output({
cat("\n========================================\n")
cat("FILE:", path, "\n")
cat("========================================\n")
tryCatch({
if (grepl("\\.rds$", path, ignore.case = TRUE)) {
x <- readRDS(path)
describe_object10A(
x,
basename(path)
)
rm(x)
} else {
e <- new.env(parent = emptyenv())
object_names <- load(
path,
envir = e
)
cat("Saved objects:\n")
print(object_names)
for (nm in head(object_names, 20)) {
describe_object10A(
get(nm, envir = e),
nm
)
}
rm(e)
}
}, error = function(err) {
cat("READ ERROR:", conditionMessage(err), "\n")
})
gc(verbose = FALSE)
})
}
R_audit10A <- lapply(
inspect_r10A$file,
audit_one_R10A
)
# ============================================================
# 4. 检查文本类表达矩阵及临床文件
# 仅查看文件头，不读完整大型矩阵
# ============================================================
text_candidates10A <- bulk_inventory10A[
grepl(
"\\.(csv|tsv|txt|gmt|soft|gct)(\\.gz)?$",
bulk_inventory10A$file,
ignore.case = TRUE
),
,
drop = FALSE
]
text_candidates10A <- text_candidates10A[
order(
text_candidates10A$cohort == "Other",
text_candidates10A$size_MB
),
,
drop = FALSE
]
text_candidates10A <- head(
text_candidates10A, 35
)
inspect_header10A <- function(path) {
capture.output({
cat("\nFILE:", path, "\n")
tryCatch({
con <- if (
grepl("\\.gz$", path, ignore.case = TRUE)
) {
gzfile(path, open = "rt")
} else {
file(path, open = "rt")
}
z <- tryCatch(
readLines(
con,
n = 5,
warn = FALSE
),
finally = close(con)
)
cat(
substr(z, 1, 1000),
sep = "\n"
)
if (length(z) > 0L) {
cat("\nFirst-line tab-separated fields:",
length(strsplit(z[1], "\t")[[1]]),
"\n")
cat("First-line comma-separated fields:",
length(strsplit(z[1], ",")[[1]]),
"\n")
}
}, error = function(err) {
cat("READ ERROR:", conditionMessage(err), "\n")
})
})
}
text_audit10A <- lapply(
text_candidates10A$file,
inspect_header10A
)
# ============================================================
# 5. Excel临床文件检查
# 仅读取工作表名称与前3行
# ============================================================
excel_candidates10A <- bulk_inventory10A[
grepl(
"\\.(xlsx|xls)$",
bulk_inventory10A$file,
ignore.case = TRUE
),
,
drop = FALSE
]
excel_candidates10A <- head(
excel_candidates10A, 15
)
excel_audit10A <- list()
if (requireNamespace("readxl", quietly = TRUE)) {
excel_audit10A <- lapply(
excel_candidates10A$file,
function(path) {
capture.output({
cat("\nFILE:", path, "\n")
tryCatch({
sheets <- readxl::excel_sheets(path)
cat("Sheets:\n")
print(sheets)
for (s in head(sheets, 5)) {
z <- readxl::read_excel(
path,
sheet = s,
n_max = 3
)
cat("\nSheet:", s, "\n")
print(names(z))
print(as.data.frame(z))
}
}, error = function(err) {
cat("READ ERROR:",
conditionMessage(err), "\n")
})
})
}
)
}
# ============================================================
# 6. 查找历史Figure 7脚本与基因集定义
# ============================================================
scripts10A <- all_files10A[
grepl(
"\\.(r|rmd|rhistory)$",
all_files10A,
ignore.case = TRUE
)
]
search_pattern10A <- paste(
"ssgseaParam|ssgsea|gsva\\(",
"GSE53625|TCGA|coxph\\(",
"survfit\\(|Surv\\(",
"ppcor|pcor|partial.*cor",
"Exhaustion.*c\\(",
"Cytotoxic.*c\\(",
"Proliferation.*c\\(",
sep = "|"
)
find_code10A <- function(path) {
sz <- file.info(path)$size
if (!is.finite(sz) || sz > 5e6) {
return(NULL)
}
z <- tryCatch(
readLines(path, warn = FALSE, encoding = "UTF-8"),
error = function(e) character(0)
)
if (!length(z)) {
return(NULL)
}
z <- iconv(z, from = "UTF-8", to = "UTF-8", sub = "")
hits <- grep(
search_pattern10A,
z,
ignore.case = TRUE
)
if (!length(hits)) {
return(NULL)
}
hits <- head(hits, 30)
idx <- sort(unique(unlist(lapply(
hits,
function(i) {
seq(max(1, i - 3), min(length(z), i + 3))
}
))))
data.frame(
file = path,
line = idx,
code = z[idx]
)
}
code_list10A <- Filter(
Negate(is.null),
lapply(scripts10A, find_code10A)
)
code_hits10A <- if (length(code_list10A)) {
do.call(rbind, code_list10A)
} else {
data.frame(
file = character(),
line = integer(),
code = character()
)
}
# ============================================================
# 7. 查找第一版Figure 7及生存分析图件
# ============================================================
old_figure10A <- all_files10A[
grepl(
"\\.(pdf|tif|png|ai)$",
all_files10A,
ignore.case = TRUE
) &
grepl(
"/Main/7/|fig(ure)?[ _.-]*7|survival|prognos|生存",
all_files10A,
ignore.case = TRUE
)
]
# ============================================================
# 8. 临床及生存分析R包环境
# 不安装、不更新
# ============================================================
pkgs10A <- c(
"survival",
"survminer",
"GSVA",
"GSEABase",
"ppcor",
"limma",
"edgeR",
"readxl",
"GEOquery",
"TCGAbiolinks",
"Biobase",
"data.table",
"ggplot2",
"patchwork"
)
installed10A <- vapply(
pkgs10A,
requireNamespace,
quietly = TRUE,
FUN.VALUE = logical(1)
)
package_audit10A <- data.frame(
package = pkgs10A,
installed = installed10A,
version = vapply(
pkgs10A,
function(p) {
if (requireNamespace(p, quietly = TRUE)) {
as.character(packageVersion(p))
} else {
NA_character_
}
},
character(1)
)
)
# ============================================================
# 9. 保存检查结果
# ============================================================
write.csv(
bulk_inventory10A,
file.path(SD10A, "Bulk_file_inventory.csv"),
row.names = FALSE
)
write.csv(
rdata_inventory10A,
file.path(SD10A, "RData_inventory.csv"),
row.names = FALSE
)
write.csv(
code_hits10A,
file.path(SD10A, "Historical_code_hits.csv"),
row.names = FALSE
)
write.csv(
package_audit10A,
file.path(SD10A, "Package_audit.csv"),
row.names = FALSE
)
writeLines(
c(unlist(R_audit10A), ""),
file.path(SD10A, "R_object_audit.txt")
)
writeLines(
c(unlist(text_audit10A), ""),
file.path(SD10A, "Text_header_audit.txt")
)
writeLines(
c(unlist(excel_audit10A), ""),
file.path(SD10A, "Excel_audit.txt")
)
writeLines(
old_figure10A,
file.path(SD10A, "Original_figure_files.txt")
)
checks10A <- c(
root_exists = dir.exists(ROOT),
RData_exists = dir.exists(RD),
files_scanned = length(all_files10A) > 0L,
inventory_saved = file.exists(
file.path(SD10A, "Bulk_file_inventory.csv")
),
R_object_audit_saved = file.exists(
file.path(SD10A, "R_object_audit.txt")
),
survival_available = requireNamespace(
"survival", quietly = TRUE
)
)
checkpoint10A <- file.path(
CP,
paste0("SIRPG_Step10A_", STAMP, ".rds")
)
saveRDS(
list(
bulk_inventory = bulk_inventory10A,
RData_inventory = rdata_inventory10A,
inspected_R_files = inspect_r10A,
R_audit = R_audit10A,
text_files = text_candidates10A,
text_audit = text_audit10A,
excel_audit = excel_audit10A,
historical_code = code_hits10A,
original_figures = old_figure10A,
package_audit = package_audit10A,
checks = checks10A,
source_data = SD10A,
session = sessionInfo()
),
checkpoint10A
)
# ============================================================
# 10. RESULT SUMMARY
# ============================================================
summary10A <- capture.output({
cat("========================================\n")
cat("STEP 10A | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Bulk and clinical files\n")
cat("Total scanned files:", length(all_files10A), "\n")
cat("Candidate data files:", nrow(bulk_inventory10A), "\n")
print(table(bulk_inventory10A$cohort))
cat("\nTCGA candidates:\n")
print(
head(
bulk_inventory10A[
bulk_inventory10A$cohort == "TCGA",
c("file", "size_MB")
],
40
),
row.names = FALSE
)
cat("\nGSE53625 candidates:\n")
print(
head(
bulk_inventory10A[
bulk_inventory10A$cohort == "GSE53625",
c("file", "size_MB")
],
40
),
row.names = FALSE
)
cat("\n[2] Historical RData objects\n")
print(
rdata_inventory10A[, c("filename", "size_MB")],
row.names = FALSE
)
cat("\n[3] Candidate R object structures\n")
cat("Inspected:", nrow(inspect_r10A), "\n")
for (z in R_audit10A) {
cat(head(z, 45), sep = "\n")
cat("\n")
}
cat("\n[4] Text file headers\n")
for (z in head(text_audit10A, 20)) {
cat(head(z, 4), sep = "\n")
cat("\n")
}
cat("\n[5] Excel clinical files\n")
if (length(excel_audit10A) > 0L) {
for (z in excel_audit10A) {
cat(head(z, 30), sep = "\n")
}
} else {
cat("No Excel files inspected.\n")
}
cat("\n[6] Historical scripts\n")
cat("Scripts scanned:", length(scripts10A), "\n")
cat(
"Relevant scripts:",
length(unique(code_hits10A$file)),
"\n"
)
print(unique(code_hits10A$file))
cat("\nCode excerpts:\n")
print(
head(code_hits10A, 30),
row.names = FALSE
)
cat("\n[7] Original Figure 7 files\n")
cat(head(old_figure10A, 30), sep = "\n")
cat("\n[8] Package environment\n")
print(package_audit10A, row.names = FALSE)
cat("\n[9] Checks\n")
print(checks10A)
cat("\n[10] Saved files\n")
cat("Checkpoint:", checkpoint10A, "\n")
cat("Source Data:", SD10A, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary10A,
file.path(SD10A, "RESULT_SUMMARY.txt")
)
cat(paste(summary10A, collapse = "\n"), "\n")
gc(verbose = FALSE)
# ============================================================
