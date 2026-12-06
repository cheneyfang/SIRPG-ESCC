# Provenance: RStudio history: Step10B_008.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Reconstruction of primary TCGA ESCC and GSE53625 cohorts.
# SIRPG | Step 10B
# TCGA and GSE53625 cohort reconstruction
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
RD <- file.path(ROOT, "分析结果", "RData")
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
TC <- file.path(ROOT, "数据集", "Bulk", "TCGA-ESCC")
GE <- file.path(ROOT, "数据集", "Bulk", "GSE53625")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
SD10B <- file.path(
REV, "Source_Data", paste0("Step10B_", STAMP)
)
dir.create(SD10B, recursive = TRUE, showWarnings = FALSE)
# ============================================================
# 1. 读取TCGA原始临床和生存数据
# ============================================================
read_tsv10B <- function(path) {
con <- gzfile(path, open = "rt")
on.exit(close(con), add = TRUE)
read.delim(
con,
check.names = FALSE,
stringsAsFactors = FALSE,
quote = "",
comment.char = "",
na.strings = c("", "NA", "[Not Available]")
)
}
clin10B <- read_tsv10B(
file.path(TC, "TCGA-ESCA.clinical.tsv.gz")
)
surv10B <- read_tsv10B(
file.path(TC, "TCGA-ESCA.survival.tsv.gz")
)
Xold10B <- readRDS(
file.path(RD, "TCGA_expr_symbol.rds")
)
Iold10B <- readRDS(
file.path(RD, "TCGA_immune_analysis.rds")
)$ssgsea
Mold10B <- readRDS(
file.path(RD, "TCGA_malignancy_scores.rds")
)
oldOS10B <- readRDS(
file.path(RD, "TCGA_SIRPG_survival.rds")
)
stopifnot(
all(c("sample", "disease_type") %in% names(clin10B)),
all(c("sample", "OS.time", "OS") %in% names(surv10B)),
"SIRPG" %in% rownames(Xold10B),
ncol(Xold10B) == 99L
)
clin10B$patient_id <- substr(
clin10B$sample, 1, 12
)
surv10B$patient_id <- substr(
surv10B$sample, 1, 12
)
# ============================================================
# 2. 核查历史99个样本
# ============================================================
sample_type10B <- function(x) {
z <- substr(x, 14, 15)
ifelse(
z == "01", "Primary tumor",
ifelse(
z == "11", "Adjacent normal",
ifelse(
z == "06", "Metastatic",
paste0("Other_", z)
)
)
)
}
old_sample10B <- data.frame(
sample = colnames(Xold10B),
patient = substr(colnames(Xold10B), 1, 12),
sample_type = sample_type10B(colnames(Xold10B))
)
old_sample10B$duplicate_patient <-
duplicated(old_sample10B$patient) |
duplicated(old_sample10B$patient, fromLast = TRUE)
cat("\nHistorical sample types:\n")
print(table(old_sample10B$sample_type))
cat("\nRepeated patients:\n")
print(
old_sample10B[old_sample10B$duplicate_patient, ],
row.names = FALSE
)
cat("\nHistorical survival sample types:\n")
print(table(sample_type10B(rownames(oldOS10B))))
# ============================================================
# 3. 根据原始临床记录确认ESCC患者
# ============================================================
clean_values10B <- function(x) {
z <- trimws(as.character(x))
unique(z[
!is.na(z) &
!tolower(z) %in% c(
"", "na", "unknown", "not reported",
"not available", "[not available]",
"[not applicable]", "not applicable"
)
])
}
get_values10B <- function(d, field) {
if (!field %in% names(d)) {
return(character(0))
}
clean_values10B(d[[field]])
}
collapse10B <- function(x) {
paste(x, collapse = " | ")
}
clin_groups10B <- split(
clin10B,
clin10B$patient_id
)
histology10B <- do.call(rbind, lapply(
names(clin_groups10B),
function(pid) {
d <- clin_groups10B[[pid]]
disease <- get_values10B(d, "disease_type")
diagnosis <- get_values10B(
d, "primary_diagnosis.diagnoses"
)
morphology <- get_values10B(
d, "morphology.diagnoses"
)
site <- get_values10B(d, "primary_site")
sq_disease <- length(disease) > 0L &&
all(tolower(disease) == "squamous cell neoplasms")
# 已知明确非鳞癌诊断则排除
discordant <- any(grepl(
"adenocarcinoma|adenosquamous|small cell|neuroendocrine",
diagnosis,
ignore.case = TRUE
))
esophagus <- length(site) > 0L &&
all(grepl(
"esophag|oesophag",
site,
ignore.case = TRUE
))
data.frame(
patient = pid,
disease_type = collapse10B(disease),
diagnosis = collapse10B(diagnosis),
morphology = collapse10B(morphology),
primary_site = collapse10B(site),
eligible_ESCC =
sq_disease & esophagus & !discordant
)
}
))
escc_patients10B <- histology10B$patient[
histology10B$eligible_ESCC
]
cat("\nESCC clinical patients:",
length(escc_patients10B), "\n")
# ============================================================
# 4. 原始TPM表达矩阵
# 保留文件原有数值尺度，禁止重复log转换
# ============================================================
cat("\nReading original STAR TPM matrix...\n")
raw_tpm10B <- read_tsv10B(
file.path(TC, "TCGA-ESCA.star_tpm.tsv.gz")
)
stopifnot(
"Ensembl_ID" %in% names(raw_tpm10B),
!anyDuplicated(raw_tpm10B$Ensembl_ID)
)
raw_ids10B <- setdiff(
names(raw_tpm10B),
"Ensembl_ID"
)
stopifnot(
all(grepl("^TCGA-", raw_ids10B))
)
raw_samples10B <- data.frame(
sample = raw_ids10B,
patient = substr(raw_ids10B, 1, 12),
sample_type = sample_type10B(raw_ids10B)
)
raw_samples10B$eligible_histology <-
raw_samples10B$patient %in% escc_patients10B
raw_samples10B$eligible_primary <-
raw_samples10B$eligible_histology &
raw_samples10B$sample_type == "Primary tumor"
candidate10B <- raw_samples10B[
raw_samples10B$eligible_primary,
,
drop = FALSE
]
# 同一患者多个原发样本时：
# 固定按barcode排序选择，不根据SIRPG或生存结果选择
candidate10B <- candidate10B[
order(candidate10B$patient, candidate10B$sample),
]
selected10B <- candidate10B[
!duplicated(candidate10B$patient),
]
selected10B$in_historical_matrix <-
selected10B$sample %in% colnames(Xold10B)
stopifnot(
nrow(selected10B) > 0L,
!anyDuplicated(selected10B$patient),
all(selected10B$sample_type == "Primary tumor")
)
raw_samples10B$selected <-
raw_samples10B$sample %in% selected10B$sample
# ============================================================
# 5. Ensembl转换为Gene Symbol
# 优先重建完整的原发肿瘤队列
# ============================================================
mapping_packages10B <- c(
"AnnotationDbi",
"org.Hs.eg.db",
"GSVA",
"GSEABase"
)
mapping_audit10B <- data.frame(
package = mapping_packages10B,
installed = vapply(
mapping_packages10B,
requireNamespace,
quietly = TRUE,
FUN.VALUE = logical(1)
)
)
mapping_ready10B <- all(
mapping_audit10B$installed[1:2]
)
X10B <- NULL
gene_mapping10B <- data.frame()
mapping_error10B <- NULL
mapping_comparison10B <- data.frame()
if (mapping_ready10B) {
X10B <- tryCatch({
db <- getExportedValue(
"org.Hs.eg.db",
"org.Hs.eg.db"
)
ens <- sub(
"\\.[0-9]+$", "",
raw_tpm10B$Ensembl_ID
)
valid_keys <- intersect(
unique(ens),
AnnotationDbi::keys(db, keytype = "ENSEMBL")
)
symbol <- AnnotationDbi::mapIds(
db,
keys = valid_keys,
column = "SYMBOL",
keytype = "ENSEMBL",
multiVals = "asNA"
)
mapped_symbol <- unname(symbol[ens])
xx <- as.matrix(
raw_tpm10B[
, selected10B$sample,
drop = FALSE
]
)
storage.mode(xx) <- "double"
finite_row <- rowSums(!is.finite(xx)) == 0
keep <- !is.na(mapped_symbol) &
nzchar(mapped_symbol) &
finite_row
gene_mapping10B <- data.frame(
ensembl = raw_tpm10B$Ensembl_ID,
symbol = mapped_symbol,
finite_expression = finite_row,
mean_expression = rowMeans(xx),
mapped = keep
)
# 同一Symbol对应多条Ensembl记录时，
# 固定保留肿瘤队列中平均表达最高的一条。
# 不利用相关性、P值或生存结果选取记录。
idx <- which(keep)
idx <- idx[order(
mapped_symbol[idx],
-gene_mapping10B$mean_expression[idx],
raw_tpm10B$Ensembl_ID[idx]
)]
idx <- idx[
!duplicated(mapped_symbol[idx])
]
gene_mapping10B$selected <- FALSE
gene_mapping10B$selected[idx] <- TRUE
out <- xx[idx, , drop = FALSE]
rownames(out) <- mapped_symbol[idx]
colnames(out) <- selected10B$sample
stopifnot(
"SIRPG" %in% rownames(out),
!anyDuplicated(rownames(out)),
all(is.finite(out))
)
out
}, error = function(e) {
mapping_error10B <<- conditionMessage(e)
NULL
})
}
# 比较新旧SIRPG表达及数值尺度
if (!is.null(X10B)) {
common10B <- intersect(
colnames(X10B),
colnames(Xold10B)
)
x_new <- as.numeric(
X10B["SIRPG", common10B]
)
x_old <- as.numeric(
Xold10B["SIRPG", common10B]
)
if (length(common10B) >= 3L) {
mapping_comparison10B <- data.frame(
common_samples = length(common10B),
spearman = cor(
x_new, x_old,
method = "spearman"
),
max_abs_difference = max(
abs(x_new - x_old)
),
max_difference_log2_new_plus1 =
if (all(x_new >= 0)) {
max(abs(log2(x_new + 1) - x_old))
} else {
NA_real_
},
max_difference_log2_old_plus1 =
if (all(x_old >= 0)) {
max(abs(x_new - log2(x_old + 1)))
} else {
NA_real_
}
)
}
}
# ============================================================
# 6. 保留历史矩阵中的正确原发肿瘤子集
# 仅作为复算原稿结果的敏感性分析
# ============================================================
old_primary10B <- old_sample10B[
old_sample10B$sample_type == "Primary tumor" &
old_sample10B$patient %in% escc_patients10B,
]
old_primary10B <- old_primary10B[
order(old_primary10B$patient, old_primary10B$sample),
]
old_primary10B <- old_primary10B[
!duplicated(old_primary10B$patient),
]
Xold_primary10B <- Xold10B[
, old_primary10B$sample,
drop = FALSE
]
Iold_primary10B <- Iold10B[
, old_primary10B$sample,
drop = FALSE
]
Mold_primary10B <- Mold10B[
, old_primary10B$sample,
drop = FALSE
]
# ============================================================
# 7. TCGA生存及临床变量
# 患者级记录必须一致
# ============================================================
num10B <- function(x) {
suppressWarnings(as.numeric(as.character(x)))
}
unique_num10B <- function(x) {
z <- unique(num10B(x))
z <- z[is.finite(z)]
if (length(z) == 1L) z else NA_real_
}
unique_text10B <- function(x) {
z <- clean_values10B(x)
if (length(z) == 1L) z else NA_character_
}
safe_clin10B <- function(d, field, numeric = FALSE) {
if (!field %in% names(d)) {
return(if (numeric) NA_real_ else NA_character_)
}
if (numeric) {
unique_num10B(d[[field]])
} else {
unique_text10B(d[[field]])
}
}
surv_groups10B <- split(
surv10B,
surv10B$patient_id
)
TCGA_survival10B <- do.call(rbind, lapply(
seq_len(nrow(selected10B)),
function(i) {
pid <- selected10B$patient[i]
sid <- selected10B$sample[i]
cs <- clin_groups10B[[pid]]
ss <- surv_groups10B[[pid]]
if (is.null(ss)) {
ss <- surv10B[0, , drop = FALSE]
}
# 临床变量优先使用实际选中的样本记录
cs_exact <- cs[
cs$sample == sid,
,
drop = FALSE
]
if (nrow(cs_exact) > 0L) {
cs_use <- cs_exact
} else {
cs_use <- cs
}
time <- unique_num10B(ss$OS.time)
event <- unique_num10B(ss$OS)
# 记录患者不同样本的生存值是否冲突
time_values <- unique(num10B(ss$OS.time))
event_values <- unique(num10B(ss$OS))
time_values <- time_values[is.finite(time_values)]
event_values <- event_values[is.finite(event_values)]
data.frame(
patient = pid,
sample = sid,
OS_time_original = time,
OS_event = event,
survival_records = nrow(ss),
survival_conflict =
length(time_values) > 1L |
length(event_values) > 1L,
Age = safe_clin10B(
cs_use, "age_at_index.demographic", TRUE
),
Sex = safe_clin10B(
cs_use, "gender.demographic"
),
Stage = safe_clin10B(
cs_use, "ajcc_pathologic_stage.diagnoses"
),
days_to_death = safe_clin10B(
cs, "days_to_death.demographic", TRUE
),
vital_status = safe_clin10B(
cs, "vital_status.demographic"
)
)
}
))
TCGA_survival10B$valid_OS <-
is.finite(TCGA_survival10B$OS_time_original) &
TCGA_survival10B$OS_time_original > 0 &
TCGA_survival10B$OS_event %in% c(0, 1) &
!TCGA_survival10B$survival_conflict
# 核实原始OS.time的单位
# 对死亡患者比较原始生存时间与days_to_death
death_time_audit10B <- TCGA_survival10B[
TCGA_survival10B$valid_OS &
TCGA_survival10B$OS_event == 1 &
is.finite(TCGA_survival10B$days_to_death) &
TCGA_survival10B$days_to_death > 0,
,
drop = FALSE
]
death_time_audit10B$clinical_to_survival_ratio <-
death_time_audit10B$days_to_death /
death_time_audit10B$OS_time_original
# 对照历史生存时间是否曾除以30
old_time_match10B <- merge(
data.frame(
sample = rownames(oldOS10B),
old_time = oldOS10B$OS.time,
old_event = oldOS10B$OS
),
data.frame(
sample = surv10B$sample,
raw_time = num10B(surv10B$OS.time),
raw_event = num10B(surv10B$OS)
),
by = "sample"
)
old_time_match10B <- old_time_match10B[
is.finite(old_time_match10B$old_time) &
old_time_match10B$old_time > 0 &
is.finite(old_time_match10B$raw_time),
]
old_time_match10B$raw_to_old_ratio <-
old_time_match10B$raw_time /
old_time_match10B$old_time
if (!is.null(X10B)) {
TCGA_survival10B$SIRPG <- as.numeric(
X10B["SIRPG", TCGA_survival10B$sample]
)
}
# 核对历史生存表达量是否经过反log转换
common_old_OS10B <- intersect(
rownames(oldOS10B),
colnames(Xold10B)
)
old_expr_audit10B <- data.frame(
sample = common_old_OS10B,
historical_survival_expression =
oldOS10B[common_old_OS10B, "expr"],
historical_symbol_expression =
as.numeric(
Xold10B["SIRPG", common_old_OS10B]
)
)
old_expr_audit10B$back_transformed <-
2^old_expr_audit10B$historical_symbol_expression - 1
# ============================================================
# 8. GSE53625历史生存及探针记录
# ============================================================
GEO_old10B <- readRDS(
file.path(RD, "GSE53625_SIRPG_survival.rds")
)
GEO_expr_old10B <- readRDS(
file.path(RD, "GSE53625_coexpr.rds")
)$sirpg_gse
probe_ids10B <- readRDS(
file.path(GE, "SIRPG_probe_ids.rds")
)
probe_ids10B <- as.character(probe_ids10B)
platform10B <- readRDS(
file.path(GE, "GPL18109_full_annotation.rds")
)
stopifnot(
all(c(
"gsm", "os_time", "death", "tissue",
"OS", "is_tumor", "SIRPG"
) %in% names(GEO_old10B)),
!anyDuplicated(GEO_old10B$gsm)
)
probe_annotation10B <- platform10B[
as.character(platform10B$ID) %in% probe_ids10B,
,
drop = FALSE
]
# ============================================================
# 9. 直接从原始Series Matrix提取样本信息
# 以及历史SIRPG探针表达
# ============================================================
read_GEO10B <- function(path, probe_ids) {
con <- gzfile(path, open = "rt")
on.exit(close(con), add = TRUE)
header <- character()
repeat {
z <- readLines(con, n = 1, warn = FALSE)
if (!length(z)) {
stop("Series matrix table not found.")
}
if (grepl(
"^!series_matrix_table_begin",
z,
ignore.case = TRUE
)) {
break
}
if (grepl("^!Sample_", z)) {
header <- c(header, z)
}
}
parse_line <- function(x) {
z <- strsplit(x, "\t", fixed = TRUE)[[1]]
gsub('^"|"$', "", z)
}
table_header <- parse_line(
readLines(con, n = 1)
)
ids <- table_header[-1]
stopifnot(
length(ids) > 0L,
!anyDuplicated(ids)
)
sample_lines <- lapply(
header, parse_line
)
metadata <- data.frame(
gsm = ids,
stringsAsFactors = FALSE
)
fields <- character()
for (z in sample_lines) {
if (length(z) != length(ids) + 1L) {
next
}
nm <- sub("^!Sample_", "", z[1])
fields <- c(fields, nm)
col <- make.unique(c(
names(metadata), nm
))
metadata[[tail(col, 1)]] <- z[-1]
}
rows <- list()
repeat {
z <- readLines(
con, n = 2000,
warn = FALSE
)
if (!length(z)) break
id <- gsub(
'"', "",
sub("\t.*$", "", z),
fixed = TRUE
)
hit <- which(id %in% probe_ids)
if (length(hit)) {
for (i in hit) {
if (id[i] %in% names(rows)) {
stop("Duplicated SIRPG probe in raw matrix.")
}
a <- parse_line(z[i])
stopifnot(
length(a) == length(ids) + 1L
)
rows[[id[i]]] <- num10B(a[-1])
}
}
if (
all(probe_ids %in% names(rows)) ||
any(grepl("^!series_matrix_table_end", z))
) {
break
}
}
stopifnot(
all(probe_ids %in% names(rows))
)
expr <- do.call(
rbind, rows[probe_ids]
)
colnames(expr) <- ids
rownames(expr) <- probe_ids
list(
metadata = metadata,
expression = expr,
fields = fields
)
}
cat("\nReading GSE53625 metadata and SIRPG probes...\n")
GEO_raw10B <- read_GEO10B(
file.path(
GE, "GSE53625_series_matrix.txt.gz"
),
probe_ids10B
)
GEO_meta10B <- GEO_raw10B$metadata
GEO_probe10B <- GEO_raw10B$expression
stopifnot(
ncol(GEO_probe10B) == nrow(GEO_meta10B),
all(GEO_old10B$gsm %in% GEO_meta10B$gsm)
)
# ============================================================
# 10. 核实GSE53625历史SIRPG表达构建方法
# ============================================================
GEO_mean10B <- colMeans(
GEO_probe10B, na.rm = FALSE
)
GEO_median10B <- apply(
GEO_probe10B, 2, median
)
GEO_common10B <- intersect(
names(GEO_expr_old10B),
colnames(GEO_probe10B)
)
geo_probe_comparison10B <- data.frame(
common_samples = length(GEO_common10B),
mean_probe_max_difference = max(abs(
GEO_expr_old10B[GEO_common10B] -
GEO_mean10B[GEO_common10B]
)),
median_probe_max_difference = max(abs(
GEO_expr_old10B[GEO_common10B] -
GEO_median10B[GEO_common10B]
)),
mean_probe_spearman = cor(
GEO_expr_old10B[GEO_common10B],
GEO_mean10B[GEO_common10B],
method = "spearman"
)
)
# 每个探针与其他探针的一致性
geo_probe_cor10B <- cor(
t(GEO_probe10B),
method = "spearman",
use = "pairwise.complete.obs"
)
GEO_old10B$raw_mean_probe <-
GEO_mean10B[GEO_old10B$gsm]
GEO_old10B$expression_difference <-
GEO_old10B$SIRPG -
GEO_old10B$raw_mean_probe
# ============================================================
# 11. 提取原始GEO临床字段
# 检查患者编号、组织、OS单位
# ============================================================
geo_clin_cols10B <- grep(
"title|source_name|characteristics",
names(GEO_meta10B),
ignore.case = TRUE,
value = TRUE
)
geo_field_summary10B <- do.call(rbind, lapply(
geo_clin_cols10B,
function(nm) {
x <- GEO_meta10B[[nm]]
data.frame(
field = nm,
unique_values = length(unique(x)),
examples = paste(
head(unique(x), 4),
collapse = " | "
)
)
}
))
GEO_old10B$valid_OS <-
is.finite(GEO_old10B$os_time) &
GEO_old10B$os_time > 0 &
GEO_old10B$OS %in% c(0, 1) &
GEO_old10B$is_tumor %in% TRUE
# 此处不自动认定GSM等同于独立患者
# 下一步根据原始title和characteristics确认
GEO_metadata_match10B <- merge(
GEO_old10B,
GEO_meta10B[
, unique(c("gsm", geo_clin_cols10B)),
drop = FALSE
],
by = "gsm",
all.x = TRUE,
sort = FALSE
)
# ============================================================
# 12. 保存Source Data
# ============================================================
tables10B <- list(
TCGA_historical_samples = old_sample10B,
TCGA_histology = histology10B,
TCGA_raw_samples = raw_samples10B,
TCGA_selected_primary = selected10B,
TCGA_gene_mapping = gene_mapping10B,
TCGA_expression_comparison = mapping_comparison10B,
TCGA_survival = TCGA_survival10B,
TCGA_death_time_audit = death_time_audit10B,
TCGA_old_survival_time_audit = old_time_match10B,
TCGA_old_expression_audit = old_expr_audit10B,
GSE53625_raw_metadata = GEO_meta10B,
GSE53625_probe_annotation = probe_annotation10B,
GSE53625_probe_comparison = geo_probe_comparison10B,
GSE53625_survival_metadata = GEO_metadata_match10B,
GSE53625_field_summary = geo_field_summary10B,
Package_audit = mapping_audit10B
)
for (nm in names(tables10B)) {
write.csv(
tables10B[[nm]],
file.path(SD10B, paste0(nm, ".csv")),
row.names = FALSE,
na = "NA"
)
}
write.csv(
GEO_probe10B,
file.path(SD10B, "GSE53625_raw_SIRPG_probes.csv")
)
# ============================================================
# 13. 最终检查
# ============================================================
checks10B <- c(
original_TCGA_matrix =
ncol(Xold10B) == 99L,
raw_TCGA_samples_unique =
!anyDuplicated(raw_ids10B),
primary_tumors_only =
all(selected10B$sample_type == "Primary tumor"),
histology_confirmed =
all(selected10B$patient %in% escc_patients10B),
one_sample_per_patient =
!anyDuplicated(selected10B$patient),
survival_patient_alignment =
identical(
TCGA_survival10B$patient,
selected10B$patient
),
historical_subset_aligned =
identical(
colnames(Xold_primary10B),
colnames(Iold_primary10B)
) &&
identical(
colnames(Xold_primary10B),
colnames(Mold_primary10B)
),
GEO_all_historical_samples_matched =
all(GEO_old10B$gsm %in% GEO_meta10B$gsm),
GEO_probe_rows_recovered =
all(probe_ids10B %in% rownames(GEO_probe10B)),
GEO_metadata_unique =
!anyDuplicated(GEO_meta10B$gsm)
)
if (!is.null(X10B)) {
checks10B <- c(
checks10B,
new_expression_aligned =
identical(
colnames(X10B),
selected10B$sample
),
new_expression_unique_symbols =
!anyDuplicated(rownames(X10B))
)
}
stopifnot(all(checks10B))
# ============================================================
# 14. 保存检查点
# ============================================================
checkpoint10B <- file.path(
CP, paste0("SIRPG_Step10B_", STAMP, ".rds")
)
saveRDS(
list(
TCGA_expression = X10B,
TCGA_samples = selected10B,
TCGA_histology = histology10B,
TCGA_survival = TCGA_survival10B,
TCGA_historical_expression = Xold_primary10B,
TCGA_historical_immune_scores = Iold_primary10B,
TCGA_historical_function_scores = Mold_primary10B,
TCGA_expression_comparison = mapping_comparison10B,
TCGA_death_time_audit = death_time_audit10B,
TCGA_old_time_audit = old_time_match10B,
TCGA_gene_mapping = gene_mapping10B,
mapping_error = mapping_error10B,
GEO_metadata = GEO_meta10B,
GEO_probe_expression = GEO_probe10B,
GEO_probe_annotation = probe_annotation10B,
GEO_survival_metadata = GEO_metadata_match10B,
GEO_probe_comparison = geo_probe_comparison10B,
GEO_probe_correlation = geo_probe_cor10B,
package_audit = mapping_audit10B,
checks = checks10B,
source_data = SD10B,
session = sessionInfo()
),
checkpoint10B
)
rm(raw_tpm10B, platform10B)
gc(verbose = FALSE)
# ============================================================
# 15. RESULT SUMMARY
# ============================================================
summary10B <- capture.output({
cat("========================================\n")
cat("STEP 10B | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Historical TCGA cohort\n")
print(table(old_sample10B$sample_type))
cat(
"Historical unique patients:",
length(unique(old_sample10B$patient)),
"\n"
)
cat(
"Historical survival sample types:\n"
)
print(table(
sample_type10B(rownames(oldOS10B))
))
cat("\n[2] Reconstructed ESCC cohort\n")
cat(
"Histologically eligible patients:",
length(escc_patients10B), "\n"
)
print(table(
raw_samples10B$sample_type[
raw_samples10B$eligible_histology
]
))
cat(
"Primary tumor samples:",
nrow(candidate10B), "\n"
)
cat(
"Selected unique patients:",
nrow(selected10B), "\n"
)
cat(
"Additional samples not in old matrix:",
sum(!selected10B$in_historical_matrix),
"\n"
)
cat(
"Historical primary-only subset:",
ncol(Xold_primary10B), "\n"
)
cat("\nSelected histology categories:\n")
print(table(
histology10B$diagnosis[
match(
selected10B$patient,
histology10B$patient
)
]
))
cat("\n[3] Expression reconstruction\n")
print(mapping_audit10B, row.names = FALSE)
cat("Reconstructed:", !is.null(X10B), "\n")
if (!is.null(X10B)) {
print(dim(X10B))
cat("\nSIRPG Ensembl mapping:\n")
print(
gene_mapping10B[
!is.na(gene_mapping10B$symbol) &
gene_mapping10B$symbol == "SIRPG",
],
row.names = FALSE
)
print(
mapping_comparison10B,
row.names = FALSE
)
cat("\nExpression quantiles:\n")
print(quantile(X10B["SIRPG", ]))
} else {
cat("Mapping error:", mapping_error10B, "\n")
}
cat("\nHistorical expression transformation:\n")
print(c(
same_scale_max_diff = max(abs(
old_expr_audit10B$historical_survival_expression -
old_expr_audit10B$historical_symbol_expression
)),
back_transform_max_diff = max(abs(
old_expr_audit10B$historical_survival_expression -
old_expr_audit10B$back_transformed
))
))
cat("\n[4] TCGA survival coverage\n")
cat(
"Eligible survival patients:",
sum(TCGA_survival10B$valid_OS),
"\n"
)
cat(
"Events:",
sum(
TCGA_survival10B$valid_OS &
TCGA_survival10B$OS_event == 1,
na.rm = TRUE
),
"\n"
)
cat(
"Conflicting records:",
sum(TCGA_survival10B$survival_conflict),
"\n"
)
cat("\nClinical stage:\n")
print(table(
TCGA_survival10B$Stage,
useNA = "ifany"
))
cat("\n[5] TCGA follow-up time audit\n")
cat("Clinical days / original OS.time:\n")
print(summary(
death_time_audit10B$clinical_to_survival_ratio
))
cat("\nOriginal OS.time / historical OS.time:\n")
print(summary(
old_time_match10B$raw_to_old_ratio
))
cat("\n[6] GSE53625 probe annotation\n")
print(
probe_annotation10B[
, intersect(
c("ID", "SPOT_ID", "SEQUENCE"),
names(probe_annotation10B)
),
drop = FALSE
],
row.names = FALSE
)
cat("\nRaw probe dimensions:\n")
print(dim(GEO_probe10B))
cat("\nProbe comparison:\n")
print(
geo_probe_comparison10B,
row.names = FALSE
)
cat("\nInter-probe correlations:\n")
print(geo_probe_cor10B)
cat("\n[7] GSE53625 clinical metadata\n")
print(
geo_field_summary10B,
row.names = FALSE
)
cat(
"\nHistorical tumor survival rows:",
nrow(GEO_old10B), "\n"
)
print(table(GEO_old10B$tissue))
print(table(
GEO_old10B$death,
GEO_old10B$OS,
useNA = "ifany"
))
cat(
"Valid historical OS records:",
sum(GEO_old10B$valid_OS),
"\n"
)
cat("\nHistorical vs raw mean SIRPG difference:\n")
print(summary(
GEO_old10B$expression_difference
))
cat("\nHistorical OS time distribution:\n")
print(summary(GEO_old10B$os_time))
cat("\n[8] Final checks\n")
cat(
"Passed:", sum(checks10B),
"/", length(checks10B), "\n"
)
cat("\n[9] Saved files\n")
cat("Checkpoint:", checkpoint10B, "\n")
cat("Source Data:", SD10B, "\n")
cat(
"Checkpoint MB:",
round(
file.info(checkpoint10B)$size / 1024^2,
2
),
"\n"
)
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary10B,
file.path(SD10B, "RESULT_SUMMARY.txt")
)
cat(paste(summary10B, collapse = "\n"), "\n")
# ============================================================
