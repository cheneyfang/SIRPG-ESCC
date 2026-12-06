# Provenance: RStudio history: Step09C_004.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Patient-specific TCR reconstruction (Figure 2D/E).
# SIRPG | Step 09C
# TCR reconstruction and clonotype analysis
# Figure 2D-E
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(dplyr)
library(tidyr)
})
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
RD <- file.path(ROOT, "分析结果", "RData")
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
SD09C <- file.path(
REV, "Source_Data", paste0("Step09C_", STAMP)
)
dir.create(SD09C, recursive = TRUE, showWarnings = FALSE)
STATES <- c("Teff/Tem", "Tpex", "Tex")
MIN_TCR <- 10L
# ============================================================
# 1. 读取已验证的CD8 Metadata
# ============================================================
AUD09 <- readRDS(file.path(
CP, "SIRPG_Step09B_20261206_120902.rds"
))
stopifnot(all(AUD09$checks))
cd8_145 <- AUD09$origin |>
filter(dataset == "GSE145370")
stopifnot(
nrow(cd8_145) == 14347L,
!anyDuplicated(cd8_145$cell),
length(unique(cd8_145$patient)) == 7L,
all(grepl("^S[0-9]+[AB]$", cd8_145$sample_clean))
)
# ============================================================
# 2. 核查历史TCR对象结构
# 不覆盖、不修改历史对象
# ============================================================
historical_paths <- file.path(
RD,
c(
"CD8_TCR_mapped.rds",
"TCR_GSE145370_raw.rds"
)
)
stopifnot(all(file.exists(historical_paths)))
inspect_TCR <- function(path) {
x <- readRDS(path)
info <- capture.output({
cat("FILE:", basename(path), "\n")
cat("Class:", paste(class(x), collapse = "/"), "\n")
cat("Dimensions:", dim(x), "\n")
if (inherits(x, "Seurat")) {
m <- x[[]]
cat("Metadata columns:\n")
print(names(m))
cat("Cell examples:\n")
print(head(rownames(m), 5))
} else if (is.data.frame(x)) {
cat("Columns:\n")
print(names(x))
print(head(x, 2))
} else if (is.list(x)) {
cat("List names:\n")
print(head(names(x), 30))
str(
x,
max.level = 1,
list.len = 5
)
} else {
str(x, max.level = 1)
}
})
rm(x)
gc(verbose = FALSE)
info
}
historical_audit09C <- lapply(
historical_paths,
inspect_TCR
)
writeLines(
unlist(historical_audit09C),
file.path(SD09C, "Historical_TCR_objects.txt")
)
# ============================================================
# 3. 定位14个GSE145370原始VDJ文件
# ============================================================
RAW145 <- file.path(
ROOT, "数据集", "scRNA-seq",
"GSE145370", "RAW"
)
raw_files09C <- list.files(
RAW145,
pattern = "_filtered_contig_annotations\\.csv\\.gz$",
full.names = TRUE
)
stopifnot(length(raw_files09C) == 14L)
file_info09C <- data.frame(
file = raw_files09C,
sample_clean = sub(
"^GSM[0-9]+_(S[0-9]+[AB])_filtered_contig_annotations\\.csv\\.gz$",
"\\1",
basename(raw_files09C)
)
)
stopifnot(
!anyDuplicated(file_info09C$sample_clean),
setequal(
file_info09C$sample_clean,
unique(cd8_145$sample_clean)
)
)
file_info09C$patient <- sub(
"[AB]$", "", file_info09C$sample_clean
)
file_info09C$tissue <- ifelse(
grepl("A$", file_info09C$sample_clean),
"Tumor", "Adjacent"
)
# ============================================================
# 4. 提取10x barcode
# 要求每个细胞名称只能提取一个16碱基barcode
# ============================================================
extract_barcode09C <- function(x) {
z <- regmatches(
as.character(x),
gregexpr("[ACGT]{16}", as.character(x), perl = TRUE)
)
vapply(
z,
function(a) {
if (length(a) == 1L) a[1] else NA_character_
},
character(1)
)
}
cd8_145$barcode <- extract_barcode09C(cd8_145$cell)
cd8_145$key <- paste(
cd8_145$sample_clean,
cd8_145$barcode,
sep = "__"
)
barcode_audit09C <- cd8_145 |>
group_by(sample_clean, tissue_verified) |>
summarise(
cells = n(),
valid_barcode = sum(!is.na(barcode)),
duplicate_keys = sum(duplicated(key)),
.groups = "drop"
)
# 如果历史细胞名称无法提取barcode
# 不猜测映射，不生成错误克隆结果
if (
anyNA(cd8_145$barcode) ||
anyDuplicated(cd8_145$key)
) {
print(barcode_audit09C)
print(head(
cd8_145[, c("cell", "sample_clean", "barcode")],
15
))
stop("Barcode mapping requires further verification.")
}
# ============================================================
# 5. 读取原始contig文件
# 保留productive、high-confidence TRA/TRB
# ============================================================
as_true09C <- function(x) {
tolower(trimws(as.character(x))) %in% c("true", "t", "1")
}
read_contigs09C <- function(path, sample_id) {
x <- read.csv(
gzfile(path),
stringsAsFactors = FALSE,
check.names = FALSE
)
required <- c(
"barcode", "chain", "cdr3",
"productive", "high_confidence", "is_cell"
)
if (!all(required %in% names(x))) {
print(names(x))
stop(
"Missing required VDJ columns: ",
paste(setdiff(required, names(x)), collapse = ", ")
)
}
n_raw <- nrow(x)
x <- x[
as_true09C(x$is_cell) &
as_true09C(x$high_confidence) &
as_true09C(x$productive) &
x$chain %in% c("TRA", "TRB") &
!is.na(x$cdr3) &
grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", x$cdr3),
,
drop = FALSE
]
x$barcode_original <- as.character(x$barcode)
x$barcode <- extract_barcode09C(x$barcode_original)
stopifnot(!anyNA(x$barcode))
# 确保去除10x后缀后没有将不同原始细胞合并
barcode_map <- unique(
x[, c("barcode_original", "barcode")]
)
stopifnot(!anyDuplicated(barcode_map$barcode))
x$sample_clean <- sample_id
x$key <- paste(
sample_id, x$barcode, sep = "__"
)
out <- x |>
select(
key, sample_clean, barcode,
barcode_original, chain, cdr3
) |>
distinct()
list(
contigs = out,
audit = data.frame(
sample_clean = sample_id,
raw_contigs = n_raw,
retained_contigs = nrow(x),
unique_chain_sequences = nrow(out),
VDJ_cells = n_distinct(out$key)
)
)
}
cat("\nReading original VDJ files...\n")
vdj_list09C <- lapply(
seq_len(nrow(file_info09C)),
function(i) {
cat(file_info09C$sample_clean[i], "\n")
read_contigs09C(
file_info09C$file[i],
file_info09C$sample_clean[i]
)
}
)
vdj09C <- bind_rows(
lapply(vdj_list09C, `[[`, "contigs")
)
vdj_audit09C <- bind_rows(
lapply(vdj_list09C, `[[`, "audit")
)
# ============================================================
# 6. 构建每个细胞的完整TCR链序列
# ============================================================
collapse_chain09C <- function(x) {
if (!length(x)) {
return(NA_character_)
}
paste(sort(unique(x)), collapse = ";")
}
tcr_cells09C <- vdj09C |>
group_by(key, sample_clean, barcode) |>
summarise(
TRA = collapse_chain09C(
cdr3[chain == "TRA"]
),
TRB = collapse_chain09C(
cdr3[chain == "TRB"]
),
n_TRA = n_distinct(
cdr3[chain == "TRA"]
),
n_TRB = n_distinct(
cdr3[chain == "TRB"]
),
.groups = "drop"
) |>
mutate(
paired_TCR =
!is.na(TRA) & !is.na(TRB),
sequence_key = ifelse(
paired_TCR,
paste0("TRA:", TRA, "|TRB:", TRB),
NA_character_
)
)
stopifnot(!anyDuplicated(tcr_cells09C$key))
# ============================================================
# 7. 映射到CD8细胞
# ============================================================
mapped09C <- cd8_145 |>
left_join(
tcr_cells09C |>
select(
key, TRA, TRB,
n_TRA, n_TRB,
paired_TCR, sequence_key
),
by = "key"
) |>
mutate(
VDJ_detected = !is.na(n_TRA),
paired_TCR = coalesce(paired_TCR, FALSE),
clone_id = ifelse(
paired_TCR,
paste(unit, sequence_key, sep = "__"),
NA_character_
)
)
stopifnot(
nrow(mapped09C) == 14347L,
!anyDuplicated(mapped09C$cell)
)
mapping_coverage09C <- mapped09C |>
group_by(
patient, sample_clean, tissue_verified
) |>
summarise(
CD8_cells = n(),
VDJ_matched = sum(VDJ_detected),
paired_TCR_cells = sum(paired_TCR),
paired_percent = 100 * mean(paired_TCR),
single_TRA_TRB = sum(
n_TRA == 1 & n_TRB == 1,
na.rm = TRUE
),
.groups = "drop"
)
# 保存映射核查结果
# 即使后续克隆分析不满足要求，也可以检查这些文件
write.csv(
barcode_audit09C,
file.path(SD09C, "Barcode_audit.csv"),
row.names = FALSE
)
write.csv(
vdj_audit09C,
file.path(SD09C, "Raw_VDJ_audit.csv"),
row.names = FALSE
)
write.csv(
mapping_coverage09C,
file.path(SD09C, "CD8_TCR_mapping_coverage.csv"),
row.names = FALSE
)
print(mapping_coverage09C, n = Inf)
stopifnot(
sum(mapped09C$paired_TCR) > 0L,
any(mapped09C$paired_TCR &
mapped09C$tissue_verified == "Tumor")
)
# ============================================================
# 8. 仅使用肿瘤CD8细胞计算患者内克隆大小
#
# 同一患者内合并相同配对TRA/TRB序列
# 不跨患者合并克隆
# ============================================================
tumor_tcr09C <- mapped09C |>
filter(
tissue_verified == "Tumor",
paired_TCR
) |>
group_by(unit, clone_id) |>
mutate(
clone_size = n()
) |>
ungroup()
stopifnot(
all(!is.na(tumor_tcr09C$clone_id)),
all(tumor_tcr09C$clone_size >= 1L)
)
# 固定克隆分档
# 不根据最终结果调整
CLONE_BINS <- c(
"Singleton (1)",
"Small (2-4)",
"Medium (5-19)",
"Large (>=20)"
)
tumor_tcr09C$clone_class <- cut(
tumor_tcr09C$clone_size,
breaks = c(0, 1, 4, 19, Inf),
labels = CLONE_BINS,
include.lowest = TRUE,
right = TRUE
)
tumor_tcr09C$state <- factor(
tumor_tcr09C$state,
levels = STATES
)
# ============================================================
# 9. Figure 2D
# 患者内各CD8状态的克隆扩增
# ============================================================
state_tcr_coverage09C <- mapped09C |>
filter(tissue_verified == "Tumor") |>
group_by(patient, unit, state) |>
summarise(
CD8_cells = n(),
paired_TCR_cells = sum(paired_TCR),
paired_percent = 100 * mean(paired_TCR),
eligible = paired_TCR_cells >= MIN_TCR,
.groups = "drop"
)
expansion_patient09C <- tumor_tcr09C |>
group_by(patient, unit, state) |>
summarise(
cells = n(),
unique_clones = n_distinct(clone_id),
singleton_percent =
100 * mean(clone_size == 1),
expanded_percent =
100 * mean(clone_size >= 2),
small_percent =
100 * mean(clone_size >= 2 & clone_size <= 4),
medium_percent =
100 * mean(clone_size >= 5 & clone_size <= 19),
large_percent =
100 * mean(clone_size >= 20),
max_clone_size = max(clone_size),
eligible = cells >= MIN_TCR,
.groups = "drop"
)
# 汇总时对患者等权
# 不直接混合全部细胞作为独立重复
expansion_summary09C <- expansion_patient09C |>
filter(eligible) |>
group_by(state) |>
summarise(
patients = n(),
mean_singleton = mean(singleton_percent),
mean_expanded = mean(expanded_percent),
mean_small = mean(small_percent),
mean_medium = mean(medium_percent),
mean_large = mean(large_percent),
.groups = "drop"
)
# ============================================================
# 10. 配对比较Tex和Teff/Tem
# 每位患者是一个独立统计单位
# ============================================================
exact_signed09C <- function(delta) {
delta <- delta[is.finite(delta) & delta != 0]
if (!length(delta)) {
return(1)
}
r <- rank(abs(delta), ties.method = "average")
obs <- abs(sum(sign(delta) * r))
s <- as.matrix(
expand.grid(
rep(list(c(-1, 1)), length(delta))
)
)
mean(abs(as.numeric(s %*% r)) >= obs - 1e-10)
}
compare_expansion09C <- function(metric) {
d <- expansion_patient09C |>
filter(
eligible,
state %in% c("Teff/Tem", "Tex")
) |>
select(
patient, state,
value = all_of(metric)
) |>
pivot_wider(
names_from = state,
values_from = value
)
for (nm in c("Teff/Tem", "Tex")) {
if (!nm %in% names(d)) {
d[[nm]] <- NA_real_
}
}
d <- d[
complete.cases(d[, c("Teff/Tem", "Tex")]),
,
drop = FALSE
]
delta <- d$Tex - d[["Teff/Tem"]]
data.frame(
metric = metric,
pairs = nrow(d),
increased = sum(delta > 0),
decreased = sum(delta < 0),
mean_delta = if (length(delta)) {
mean(delta)
} else {
NA_real_
},
median_delta = if (length(delta)) {
median(delta)
} else {
NA_real_
},
PValue = if (nrow(d) >= 3L) {
exact_signed09C(delta)
} else {
NA_real_
}
)
}
expansion_stats09C <- bind_rows(
lapply(
c("expanded_percent", "large_percent"),
compare_expansion09C
)
)
expansion_stats09C$FDR <- p.adjust(
expansion_stats09C$PValue,
method = "BH"
)
# ============================================================
# 11. Figure 2E
# 患者内克隆共享
# 不跨患者比较同名CDR3
# ============================================================
sharing09C <- bind_rows(
lapply(
sort(unique(tumor_tcr09C$patient)),
function(pid) {
d <- tumor_tcr09C |>
filter(patient == pid)
clone_sets <- setNames(
lapply(
STATES,
function(s) {
unique(d$clone_id[d$state == s])
}
),
STATES
)
bind_rows(lapply(STATES, function(a) {
bind_rows(lapply(STATES, function(b) {
A <- clone_sets[[a]]
B <- clone_sets[[b]]
shared <- length(intersect(A, B))
union_n <- length(union(A, B))
n_a <- sum(d$state == a)
n_b <- sum(d$state == b)
data.frame(
patient = pid,
state_A = a,
state_B = b,
cells_A = n_a,
cells_B = n_b,
clones_A = length(A),
clones_B = length(B),
shared_clones = shared,
Jaccard = if (union_n > 0) {
shared / union_n
} else {
NA_real_
},
eligible =
n_a >= MIN_TCR &
n_b >= MIN_TCR
)
}))
}))
}
)
)
sharing_summary09C <- sharing09C |>
filter(eligible, is.finite(Jaccard)) |>
group_by(state_A, state_B) |>
summarise(
patients = n(),
mean_Jaccard = mean(Jaccard),
median_Jaccard = median(Jaccard),
patients_with_shared_clones =
sum(shared_clones > 0),
total_patient_specific_shared_clones =
sum(shared_clones),
.groups = "drop"
)
# ============================================================
# 12. 单TRA+单TRB敏感性分析
# 检查多链TCR是否影响结果
# ============================================================
single_chain09C <- tumor_tcr09C |>
filter(n_TRA == 1, n_TRB == 1) |>
group_by(unit, clone_id) |>
mutate(
restricted_clone_size = n()
) |>
ungroup()
single_chain_summary09C <- single_chain09C |>
group_by(patient, state) |>
summarise(
cells = n(),
expanded_percent =
100 * mean(restricted_clone_size >= 2),
large_percent =
100 * mean(restricted_clone_size >= 20),
eligible = cells >= MIN_TCR,
.groups = "drop"
) |>
filter(eligible) |>
group_by(state) |>
summarise(
patients = n(),
mean_expanded = mean(expanded_percent),
mean_large = mean(large_percent),
.groups = "drop"
)
# ============================================================
# 13. 检查后续拟时序和HALLMARK分析环境
# 不安装、不联网下载
# ============================================================
packages09C <- c(
"slingshot",
"SingleCellExperiment",
"mgcv",
"msigdbr",
"GSEABase",
"GSVA"
)
package_audit09C <- data.frame(
package = packages09C,
installed = vapply(
packages09C,
requireNamespace,
quietly = TRUE,
FUN.VALUE = logical(1)
),
version = vapply(
packages09C,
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
# 14. 最终完整性检查
# ============================================================
checks09C <- c(
raw_VDJ_files =
nrow(file_info09C) == 14L,
CD8_preserved =
nrow(mapped09C) == 14347L,
barcode_unique =
!anyDuplicated(mapped09C$key),
CD8_cells_unique =
!anyDuplicated(mapped09C$cell),
tumor_only =
all(tumor_tcr09C$tissue_verified == "Tumor"),
paired_TRA_TRB =
all(tumor_tcr09C$paired_TCR),
clone_size_valid =
all(tumor_tcr09C$clone_size >= 1L),
clone_bins_complete =
!anyNA(tumor_tcr09C$clone_class),
state_valid =
all(as.character(tumor_tcr09C$state) %in% STATES),
Jaccard_valid =
all(
sharing09C$Jaccard >= 0 &
sharing09C$Jaccard <= 1,
na.rm = TRUE
),
cloned_cells_not_duplicated =
!anyDuplicated(tumor_tcr09C$cell)
)
stopifnot(all(checks09C))
# ============================================================
# 15. 保存Source Data
# ============================================================
tables09C <- list(
Raw_VDJ_files = file_info09C,
Raw_VDJ_audit = vdj_audit09C,
CD8_TCR_mapping_coverage = mapping_coverage09C,
TCR_state_coverage = state_tcr_coverage09C,
Fig2D_patient_expansion = expansion_patient09C,
Fig2D_expansion_summary = expansion_summary09C,
Fig2D_expansion_statistics = expansion_stats09C,
Fig2E_patient_sharing = sharing09C,
Fig2E_sharing_summary = sharing_summary09C,
Single_TRA_TRB_sensitivity = single_chain_summary09C,
Package_audit = package_audit09C
)
for (nm in names(tables09C)) {
write.csv(
tables09C[[nm]],
file.path(SD09C, paste0(nm, ".csv")),
row.names = FALSE,
na = "NA"
)
}
checkpoint09C <- file.path(
CP, paste0("SIRPG_Step09C_", STAMP, ".rds")
)
saveRDS(
list(
mapped_CD8 = mapped09C,
tumor_TCR = tumor_tcr09C,
barcode_audit = barcode_audit09C,
mapping_coverage = mapping_coverage09C,
state_coverage = state_tcr_coverage09C,
expansion_patient = expansion_patient09C,
expansion_summary = expansion_summary09C,
expansion_statistics = expansion_stats09C,
sharing_patient = sharing09C,
sharing_summary = sharing_summary09C,
single_chain_sensitivity =
single_chain_summary09C,
historical_audit = historical_audit09C,
package_audit = package_audit09C,
parameters = list(
cohort = "GSE145370",
tissue = "Tumor",
clone_definition =
"Patient-specific paired productive TRA/TRB CDR3 AA",
clone_bins = CLONE_BINS,
minimum_TCR_cells = MIN_TCR
),
checks = checks09C,
source_data = SD09C,
session = sessionInfo()
),
checkpoint09C
)
# ============================================================
# 16. RESULT SUMMARY
# ============================================================
summary09C <- capture.output({
cat("========================================\n")
cat("STEP 09C | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Historical TCR objects\n")
for (z in historical_audit09C) {
cat(head(z, 12), sep = "\n")
cat("\n")
}
cat("\n[2] Raw VDJ files\n")
print(vdj_audit09C, row.names = FALSE)
cat("\n[3] Barcode mapping coverage\n")
print(
as.data.frame(mapping_coverage09C),
row.names = FALSE,
digits = 4
)
cat("\n[4] Tumor TCR coverage\n")
cat(
"Paired TCR cells:",
nrow(tumor_tcr09C),
"\n"
)
cat(
"Patients:",
n_distinct(tumor_tcr09C$patient),
"\n"
)
cat(
"Patient-specific clones:",
n_distinct(tumor_tcr09C$clone_id),
"\n"
)
print(table(
tumor_tcr09C$state,
tumor_tcr09C$clone_class
))
cat("\n[5] Patient-state coverage\n")
print(
as.data.frame(state_tcr_coverage09C),
row.names = FALSE,
digits = 4
)
cat("\n[6] Figure 2D: expansion\n")
print(
as.data.frame(expansion_summary09C),
row.names = FALSE,
digits = 4
)
cat("\nPaired patient statistics:\n")
print(
expansion_stats09C,
row.names = FALSE,
digits = 5
)
cat("\n[7] Figure 2E: clonotype sharing\n")
print(
as.data.frame(sharing_summary09C),
row.names = FALSE,
digits = 4
)
cat("\n[8] Single TRA/TRB sensitivity\n")
print(
as.data.frame(single_chain_summary09C),
row.names = FALSE,
digits = 4
)
cat("\n[9] Next-step package environment\n")
print(
package_audit09C,
row.names = FALSE
)
cat("\n[10] Final checks\n")
cat(
"Passed:",
sum(checks09C), "/",
length(checks09C),
"\n"
)
cat("\n[11] Saved files\n")
cat("Checkpoint:", checkpoint09C, "\n")
cat("Source Data:", SD09C, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary09C,
file.path(SD09C, "RESULT_SUMMARY.txt")
)
cat(
paste(summary09C, collapse = "\n"),
"\n"
)
gc(verbose = FALSE)
# ============================================================
