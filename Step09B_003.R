# Provenance: RStudio history: Step09B_003.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Audit and extraction of inherited CD8 embeddings/state/sample metadata; not independent reannotation.
# SIRPG | Step 09B
# Figure 2 and Figure 3E audit
# 不重新降维、不重新拟时序、不重新计算CellChat
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(SeuratObject)
library(Matrix)
library(dplyr)
library(tidyr)
})
future::plan(future::sequential)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
RD <- file.path(ROOT, "分析结果", "RData")
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
SD09B <- file.path(
REV, "Source_Data", paste0("Step09B_", STAMP)
)
dir.create(SD09B, recursive = TRUE)
DSETS <- c("GSE145370", "GSE196756")
STATES <- c("Teff/Tem", "Tpex", "Tex")
GENES2C <- c(
"GZMK", "TCF7", "GZMB", "PDCD1",
"TOX", "HAVCR2", "ENTPD1", "LAG3"
)
GENES3E <- c(
"TOX", "PDCD1", "HAVCR2", "LAG3",
"TIGIT", "CTLA4", "ENTPD1"
)
GENES_ALL <- unique(c(GENES2C, GENES3E))
# ============================================================
# 1. 读取已核实的T/NK Metadata
# ============================================================
tnk_meta09B <- readRDS(file.path(
CP, "Step09A_TNK_metadata.rds"
))
stopifnot(
nrow(tnk_meta09B) == 63169L,
!anyDuplicated(tnk_meta09B$cell)
)
# ============================================================
# 2. 读取原始CD8拟时序对象
# ============================================================
cat("\nReading historical CD8 trajectory...\n")
traj_path09B <- file.path(
RD, "CD8_trajectory.rds"
)
stopifnot(file.exists(traj_path09B))
traj09B <- readRDS(traj_path09B)
mt09B <- traj09B[[]]
mt09B$cell <- rownames(mt09B)
stopifnot(
ncol(traj09B) == 34303L,
identical(mt09B$cell, colnames(traj09B)),
!anyDuplicated(mt09B$cell),
"cd8_state" %in% names(mt09B)
)
mt09B$state <- as.character(mt09B$cd8_state)
stopifnot(
!anyNA(mt09B$state),
setequal(unique(mt09B$state), STATES)
)
# ============================================================
# 3. 核对细胞来源及组织身份
# ============================================================
j09B <- match(
mt09B$cell,
tnk_meta09B$cell
)
stopifnot(!anyNA(j09B))
origin09B <- data.frame(
cell = mt09B$cell,
dataset = tnk_meta09B$dataset[j09B],
sample_id = tnk_meta09B$sample_id[j09B],
subtype = tnk_meta09B$subtype[j09B],
state = mt09B$state,
stringsAsFactors = FALSE
)
origin09B$sample_clean <- sub(
"^GSM[0-9]+_", "",
origin09B$sample_id
)
disc09B <- origin09B$dataset %in% DSETS
stopifnot(
sum(disc09B) == 18429L,
all(origin09B$subtype %in%
c("CD8_Tem", "CD8_Tex"))
)
origin09B$tissue_verified <- NA_character_
origin09B$patient <- NA_character_
origin09B$unit <- NA_character_
origin09B$tissue_verified[disc09B] <- ifelse(
grepl("[AT]$", origin09B$sample_clean[disc09B]),
"Tumor",
"Adjacent"
)
origin09B$patient[disc09B] <- sub(
"[ABTN]$", "",
origin09B$sample_clean[disc09B]
)
origin09B$unit[disc09B] <- paste(
origin09B$dataset[disc09B],
origin09B$patient[disc09B],
sep = "_"
)
tumor09B <- which(
disc09B &
origin09B$tissue_verified == "Tumor"
)
stopifnot(
length(tumor09B) == 13393L,
length(unique(origin09B$unit[tumor09B])) == 10L
)
state_coverage09B <- origin09B |>
count(dataset, tissue_verified, state)
# ============================================================
# 4. 核查历史降维及拟时序字段
# ============================================================
reductions09B <- SeuratObject::Reductions(traj09B)
reduction_summary09B <- bind_rows(
lapply(reductions09B, function(r) {
em <- SeuratObject::Embeddings(traj09B[[r]])
data.frame(
reduction = r,
cells = nrow(em),
dimensions = ncol(em),
finite = all(is.finite(em)),
all_cells_matched =
setequal(rownames(em), mt09B$cell)
)
})
)
pt_cols09B <- grep(
"pseudotime|sling.*time|monocle.*time",
names(mt09B),
ignore.case = TRUE,
value = TRUE
)
numeric_pt09B <- function(x) {
if (is.numeric(x)) {
return(as.numeric(x))
}
suppressWarnings(
as.numeric(as.character(x))
)
}
pt_summary09B <- bind_rows(
lapply(pt_cols09B, function(nm) {
z <- numeric_pt09B(mt09B[[nm]])
f <- is.finite(z)
data.frame(
field = nm,
finite_cells = sum(f),
missing_cells = sum(is.na(z)),
infinite_cells = sum(is.infinite(z)),
minimum = if (any(f)) min(z[f]) else NA_real_,
maximum = if (any(f)) max(z[f]) else NA_real_,
unique_values = length(unique(z[f]))
)
})
)
pt_by_state09B <- bind_rows(
lapply(pt_cols09B, function(nm) {
d <- origin09B[tumor09B, ]
d$value <- numeric_pt09B(mt09B[[nm]])[tumor09B]
d |>
filter(is.finite(value)) |>
group_by(dataset, state) |>
summarise(
cells = n(),
patients = n_distinct(unit),
median = median(value),
Q1 = quantile(value, 0.25),
Q3 = quantile(value, 0.75),
.groups = "drop"
) |>
mutate(field = nm, .before = 1)
})
)
pt_by_patient09B <- bind_rows(
lapply(pt_cols09B, function(nm) {
d <- origin09B[tumor09B, ]
d$value <- numeric_pt09B(mt09B[[nm]])[tumor09B]
d |>
filter(is.finite(value)) |>
group_by(dataset, unit, state) |>
summarise(
cells = n(),
median_pseudotime = median(value),
.groups = "drop"
) |>
mutate(field = nm, .before = 1)
})
)
pt_cor09B <- NULL
if (length(pt_cols09B) >= 2L) {
P <- do.call(cbind, lapply(
pt_cols09B,
function(nm) numeric_pt09B(mt09B[[nm]])
))
colnames(P) <- pt_cols09B
P[!is.finite(P)] <- NA_real_
pt_cor09B <- suppressWarnings(
cor(
P,
use = "pairwise.complete.obs",
method = "spearman"
)
)
}
# ============================================================
# 5. 提取历史UMAP坐标
# 不重新计算降维
# ============================================================
umap_names09B <- grep(
"umap", reductions09B,
ignore.case = TRUE,
value = TRUE
)
embeddings09B <- setNames(
lapply(umap_names09B, function(r) {
em <- SeuratObject::Embeddings(traj09B[[r]])
stopifnot(
all(mt09B$cell %in% rownames(em)),
ncol(em) >= 2L
)
data.frame(
cell = mt09B$cell,
UMAP_1 = em[mt09B$cell, 1],
UMAP_2 = em[mt09B$cell, 2]
)
}),
umap_names09B
)
# ============================================================
# 6. 提取Figure 2C和3E涉及的基因表达
# RNA/data层，仅提取实际需要的基因
# ============================================================
Y09B <- LayerData(
traj09B,
assay = "RNA",
layer = "data"
)
stopifnot(
identical(colnames(Y09B), mt09B$cell)
)
missing_genes09B <- setdiff(
GENES_ALL,
rownames(Y09B)
)
available_genes09B <- intersect(
GENES_ALL,
rownames(Y09B)
)
expr09B <- t(as.matrix(
Y09B[available_genes09B, , drop = FALSE]
))
stopifnot(
identical(rownames(expr09B), mt09B$cell),
all(is.finite(expr09B)),
all(expr09B >= 0)
)
gene_state09B <- bind_rows(
lapply(available_genes09B, function(g) {
d <- origin09B[tumor09B, ]
d$expression <- expr09B[tumor09B, g]
d |>
group_by(dataset, state) |>
summarise(
cells = n(),
mean_expression = mean(expression),
detected_percent = 100 * mean(expression > 0),
.groups = "drop"
) |>
mutate(gene = g, .before = 1)
})
)
# ============================================================
# 7. 核查TCR克隆型及克隆扩增相关字段
#
# 不预设clone ID的具体定义
# 不将跨患者的同名克隆视为同一克隆
# ============================================================
find_tcr_fields09B <- function(nm) {
grep(
paste(
"clono|clone|tcr|cdr3|CTaa|CTnt",
"CTstrict|CTgene|TRAV|TRBV|TRAJ|TRBJ",
sep = "|"
),
nm,
ignore.case = TRUE,
value = TRUE
)
}
tcr_cols09B <- find_tcr_fields09B(
names(mt09B)
)
# 检查缺失值以及常见未检测标记
valid_tcr09B <- function(x) {
z <- trimws(as.character(x))
!is.na(z) &
!tolower(z) %in% c(
"", "na", "nan", "none", "null",
"unassigned", "unknown", "no tcr",
"no_tcr", "not detected"
)
}
tcr_summary_fun09B <- function(m, fields, dataset) {
bind_rows(lapply(fields, function(nm) {
z <- m[[nm]]
if (!is.atomic(z)) {
return(data.frame(
dataset = "ALL",
field = nm,
class = paste(class(z), collapse = "/"),
cells = length(z),
available = NA_integer_,
unique_values = NA_integer_
))
}
ok <- valid_tcr09B(z)
bind_rows(lapply(
sort(unique(dataset)),
function(ds) {
i <- dataset == ds
data.frame(
dataset = ds,
field = nm,
class = paste(class(z), collapse = "/"),
cells = sum(i),
available = sum(i & ok),
unique_values = length(unique(
as.character(z[i & ok])
))
)
}
))
}))
}
tcr_summary09B <- tcr_summary_fun09B(
mt09B, tcr_cols09B, origin09B$dataset
)
# 若拟时序对象无TCR字段
# 再检查原始T/NK对象
tcr_parent_fields09B <- character(0)
tcr_parent_summary09B <- data.frame()
tcr_parent_data09B <- NULL
if (length(tcr_cols09B) == 0L) {
cat("\nChecking parent T/NK metadata for TCR...\n")
tcr_parent_result <- local({
x <- readRDS(file.path(
RD, "T_NK_v2_annotated.rds"
))
m <- x[[]]
fields <- find_tcr_fields09B(names(m))
j <- match(mt09B$cell, rownames(m))
stopifnot(!anyNA(j))
z <- m[j, fields, drop = FALSE]
out <- list(
fields = fields,
data = z,
summary = tcr_summary_fun09B(
z, fields, origin09B$dataset
)
)
rm(x, m)
gc(verbose = FALSE)
out
})
tcr_parent_fields09B <- tcr_parent_result$fields
tcr_parent_summary09B <- tcr_parent_result$summary
tcr_parent_data09B <- tcr_parent_result$data
}
# ============================================================
# 8. 核查历史功能评分字段
# 不凭字段名称认定具体基因集
# ============================================================
score_cols09B <- grep(
paste(
"score|hallmark|glycol|oxidative",
"oxphos|hypoxia|metabolic|cytotoxic",
"exhaustion|stemness|fatty.acid|mtorc",
sep = "|"
),
names(mt09B),
ignore.case = TRUE,
value = TRUE
)
# 排除预测注释置信度、S/G2M细胞周期评分
score_cols09B <- score_cols09B[
!grepl(
"^prediction|^S\\.Score$|^G2M\\.Score$",
score_cols09B,
ignore.case = TRUE
)
]
score_numeric09B <- score_cols09B[
vapply(
mt09B[score_cols09B],
is.numeric,
logical(1)
)
]
score_summary09B <- bind_rows(
lapply(score_numeric09B, function(nm) {
z <- mt09B[[nm]]
f <- is.finite(z)
data.frame(
field = nm,
finite_cells = sum(f),
missing_cells = sum(!f),
minimum = if (any(f)) min(z[f]) else NA_real_,
maximum = if (any(f)) max(z[f]) else NA_real_
)
})
)
score_by_state09B <- bind_rows(
lapply(score_numeric09B, function(nm) {
d <- origin09B[tumor09B, ]
d$score <- mt09B[[nm]][tumor09B]
d |>
filter(is.finite(score)) |>
group_by(dataset, unit, state) |>
summarise(
cells = n(),
mean_score = mean(score),
.groups = "drop"
) |>
mutate(field = nm, .before = 1)
})
)
# ============================================================
# 9. 历史拟时序对象的附加记录
# ============================================================
commands09B <- names(traj09B@commands)
tools09B <- names(traj09B@tools)
misc09B <- names(traj09B@misc)
# ============================================================
# 10. 查找历史Figure 2及Figure 3E文件
# ============================================================
old_fig09B <- list.files(
file.path(ROOT, "分析结果", "Figure", "Main"),
recursive = TRUE,
full.names = TRUE,
pattern = "\\.(pdf|png|tif)$",
ignore.case = TRUE
)
old_fig09B <- gsub("\\\\", "/", old_fig09B)
old_fig2_09B <- old_fig09B[
grepl("/2/", old_fig09B, fixed = TRUE)
]
old_fig3E_09B <- old_fig09B[
grepl(
"/3/.*(pseudotime|trajectory|exhaustion)",
old_fig09B,
ignore.case = TRUE
)
]
# 查找原始TCR相关数据及历史基因集文件
# 此处仅列出文件名，不读取大文件
other_files09B <- list.files(
ROOT,
recursive = TRUE,
full.names = TRUE
)
other_files09B <- gsub("\\\\", "/", other_files09B)
other_files09B <- other_files09B[
!grepl(
"/(Biology_revision|renv|R_library|R_packages)/",
other_files09B,
ignore.case = TRUE
)
]
tcr_files09B <- other_files09B[
grepl(
"tcr|vdj|clonotype|contig_annotations|scRepertoire",
basename(other_files09B),
ignore.case = TRUE
)
]
geneset_files09B <- other_files09B[
grepl(
"hallmark|geneset|msigdb|\\.gmt(\\.gz)?$",
basename(other_files09B),
ignore.case = TRUE
)
]
# ============================================================
# 11. 保存轻量化作图及复核数据
# ============================================================
keep_meta09B <- unique(c(
"cell", "cd8_state", "state",
pt_cols09B, tcr_cols09B,
score_cols09B
))
meta_small09B <- mt09B[
, keep_meta09B, drop = FALSE
]
checks09B <- c(
all_CD8_preserved =
nrow(origin09B) == 34303L,
all_CD8_matched_to_TNK =
!anyNA(j09B),
discovery_CD8 =
sum(disc09B) == 18429L,
discovery_tumor_CD8 =
length(tumor09B) == 13393L,
ten_discovery_tumor_patients =
length(unique(origin09B$unit[tumor09B])) == 10L,
three_states =
setequal(unique(origin09B$state), STATES),
expression_aligned =
identical(rownames(expr09B), origin09B$cell),
expression_finite =
all(is.finite(expr09B))
)
stopifnot(all(checks09B))
checkpoint09B <- file.path(
CP, paste0("SIRPG_Step09B_", STAMP, ".rds")
)
saveRDS(
list(
origin = origin09B,
metadata = meta_small09B,
tumor_index = tumor09B,
expression = expr09B,
embeddings = embeddings09B,
reductions = reduction_summary09B,
pseudotime_summary = pt_summary09B,
pseudotime_by_state = pt_by_state09B,
pseudotime_by_patient = pt_by_patient09B,
pseudotime_correlation = pt_cor09B,
gene_state_summary = gene_state09B,
TCR_fields = tcr_cols09B,
TCR_summary = tcr_summary09B,
TCR_parent_fields = tcr_parent_fields09B,
TCR_parent_summary = tcr_parent_summary09B,
TCR_parent_data = tcr_parent_data09B,
score_fields = score_cols09B,
score_summary = score_summary09B,
score_patient_means = score_by_state09B,
original_Figure2 = old_fig2_09B,
original_Figure3E = old_fig3E_09B,
TCR_files = tcr_files09B,
geneset_files = geneset_files09B,
missing_genes = missing_genes09B,
checks = checks09B,
session = sessionInfo()
),
checkpoint09B
)
# ============================================================
# 12. Source Data
# ============================================================
tables09B <- list(
CD8_state_coverage = state_coverage09B,
Reductions = reduction_summary09B,
Pseudotime_fields = pt_summary09B,
Pseudotime_by_state = pt_by_state09B,
Pseudotime_patient_medians = pt_by_patient09B,
Gene_expression_by_state = gene_state09B,
TCR_metadata_coverage = tcr_summary09B,
TCR_parent_metadata_coverage = tcr_parent_summary09B,
Historical_score_fields = score_summary09B,
Score_patient_means = score_by_state09B
)
for (nm in names(tables09B)) {
write.csv(
tables09B[[nm]],
file.path(SD09B, paste0(nm, ".csv")),
row.names = FALSE,
na = "NA"
)
}
# 释放大型对象，保留轻量化结果
rm(traj09B, Y09B, mt09B)
gc(verbose = FALSE)
# ============================================================
# 13. RESULT SUMMARY
# ============================================================
summary09B <- capture.output({
cat("========================================\n")
cat("STEP 09B | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] CD8 coverage\n")
cat("All CD8:", nrow(origin09B), "\n")
cat("Discovery CD8:", sum(disc09B), "\n")
cat("Discovery tumor CD8:", length(tumor09B), "\n")
print(table(
origin09B$dataset,
origin09B$state
))
cat("\n[2] Historical reductions\n")
print(reduction_summary09B, row.names = FALSE)
cat("\n[3] Pseudotime fields\n")
print(pt_summary09B, row.names = FALSE)
cat("\nPseudotime by state:\n")
print(
as.data.frame(pt_by_state09B),
row.names = FALSE,
digits = 4
)
cat("\nPseudotime correlations:\n")
print(pt_cor09B)
cat("\n[4] Figure 2C and 3E genes\n")
cat("Available:", length(available_genes09B), "\n")
cat("Missing:", length(missing_genes09B), "\n")
print(missing_genes09B)
cat("\n[5] TCR metadata\n")
print(tcr_cols09B)
if (nrow(tcr_summary09B) > 0L) {
print(
as.data.frame(tcr_summary09B),
row.names = FALSE
)
}
cat("\nParent T/NK TCR fields:\n")
print(tcr_parent_fields09B)
if (nrow(tcr_parent_summary09B) > 0L) {
print(
as.data.frame(tcr_parent_summary09B),
row.names = FALSE
)
}
cat("\n[6] Historical functional scores\n")
print(
as.data.frame(score_summary09B),
row.names = FALSE,
digits = 4
)
cat("\n[7] Historical object records\n")
cat("Commands:\n")
print(commands09B)
cat("Tools:\n")
print(tools09B)
cat("Misc:\n")
print(misc09B)
cat("\n[8] Original Figure 2 files\n")
cat(head(old_fig2_09B, 30), sep = "\n")
cat("\n[9] Original Figure 3E files\n")
cat(old_fig3E_09B, sep = "\n")
cat("\n[10] Potential TCR source files\n")
cat("Files found:", length(tcr_files09B), "\n")
cat(head(tcr_files09B, 20), sep = "\n")
cat("\n[11] Potential gene-set files\n")
cat("Files found:", length(geneset_files09B), "\n")
cat(head(geneset_files09B, 15), sep = "\n")
cat("\n[12] Final checks\n")
cat(
"Passed:",
sum(checks09B), "/",
length(checks09B), "\n"
)
cat("\n[13] Saved checkpoint\n")
cat(checkpoint09B, "\n")
cat(
"Checkpoint MB:",
round(file.info(checkpoint09B)$size / 1024^2, 2),
"\n"
)
cat("Source Data:", SD09B, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary09B,
file.path(SD09B, "RESULT_SUMMARY.txt")
)
cat(paste(summary09B, collapse = "\n"), "\n")
# ============================================================
