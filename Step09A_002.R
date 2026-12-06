# Provenance: RStudio history: Step09A_002.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Patient-level paired composition and corrected stage analyses (Figure 1D and S1).
# SIRPG | Step 09A
# Figure 1D-F
# Patient-level composition and corrected clinical stage
# Style reference: Manuscript-0712
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(SeuratObject)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
})
future::plan(future::sequential)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
RD <- file.path(ROOT, "分析结果", "RData")
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT1 <- file.path(
REV, "Draft_Figures", "Figure1", STAMP
)
SD09 <- file.path(
REV, "Source_Data", paste0("Step09A_", STAMP)
)
for (d in c(OUT1, SD09, CP)) {
dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
FONT <- "Arial"
stopifnot(capabilities("cairo"))
if (.Platform$OS.type == "windows") {
grDevices::windowsFonts(
Arial = grDevices::windowsFont("Arial")
)
}
# ============================================================
# 1. 固定分析队列、细胞分类及临床分期
# ============================================================
DSETS <- c("GSE145370", "GSE196756")
SUBTYPES <- c(
"T_Naive",
"CD4_T",
"Treg",
"CD8_Tem",
"CD8_Tex",
"NK",
"NKT",
"gdT"
)
SUB_LABEL <- c(
"T_Naive" = "Naive T",
"CD4_T" = "CD4 T",
"Treg" = "Treg",
"CD8_Tem" = "CD8 Tem",
"CD8_Tex" = "CD8 Tex",
"NK" = "NK",
"NKT" = "NKT",
"gdT" = "\u03b3\u03b4 T"
)
STAGE_MAP <- c(
S133 = "IIIB",
S134 = "IIIA",
S135 = "IIA",
S149 = "IIA",
S150 = "IIIB",
S158 = "IIB",
S159 = "IIIB"
)
# ============================================================
# 2. 提取原始T/NK Metadata
# 不修改原始对象
# ============================================================
metadata_cache09 <- file.path(
CP, "Step09A_TNK_metadata.rds"
)
if (!file.exists(metadata_cache09)) {
meta09 <- local({
x <- readRDS(file.path(
RD, "T_NK_v2_annotated.rds"
))
m <- x[[]]
stopifnot(
nrow(m) == 63169L,
identical(rownames(m), colnames(x)),
all(c(
"dataset", "sample_id", "tnk_subtype"
) %in% names(m))
)
out <- data.frame(
cell = rownames(m),
dataset = as.character(m$dataset),
sample_id = as.character(m$sample_id),
subtype = as.character(m$tnk_subtype),
stringsAsFactors = FALSE
)
if ("tissue_type" %in% names(m)) {
out$tissue_original <- as.character(
m$tissue_type
)
}
rm(x, m)
gc(verbose = FALSE)
out
})
saveRDS(meta09, metadata_cache09)
} else {
meta09 <- readRDS(metadata_cache09)
}
stopifnot(
nrow(meta09) == 63169L,
!anyDuplicated(meta09$cell)
)
print(table(meta09$dataset))
# ============================================================
# 3. 核实患者及组织来源
# 仅分析发现队列
# ============================================================
d09 <- meta09 |>
filter(dataset %in% DSETS)
stopifnot(
nrow(d09) == 35170L,
!anyNA(d09$sample_id),
setequal(unique(d09$subtype), SUBTYPES)
)
d09$sample_clean <- sub(
"^GSM[0-9]+_", "", d09$sample_id
)
stopifnot(
all(grepl(
"^S[0-9]+[AB]$",
d09$sample_clean[
d09$dataset == "GSE145370"
]
)),
all(grepl(
"^[123][TN]$",
d09$sample_clean[
d09$dataset == "GSE196756"
]
))
)
d09$patient <- sub(
"[ABTN]$", "", d09$sample_clean
)
d09$unit <- paste(
d09$dataset,
d09$patient,
sep = "_"
)
d09$tissue <- ifelse(
grepl("[AT]$", d09$sample_clean),
"Tumor",
"Adjacent"
)
d09$clinical_stage <- NA_character_
is145 <- d09$dataset == "GSE145370"
d09$clinical_stage[is145] <- unname(
STAGE_MAP[d09$patient[is145]]
)
# 临床分期仅赋予肿瘤样本
d09$stage <- ifelse(
is145 & d09$tissue == "Tumor",
sub("[AB]$", "", d09$clinical_stage),
NA_character_
)
d09$subtype <- factor(
d09$subtype,
levels = SUBTYPES
)
d09$tissue <- factor(
d09$tissue,
levels = c("Adjacent", "Tumor")
)
stopifnot(
length(unique(d09$unit)) == 10L,
length(unique(d09$sample_id)) == 20L,
!anyNA(d09$clinical_stage[is145])
)
# 历史组织标签仅核查，不再用于分析
old_tissue_audit <- NULL
if ("tissue_original" %in% names(d09)) {
old_tissue_audit <- table(
d09$dataset,
d09$tissue_original,
d09$tissue,
useNA = "ifany"
)
}
# ============================================================
# 4. 每位患者、每个组织的T/NK组成
#
# 分母：对应样本全部T/NK细胞
# 保留真实的零计数亚群
# ============================================================
sample09 <- d09 |>
group_by(
dataset, patient, unit,
tissue, clinical_stage, stage
) |>
summarise(
total_TNK = n(),
.groups = "drop"
)
stopifnot(
nrow(sample09) == 20L,
all(sample09$total_TNK > 0),
sum(sample09$total_TNK) == 35170L,
all(table(sample09$unit, sample09$tissue) == 1L)
)
observed09 <- d09 |>
count(unit, tissue, subtype, name = "cells")
composition09 <- merge(
sample09,
data.frame(
subtype = factor(SUBTYPES, levels = SUBTYPES)
)
) |>
left_join(
observed09,
by = c("unit", "tissue", "subtype")
) |>
mutate(
cells = coalesce(cells, 0L),
fraction = cells / total_TNK,
percent = fraction * 100
)
composition09$subtype <- factor(
composition09$subtype,
levels = SUBTYPES
)
composition09$tissue <- factor(
composition09$tissue,
levels = c("Adjacent", "Tumor")
)
total_check09 <- composition09 |>
group_by(unit, tissue) |>
summarise(
sum_cells = sum(cells),
total_TNK = first(total_TNK),
sum_fraction = sum(fraction),
.groups = "drop"
)
stopifnot(
nrow(composition09) == 160L,
all(total_check09$sum_cells == total_check09$total_TNK),
all(abs(total_check09$sum_fraction - 1) < 1e-10)
)
# ============================================================
# 5. 精确配对符号秩检验
#
# 枚举非零配对差值的符号组合
# 可处理相同秩及零差值
# ============================================================
exact_paired09 <- function(a, b) {
stopifnot(
length(a) == length(b),
all(is.finite(a)),
all(is.finite(b))
)
delta <- b - a
delta <- delta[delta != 0]
n <- length(delta)
if (n == 0L) {
return(1)
}
ranks <- rank(
abs(delta),
ties.method = "average"
)
observed <- abs(
sum(sign(delta) * ranks)
)
signs <- as.matrix(
expand.grid(
rep(list(c(-1, 1)), n)
)
)
permuted <- abs(
as.numeric(signs %*% ranks)
)
mean(permuted >= observed - 1e-10)
}
# ============================================================
# 6. 精确非配对秩和检验
# II期3例、III期4例
# ============================================================
exact_unpaired09 <- function(a, b) {
stopifnot(
length(a) > 0,
length(b) > 0,
all(is.finite(a)),
all(is.finite(b))
)
values <- c(a, b)
ranks <- rank(values, ties.method = "average")
n_a <- length(a)
expected <- n_a * (length(values) + 1) / 2
observed <- abs(
sum(ranks[seq_len(n_a)]) - expected
)
combinations <- combn(
seq_along(values),
n_a
)
permuted <- apply(
combinations, 2,
function(i) {
abs(sum(ranks[i]) - expected)
}
)
mean(permuted >= observed - 1e-10)
}
# ============================================================
# 7. Figure 1D
# 10位患者的肿瘤与癌旁配对比较
# ============================================================
paired09 <- composition09 |>
select(
dataset, patient, unit,
subtype, tissue, percent
) |>
pivot_wider(
names_from = tissue,
values_from = percent
) |>
mutate(
delta = Tumor - Adjacent
)
stopifnot(
nrow(paired09) == 80L,
!anyNA(paired09$Adjacent),
!anyNA(paired09$Tumor)
)
stats1D <- paired09 |>
group_by(subtype) |>
summarise(
patients = n(),
Adjacent_mean = mean(Adjacent),
Tumor_mean = mean(Tumor),
Adjacent_median = median(Adjacent),
Tumor_median = median(Tumor),
mean_delta = mean(delta),
median_delta = median(delta),
increased = sum(delta > 0),
decreased = sum(delta < 0),
PValue = exact_paired09(Adjacent, Tumor),
.groups = "drop"
) |>
mutate(
FDR = p.adjust(PValue, method = "BH")
)
# 分队列方向一致性，仅作描述
tissue_by_cohort09 <- paired09 |>
group_by(dataset, subtype) |>
summarise(
patients = n(),
mean_delta = mean(delta),
median_delta = median(delta),
increased = sum(delta > 0),
decreased = sum(delta < 0),
.groups = "drop"
)
# ============================================================
# 8. Figure 1E
# 更正后的II期与III期
# ============================================================
stage09 <- composition09 |>
filter(
dataset == "GSE145370",
tissue == "Tumor"
)
stage09$stage <- factor(
stage09$stage,
levels = c("II", "III")
)
stage_samples09 <- stage09 |>
distinct(
patient, unit,
clinical_stage, stage, total_TNK
) |>
arrange(stage, patient)
stopifnot(
nrow(stage_samples09) == 7L,
sum(stage_samples09$stage == "II") == 3L,
sum(stage_samples09$stage == "III") == 4L,
!anyNA(stage09$stage)
)
stats1E <- stage09 |>
group_by(subtype) |>
summarise(
n_II = sum(stage == "II"),
n_III = sum(stage == "III"),
mean_II = mean(percent[stage == "II"]),
mean_III = mean(percent[stage == "III"]),
median_II = median(percent[stage == "II"]),
median_III = median(percent[stage == "III"]),
delta_III_II = mean_III - mean_II,
PValue = exact_unpaired09(
percent[stage == "II"],
percent[stage == "III"]
),
.groups = "drop"
) |>
mutate(
FDR = p.adjust(PValue, method = "BH")
)
# ============================================================
# 9. Figure 1F
# 效应相关/耗竭及调节相关细胞比例
#
# numerator = CD8_Tem + NK
# denominator = CD8_Tex + Treg
#
# 仅描述组成，不代表实际功能
# ============================================================
EFF09 <- c("CD8_Tem", "NK")
SUP09 <- c("CD8_Tex", "Treg")
ratio09 <- stage09 |>
group_by(
patient, unit, stage, clinical_stage
) |>
summarise(
effector_cells = sum(
cells[subtype %in% EFF09]
),
regulatory_exhausted_cells = sum(
cells[subtype %in% SUP09]
),
.groups = "drop"
)
# 仅在存在零分子或零分母时
# 对所有患者采用统一0.5连续性校正
ratio_correction09 <- if (
any(ratio09$effector_cells == 0) ||
any(ratio09$regulatory_exhausted_cells == 0)
) {
0.5
} else {
0
}
ratio09$log2_ratio <- log2(
(ratio09$effector_cells + ratio_correction09) /
(
ratio09$regulatory_exhausted_cells +
ratio_correction09
)
)
stopifnot(
nrow(ratio09) == 7L,
all(is.finite(ratio09$log2_ratio))
)
ratio_stats09 <- data.frame(
definition = "(CD8_Tem + NK)/(CD8_Tex + Treg)",
pseudocount = ratio_correction09,
n_II = sum(ratio09$stage == "II"),
n_III = sum(ratio09$stage == "III"),
mean_II = mean(
ratio09$log2_ratio[ratio09$stage == "II"]
),
mean_III = mean(
ratio09$log2_ratio[ratio09$stage == "III"]
),
median_II = median(
ratio09$log2_ratio[ratio09$stage == "II"]
),
median_III = median(
ratio09$log2_ratio[ratio09$stage == "III"]
),
PValue = exact_unpaired09(
ratio09$log2_ratio[ratio09$stage == "II"],
ratio09$log2_ratio[ratio09$stage == "III"]
)
)
# 将8个分期亚群和比例指标视作
# 同一探索性分期分析家族，额外报告9项BH校正
stage_family_FDR09 <- p.adjust(
c(stats1E$PValue, ratio_stats09$PValue),
method = "BH"
)
stats1E$FDR_stage_family <- head(
stage_family_FDR09, 8
)
ratio_stats09$FDR_stage_family <- tail(
stage_family_FDR09, 1
)
# ============================================================
# 10. 原稿配色与统一图形主题
# ============================================================
TISSUE_COL <- c(
"Adjacent" = "#90C5DE",
"Tumor" = "#B90929"
)
STAGE_COL <- c(
"II" = "#DDA13D",
"III" = "#BF3036"
)
theme09 <- function() {
theme_classic(
base_family = FONT,
base_size = 8
) +
theme(
plot.title = element_text(
size = 10, hjust = 0.5
),
plot.subtitle = element_text(
size = 7.5, hjust = 0.5
),
axis.title = element_text(size = 8),
axis.text = element_text(
size = 8, color = "black"
),
axis.line = element_line(linewidth = 0.4),
axis.ticks = element_line(linewidth = 0.4),
strip.background = element_blank(),
strip.text = element_text(
size = 8, face = "plain"
),
legend.position = "none",
plot.margin = margin(5, 5, 5, 5)
)
}
format_p09 <- function(p) {
ifelse(
p < 0.001,
formatC(p, format = "e", digits = 1),
formatC(p, format = "f", digits = 3)
)
}
# ============================================================
# 11. Figure 1D
# 8个亚群的患者级配对图
# ============================================================
labels1D <- setNames(
paste0(
SUB_LABEL[as.character(stats1D$subtype)],
"\nFDR = ",
format_p09(stats1D$FDR)
),
as.character(stats1D$subtype)
)
p1D <- ggplot(
composition09,
aes(tissue, percent)
) +
geom_line(
aes(group = unit),
color = "#A8A8A8",
linewidth = 0.35,
alpha = 0.75
) +
geom_point(
aes(color = tissue),
size = 1.7,
alpha = 0.85
) +
stat_summary(
fun = median,
geom = "point",
shape = 23,
size = 2.5,
color = "black",
fill = "white"
) +
scale_color_manual(
values = TISSUE_COL
) +
facet_wrap(
~ subtype,
ncol = 4,
scales = "free_y",
labeller = as_labeller(labels1D)
) +
labs(
title = "T/NK composition in adjacent and tumor tissues",
subtitle = "10 paired patients",
x = NULL,
y = "Percentage of T/NK cells"
) +
theme09() +
theme(
axis.text.x = element_text(
angle = 35,
hjust = 1,
size = 7
),
panel.spacing = grid::unit(3, "mm")
)
# ============================================================
# 12. Figure 1E
# 预先确定4种关键亚群用于主图展示
# 其余4种保留完整结果及补充图
# ============================================================
KEY09 <- c(
"CD8_Tem",
"CD8_Tex",
"Treg",
"NK"
)
labels1E <- setNames(
paste0(
SUB_LABEL[as.character(stats1E$subtype)],
"\nFDR = ",
format_p09(stats1E$FDR_stage_family)
),
as.character(stats1E$subtype)
)
make_stage_plot09 <- function(subset_names) {
d <- stage09 |>
filter(subtype %in% subset_names)
d$subtype <- factor(
d$subtype, levels = subset_names
)
ggplot(
d,
aes(stage, percent)
) +
geom_boxplot(
aes(fill = stage),
width = 0.5,
alpha = 0.3,
linewidth = 0.4,
outlier.shape = NA
) +
geom_point(
aes(color = stage),
position = position_jitter(
width = 0.07,
height = 0,
seed = 4753288
),
size = 2.1,
alpha = 0.9
) +
scale_color_manual(values = STAGE_COL) +
scale_fill_manual(values = STAGE_COL) +
scale_x_discrete(
labels = c(
"II" = "II",
"III" = "III"
)
) +
facet_wrap(
~ subtype,
ncol = 4,
scales = "free_y",
labeller = as_labeller(labels1E)
) +
labs(
title = "T/NK composition by TNM stage",
subtitle = "GSE145370: Stage II (n = 3), III (n = 4)",
x = "TNM stage",
y = "Percentage of T/NK cells"
) +
theme09() +
theme(
panel.spacing = grid::unit(3, "mm")
)
}
p1E <- make_stage_plot09(KEY09)
pStage_all09 <- make_stage_plot09(SUBTYPES)
# ============================================================
# 13. Figure 1F
# 患者级细胞组成比值
# ============================================================
p1F <- ggplot(
ratio09,
aes(stage, log2_ratio)
) +
geom_hline(
yintercept = 0,
linewidth = 0.35,
linetype = "dashed",
color = "#999999"
) +
geom_boxplot(
aes(fill = stage),
width = 0.5,
alpha = 0.3,
linewidth = 0.4,
outlier.shape = NA
) +
geom_point(
aes(color = stage),
position = position_jitter(
width = 0.07,
height = 0,
seed = 4753288
),
size = 2.5
) +
scale_color_manual(values = STAGE_COL) +
scale_fill_manual(values = STAGE_COL) +
scale_x_discrete(
labels = c(
"II" = "II (n = 3)",
"III" = "III (n = 4)"
)
) +
labs(
title = "T/NK composition ratio",
subtitle = paste0(
"FDR = ",
format_p09(
ratio_stats09$FDR_stage_family
)
),
x = "TNM stage",
y = expression(
log[2] * "(Effector / Tex + Treg)"
)
) +
theme09()
# 明确分子分母，避免原稿比例定义不清
p1F <- p1F +
labs(
y = expression(
log[2] * "[(CD8 Tem + NK)/(CD8 Tex + Treg)]"
)
)
# ============================================================
# 14. 导出独立Panel
# PDF + 600 dpi TIFF
# ============================================================
save09 <- function(
p, name, w, h, directory = OUT1
) {
pdf_path <- file.path(
directory, paste0(name, ".pdf")
)
tif_path <- file.path(
directory, paste0(name, ".tif")
)
grDevices::cairo_pdf(
filename = pdf_path,
width = w / 25.4,
height = h / 25.4,
family = FONT,
bg = "white"
)
tryCatch(
print(p),
finally = grDevices::dev.off()
)
grDevices::tiff(
filename = tif_path,
width = w,
height = h,
units = "mm",
res = 600,
compression = "lzw",
type = "cairo",
bg = "white"
)
tryCatch(
print(p),
finally = grDevices::dev.off()
)
stopifnot(
all(file.exists(c(pdf_path, tif_path))),
all(file.info(c(pdf_path, tif_path))$size > 0)
)
cat("Saved:", name, "\n")
}
save09(p1D, "Fig1D", 190, 135)
save09(p1E, "Fig1E", 150, 85)
save09(p1F, "Fig1F", 100, 85)
SUP09_DIR <- file.path(
REV, "Draft_Figures", "Supplementary", STAMP
)
dir.create(
SUP09_DIR,
recursive = TRUE,
showWarnings = FALSE
)
save09(
pStage_all09,
"Corrected_stage_all_subsets",
190,
135,
directory = SUP09_DIR
)
# ============================================================
# 15. 生成Figure 1D-F预览
# ============================================================
preview09 <- wrap_plots(
D = p1D + labs(tag = "D"),
E = p1E + labs(tag = "E"),
F = p1F + labs(tag = "F"),
design = "
DDD
EEF
",
heights = c(1.4, 1)
) &
theme(
plot.tag = element_text(
size = 12,
face = "bold",
family = FONT
)
)
preview09_path <- file.path(
OUT1, "Figure1_DEF_preview.png"
)
grDevices::png(
filename = preview09_path,
width = 250,
height = 215,
units = "mm",
res = 300,
type = "cairo",
bg = "white"
)
tryCatch(
print(preview09),
finally = grDevices::dev.off()
)
# ============================================================
# 16. 查找原版Figure 1A-C及历史分析脚本
# 不自动覆盖原图
# ============================================================
old_main09 <- file.path(
ROOT, "分析结果", "Figure", "Main"
)
old_fig1_files <- list.files(
old_main09,
recursive = TRUE,
full.names = TRUE,
pattern = "\\.(pdf|tif|png)$",
ignore.case = TRUE
)
old_fig1_files <- gsub(
"\\\\", "/", old_fig1_files
)
original1_candidates <- old_fig1_files[
grepl(
"/1/|fig(ure)?[ _.-]*1[abc]",
old_fig1_files,
ignore.case = TRUE
)
]
# 核查原版比例是否有明确代码记录
script_files09 <- list.files(
ROOT,
pattern = "\\.[Rr]$|\\.Rmd$|\\.rmd$",
recursive = TRUE,
full.names = TRUE
)
script_files09 <- gsub(
"\\\\", "/", script_files09
)
script_files09 <- script_files09[
!grepl(
"/(Biology_revision|renv|R_library|R_packages)/",
script_files09,
ignore.case = TRUE
)
]
ratio_script_hits09 <- bind_rows(
lapply(script_files09, function(f) {
sz <- file.info(f)$size
if (!is.finite(sz) || sz > 5e6) {
return(NULL)
}
x <- tryCatch(
readLines(
f,
warn = FALSE,
encoding = "UTF-8"
),
error = function(e) character(0)
)
i <- grep(
"effector.*suppress|suppress.*effector",
x,
ignore.case = TRUE
)
if (!length(i)) {
return(NULL)
}
j <- sort(unique(unlist(
lapply(i, function(k) {
seq(
max(1, k - 3),
min(length(x), k + 3)
)
})
)))
data.frame(
file = f,
line = j,
code = x[j],
stringsAsFactors = FALSE
)
})
)
# ============================================================
# 17. 保存Source Data
# ============================================================
tables09 <- list(
Fig1_samples = sample09,
Fig1D_composition = composition09,
Fig1D_paired = paired09,
Fig1D_statistics = stats1D,
Fig1D_cohort_consistency = tissue_by_cohort09,
Fig1E_corrected_stages = stage_samples09,
Fig1E_composition = stage09,
Fig1E_statistics = stats1E,
Fig1F_patient_ratio = ratio09,
Fig1F_statistics = ratio_stats09,
Historical_ratio_code = ratio_script_hits09
)
for (nm in names(tables09)) {
write.csv(
tables09[[nm]],
file.path(SD09, paste0(nm, ".csv")),
row.names = FALSE,
na = "NA"
)
}
if (!is.null(old_tissue_audit)) {
write.csv(
as.data.frame(old_tissue_audit),
file.path(
SD09, "Historical_tissue_label_audit.csv"
),
row.names = FALSE
)
}
# ============================================================
# 18. 完整性检查
# ============================================================
checks09A <- c(
original_TNK_cells =
nrow(meta09) == 63169L,
discovery_TNK_cells =
nrow(d09) == 35170L,
ten_patients =
length(unique(d09$unit)) == 10L,
twenty_paired_samples =
nrow(sample09) == 20L,
eight_subtypes =
length(unique(composition09$subtype)) == 8L,
complete_composition =
nrow(composition09) == 160L,
correct_denominators =
all(abs(total_check09$sum_fraction - 1) < 1e-10),
paired_statistics =
nrow(stats1D) == 8L,
correct_stage_II =
sum(stage_samples09$stage == "II") == 3L,
correct_stage_III =
sum(stage_samples09$stage == "III") == 4L,
stage_only_tumor =
all(stage09$tissue == "Tumor"),
stage_statistics =
nrow(stats1E) == 8L,
ratio_seven_patients =
nrow(ratio09) == 7L,
ratio_finite =
all(is.finite(ratio09$log2_ratio)),
three_main_PDF =
length(list.files(
OUT1, pattern = "\\.pdf$"
)) == 3L,
three_main_TIFF =
length(list.files(
OUT1, pattern = "\\.tif$"
)) == 3L,
preview_saved =
file.exists(preview09_path)
)
stopifnot(all(checks09A))
# ============================================================
# 19. 保存检查点
# ============================================================
checkpoint09A <- file.path(
CP,
paste0("SIRPG_Step09A_", STAMP, ".rds")
)
saveRDS(
list(
samples = sample09,
composition = composition09,
paired = paired09,
tissue_statistics = stats1D,
tissue_cohort_consistency =
tissue_by_cohort09,
stage_samples = stage_samples09,
stage_composition = stage09,
stage_statistics = stats1E,
ratio = ratio09,
ratio_statistics = ratio_stats09,
ratio_definition = list(
numerator = EFF09,
denominator = SUP09,
pseudocount = ratio_correction09,
historical_definition_verified = FALSE
),
plots = list(
D = p1D,
E = p1E,
F = p1F,
Supplement_stage = pStage_all09
),
historical_ratio_scripts =
ratio_script_hits09,
original_figure_candidates =
original1_candidates,
output = OUT1,
source_data = SD09,
checks = checks09A,
session = sessionInfo()
),
checkpoint09A
)
# ============================================================
# 20. RESULT SUMMARY
# ============================================================
summary09A <- capture.output({
cat("========================================\n")
cat("STEP 09A | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Sample coverage\n")
print(
as.data.frame(sample09),
row.names = FALSE
)
cat("\n[2] Historical tissue label audit\n")
if (!is.null(old_tissue_audit)) {
print(old_tissue_audit)
}
cat("\n[3] Figure 1D: tumor vs adjacent\n")
print(
as.data.frame(
stats1D[, c(
"subtype",
"patients",
"Adjacent_mean",
"Tumor_mean",
"mean_delta",
"increased",
"decreased",
"PValue",
"FDR"
)]
),
row.names = FALSE,
digits = 4
)
cat("\n[4] Direction by dataset\n")
print(
as.data.frame(tissue_by_cohort09),
row.names = FALSE,
digits = 4
)
cat("\n[5] Corrected clinical stages\n")
print(
as.data.frame(stage_samples09),
row.names = FALSE
)
cat("\n[6] Figure 1E: Stage III vs II\n")
print(
as.data.frame(
stats1E[, c(
"subtype",
"mean_II",
"mean_III",
"delta_III_II",
"PValue",
"FDR_stage_family"
)]
),
row.names = FALSE,
digits = 4
)
cat("\n[7] Figure 1F: composition ratio\n")
print(
as.data.frame(ratio09),
row.names = FALSE,
digits = 4
)
print(
ratio_stats09,
row.names = FALSE,
digits = 4
)
cat("\n[8] Historical ratio code search\n")
if (nrow(ratio_script_hits09) > 0L) {
print(
head(ratio_script_hits09, 25),
row.names = FALSE
)
} else {
cat("Original ratio definition not recovered.\n")
}
cat("\n[9] Original Figure 1 files\n")
cat(
head(original1_candidates, 20),
sep = "\n"
)
cat("\n[10] Final checks\n")
cat(
"Passed:",
sum(checks09A), "/",
length(checks09A), "\n"
)
cat("\n[11] Saved files\n")
cat("Figure 1:", OUT1, "\n")
cat("Supplementary:", SUP09_DIR, "\n")
cat("Source Data:", SD09, "\n")
cat("Checkpoint:", checkpoint09A, "\n")
cat("Preview:", preview09_path, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary09A,
file.path(SD09, "RESULT_SUMMARY.txt")
)
cat(
paste(summary09A, collapse = "\n"),
"\n"
)
gc(verbose = FALSE)
# ============================================================
