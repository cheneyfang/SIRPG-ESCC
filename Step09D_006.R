# Provenance: RStudio history: Step09D_006.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Trajectory and Hallmark plotting workflow. Run initial section then continuation in same session; GAM later updated in 11A.
# SIRPG | Step 09D-Fix
# 从Figure 2E继续执行
# 不重新计算Slingshot、TCR和已完成的图件
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(Matrix)
library(SeuratObject)
})
future::plan(future::sequential)
# ============================================================
# 1. 检查上一阶段对象
# ============================================================
required_objects <- c(
"ROOT", "RD", "REV", "CP", "STAMP",
"OUT2", "OUT3E", "OUTS", "SD09D",
"AUD", "TCR", "tumor_meta",
"p2A", "p2B", "p2C", "p2D",
"p3E", "pTCR_pair",
"d2D", "d2D_mean",
"complete_TCR_units",
"theme09D", "save09D"
)
missing_objects <- required_objects[
!vapply(
required_objects,
exists,
logical(1),
envir = .GlobalEnv,
inherits = FALSE
)
]
if (length(missing_objects) > 0) {
stop(
"缺少上一阶段对象: ",
paste(missing_objects, collapse = ", ")
)
}
stopifnot(
length(complete_TCR_units) == 6L,
nrow(tumor_meta) == 13393L,
all(file.exists(file.path(
OUT2, paste0("Fig2", LETTERS[1:4], ".pdf")
))),
file.exists(file.path(OUT3E, "Fig3E.pdf"))
)
cat("Previous panels verified.\n")
# ============================================================
# 2. Figure 2E
# 修复count函数冲突
# ============================================================
clone_sharing09D <- TCR$tumor_TCR |>
dplyr::filter(unit %in% complete_TCR_units) |>
dplyr::group_by(unit, clone_id) |>
dplyr::summarise(
cells = dplyr::n(),
states = dplyr::n_distinct(state),
.groups = "drop"
)
clone_categories <- c(
"State-restricted",
"Shared across 2 states",
"Shared across 3 states"
)
clone_sharing09D$category <- factor(
clone_sharing09D$states,
levels = 1:3,
labels = clone_categories
)
stopifnot(!anyNA(clone_sharing09D$category))
# 使用基础R计数，彻底避免count冲突
clone_counts <- base::table(
clone_sharing09D$category
)
d2E <- data.frame(
category = factor(
names(clone_counts),
levels = clone_categories
),
clones = as.integer(clone_counts)
)
d2E$percent <- 100 * d2E$clones / sum(d2E$clones)
stopifnot(
nrow(d2E) == 3L,
sum(d2E$clones) == nrow(clone_sharing09D),
abs(sum(d2E$percent) - 100) < 1e-8
)
print(d2E)
PIE_COL <- c(
"State-restricted" = "#C6DDEE",
"Shared across 2 states" = "#E0A244",
"Shared across 3 states" = "#B62B35"
)
pie_labels <- setNames(
paste0(
d2E$category,
" (",
sprintf("%.1f", d2E$percent),
"%)"
),
as.character(d2E$category)
)
p2E <- ggplot(
d2E,
aes(x = 1, y = clones, fill = category)
) +
geom_col(
width = 1,
color = "white",
linewidth = 0.3
) +
coord_polar(theta = "y") +
scale_fill_manual(
values = PIE_COL,
labels = pie_labels,
name = NULL,
drop = FALSE
) +
labs(
title = "TCR clonotype sharing",
subtitle = "6 matched patients"
) +
theme_void(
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
legend.position = "right",
legend.text = element_text(size = 7),
plot.margin = margin(5, 5, 5, 5)
)
save09D(p2E, OUT2, "Fig2E", 115, 85)
# ============================================================
# 3. Figure 2F
# 恢复原稿4条Hallmark通路
# ============================================================
PATH_MAP <- c(
HALLMARK_GLYCOLYSIS =
"Glycolysis",
HALLMARK_OXIDATIVE_PHOSPHORYLATION =
"OXPHOS",
HALLMARK_INTERFERON_GAMMA_RESPONSE =
"IFN-gamma response",
HALLMARK_FATTY_ACID_METABOLISM =
"Fatty acid metabolism"
)
HALLMARK_CACHE <- file.path(
CP, "Step09D_Hallmark_four_sets.rds"
)
SCORE_CACHE <- file.path(
CP, "Step09D_Hallmark_scores.rds"
)
hallmark_error09D <- NULL
HALLMARK09D <- tryCatch({
if (file.exists(SCORE_CACHE)) {
readRDS(SCORE_CACHE)
} else {
# 优先读取本地缓存
if (!file.exists(HALLMARK_CACHE)) {
stopifnot(
requireNamespace(
"msigdbr",
quietly = TRUE
)
)
cat("\nRetrieving Hallmark gene sets...\n")
h <- msigdbr::msigdbr(
species = "Homo sapiens",
collection = "H"
)
h <- dplyr::filter(
h, gs_name %in% names(PATH_MAP)
)
gene_sets <- split(
h$gene_symbol,
h$gs_name
)
gene_sets <- lapply(
gene_sets, unique
)
stopifnot(
all(
names(PATH_MAP) %in% names(gene_sets)
)
)
hallmark_db <- list(
genes = gene_sets[names(PATH_MAP)],
msigdbr_version = as.character(
packageVersion("msigdbr")
),
database_version = if (
"db_version" %in% names(h)
) {
unique(h$db_version)
} else {
NA_character_
}
)
saveRDS(
hallmark_db,
HALLMARK_CACHE
)
}
hallmark_db <- readRDS(HALLMARK_CACHE)
# 恢复发现队列原始counts
if (
!exists("DISC07", inherits = FALSE) ||
!exists(
"C8",
envir = DISC07,
inherits = FALSE
)
) {
DISC07 <- new.env()
load(
file.path(
CP,
"SIRPG_Step04C_20261205_234211.RData"
),
envir = DISC07
)
}
stopifnot(
all(DISC07$final_check04C),
requireNamespace("Seurat", quietly = TRUE)
)
score_result <- local({
counts <- DISC07$C8
stopifnot(
ncol(counts) == 18429L,
all(
tumor_meta$cell %in% colnames(counts)
)
)
counts <- counts[
, tumor_meta$cell, drop = FALSE
]
so <- SeuratObject::CreateSeuratObject(
counts = counts,
min.cells = 0,
min.features = 0
)
stopifnot(
identical(
colnames(so),
tumor_meta$cell
)
)
so <- Seurat::NormalizeData(
so,
normalization.method = "LogNormalize",
scale.factor = 10000,
verbose = FALSE
)
gene_sets <- hallmark_db$genes[
names(PATH_MAP)
]
available_sets <- lapply(
gene_sets,
intersect,
y = rownames(so)
)
coverage <- data.frame(
pathway = names(gene_sets),
original_genes = lengths(gene_sets),
matched_genes = lengths(available_sets)
)
coverage$coverage_percent <-
100 * coverage$matched_genes /
coverage$original_genes
print(coverage)
stopifnot(
all(coverage$matched_genes >= 10L)
)
set.seed(SEED)
so <- Seurat::AddModuleScore(
so,
features = unname(available_sets),
name = "Hallmark09D_",
nbin = 24,
ctrl = 100,
seed = SEED,
search = FALSE
)
sm <- so[[]]
out <- tumor_meta[
, c("cell", "dataset", "unit", "state")
]
score_cols <- paste0(
"Hallmark09D_", seq_along(available_sets)
)
stopifnot(
all(score_cols %in% names(sm))
)
for (k in seq_along(score_cols)) {
out[[names(PATH_MAP)[k]]] <-
sm[out$cell, score_cols[k]]
}
stopifnot(
all(is.finite(
as.matrix(out[, names(PATH_MAP)])
))
)
rm(so, counts, sm)
gc(verbose = FALSE)
list(
scores = out,
coverage = coverage,
gene_sets = available_sets,
database = hallmark_db,
scoring_method = "Seurat AddModuleScore",
nbin = 24L,
ctrl = 100L,
seed = SEED
)
})
saveRDS(
score_result,
SCORE_CACHE
)
score_result
}
}, error = function(e) {
hallmark_error09D <<- conditionMessage(e)
cat(
"\nHallmark analysis deferred:",
hallmark_error09D,
"\n"
)
NULL
})
# ============================================================
# 4. Hallmark患者级统计
# ============================================================
signed_test09D <- function(delta) {
delta <- delta[
is.finite(delta) & delta != 0
]
if (!length(delta)) {
return(1)
}
r <- rank(
abs(delta),
ties.method = "average"
)
obs <- abs(sum(sign(delta) * r))
perm <- as.matrix(
expand.grid(
rep(list(c(-1, 1)), length(delta))
)
)
mean(
abs(as.numeric(perm %*% r)) >=
obs - 1e-10
)
}
p2F <- NULL
pHallmark_pair <- NULL
hallmark_long09D <- data.frame()
hallmark_patient09D <- data.frame()
hallmark_stats09D <- data.frame()
if (!is.null(HALLMARK09D)) {
stopifnot(
nrow(HALLMARK09D$scores) == 13393L,
identical(
HALLMARK09D$scores$cell,
tumor_meta$cell
)
)
hallmark_long09D <- HALLMARK09D$scores |>
tidyr::pivot_longer(
cols = dplyr::all_of(names(PATH_MAP)),
names_to = "pathway",
values_to = "score"
)
hallmark_long09D$state <- factor(
hallmark_long09D$state,
levels = STATES
)
hallmark_long09D$pathway <- factor(
hallmark_long09D$pathway,
levels = names(PATH_MAP)
)
hallmark_patient09D <- hallmark_long09D |>
dplyr::group_by(
dataset, unit, state, pathway
) |>
dplyr::summarise(
cells = dplyr::n(),
mean_score = mean(score),
.groups = "drop"
) |>
dplyr::mutate(
eligible = cells >= 20L
)
hallmark_paired09D <- hallmark_patient09D |>
dplyr::filter(
eligible,
state %in% c("Teff/Tem", "Tex")
) |>
dplyr::select(
dataset, unit, pathway,
state, mean_score
) |>
tidyr::pivot_wider(
names_from = state,
values_from = mean_score
) |>
dplyr::filter(
is.finite(`Teff/Tem`),
is.finite(Tex)
) |>
dplyr::mutate(
delta = Tex - `Teff/Tem`
)
hallmark_stats09D <- hallmark_paired09D |>
dplyr::group_by(pathway) |>
dplyr::summarise(
patients = dplyr::n(),
mean_delta = mean(delta),
median_delta = median(delta),
increased = sum(delta > 0),
decreased = sum(delta < 0),
PValue = if (dplyr::n() >= 3L) {
signed_test09D(delta)
} else {
NA_real_
},
.groups = "drop"
) |>
dplyr::mutate(
FDR = p.adjust(
PValue, method = "BH"
)
)
print(hallmark_stats09D)
# ==========================================================
# 5. Figure 2F
# 原稿小提琴图形式
# ==========================================================
p2F <- ggplot(
hallmark_long09D,
aes(state, score, fill = state)
) +
geom_violin(
scale = "width",
trim = TRUE,
linewidth = 0.3
) +
geom_boxplot(
width = 0.14,
fill = "white",
outlier.shape = NA,
linewidth = 0.3
) +
scale_fill_manual(
values = STATE_COL
) +
facet_wrap(
~ pathway,
nrow = 1,
scales = "free_y",
labeller = as_labeller(PATH_MAP)
) +
labs(
x = NULL,
y = "Module score"
) +
theme09D() +
theme(
legend.position = "none",
axis.text.x = element_text(
angle = 40,
hjust = 1,
size = 7
)
)
save09D(
p2F, OUT2, "Fig2F",
190, 85
)
# ==========================================================
# 6. 患者级配对补充图
# ==========================================================
pathway_labels <- setNames(
paste0(
PATH_MAP[
as.character(
hallmark_stats09D$pathway
)
],
"\nFDR = ",
formatC(
hallmark_stats09D$FDR,
format = "g",
digits = 3
)
),
as.character(
hallmark_stats09D$pathway
)
)
dHallmark_pair <- hallmark_paired09D |>
dplyr::select(
dataset, unit, pathway,
`Teff/Tem`, Tex
) |>
tidyr::pivot_longer(
cols = c(`Teff/Tem`, Tex),
names_to = "state",
values_to = "score"
)
dHallmark_pair$state <- factor(
dHallmark_pair$state,
levels = c("Teff/Tem", "Tex")
)
pHallmark_pair <- ggplot(
dHallmark_pair,
aes(state, score)
) +
geom_line(
aes(group = unit),
color = "#AAAAAA",
linewidth = 0.4
) +
geom_point(
aes(color = state),
size = 1.8
) +
scale_color_manual(
values = STATE_COL
) +
facet_wrap(
~ pathway,
nrow = 1,
scales = "free_y",
labeller = as_labeller(
pathway_labels
)
) +
labs(
x = NULL,
y = "Patient mean module score"
) +
theme09D() +
theme(
legend.position = "none",
axis.text.x = element_text(
angle = 35,
hjust = 1,
size = 7
)
)
save09D(
pHallmark_pair,
OUTS,
"Hallmark_patient_pairs",
190, 85
)
}
# ============================================================
# 7. Figure 2组图预览
# ============================================================
plots2 <- list(
A = p2A + labs(tag = "A"),
B = p2B + labs(tag = "B"),
C = p2C + labs(tag = "C"),
D = p2D + labs(tag = "D"),
E = p2E + labs(tag = "E")
)
if (!is.null(p2F)) {
plots2$F <- p2F + labs(tag = "F")
layout2 <- "
AABB
CCCD
EFFF
"
} else {
layout2 <- "
AABB
CCCD
EEEE
"
}
preview2 <- patchwork::wrap_plots(
plots2,
design = layout2,
heights = c(1.1, 1, 1)
) &
theme(
plot.tag = element_text(
family = FONT,
size = 12,
face = "bold"
)
)
preview2_path <- file.path(
OUT2, "Figure2_preview.png"
)
grDevices::png(
preview2_path,
width = 260,
height = 245,
units = "mm",
res = 300,
type = "cairo",
bg = "white"
)
tryCatch(
print(preview2),
finally = grDevices::dev.off()
)
# Figure 3E额外输出PNG，方便发送预览
preview3E_path <- file.path(
OUT3E, "Figure3E_preview.png"
)
grDevices::png(
preview3E_path,
width = 190,
height = 95,
units = "mm",
res = 300,
type = "cairo",
bg = "white"
)
tryCatch(
print(p3E),
finally = grDevices::dev.off()
)
# ============================================================
# 8. 保存完整Source Data
# ============================================================
tables09D <- list(
Fig2A_embedding = d2A,
Fig2B_pseudotime = d2B,
Fig2B_coverage = pt_coverage09D,
Fig2B_state_summary = pt_state09D,
Fig2B_patient_medians = pt_patient09D,
Fig2C_Fig3E_patient_bins = dyn_bin09D,
Fig2C_Fig3E_GAM_curves = dyn_curve09D,
Fig2C_Fig3E_GAM_summary = dyn_stats09D,
Fig2D_patient_expansion = d2D,
Fig2D_common_patient_means = d2D_mean,
Fig2D_statistics = TCR$expansion_statistics,
Fig2E_clone_sharing = clone_sharing09D,
Fig2E_pie_data = d2E,
TCR_patient_Jaccard = TCR$sharing_patient
)
if (!is.null(HALLMARK09D)) {
tables09D$Fig2F_cell_scores <-
hallmark_long09D
tables09D$Fig2F_patient_scores <-
hallmark_patient09D
tables09D$Fig2F_statistics <-
hallmark_stats09D
tables09D$Fig2F_gene_coverage <-
HALLMARK09D$coverage
tables09D$Fig2F_gene_sets <-
dplyr::bind_rows(lapply(
names(HALLMARK09D$gene_sets),
function(nm) {
data.frame(
pathway = nm,
gene = HALLMARK09D$gene_sets[[nm]]
)
}
))
}
for (nm in names(tables09D)) {
write.csv(
tables09D[[nm]],
file.path(
SD09D, paste0(nm, ".csv")
),
row.names = FALSE,
na = "NA"
)
}
# ============================================================
# 9. 完整性检查
# ============================================================
expected_panels <- if (
is.null(p2F)
) {
5L
} else {
6L
}
checks09D <- c(
original_CD8 =
nrow(d2A) == 34303L,
discovery_tumor_CD8 =
nrow(tumor_meta) == 13393L,
PCA_dimensions =
ncol(pca09D) == 30L,
unique_lineage =
length(valid_lineages) == 1L,
pseudotime_available =
sum(valid_pt) > 0L,
gene_dynamics =
dplyr::n_distinct(
dyn_curve09D$gene
) == 10L,
TCR_cells_preserved =
nrow(TCR$tumor_TCR) == 5603L,
TCR_common_patients =
length(complete_TCR_units) == 6L,
TCR_clone_classes =
nrow(d2D_mean) == 12L,
clone_pie_complete =
sum(d2E$clones) ==
nrow(clone_sharing09D),
Figure2_PDF =
length(list.files(
OUT2, pattern = "^Fig2[A-F]\\.pdf$"
)) == expected_panels,
Figure2_TIFF =
length(list.files(
OUT2, pattern = "^Fig2[A-F]\\.tif$"
)) == expected_panels,
Figure3E_PDF =
file.exists(
file.path(OUT3E, "Fig3E.pdf")
),
previews_saved =
all(file.exists(c(
preview2_path,
preview3E_path
)))
)
if (!is.null(HALLMARK09D)) {
checks09D <- c(
checks09D,
hallmark_four_pathways =
nrow(hallmark_stats09D) == 4L,
hallmark_nine_pairs =
all(
hallmark_stats09D$patients == 9L
),
hallmark_scores_finite =
all(
is.finite(hallmark_long09D$score)
)
)
}
print(checks09D)
# ============================================================
# 10. 保存完整检查点
# ============================================================
checkpoint09D <- file.path(
CP, paste0("SIRPG_Step09D_", STAMP, ".rds")
)
saveRDS(
list(
Figure2 = list(
A = p2A,
B = p2B,
C = p2C,
D = p2D,
E = p2E,
F = p2F
),
Figure3E = p3E,
Supplementary = list(
TCR_expansion = pTCR_pair,
Hallmark = pHallmark_pair
),
pseudotime = tumor_meta,
lineages = lineages09D,
selected_lineage = li,
old_pseudotime_correlation =
pt_old_cor09D,
trajectory_summary = pt_state09D,
gene_dynamics = dyn_stats09D,
TCR_common_patients =
complete_TCR_units,
TCR_expansion = d2D_mean,
TCR_sharing = d2E,
Hallmark = HALLMARK09D,
Hallmark_statistics =
hallmark_stats09D,
Hallmark_error =
hallmark_error09D,
directories = list(
Figure2 = OUT2,
Figure3E = OUT3E,
Supplementary = OUTS
),
source_data = SD09D,
checks = checks09D,
session = sessionInfo()
),
checkpoint09D
)
# ============================================================
# 11. RESULT SUMMARY
# ============================================================
summary09D <- capture.output({
cat("========================================\n")
cat("STEP 09D | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Slingshot trajectory\n")
print(lineages09D)
cat(
"Finite pseudotime:",
sum(valid_pt), "/",
nrow(tumor_meta), "\n"
)
cat(
"Old vs new pseudotime Spearman:",
pt_old_cor09D, "\n"
)
print(
as.data.frame(pt_coverage09D),
row.names = FALSE
)
cat("\n[2] Pseudotime by state\n")
print(
as.data.frame(pt_state09D),
row.names = FALSE,
digits = 4
)
cat("\n[3] Gene dynamics\n")
print(
dyn_stats09D,
row.names = FALSE,
digits = 4
)
cat("\n[4] TCR expansion\n")
print(complete_TCR_units)
print(
as.data.frame(d2D_mean),
row.names = FALSE,
digits = 4
)
cat("\n[5] TCR clonotype sharing\n")
print(
d2E,
row.names = FALSE,
digits = 4
)
cat("\n[6] Hallmark analysis\n")
if (!is.null(HALLMARK09D)) {
cat("Completed: TRUE\n")
print(
HALLMARK09D$coverage,
row.names = FALSE
)
cat(
"Database version:",
HALLMARK09D$database$database_version,
"\n"
)
print(
as.data.frame(hallmark_stats09D),
row.names = FALSE,
digits = 5
)
} else {
cat("Completed: FALSE\n")
cat(
"Reason:",
hallmark_error09D,
"\n"
)
}
cat("\n[7] Final checks\n")
cat(
"Passed:",
sum(checks09D), "/",
length(checks09D), "\n"
)
if (any(!checks09D)) {
print(checks09D[!checks09D])
}
cat(
"Figure 2 complete:",
all(checks09D) && !is.null(p2F),
"\n"
)
cat("\n[8] Saved files\n")
cat("Figure 2:", OUT2, "\n")
cat("Figure 3E:", OUT3E, "\n")
cat("Supplementary:", OUTS, "\n")
cat("Source Data:", SD09D, "\n")
cat("Checkpoint:", checkpoint09D, "\n")
cat("\n[9] Previews\n")
cat(preview2_path, "\n")
cat(preview3E_path, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary09D,
file.path(SD09D, "RESULT_SUMMARY.txt")
)
cat(
paste(summary09D, collapse = "\n"),
"\n"
)
gc(verbose = FALSE)
# 自动打开预览图所在文件夹
if (.Platform$OS.type == "windows") {
shell.exec(normalizePath(OUT2))
}
# ============================================================
