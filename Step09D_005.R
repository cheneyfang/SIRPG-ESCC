# Provenance: RStudio history: Step09D_005.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Trajectory and Hallmark plotting workflow. Run initial section then continuation in same session; GAM later updated in 11A.
# SIRPG | Step 09D
# Figure 2A-F and Figure 3E
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(SeuratObject)
library(Matrix)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(slingshot)
library(mgcv)
})
future::plan(future::sequential)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
RD <- file.path(ROOT, "分析结果", "RData")
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT2 <- file.path(
REV, "Draft_Figures", "Figure2", STAMP
)
OUT3E <- file.path(
REV, "Draft_Figures", "Figure3", STAMP
)
OUTS <- file.path(
REV, "Draft_Figures", "Supplementary", STAMP
)
SD09D <- file.path(
REV, "Source_Data", paste0("Step09D_", STAMP)
)
for (d in c(OUT2, OUT3E, OUTS, SD09D)) {
dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
FONT <- "Arial"
SEED <- 4753288L
stopifnot(capabilities("cairo"))
if (.Platform$OS.type == "windows") {
grDevices::windowsFonts(
Arial = grDevices::windowsFont("Arial")
)
}
STATES <- c("Teff/Tem", "Tpex", "Tex")
STATE_COL <- c(
"Teff/Tem" = "#328747",
"Tpex" = "#DDA13D",
"Tex" = "#BF3036"
)
CLONE_COL <- c(
"Singleton (1)" = "#C6DDEE",
"Small (2-4)" = "#5EA4CA",
"Medium (5-19)" = "#E0A244",
"Large (>=20)" = "#B62B35"
)
GENES2C <- c(
"GZMK", "TCF7", "GZMB", "PDCD1",
"TOX", "HAVCR2", "ENTPD1", "LAG3"
)
GENES3E <- c(
"TOX", "PDCD1", "HAVCR2", "LAG3",
"TIGIT", "CTLA4", "ENTPD1"
)
# ============================================================
# 1. 恢复已锁定数据
# ============================================================
AUD <- readRDS(file.path(
CP, "SIRPG_Step09B_20261206_120902.rds"
))
TCR <- readRDS(file.path(
CP, "SIRPG_Step09C_20261206_121348.rds"
))
stopifnot(
all(AUD$checks),
all(TCR$checks),
nrow(AUD$origin) == 34303L,
length(AUD$tumor_index) == 13393L,
nrow(TCR$tumor_TCR) == 5603L,
"umap" %in% names(AUD$embeddings)
)
origin <- AUD$origin
origin$state <- factor(
origin$state,
levels = STATES
)
embedding <- AUD$embeddings$umap
stopifnot(
!anyDuplicated(embedding$cell),
setequal(origin$cell, embedding$cell)
)
d2A <- origin |>
left_join(embedding, by = "cell")
tumor_meta <- origin[AUD$tumor_index, ]
stopifnot(
all(tumor_meta$tissue_verified == "Tumor"),
n_distinct(tumor_meta$unit) == 10L
)
# ============================================================
# 2. 原稿风格主题及导出函数
# ============================================================
theme09D <- function() {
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
legend.title = element_text(size = 8),
legend.text = element_text(size = 7),
legend.key.size = grid::unit(3, "mm"),
plot.margin = margin(5, 5, 5, 5)
)
}
save09D <- function(
p, directory, name, w, h
) {
pdf_path <- file.path(
directory, paste0(name, ".pdf")
)
tif_path <- file.path(
directory, paste0(name, ".tif")
)
grDevices::cairo_pdf(
pdf_path,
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
tif_path,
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
# ============================================================
# 3. Figure 2A
# 保留历史UMAP及全部CD8细胞状态
# ============================================================
set.seed(SEED)
d2A <- d2A[sample.int(nrow(d2A)), ]
p2A <- ggplot(
d2A,
aes(UMAP_1, UMAP_2, color = state)
) +
geom_point(
size = 0.22,
alpha = 0.8,
stroke = 0
) +
scale_color_manual(
values = STATE_COL,
name = NULL
) +
coord_fixed() +
labs(
title = "CD8+ T cell states",
x = "UMAP 1",
y = "UMAP 2"
) +
guides(
color = guide_legend(
override.aes = list(
size = 2.5,
alpha = 1
)
)
) +
theme09D()
save09D(p2A, OUT2, "Fig2A", 105, 90)
# ============================================================
# 4. 恢复发现队列肿瘤CD8细胞的原始PCA
# 不重新进行PCA
# ============================================================
traj_cache09D <- file.path(
CP, "Step09D_discovery_pca.rds"
)
if (!file.exists(traj_cache09D)) {
pca09D <- local({
x <- readRDS(file.path(
RD, "CD8_trajectory.rds"
))
stopifnot(
ncol(x) == 34303L,
"pca" %in% Reductions(x)
)
em <- Embeddings(x[["pca"]])
stopifnot(
all(tumor_meta$cell %in% rownames(em)),
ncol(em) == 30L
)
out <- em[
tumor_meta$cell,
,
drop = FALSE
]
rm(x, em)
gc(verbose = FALSE)
out
})
saveRDS(pca09D, traj_cache09D)
} else {
pca09D <- readRDS(traj_cache09D)
}
stopifnot(
identical(rownames(pca09D), tumor_meta$cell),
nrow(pca09D) == 13393L,
ncol(pca09D) == 30L,
all(is.finite(pca09D))
)
# ============================================================
# 5. 重新计算Slingshot
#
# 沿用原稿指定起点和终点的分析逻辑
# Teff/Tem为起点，Tex为终点
# 不使用UMAP作为拟时序计算空间
# ============================================================
PT_CACHE <- file.path(
CP, "Step09D_slingshot_discovery.rds"
)
if (!file.exists(PT_CACHE)) {
cat("\nComputing Slingshot in PCA space...\n")
set.seed(SEED)
sl09D <- slingshot::slingshot(
pca09D,
clusterLabels = as.character(
tumor_meta$state
),
start.clus = "Teff/Tem",
end.clus = "Tex",
approx_points = 150
)
PT09D <- slingshot::slingPseudotime(
sl09D, na = TRUE
)
lineages09D <- slingshot::slingLineages(
sl09D
)
weights09D <- slingshot::slingCurveWeights(
sl09D
)
saveRDS(
list(
model = sl09D,
pseudotime = PT09D,
lineages = lineages09D,
weights = weights09D,
cells = tumor_meta$cell
),
PT_CACHE
)
}
PT_RESULT <- readRDS(PT_CACHE)
stopifnot(
identical(PT_RESULT$cells, tumor_meta$cell)
)
PT09D <- PT_RESULT$pseudotime
lineages09D <- PT_RESULT$lineages
print(lineages09D)
# 只接受预先指定起终点的唯一轨迹
# 不按照基因变化趋势挑选轨迹
valid_lineages <- which(vapply(
lineages09D,
function(z) {
length(z) >= 2L &&
z[1] == "Teff/Tem" &&
tail(z, 1) == "Tex"
},
logical(1)
))
if (length(valid_lineages) != 1L) {
print(lineages09D)
stop(
"没有唯一符合预设起终点的轨迹，",
"Slingshot结果已保存，请反馈lineages。"
)
}
li <- valid_lineages[1]
stopifnot(nrow(PT09D) == nrow(tumor_meta))
if (!is.null(rownames(PT09D))) {
stopifnot(
identical(rownames(PT09D), tumor_meta$cell)
)
}
tumor_meta$pseudotime <- as.numeric(
PT09D[, li]
)
tumor_meta$old_pseudotime <-
AUD$metadata$pseudotime[
match(tumor_meta$cell, AUD$metadata$cell)
]
valid_pt <- is.finite(
tumor_meta$pseudotime
)
stopifnot(
sum(valid_pt) > 0L,
diff(range(tumor_meta$pseudotime[valid_pt])) > 0
)
pt_range <- range(
tumor_meta$pseudotime[valid_pt]
)
# 统一为0-100拟时序
# 仅用于图形展示
tumor_meta$PT100 <- NA_real_
tumor_meta$PT100[valid_pt] <-
100 * (
tumor_meta$pseudotime[valid_pt] -
pt_range[1]
) / diff(pt_range)
pt_coverage09D <- tumor_meta |>
group_by(dataset, state) |>
summarise(
cells = n(),
valid_pseudotime = sum(is.finite(PT100)),
patients = n_distinct(unit),
.groups = "drop"
)
pt_state09D <- tumor_meta |>
filter(is.finite(PT100)) |>
group_by(dataset, state) |>
summarise(
cells = n(),
median_PT = median(PT100),
Q1 = quantile(PT100, 0.25),
Q3 = quantile(PT100, 0.75),
.groups = "drop"
)
pt_patient09D <- tumor_meta |>
filter(is.finite(PT100)) |>
group_by(dataset, unit, state) |>
summarise(
cells = n(),
median_PT = median(PT100),
.groups = "drop"
)
pt_old_cor09D <- cor(
tumor_meta$pseudotime,
tumor_meta$old_pseudotime,
method = "spearman",
use = "complete.obs"
)
# ============================================================
# 6. Figure 2B
# 在历史UMAP上展示新拟时序
# 不绘制未经验证的投影曲线或方向箭头
# ============================================================
d2B <- tumor_meta |>
left_join(embedding, by = "cell") |>
arrange(PT100)
p2B <- ggplot(
d2B,
aes(UMAP_1, UMAP_2, color = PT100)
) +
geom_point(
size = 0.27,
alpha = 0.85,
stroke = 0
) +
scale_color_viridis_c(
option = "plasma",
limits = c(0, 100),
na.value = "#D5D5D5",
name = "Pseudotime"
) +
coord_fixed() +
labs(
title = "CD8+ T cell pseudotime",
x = "UMAP 1",
y = "UMAP 2"
) +
theme09D()
save09D(p2B, OUT2, "Fig2B", 105, 90)
# ============================================================
# 7. Figure 2C及Figure 3E
# 基因沿拟时序的表达动态
#
# 先计算患者内拟时序区间平均表达
# 再拟合描述性GAM曲线
# 不使用细胞级P值
# ============================================================
all_genes09D <- unique(
c(GENES2C, GENES3E)
)
stopifnot(
all(all_genes09D %in% colnames(AUD$expression))
)
idx_expr <- match(
tumor_meta$cell,
rownames(AUD$expression)
)
stopifnot(!anyNA(idx_expr))
expr_tumor09D <- AUD$expression[
idx_expr,
all_genes09D,
drop = FALSE
]
stopifnot(
identical(
rownames(expr_tumor09D),
tumor_meta$cell
)
)
dyn_data09D <- data.frame(
cell = tumor_meta$cell,
dataset = tumor_meta$dataset,
unit = tumor_meta$unit,
state = tumor_meta$state,
PT100 = tumor_meta$PT100,
expr_tumor09D,
check.names = FALSE
)
# 固定20个拟时序区间
# 每位患者每个区间至少5个细胞
dyn_long09D <- dyn_data09D |>
filter(is.finite(PT100)) |>
mutate(
PT_bin = cut(
PT100,
breaks = seq(0, 100, by = 5),
include.lowest = TRUE,
labels = FALSE
)
) |>
pivot_longer(
cols = all_of(all_genes09D),
names_to = "gene",
values_to = "expression"
)
dyn_bin09D <- dyn_long09D |>
group_by(
dataset, unit, gene, PT_bin
) |>
summarise(
cells = n(),
PT = mean(PT100),
mean_expression = mean(expression),
.groups = "drop"
) |>
filter(cells >= 5L)
# 每位患者在拟合中具有相同总权重
dyn_bin09D <- dyn_bin09D |>
group_by(gene, unit) |>
mutate(
weight = 1 / n()
) |>
ungroup()
fit_gene09D <- function(g) {
d <- dyn_bin09D |>
filter(gene == g)
stopifnot(
nrow(d) >= 10L,
n_distinct(d$PT) >= 5L
)
fit <- mgcv::gam(
mean_expression ~ s(PT, k = 5),
data = d,
weights = weight,
method = "REML"
)
grid <- data.frame(
PT = seq(
min(d$PT),
max(d$PT),
length.out = 200
)
)
grid$fitted <- as.numeric(
predict(fit, newdata = grid)
)
grid$gene <- g
# 记录曲线变化方向
# 不预设单调增加或减少
slope <- diff(grid$fitted)
stats <- data.frame(
gene = g,
patients = n_distinct(d$unit),
patient_bins = nrow(d),
fitted_start = head(grid$fitted, 1),
fitted_end = tail(grid$fitted, 1),
end_minus_start =
tail(grid$fitted, 1) -
head(grid$fitted, 1),
increasing_fraction =
mean(slope > 1e-8),
decreasing_fraction =
mean(slope < -1e-8)
)
list(
curve = grid,
stats = stats
)
}
dyn_fit09D <- lapply(
all_genes09D,
fit_gene09D
)
dyn_curve09D <- bind_rows(
lapply(dyn_fit09D, `[[`, "curve")
)
dyn_stats09D <- bind_rows(
lapply(dyn_fit09D, `[[`, "stats")
)
GENE_COL <- setNames(
rep("#BF3036", length(all_genes09D)),
all_genes09D
)
GENE_COL[c("GZMK", "TCF7")] <- "#328747"
GENE_COL["HAVCR2"] <- "#DDA13D"
make_dynamic_plot <- function(genes, ncol) {
d <- dyn_curve09D |>
filter(gene %in% genes)
d$gene <- factor(
d$gene,
levels = genes
)
ggplot(
d,
aes(PT, fitted, color = gene)
) +
geom_line(
linewidth = 0.85
) +
scale_color_manual(
values = GENE_COL
) +
scale_x_continuous(
breaks = c(0, 25, 50, 75, 100)
) +
facet_wrap(
~ gene,
scales = "free_y",
ncol = ncol
) +
labs(
x = "Pseudotime",
y = "Fitted expression"
) +
theme09D() +
theme(
legend.position = "none",
strip.text = element_text(
face = "italic",
size = 8
),
panel.spacing = grid::unit(3, "mm")
)
}
p2C <- make_dynamic_plot(
GENES2C, ncol = 4
)
p3E <- make_dynamic_plot(
GENES3E, ncol = 4
)
save09D(p2C, OUT2, "Fig2C", 190, 95)
save09D(p3E, OUT3E, "Fig3E", 190, 95)
# ============================================================
# 8. Figure 2D
# 患者等权克隆扩增比例
#
# 三个状态统一使用相同的6位患者
# ============================================================
complete_TCR_units <- TCR$expansion_patient |>
filter(eligible) |>
group_by(unit) |>
summarise(
states = n_distinct(state),
.groups = "drop"
) |>
filter(states == 3L) |>
pull(unit)
stopifnot(length(complete_TCR_units) == 6L)
expansion_common09D <- TCR$expansion_patient |>
filter(
unit %in% complete_TCR_units,
eligible
)
stopifnot(
nrow(expansion_common09D) == 18L
)
d2D <- expansion_common09D |>
select(
unit, state,
singleton_percent,
small_percent,
medium_percent,
large_percent
) |>
pivot_longer(
cols = ends_with("_percent"),
names_to = "clone_class",
values_to = "percent"
)
class_map09D <- c(
singleton_percent = "Singleton (1)",
small_percent = "Small (2-4)",
medium_percent = "Medium (5-19)",
large_percent = "Large (>=20)"
)
d2D$clone_class <- factor(
unname(class_map09D[d2D$clone_class]),
levels = names(CLONE_COL)
)
d2D$state <- factor(
d2D$state,
levels = STATES
)
d2D_mean <- d2D |>
group_by(state, clone_class) |>
summarise(
patients = n(),
mean_percent = mean(percent),
.groups = "drop"
)
stopifnot(
all(d2D_mean$patients == 6L),
all(abs(
tapply(
d2D_mean$mean_percent,
d2D_mean$state,
sum
) - 100
) < 1e-8)
)
p2D <- ggplot(
d2D_mean,
aes(state, mean_percent, fill = clone_class)
) +
geom_col(
width = 0.68
) +
scale_fill_manual(
values = CLONE_COL,
name = NULL
) +
scale_y_continuous(
breaks = seq(0, 100, 25),
expand = expansion(mult = c(0, 0.02))
) +
labs(
title = "Clonal expansion",
subtitle = "6 matched patients",
x = NULL,
y = "Percentage of paired-TCR cells"
) +
theme09D()
save09D(p2D, OUT2, "Fig2D", 105, 85)
# ============================================================
# 9. Figure 2D补充统计图
# 配对患者的扩增克隆比例
# ============================================================
d2D_pair <- expansion_common09D |>
filter(
state %in% c("Teff/Tem", "Tex")
) |>
select(
unit, state,
expanded_percent,
large_percent
) |>
pivot_longer(
cols = c(expanded_percent, large_percent),
names_to = "metric",
values_to = "percent"
)
d2D_pair$state <- factor(
d2D_pair$state,
levels = c("Teff/Tem", "Tex")
)
metric_labels <- c(
expanded_percent =
"Expanded clones\nFDR = 0.125",
large_percent =
"Large clones\nFDR = 0.125"
)
pTCR_pair <- ggplot(
d2D_pair,
aes(state, percent)
) +
geom_line(
aes(group = unit),
color = "#AAAAAA",
linewidth = 0.45
) +
geom_point(
aes(color = state),
size = 2
) +
scale_color_manual(
values = STATE_COL
) +
facet_wrap(
~ metric,
labeller = as_labeller(metric_labels)
) +
labs(
x = NULL,
y = "Percentage of paired-TCR cells"
) +
theme09D() +
theme(
legend.position = "none"
)
save09D(
pTCR_pair,
OUTS,
"TCR_expansion_patient_pairs",
120, 80
)
# ============================================================
# 10. Figure 2E
# 保留原稿克隆共享饼图
#
# 每个克隆只计数一次
# 采用三个状态均合格的6位患者
# ============================================================
clone_sharing09D <- TCR$tumor_TCR |>
filter(unit %in% complete_TCR_units) |>
group_by(unit, clone_id) |>
summarise(
cells = n(),
states = n_distinct(state),
.groups = "drop"
)
clone_sharing09D$category <- factor(
clone_sharing09D$states,
levels = 1:3,
labels = c(
"State-restricted",
"Shared across 2 states",
"Shared across 3 states"
)
)
d2E <- clone_sharing09D |>
count(category, name = "clones", .drop = FALSE) |>
mutate(
percent = 100 * clones / sum(clones)
)
# ============================================================
