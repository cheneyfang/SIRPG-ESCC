# Provenance: RStudio history: Step08B_001.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Plots inferred communications using the final Step08A checkpoint; original plot numbering differs from manuscript.
# SIRPG | Step 08B
# Figure 3A-D and Figure 5E-F
# Style reference: Manuscript-0712
# No CellChat recalculation
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(scales)
})
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
FONT <- "Arial"
stopifnot(capabilities("cairo"))
if (.Platform$OS.type == "windows") {
grDevices::windowsFonts(
Arial = grDevices::windowsFont("Arial")
)
}
stamp08B <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT3 <- file.path(
REV, "Draft_Figures", "Figure3", stamp08B
)
OUT5 <- file.path(
REV, "Draft_Figures", "Figure5", stamp08B
)
SD08B <- file.path(
REV, "Source_Data", paste0("Step08B_", stamp08B)
)
for (d in c(OUT3, OUT5, SD08B)) {
dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
# ============================================================
# 1. 读取已锁定的CellChat结果
# ============================================================
input08B <- file.path(
CP,
"SIRPG_Step08A_network_20261206_011857.rds"
)
stopifnot(file.exists(input08B))
NET08 <- readRDS(input08B)
stopifnot(
all(NET08$checks),
NET08$parameters$nboot == 1000L,
NET08$parameters$aggregation == "triMean",
nrow(NET08$network_global) == 3316L,
sum(NET08$group_summary$cells_after) == 26894L
)
net_all <- NET08$network_all
net_global <- NET08$network_global
GROUPS <- c(
"Epithelial cells",
"Myeloid cells",
"Fibroblasts",
"Endothelial cells",
"B cells",
"Plasma cells",
"Plasmablasts",
"Mast cells",
"T/NK cells",
"CD8_Teff/Tem",
"CD8_Tpex",
"CD8_Tex"
)
stopifnot(
setequal(GROUPS, unique(net_all$source)),
setequal(GROUPS, unique(net_all$target))
)
GROUP_LABELS <- setNames(GROUPS, GROUPS)
GROUP_LABELS["T/NK cells"] <- "Other T/NK cells"
STATE_ORDER <- c(
"CD8_Teff/Tem",
"CD8_Tpex",
"CD8_Tex"
)
# ============================================================
# 2. 配色
# 继承第一版文章近似色值
# ============================================================
GROUP_COL <- c(
"Epithelial cells"  = "#477CB5",
"Myeloid cells"     = "#579D8C",
"Fibroblasts"       = "#C46E32",
"Endothelial cells" = "#479649",
"B cells"           = "#B6A438",
"Plasma cells"      = "#7654AB",
"Plasmablasts"      = "#A66C94",
"Mast cells"        = "#685046",
"T/NK cells"        = "#659EBC",
"CD8_Teff/Tem"      = "#328747",
"CD8_Tpex"          = "#DDA13D",
"CD8_Tex"           = "#BF3036"
)
PATH_COL <- c(
"MHC-I" = "#4783BB",
"MIF"   = "#7654AB",
"APP"   = "#D36E69",
"CypA"  = "#48A74C",
"CD99"  = "#BA9445"
)
all_pathways <- sort(
unique(as.character(net_all$pathway))
)
extra_pathways <- setdiff(
all_pathways,
names(PATH_COL)
)
if (length(extra_pathways) > 0L) {
PATH_COL <- c(
PATH_COL,
setNames(
hcl.colors(length(extra_pathways), "Dark 3"),
extra_pathways
)
)
}
theme08 <- function() {
theme_classic(
base_family = FONT,
base_size = 8
) +
theme(
plot.title = element_text(
size = 10, hjust = 0.5
),
axis.title = element_text(size = 8),
axis.text = element_text(
size = 8, color = "black"
),
axis.line = element_line(linewidth = 0.4),
axis.ticks = element_line(linewidth = 0.4),
legend.title = element_text(size = 8),
legend.text = element_text(size = 7),
legend.key.size = grid::unit(3, "mm"),
plot.margin = margin(5, 5, 5, 5)
)
}
# ============================================================
# 3. 统一图件导出
# PDF + 600 dpi TIFF
# ============================================================
save08 <- function(p, directory, name, w, h) {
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
# 4. Figure 3A
# 全局通讯强度热图
#
# 汇总通过置换检验的配受体概率
# 不包含单独分析的CD47-SIRPG
# ============================================================
d3A <- expand.grid(
source = GROUPS,
target = GROUPS,
stringsAsFactors = FALSE
) |>
left_join(
NET08$global_summary,
by = c("source", "target")
) |>
mutate(
interactions = coalesce(interactions, 0L),
total_probability = coalesce(
total_probability, 0
)
)
stopifnot(
nrow(d3A) == 144L,
sum(d3A$interactions) == 3316L
)
d3A$source <- factor(
d3A$source, levels = rev(GROUPS)
)
d3A$target <- factor(
d3A$target, levels = GROUPS
)
p3A <- ggplot(
d3A,
aes(target, source, fill = total_probability)
) +
geom_tile(
color = "white",
linewidth = 0.25
) +
scale_fill_gradientn(
colors = c(
"#FFF9F2",
"#FDD9BD",
"#ED9974",
"#BD4939",
"#8B1018"
),
name = "Interaction\nstrength"
) +
scale_x_discrete(labels = GROUP_LABELS) +
scale_y_discrete(
labels = GROUP_LABELS,
position = "right"
) +
coord_fixed() +
labs(
title = "Cell-cell interaction strength",
x = "Receiver",
y = "Sender"
) +
theme08() +
theme(
axis.text.x = element_text(
angle = 55, hjust = 1, size = 7
),
axis.text.y = element_text(size = 7),
axis.line = element_blank(),
axis.ticks = element_blank(),
legend.position = "left"
)
save08(p3A, OUT3, "Fig3A", 115, 125)
# ============================================================
# 5. Figure 3B
# 上皮细胞 -> Tex
# 按实际通讯概率排列前12个配受体
# ============================================================
d3B <- NET08$epithelial |>
filter(
target == "CD8_Tex",
significant
) |>
arrange(desc(prob), LR_ID) |>
slice_head(n = 12)
d3B$label <- make.unique(d3B$pair)
d3B$label <- factor(
d3B$label,
levels = rev(as.character(d3B$label))
)
p3B <- ggplot(
d3B,
aes(prob, label, color = pathway)
) +
geom_point(size = 2.8) +
scale_color_manual(
values = PATH_COL,
name = NULL
) +
labs(
title = "Epithelium to CD8 Tex",
x = "Communication probability",
y = NULL
) +
theme08() +
theme(
legend.position = "right",
axis.text.y = element_text(size = 7.5)
)
save08(p3B, OUT3, "Fig3B", 105, 85)
# ============================================================
# 6. Figure 3C
# 上皮来源通讯在Tex与Teff/Tem间的差值
#
# 使用同一模型中的原始通讯概率
# 不将置换P值视为状态间差异检验
# ============================================================
d3C_all <- NET08$epithelial_compare
stopifnot(
all(c(
"prob__CD8_Tex",
"prob__CD8_Teff/Tem",
"significant__CD8_Tex",
"delta_probability"
) %in% names(d3C_all))
)
d3C <- d3C_all |>
filter(
significant__CD8_Tex,
is.finite(delta_probability),
delta_probability > 0
) |>
arrange(desc(delta_probability), LR_ID) |>
slice_head(n = 12)
stopifnot(nrow(d3C) > 0L)
d3C$label <- make.unique(d3C$pair)
d3C$label <- factor(
d3C$label,
levels = rev(as.character(d3C$label))
)
p3C <- ggplot(
d3C,
aes(delta_probability, label, fill = pathway)
) +
geom_col(width = 0.7) +
scale_fill_manual(
values = PATH_COL,
name = NULL
) +
labs(
title = "Epithelial signals toward Tex",
x = expression(
Delta * " probability (Tex - Teff/Tem)"
),
y = NULL
) +
theme08() +
theme(
legend.position = "right",
axis.text.y = element_text(size = 7.5)
)
save08(p3C, OUT3, "Fig3C", 110, 85)
# ============================================================
# 7. Figure 3D
# 多细胞来源的共抑制相关通讯
#
# 保留原稿中的LGALS9-HAVCR2、
# CD86-CTLA4和HLA-E-NKG2A
# 增加本次观察到的NECTIN2-TIGIT
# ============================================================
d3D_all <- net_all |>
filter(
target == "CD8_Tex",
LR_ID != unique(NET08$pair_all$LR_ID),
(
ligand == "LGALS9" &
receptor == "HAVCR2"
) |
(
ligand == "CD86" &
receptor == "CTLA4"
) |
(
ligand == "NECTIN2" &
receptor == "TIGIT"
) |
(
ligand == "HLA-E" &
grepl(
"KLRC1|NKG2A",
paste(receptor, LR_ID),
ignore.case = TRUE
)
)
)
stopifnot(nrow(d3D_all) > 0L)
# 每个LR配受体采用相同的发送细胞集合
pair_labels3D <- d3D_all |>
distinct(LR_ID, pair) |>
arrange(pair, LR_ID)
pair_labels3D$display_pair <- make.unique(
pair_labels3D$pair
)
d3D_all <- d3D_all |>
left_join(
pair_labels3D[, c("LR_ID", "display_pair")],
by = "LR_ID"
)
d3D_all$source <- factor(
d3D_all$source,
levels = GROUPS
)
d3D_all$display_pair <- factor(
d3D_all$display_pair,
levels = rev(pair_labels3D$display_pair)
)
# 仅显著且概率大于0的通讯绘制气泡
# 非显著结果仍保留在完整Source Data中
d3D <- d3D_all |>
filter(significant, prob > 0)
# 核查每个配受体的主要发送细胞
source_rank3D <- d3D_all |>
filter(significant, prob > 0) |>
group_by(LR_ID, pair) |>
arrange(desc(prob), .by_group = TRUE) |>
mutate(sender_rank = row_number()) |>
ungroup()
top_sender3D <- source_rank3D |>
filter(sender_rank == 1L) |>
select(
pair,
source,
prob,
P_report
)
myeloid_rank3D <- source_rank3D |>
filter(source == "Myeloid cells") |>
select(
pair,
prob,
sender_rank,
P_report
)
p3D <- ggplot(
d3D_all,
aes(source, display_pair)
) +
geom_tile(
fill = "white",
color = "#E5E5E5",
linewidth = 0.3
) +
geom_point(
data = d3D,
aes(size = prob, color = prob)
) +
scale_color_gradientn(
colors = c(
"#F8D6BD",
"#DB8C58",
"#B84C30",
"#831C17"
),
name = "Probability"
) +
scale_size_continuous(
range = c(1.1, 5),
name = "Probability"
) +
scale_x_discrete(labels = GROUP_LABELS) +
labs(
title = "Co-inhibitory signals toward CD8 Tex",
x = "Sender",
y = NULL
) +
theme08() +
theme(
axis.text.x = element_text(
angle = 55, hjust = 1,
size = 7
),
axis.text.y = element_text(size = 7),
axis.line = element_blank(),
axis.ticks = element_blank(),
legend.position = "right"
)
save08(p3D, OUT3, "Fig3D", 135, 85)
# ============================================================
# 8. Figure 5E
# CD47 -> SIRPG通讯热图
# ============================================================
d5E_all <- NET08$pair_all
stopifnot(
nrow(d5E_all) == 144L,
all(d5E_all$ligand == "CD47"),
all(d5E_all$receptor == "SIRPG")
)
# 保留三个CD8状态及剩余T/NK群
# 若其他细胞群存在显著接收通讯，也一并纳入
receivers5E <- unique(c(
STATE_ORDER,
"T/NK cells",
as.character(
d5E_all$target[d5E_all$significant]
)
))
d5E <- d5E_all |>
filter(target %in% receivers5E) |>
mutate(
display_prob = ifelse(significant, prob, 0),
display_label = ifelse(
significant,
sprintf("%.4f", prob),
"0"
)
)
d5E$source <- factor(
d5E$source,
levels = rev(GROUPS)
)
d5E$target <- factor(
d5E$target,
levels = receivers5E
)
p5E <- ggplot(
d5E,
aes(target, source, fill = display_prob)
) +
geom_tile(
color = "white",
linewidth = 0.35
) +
geom_text(
aes(label = display_label),
size = 2.25,
family = FONT
) +
scale_fill_gradientn(
colors = c(
"#FFF7F8",
"#F6C5CB",
"#E58090",
"#C53851",
"#9E122D"
),
name = "Comm.\nprob."
) +
scale_x_discrete(labels = GROUP_LABELS) +
scale_y_discrete(labels = GROUP_LABELS) +
labs(
title = "CD47 \u2192 SIRPG communication",
x = "Receiver",
y = "Sender"
) +
theme08() +
theme(
axis.text.x = element_text(
angle = 45, hjust = 1, size = 7
),
axis.text.y = element_text(size = 7),
axis.line = element_blank(),
axis.ticks = element_blank()
)
save08(p5E, OUT5, "Fig5E", 115, 105)
# ============================================================
# 9. Figure 5F
# CD47 -> SIRPG通讯圈图
#
# 连线颜色对应发送细胞
# 箭头指向接收细胞
# 线宽对应通讯概率
# ============================================================
circle_order <- c(
"CD8_Tpex",
"CD8_Tex",
"CD8_Teff/Tem",
"B cells",
"T/NK cells",
"Plasmablasts",
"Plasma cells",
"Myeloid cells",
"Mast cells",
"Fibroblasts",
"Epithelial cells",
"Endothelial cells"
)
theta <- pi / 2 -
2 * pi * (seq_along(circle_order) - 1) /
length(circle_order)
nodes5F <- data.frame(
group = circle_order,
x = cos(theta),
y = sin(theta),
theta = theta,
stringsAsFactors = FALSE
)
nodes5F$label_x <- 1.17 * nodes5F$x
nodes5F$label_y <- 1.17 * nodes5F$y
nodes5F$label <- unname(
GROUP_LABELS[nodes5F$group]
)
edges5F <- d5E_all |>
filter(significant, prob > 0)
stopifnot(nrow(edges5F) > 0L)
si <- match(edges5F$source, nodes5F$group)
ti <- match(edges5F$target, nodes5F$group)
stopifnot(!anyNA(si), !anyNA(ti))
edges5F$x <- nodes5F$x[si]
edges5F$y <- nodes5F$y[si]
edges5F$xend <- nodes5F$x[ti]
edges5F$yend <- nodes5F$y[ti]
nonself5F <- edges5F |>
filter(source != target)
# 将箭头终点稍微缩短，避免被节点遮挡
dx <- nonself5F$xend - nonself5F$x
dy <- nonself5F$yend - nonself5F$y
dist5F <- sqrt(dx^2 + dy^2)
nonself5F$x <- nonself5F$x +
0.045 * dx / dist5F
nonself5F$y <- nonself5F$y +
0.045 * dy / dist5F
nonself5F$xend <- nonself5F$xend -
0.065 * dx / dist5F
nonself5F$yend <- nonself5F$yend -
0.065 * dy / dist5F
# 自分泌通讯单独绘制小环
# 不删除自环结果
self5F <- edges5F |>
filter(source == target)
loop5F <- data.frame()
if (nrow(self5F) > 0L) {
loop5F <- bind_rows(lapply(
seq_len(nrow(self5F)),
function(i) {
z <- self5F[i, ]
th <- atan2(z$y, z$x)
a <- seq(
th + pi + 0.3,
th + 3*pi - 0.3,
length.out = 80
)
data.frame(
source = z$source,
LR_ID = z$LR_ID,
prob = z$prob,
x = 1.11*z$x + 0.11*cos(a),
y = 1.11*z$y + 0.11*sin(a),
loop = i
)
}
))
}
p5F <- ggplot() +
geom_curve(
data = nonself5F,
aes(
x = x,
y = y,
xend = xend,
yend = yend,
color = source,
linewidth = prob
),
curvature = 0.16,
alpha = 0.60,
arrow = grid::arrow(
type = "closed",
length = grid::unit(1.5, "mm")
)
)
if (nrow(loop5F) > 0L) {
p5F <- p5F +
geom_path(
data = loop5F,
aes(
x, y,
group = loop,
color = source,
linewidth = prob
),
alpha = 0.6,
arrow = grid::arrow(
type = "closed",
length = grid::unit(1.4, "mm")
)
)
}
p5F <- p5F +
geom_point(
data = nodes5F,
aes(x, y, color = group),
size = 3.5
) +
geom_text(
data = nodes5F,
aes(
label_x,
label_y,
label = label
),
family = FONT,
size = 2.4
) +
scale_color_manual(values = GROUP_COL) +
scale_linewidth_continuous(
range = c(0.25, 1.8),
name = "Comm. prob."
) +
guides(color = "none") +
coord_fixed(
xlim = c(-1.65, 1.65),
ylim = c(-1.45, 1.45),
clip = "off"
) +
labs(
title = "CD47 \u2192 SIRPG network"
) +
theme_void(
base_family = FONT,
base_size = 8
) +
theme(
plot.title = element_text(
size = 10,
hjust = 0.5
),
legend.position = "bottom",
plot.margin = margin(5, 8, 5, 8)
)
save08(p5F, OUT5, "Fig5F", 135, 125)
# ============================================================
# 10. 预览组图
# Figure 3E尚待复核，不提前加入
# ============================================================
tag_theme <- theme(
plot.tag = element_text(
family = FONT,
size = 12,
face = "bold"
)
)
preview3 <- wrap_plots(
A = p3A + labs(tag = "A"),
B = p3B + labs(tag = "B"),
C = p3C + labs(tag = "C"),
D = p3D + labs(tag = "D"),
design = "
AB
AC
DD
",
widths = c(1.1, 1),
heights = c(1, 1, 1)
) & tag_theme
preview5 <- wrap_plots(
p5E + labs(tag = "E"),
p5F + labs(tag = "F"),
widths = c(1, 1.1)
) & tag_theme
save_preview08 <- function(p, path, w, h) {
grDevices::png(
path,
width = w,
height = h,
units = "mm",
res = 300,
type = "cairo",
bg = "white"
)
tryCatch(
print(p),
finally = grDevices::dev.off()
)
stopifnot(
file.exists(path),
file.info(path)$size > 0
)
}
preview3_path <- file.path(
OUT3, "Figure3_ABCD_preview.png"
)
preview5_path <- file.path(
OUT5, "Figure5_EF_preview.png"
)
save_preview08(
preview3, preview3_path,
220, 245
)
save_preview08(
preview5, preview5_path,
230, 125
)
# ============================================================
# 11. 保存正式图件对应Source Data
# ============================================================
tables08B <- list(
Fig3A_global_strength = d3A,
Fig3B_epithelial_top = d3B,
Fig3C_epithelial_delta = d3C,
Fig3C_all_interactions = d3C_all,
Fig3D_all_senders = d3D_all,
Fig3D_significant = d3D,
Fig3D_sender_ranking = source_rank3D,
Fig3D_top_senders = top_sender3D,
Fig3D_myeloid_ranking = myeloid_rank3D,
Fig5E_heatmap = d5E,
Fig5E_complete_matrix = d5E_all,
Fig5F_edges = edges5F,
Fig5F_nodes = nodes5F,
CD47_SIRPG_receiver_summary =
NET08$pair_receiver_summary,
CellChat_gene_coverage =
NET08$gene_coverage
)
for (nm in names(tables08B)) {
write.csv(
tables08B[[nm]],
file.path(SD08B, paste0(nm, ".csv")),
row.names = FALSE,
na = "NA"
)
}
# ============================================================
# 12. 定位Figure 3E原始拟时序图
# 仅寻找文件，不自动纳入正式图件
# ============================================================
original_main <- file.path(
ROOT, "分析结果", "Figure", "Main"
)
original_files <- list.files(
original_main,
recursive = TRUE,
full.names = TRUE,
pattern = "\\.(pdf|tif|png)$",
ignore.case = TRUE
)
original_files <- gsub(
"\\\\", "/", original_files
)
old3E_candidates <- original_files[
grepl(
"/3/.*(trajectory|pseudotime|exhaustion)|fig(ure)?[ _.-]*3e",
original_files,
ignore.case = TRUE
)
]
# ============================================================
# 13. 保存图形检查点
# ============================================================
checkpoint08B <- file.path(
CP,
paste0(
"SIRPG_Step08B_plots_",
stamp08B,
".rds"
)
)
saveRDS(
list(
Figure3 = list(
A = p3A,
B = p3B,
C = p3C,
D = p3D
),
Figure5 = list(
E = p5E,
F = p5F
),
previews = list(
Figure3 = preview3,
Figure5 = preview5
),
directories = list(
Figure3 = OUT3,
Figure5 = OUT5
),
source_data = SD08B,
original3E_candidates = old3E_candidates,
input_checkpoint = input08B,
session = sessionInfo()
),
checkpoint08B
)
# ============================================================
# 14. 完整性检查
# ============================================================
count_files08 <- function(d, extension) {
length(list.files(
d,
pattern = paste0("\\.", extension, "$")
))
}
checks08B <- c(
network_groups =
length(GROUPS) == 12L,
network_cells =
sum(NET08$group_summary$cells_after) == 26894L,
Fig3A_complete_matrix =
nrow(d3A) == 144L,
Fig3A_edges =
sum(d3A$interactions) == 3316L,
Fig3B_significant =
all(d3B$significant),
Fig3C_positive_delta =
all(d3C$delta_probability > 0),
Fig3D_all_significant =
all(d3D$significant),
Fig5E_correct_orientation =
all(
d5E$ligand == "CD47" &
d5E$receptor == "SIRPG"
),
Fig5F_all_significant_edges =
nrow(edges5F) ==
nrow(NET08$pair_significant),
Fig3_PDF =
count_files08(OUT3, "pdf") == 4L,
Fig3_TIFF =
count_files08(OUT3, "tif") == 4L,
Fig5_PDF =
count_files08(OUT5, "pdf") == 2L,
Fig5_TIFF =
count_files08(OUT5, "tif") == 2L,
checkpoint_saved =
file.exists(checkpoint08B)
)
stopifnot(all(checks08B))
# ============================================================
# 15. RESULT SUMMARY
# ============================================================
summary08B <- capture.output({
cat("========================================\n")
cat("STEP 08B | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Figure 3A\n")
cat("Groups:", length(GROUPS), "\n")
cat("Significant global edges:",
sum(d3A$interactions), "\n")
cat("\n[2] Figure 3B: top epithelial signals\n")
print(
as.data.frame(
d3B[, c(
"pair", "pathway", "prob", "P_report"
)]
),
row.names = FALSE,
digits = 5
)
cat("\n[3] Figure 3C: positive probability differences\n")
print(
as.data.frame(
d3C[, c(
"pair",
"pathway",
"delta_probability"
)]
),
row.names = FALSE,
digits = 5
)
cat("\n[4] Figure 3D: strongest senders\n")
print(
as.data.frame(top_sender3D),
row.names = FALSE,
digits = 5
)
cat("\nMyeloid sender rankings:\n")
print(
as.data.frame(myeloid_rank3D),
row.names = FALSE,
digits = 5
)
cat("\n[5] Figure 5E: CD47-SIRPG\n")
print(
as.data.frame(NET08$pair_receiver_summary),
row.names = FALSE,
digits = 5
)
cat("\n[6] Figure 5F\n")
cat("Significant edges:", nrow(edges5F), "\n")
cat("Self-interactions:", nrow(self5F), "\n")
cat("\n[7] Original Figure 3E candidates\n")
if (length(old3E_candidates)) {
cat(
head(old3E_candidates, 15),
sep = "\n"
)
} else {
cat("No matching individual files found.\n")
}
cat("\n[8] Checks\n")
cat(
"Passed:",
sum(checks08B), "/",
length(checks08B), "\n"
)
cat("\n[9] Output directories\n")
cat("Figure 3:", OUT3, "\n")
cat("Figure 5:", OUT5, "\n")
cat("Source Data:", SD08B, "\n")
cat("Checkpoint:", checkpoint08B, "\n")
cat("\n[10] Preview files\n")
cat(preview3_path, "\n")
cat(preview5_path, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary08B,
file.path(SD08B, "RESULT_SUMMARY.txt")
)
cat(
paste(summary08B, collapse = "\n"),
"\n"
)
gc(verbose = FALSE)
# ============================================================
