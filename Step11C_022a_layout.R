# Provenance: RStudio history: Step11C_022.R lines 1–361
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Final layout of Fig2B and Fig3A; preliminary Fig5F superseded.
# SIRPG | Step 11C
# Final layout: Figure 2B, 3A, 5F
# ============================================================
library(ggplot2)
library(patchwork)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT <- setNames(
file.path(
REV, "Draft_Figures",
paste0("Figure", c(2, 3, 5)), STAMP
),
c("F2", "F3", "F5")
)
for (p in OUT) {
dir.create(p, recursive = TRUE, showWarnings = FALSE)
}
J <- readRDS(file.path(
CP, "SIRPG_Step11B_20261206_142738.rds"
))
# ============================================================
# 1. Export function
# ============================================================
save11C <- function(p, folder, name, w, h) {
ggsave(
file.path(folder, paste0(name, ".pdf")),
p, device = grDevices::cairo_pdf,
width = w, height = h, units = "mm",
bg = "white", limitsize = FALSE
)
ggsave(
file.path(folder, paste0(name, ".tif")),
p, device = "tiff",
width = w, height = h, units = "mm",
dpi = 600, compression = "lzw",
type = "cairo", bg = "white",
limitsize = FALSE
)
ggsave(
file.path(folder, paste0(name, "_preview.png")),
p, width = w, height = h,
units = "mm", dpi = 300, bg = "white"
)
}
# ============================================================
# 2. Figure 2B
# 灰色背景：未参与拟时序分析的细胞
# 彩色细胞：原有13,393个肿瘤CD8 T细胞
# ============================================================
p2B_final <- J$Figure2$B
A <- ggplot_build(J$Figure2$A)$data[[1]]
B <- ggplot_build(J$Figure2$B)$data[[1]]
stopifnot(
nrow(A) == 34303L,
nrow(B) == 13393L,
all(is.finite(A$x)),
all(is.finite(A$y)),
all(is.finite(B$x)),
all(is.finite(B$y))
)
coord_key <- function(x, y) {
paste(
sprintf("%.12g", x),
sprintf("%.12g", y),
sep = "_"
)
}
key_A <- coord_key(A$x, A$y)
key_B <- coord_key(B$x, B$y)
stopifnot(all(key_B %in% key_A))
background2B <- data.frame(
UMAP_1 = A$x[!key_A %in% key_B],
UMAP_2 = A$y[!key_A %in% key_B]
)
background_layer <- geom_point(
data = background2B,
aes(x = UMAP_1, y = UMAP_2),
inherit.aes = FALSE,
color = "#D9D9D9",
size = 0.16,
alpha = 0.65,
stroke = 0,
show.legend = FALSE
)
# 将灰色背景放置在原彩色图层下方
p2B_final$layers <- c(
list(background_layer),
p2B_final$layers
)
p2B_final <- p2B_final +
labs(
title = "CD8+ T cell pseudotime",
subtitle = "Colored: discovery tumor CD8 T cells"
)
save11C(
p2B_final, OUT["F2"],
"Fig2B", 110, 105
)
# 检查原拟时序图层坐标是否完全保留
B_after <- ggplot_build(p2B_final)$data[[2]]
stopifnot(
nrow(B_after) == nrow(B),
identical(B_after$x, B$x),
identical(B_after$y, B$y),
identical(B_after$colour, B$colour)
)
# ============================================================
# 3. Figure 3A
# 缩短细胞名称，消除横坐标裁切
# ============================================================
p3A_final <- J$Figure3$A
SHORT_NAMES <- c(
"Epithelial cells" = "Epithelial",
"Myeloid cells" = "Myeloid",
"Fibroblasts" = "Fibroblasts",
"Endothelial cells" = "Endothelial",
"B cells" = "B cells",
"Plasma cells" = "Plasma cells",
"Plasmablasts" = "Plasmablasts",
"Mast cells" = "Mast cells",
"Other T/NK cells" = "Other T/NK",
"CD8_Teff/Tem" = "CD8 Teff/Tem",
"CD8_Tpex" = "CD8 Tpex",
"CD8_Tex" = "CD8 Tex"
)
short_label <- function(x) {
out <- unname(SHORT_NAMES[as.character(x)])
out[is.na(out)] <-
as.character(x)[is.na(out)]
out
}
# 保留原坐标顺序和scale设置
# 仅替换显示名称
sx <- p3A_final$scales$get_scales("x")
sy <- p3A_final$scales$get_scales("y")
if (!is.null(sx)) {
sx$labels <- short_label
} else {
p3A_final <- p3A_final +
scale_x_discrete(labels = short_label)
}
if (!is.null(sy)) {
sy$labels <- short_label
} else {
p3A_final <- p3A_final +
scale_y_discrete(labels = short_label)
}
p3A_final <- p3A_final +
theme(
axis.text.x = element_text(
angle = 55,
hjust = 1,
vjust = 1,
size = 8
),
axis.text.y = element_text(size = 8),
plot.margin = ggplot2::margin(
5, 8, 8, 15,
unit = "mm"
)
)
save11C(
p3A_final, OUT["F3"],
"Fig3A", 145, 135
)
# ============================================================
# 4. Figure 5F
# 使用圆周外侧的静态标签
# 不改变节点、连线、箭头和通讯概率
# ============================================================
p5F_final <- J$Figure5$F
BF <- ggplot_build(p5F_final)
text_i <- which(vapply(
p5F_final$layers,
function(z) {
inherits(z$geom, "GeomText") ||
inherits(z$geom, "GeomTextRepel")
},
logical(1)
))
stopifnot(length(text_i) == 1L)
old_lab <- BF$data[[text_i]]
stopifnot(
all(c("x", "y", "label") %in% names(old_lab)),
nrow(old_lab) == 12L,
!anyDuplicated(old_lab$label)
)
# 明确识别原12个节点的坐标
point_i <- which(vapply(
p5F_final$layers,
function(z) inherits(z$geom, "GeomPoint"),
logical(1)
))
point_i <- point_i[vapply(
point_i,
function(i) {
d <- BF$data[[i]]
nrow(d) == 12L &&
all(c("x", "y") %in% names(d)) &&
all(is.finite(d$x)) &&
all(is.finite(d$y)) &&
nrow(unique(d[, c("x", "y")])) == 12L
},
logical(1)
)]
stopifnot(length(point_i) == 1L)
nodes <- BF$data[[point_i]][, c("x", "y")]
cx <- mean(nodes$x)
cy <- mean(nodes$y)
# 根据圆周角度，将文字和对应节点匹配
node_angle <- atan2(
nodes$y - cy,
nodes$x - cx
)
label_angle <- atan2(
old_lab$y - cy,
old_lab$x - cx
)
angle_diff <- outer(
label_angle,
node_angle,
function(a, b) {
abs(atan2(sin(a - b), cos(a - b)))
}
)
node_match <- apply(
angle_diff,
1, which.min
)
stopifnot(
length(unique(node_match)) == 12L,
max(angle_diff[
cbind(seq_len(12L), node_match)
]) < pi / 6
)
labs5F <- data.frame(
label = short_label(old_lab$label),
node_x = nodes$x[node_match],
node_y = nodes$y[node_match]
)
# 沿径向向外移动文字
dx <- labs5F$node_x - cx
dy <- labs5F$node_y - cy
radius <- max(sqrt(dx^2 + dy^2))
labs5F$x <- cx + dx * 1.27
labs5F$y <- cy + dy * 1.27
labs5F$hjust <- ifelse(
dx > radius * 0.2, 0,
ifelse(dx < -radius * 0.2, 1, 0.5)
)
# 删除之前的repel图层，保留原网络图层
p5F_final$layers <-
p5F_final$layers[-text_i]
p5F_final <- p5F_final +
geom_text(
data = labs5F,
aes(
x = x,
y = y,
label = label,
hjust = hjust
),
inherit.aes = FALSE,
family = "Arial",
color = "black",
size = 2.8,
show.legend = FALSE
) +
coord_fixed(
xlim = cx + c(-1.85, 1.85) * radius,
ylim = cy + c(-1.55, 1.55) * radius,
expand = FALSE,
clip = "off"
) +
theme(
legend.position = "bottom",
plot.margin = ggplot2::margin(
5, 8, 5, 8,
unit = "mm"
)
)
# 核查原有非文字图层的数据没有发生改变
BF_after <- ggplot_build(p5F_final)
original_nontext <- setdiff(
seq_along(BF$data),
text_i
)
network_preserved <- all(vapply(
seq_along(original_nontext),
function(i) {
isTRUE(all.equal(
BF$data[[original_nontext[i]]],
BF_after$data[[i]],
check.attributes = FALSE
))
},
logical(1)
))
stopifnot(network_preserved)
save11C(
p5F_final, OUT["F5"],
"Fig5F", 170, 150
)
# ============================================================
# 5. 保存检查点
# ============================================================
checkpoint11C <- file.path(
CP, paste0("SIRPG_Step11C_", STAMP, ".rds")
)
saveRDS(
list(
Figure2B = p2B_final,
Figure3A = p3A_final,
Figure5F = p5F_final,
Figure2B_background = background2B,
Figure5F_label_positions = labs5F,
network_preserved = network_preserved,
directories = OUT,
previous_checkpoint =
"SIRPG_Step11B_20261206_142738.rds"
),
checkpoint11C
)
# ============================================================
# 6. RESULT SUMMARY
# ============================================================
cat("\n========================================\n")
cat("STEP 11C | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Figure 2B\n")
cat("Reference embedding cells:", nrow(A), "\n")
cat("Pseudotime cells:", nrow(B), "\n")
cat("Gray background cells:", nrow(background2B), "\n")
cat("Original pseudotime colors preserved: TRUE\n")
cat("\n[2] Figure 3A\n")
cat("Shortened labels and expanded margins: TRUE\n")
cat("\n[3] Figure 5F\n")
cat("Network nodes:", nrow(nodes), "\n")
cat("Node labels:", nrow(labs5F), "\n")
cat("Network layers preserved:", network_preserved, "\n")
cat("\n[4] Exported files\n")
for (nm in names(OUT)) {
cat("\n", nm, ": ", OUT[[nm]], "\n", sep = "")
print(list.files(OUT[[nm]]))
}
cat("\n[5] Checkpoint\n")
cat(checkpoint11C, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
if (.Platform$OS.type == "windows") {
for (p in OUT) {
shell.exec(normalizePath(p))
}
}
# ============================================================
