# Provenance: RStudio history: Step11B_021.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Panel layout refinement.
# SIRPG | Step 11B
# Final panel layout adjustment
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
paste0("Figure", c(2, 3, 5, 7)),
STAMP
),
c("F2", "F3", "F5", "F7")
)
for (p in OUT) {
dir.create(p, recursive = TRUE, showWarnings = FALSE)
}
# 1. 恢复绘图检查点
J2 <- readRDS(file.path(
CP, "SIRPG_Step09D_20261206_123837.rds"
))
J35 <- readRDS(file.path(
CP, "SIRPG_Step08B_plots_20261206_115942.rds"
))
J7 <- readRDS(file.path(
CP, "SIRPG_Step10E_20261206_135214.rds"
))
J11 <- readRDS(file.path(
CP, "SIRPG_Step11A_20261206_142255.rds"
))
stopifnot(all(J11$checks))
# 2. 统一输出格式
save11B <- function(p, directory, name, w, h) {
ggplot2::ggsave(
file.path(directory, paste0(name, ".pdf")),
plot = p,
device = grDevices::cairo_pdf,
width = w,
height = h,
units = "mm",
bg = "white",
limitsize = FALSE
)
ggplot2::ggsave(
file.path(directory, paste0(name, ".tif")),
plot = p,
device = "tiff",
width = w,
height = h,
units = "mm",
dpi = 600,
compression = "lzw",
type = "cairo",
bg = "white",
limitsize = FALSE
)
ggplot2::ggsave(
file.path(directory, paste0(name, "_preview.png")),
plot = p,
width = w,
height = h,
units = "mm",
dpi = 300,
bg = "white",
limitsize = FALSE
)
}
# ============================================================
# 3. Figure 2A/B
# 统一UMAP坐标范围，不改变原始坐标
# ============================================================
p2A <- J2$Figure2$A
p2B <- J2$Figure2$B
a <- ggplot_build(p2A)$data[[1]]
b <- ggplot_build(p2B)$data[[1]]
stopifnot(
all(c("x", "y") %in% names(a)),
all(c("x", "y") %in% names(b))
)
pad_range <- function(x) {
z <- range(x, finite = TRUE)
z + c(-1, 1) * diff(z) * 0.03
}
xr <- pad_range(c(a$x, b$x))
yr <- pad_range(c(a$y, b$y))
p2A_new <- p2A +
coord_fixed(
xlim = xr,
ylim = yr,
expand = FALSE
) +
theme(
legend.position = "right",
plot.margin = ggplot2::margin(3, 3, 3, 3)
)
p2B_new <- p2B +
coord_fixed(
xlim = xr,
ylim = yr,
expand = FALSE
) +
labs(subtitle = "Discovery tumor CD8 T cells") +
theme(
legend.position = "right",
plot.margin = ggplot2::margin(3, 3, 3, 3)
)
save11B(p2A_new, OUT["F2"], "Fig2A", 110, 105)
save11B(p2B_new, OUT["F2"], "Fig2B", 110, 105)
# ============================================================
# 4. Figure 2D
# 解决横坐标标签重叠
# ============================================================
p2D_new <- J2$Figure2$D +
theme(
axis.text.x = element_text(
angle = 30,
hjust = 1,
vjust = 1,
size = 8
),
plot.margin = ggplot2::margin(5, 5, 5, 5)
)
save11B(p2D_new, OUT["F2"], "Fig2D", 115, 100)
# ============================================================
# 5. Figure 3A
# 放大通讯热图，减少空白
# ============================================================
p3A_new <- J35$Figure3$A +
theme(
axis.text.x = element_text(
angle = 45,
hjust = 1,
size = 8
),
axis.text.y = element_text(size = 8),
legend.position = "right",
plot.margin = ggplot2::margin(3, 3, 3, 3)
)
save11B(p3A_new, OUT["F3"], "Fig3A", 135, 125)
# ============================================================
# 6. Figure 5E
# 根据热图背景颜色调整数字对比度
# 不改变任何通讯概率
# ============================================================
p5E_new <- J35$Figure5$E
B5E <- ggplot_build(p5E_new)
tile_i <- which(vapply(
p5E_new$layers,
function(z) inherits(z$geom, "GeomTile"),
logical(1)
))
text_i <- which(vapply(
p5E_new$layers,
function(z) inherits(z$geom, "GeomText"),
logical(1)
))
contrast_fixed <- FALSE
if (length(tile_i) == 1L &&
length(text_i) == 1L) {
td <- B5E$data[[tile_i]]
ld <- B5E$data[[text_i]]
key_tile <- paste(td$PANEL, td$x, td$y)
key_text <- paste(ld$PANEL, ld$x, ld$y)
j <- match(key_text, key_tile)
if (!anyNA(j) && !anyNA(td$fill[j])) {
rgb <- grDevices::col2rgb(td$fill[j]) / 255
luminance <- colSums(
rgb * c(0.299, 0.587, 0.114)
)
text_col <- ifelse(
luminance < 0.53,
"white",
"black"
)
p5E_new$layers[[text_i]]$mapping$colour <- NULL
p5E_new$layers[[text_i]]$mapping$color <- NULL
p5E_new$layers[[text_i]]$aes_params$colour <-
text_col
contrast_fixed <- TRUE
}
}
p5E_new <- p5E_new +
theme(
axis.text.x = element_text(
angle = 30,
hjust = 1,
size = 8
),
plot.margin = ggplot2::margin(5, 5, 5, 5)
)
save11B(p5E_new, OUT["F5"], "Fig5E", 115, 125)
# ============================================================
# 7. Figure 5F
# 仅调整通讯圈图的节点标签
# 不改变连线、方向、概率和节点位置
# ============================================================
p5F_new <- J35$Figure5$F
label_fixed <- FALSE
if (inherits(p5F_new, "ggplot")) {
BF <- ggplot_build(p5F_new)
text_layers <- which(vapply(
p5F_new$layers,
function(z) {
inherits(z$geom, "GeomText") ||
inherits(z$geom, "GeomTextRepel")
},
logical(1)
))
# 只处理能够明确识别的单个节点文字图层
if (length(text_layers) == 1L &&
requireNamespace("ggrepel", quietly = TRUE)) {
lab <- BF$data[[text_layers]]
if (
all(c("x", "y", "label") %in% names(lab)) &&
nrow(lab) >= 2L &&
nrow(lab) <= 20L &&
length(unique(lab$PANEL)) == 1L &&
all(is.finite(lab$x)) &&
all(is.finite(lab$y)) &&
all(grepl("[A-Za-z]", lab$label))
) {
p5F_new$layers <-
p5F_new$layers[-text_layers]
p5F_new <- p5F_new +
ggrepel::geom_text_repel(
data = lab,
aes(x = x, y = y, label = label),
inherit.aes = FALSE,
family = "Arial",
size = 2.8,
color = "black",
box.padding = 0.45,
point.padding = 0.4,
max.overlaps = Inf,
min.segment.length = 0,
seed = 4753288,
show.legend = FALSE
)
label_fixed <- TRUE
}
}
p5F_new <- p5F_new +
theme(
plot.margin = ggplot2::margin(12, 12, 12, 12)
)
}
save11B(p5F_new, OUT["F5"], "Fig5F", 155, 155)
# ============================================================
# 8. Figure 7F
# OS森林图：CI保留四位小数
# ============================================================
p7F_new <- J7$Figure7$F
d7F_new <- p7F_new$data
stopifnot(
nrow(d7F_new) == 4L,
all(c(
"cohort", "adjusted_stage", "HR",
"CI_lower", "CI_upper", "PValue"
) %in% names(d7F_new))
)
d7F_new$label <- paste0(
d7F_new$cohort,
ifelse(
d7F_new$adjusted_stage,
" | Stage adjusted",
" | Unadjusted"
),
"\nHR ",
sprintf("%.3f", d7F_new$HR),
" (",
sprintf("%.4f", d7F_new$CI_lower),
"-",
sprintf("%.4f", d7F_new$CI_upper),
"); P = ",
sprintf("%.4f", d7F_new$PValue)
)
d7F_new$label <- factor(
d7F_new$label,
levels = rev(d7F_new$label)
)
p7F_new$data <- d7F_new
save11B(p7F_new, OUT["F7"], "Fig7F", 175, 90)
# ============================================================
# 9. 预览图
# ============================================================
preview2 <- p2A_new | p2B_new | p2D_new
ggsave(
file.path(OUT["F2"], "Updated_panels_preview.png"),
preview2,
width = 330,
height = 115,
units = "mm",
dpi = 300,
bg = "white"
)
preview5 <- p5E_new | p5F_new
ggsave(
file.path(OUT["F5"], "Updated_panels_preview.png"),
preview5,
width = 270,
height = 155,
units = "mm",
dpi = 300,
bg = "white"
)
# ============================================================
# 10. 保存最后的绘图检查点
# ============================================================
checkpoint11B <- file.path(
CP,
paste0("SIRPG_Step11B_", STAMP, ".rds")
)
saveRDS(
list(
Figure2 = list(
A = p2A_new,
B = p2B_new,
C = J11$Figure2C,
D = p2D_new
),
Figure3 = list(
A = p3A_new,
E = J11$Figure3E
),
Figure5 = list(
E = p5E_new,
F = p5F_new
),
Figure7 = list(
F = p7F_new
),
directories = OUT,
contrast_fixed = contrast_fixed,
network_labels_adjusted = label_fixed,
survival_selection = "OS only",
DFI_PFI_retained_as_source_data = TRUE
),
checkpoint11B
)
# ============================================================
# 11. RESULT SUMMARY
# ============================================================
cat("\n========================================\n")
cat("STEP 11B | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Revised panels\n")
cat("Figure 2: A, B, D\n")
cat("Figure 3: A\n")
cat("Figure 5: E, F\n")
cat("Figure 7: F\n")
cat("\n[2] Figure 5 adjustments\n")
cat("Heatmap contrast adjusted:", contrast_fixed, "\n")
cat("Network labels adjusted:", label_fixed, "\n")
cat("\n[3] Survival figure selection\n")
cat("OS: INCLUDED\n")
cat("DFI/PFI: SOURCE DATA ONLY\n")
cat("\n[4] Exported files\n")
for (nm in names(OUT)) {
cat("\n", nm, ": ", OUT[[nm]], "\n", sep = "")
print(list.files(
OUT[[nm]],
pattern = "\\.(pdf|tif)$"
))
}
cat("\n[5] Checkpoint\n")
cat(checkpoint11B, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
if (.Platform$OS.type == "windows") {
for (p in OUT) {
shell.exec(normalizePath(p))
}
}
# ============================================================
