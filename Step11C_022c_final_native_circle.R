# Provenance: RStudio history: Step11C_022.R lines 673–737 and 775–936
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Final native plot with named color-vector correction. Failed unnamed-color plot and debugger Q omitted.
# Figure 5F | Final native CellChat
# ============================================================
library(CellChat)
library(ggplot2)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT5F <- file.path(
REV, "Draft_Figures", "Figure5",
paste0("Native_Final_", STAMP)
)
dir.create(OUT5F, recursive = TRUE, showWarnings = FALSE)
# 1. 继承成功运行的通讯矩阵
stopifnot(exists("NET"))
NET5 <- NET
stopifnot(
is.matrix(NET5),
identical(rownames(NET5), colnames(NET5)),
nrow(NET5) == 12L,
sum(NET5 > 0) == 22L,
sum(diag(NET5) > 0) == 2L,
all(is.finite(NET5))
)
GROUPS <- rownames(NET5)
# 2. 读取Figure 2A原有CD8配色
J2 <- readRDS(file.path(
CP, "SIRPG_Step09D_20261206_123837.rds"
))
BUILD2A <- ggplot_build(J2$Figure2$A)
SCALE2A <- BUILD2A$plot$scales$get_scales("colour")
STATES <- c("Teff/Tem", "Tpex", "Tex")
stopifnot(
!is.null(SCALE2A),
all(STATES %in% SCALE2A$get_limits())
)
STATE_COLORS <- setNames(
SCALE2A$map(STATES),
STATES
)
# 其他细胞使用CellChat原生配色
palette_fun <- getFromNamespace("scPalette", "CellChat")
COLORS <- setNames(
palette_fun(length(GROUPS)),
GROUPS
)
CD8_GROUPS <- c(
"CD8_Teff/Tem",
"CD8_Tpex",
"CD8_Tex"
)
stopifnot(all(CD8_GROUPS %in% GROUPS))
COLORS[CD8_GROUPS] <- unname(STATE_COLORS)
# 3. 仅修改显示标签
LABELS <- gsub("_", " ", GROUPS, fixed = TRUE)
LABELS[LABELS == "T/NK cells"] <- "Other T/NK"
NET_PLOT <- NET5
dimnames(NET_PLOT) <- list(LABELS, LABELS)
stopifnot(
identical(as.numeric(NET_PLOT), as.numeric(NET5)),
!anyDuplicated(LABELS)
)
# Figure 5F | CellChat color.use 修复
# 继承上一轮通讯矩阵及配色
# ============================================================
# 1. 修复颜色向量名称
COLORS_PLOT <- setNames(
as.character(COLORS[rownames(NET5)]),
rownames(NET_PLOT)
)
stopifnot(
length(COLORS_PLOT) == 12L,
!anyNA(COLORS_PLOT),
identical(names(COLORS_PLOT), rownames(NET_PLOT)),
identical(rownames(NET_PLOT), colnames(NET_PLOT)),
sum(NET_PLOT > 0) == 22L,
sum(diag(NET_PLOT) > 0) == 2L
)
# 2. CellChat原生绘图
draw_final_5F <- function() {
par(
family = "Arial",
mar = c(1, 1, 3, 1),
xpd = TRUE
)
CellChat::netVisual_circle(
NET_PLOT,
color.use = COLORS_PLOT,
title.name = "CD47-SIRPG signaling",
weight.scale = TRUE,
vertex.weight = rep(1, nrow(NET_PLOT)),
vertex.size.max = 6,
vertex.label.cex = 0.85,
vertex.label.color = "black",
edge.weight.max = max(NET_PLOT),
edge.width.max = 8,
alpha.edge = 0.65,
edge.curved = 0.2,
arrow.width = 1,
arrow.size = 0.2,
label.edge = FALSE,
remove.isolate = FALSE,
margin = 0.35
)
}
# 3. 建立新的输出目录
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT5F <- file.path(
REV, "Draft_Figures", "Figure5",
paste0("Native_Final_Fix_", STAMP)
)
dir.create(
OUT5F,
recursive = TRUE,
showWarnings = FALSE
)
# 4. 输出PDF
grDevices::cairo_pdf(
file.path(OUT5F, "Fig5F.pdf"),
width = 7,
height = 7,
family = "Arial"
)
tryCatch(
draw_final_5F(),
finally = dev.off()
)
# 5. 输出600 dpi TIFF
grDevices::tiff(
file.path(OUT5F, "Fig5F.tif"),
width = 7,
height = 7,
units = "in",
res = 600,
compression = "lzw",
type = "cairo",
bg = "white"
)
tryCatch(
draw_final_5F(),
finally = dev.off()
)
# 6. 输出预览图
grDevices::png(
file.path(OUT5F, "Fig5F_preview.png"),
width = 7,
height = 7,
units = "in",
res = 300,
type = "cairo",
bg = "white"
)
tryCatch(
draw_final_5F(),
finally = dev.off()
)
# 7. 保存数据及绘图参数
write.csv(
NET5,
file.path(OUT5F, "CD47_SIRPG_matrix.csv")
)
write.csv(
data.frame(
celltype = names(COLORS_PLOT),
color = unname(COLORS_PLOT)
),
file.path(OUT5F, "Cell_colors.csv"),
row.names = FALSE
)
checkpoint5F <- file.path(
CP,
paste0(
"SIRPG_Figure5F_native_final_fix_",
STAMP, ".rds"
)
)
saveRDS(
list(
network = NET5,
plot_matrix = NET_PLOT,
colors = COLORS_PLOT,
directory = OUT5F,
function_used = "CellChat::netVisual_circle",
CellChat_version = as.character(
packageVersion("CellChat")
)
),
checkpoint5F
)
# 8. 完整性检查
files <- file.path(
OUT5F,
c("Fig5F.pdf", "Fig5F.tif", "Fig5F_preview.png")
)
checks <- c(
files_exist = all(file.exists(files)),
files_nonempty = all(file.info(files)$size > 0),
named_colors = identical(
names(COLORS_PLOT),
rownames(NET_PLOT)
),
original_probabilities = identical(
as.numeric(NET5),
as.numeric(NET_PLOT)
),
nodes_preserved = nrow(NET_PLOT) == 12L,
interactions_preserved = sum(NET_PLOT > 0) == 22L,
self_loops_preserved = sum(diag(NET_PLOT) > 0) == 2L
)
stopifnot(all(checks))
# 9. RESULT SUMMARY
cat("\n========================================\n")
cat("FIGURE 5F FINAL FIX | RESULT SUMMARY\n")
cat("========================================\n")
print(COLORS_PLOT)
cat("\nNodes:", nrow(NET_PLOT), "\n")
cat("Interactions:", sum(NET_PLOT > 0), "\n")
cat("Self-loops:", sum(diag(NET_PLOT) > 0), "\n")
cat("Checks passed:", sum(checks), "/", length(checks), "\n")
cat("\nOutput:", OUT5F, "\n")
cat("Checkpoint:", checkpoint5F, "\n")
cat("========================================\n")
shell.exec(normalizePath(OUT5F))
# ============================================================
