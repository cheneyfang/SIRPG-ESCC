# Provenance: RStudio history: Step11C_022.R lines 412–672
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Successful native network preparation; provides NET for final fix.
# Figure 5F | Native CellChat - Fix
# 自动识别真实细胞群名称
# ============================================================
library(CellChat)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT5F <- file.path(
REV, "Draft_Figures", "Figure5",
paste0("Native_", STAMP)
)
dir.create(
OUT5F,
recursive = TRUE,
showWarnings = FALSE
)
# 1. 读取真实CellChat分析结果
CC <- readRDS(file.path(
CP, "SIRPG_Step08A_network_20261206_011857.rds"
))
LR <- as.data.frame(CC$pair_significant)
stopifnot(
all(c("source", "target", "prob") %in% names(LR)),
nrow(LR) == 22L,
all(is.finite(LR$prob)),
all(LR$prob > 0)
)
LR$source <- as.character(LR$source)
LR$target <- as.character(LR$target)
cat("\nActual CD47-SIRPG senders:\n")
print(unique(LR$source))
cat("\nActual CD47-SIRPG receivers:\n")
print(unique(LR$target))
# ============================================================
# 2. 自动恢复全部12个细胞群名称
# 不再手动指定分组
# ============================================================
CANDIDATES <- list()
for (nm in c("network_all", "network_global")) {
d <- as.data.frame(CC[[nm]])
if (all(c("source", "target") %in% names(d))) {
CANDIDATES[[paste0(nm, "_observed")]] <- unique(c(
as.character(d$source),
as.character(d$target)
))
if (is.factor(d$source)) {
CANDIDATES[[paste0(nm, "_levels")]] <-
levels(d$source)
}
}
}
# 从原有细胞群汇总表读取分组
GS <- as.data.frame(CC$group_summary)
for (nm in names(GS)) {
if (is.character(GS[[nm]]) ||
is.factor(GS[[nm]])) {
CANDIDATES[[paste0("group_summary_", nm)]] <-
unique(as.character(GS[[nm]]))
}
}
# 从原始Figure 3A读取通讯矩阵的细胞群
J35 <- readRDS(file.path(
CP, "SIRPG_Step08B_plots_20261206_115942.rds"
))
H <- ggplot2::ggplot_build(J35$Figure3$A)
CANDIDATES[["Figure3A_x"]] <-
H$layout$panel_scales_x[[1]]$get_limits()
CANDIDATES[["Figure3A_y"]] <-
H$layout$panel_scales_y[[1]]$get_limits()
# 核查所有候选分组
LR_GROUPS <- unique(c(LR$source, LR$target))
CANDIDATES <- lapply(
CANDIDATES,
function(x) {
unique(as.character(x[!is.na(x)]))
}
)
valid <- vapply(
CANDIDATES,
function(x) {
length(x) == 12L &&
all(LR_GROUPS %in% x)
},
logical(1)
)
cat("\nGroup-name audit:\n")
print(data.frame(
source = names(CANDIDATES),
groups = lengths(CANDIDATES),
valid = valid
))
if (!any(valid)) {
print(CANDIDATES)
stop(
"No exact 12-group match. ",
"See group-name audit above."
)
}
# 优先采用CellChat原始factor顺序
VALID <- CANDIDATES[valid]
priority <- c(
grep("_levels$", names(VALID), value = TRUE),
"Figure3A_x",
names(VALID)
)
priority <- unique(priority)
priority <- priority[priority %in% names(VALID)]
GROUPS <- VALID[[priority[1]]]
# 保证不同来源的12组名称一致
stopifnot(all(vapply(
VALID,
function(x) setequal(x, GROUPS),
logical(1)
)))
cat("\nFinal CellChat groups:\n")
print(GROUPS)
# ============================================================
# 3. 构建CD47-SIRPG通讯矩阵
# ============================================================
stopifnot(
!anyDuplicated(paste(LR$source, LR$target))
)
NET <- matrix(
0,
nrow = length(GROUPS),
ncol = length(GROUPS),
dimnames = list(GROUPS, GROUPS)
)
idx <- cbind(
match(LR$source, GROUPS),
match(LR$target, GROUPS)
)
stopifnot(!anyNA(idx))
NET[idx] <- LR$prob
# 严格核查通讯概率没有发生变化
stopifnot(
nrow(NET) == 12L,
sum(NET > 0) == 22L,
sum(diag(NET) > 0) == 2L,
identical(as.numeric(NET[idx]), LR$prob),
abs(sum(NET) - sum(LR$prob)) < 1e-10
)
# ============================================================
# 4. CellChat原生圈图
# 不使用自定义ggplot网络
# ============================================================
draw_5F <- function() {
par(
family = "Arial",
mar = c(1, 1, 3, 1),
xpd = TRUE
)
CellChat::netVisual_circle(
NET,
title.name = "CD47-SIRPG signaling",
weight.scale = TRUE,
vertex.weight = rep(1, nrow(NET)),
vertex.size.max = 15,
vertex.label.cex = 0.9,
edge.weight.max = max(NET),
edge.width.max = 8,
alpha.edge = 0.6,
edge.curved = 0.2,
arrow.width = 1,
arrow.size = 0.2,
label.edge = FALSE,
remove.isolate = FALSE,
margin = 0.35
)
}
# ============================================================
# 5. 输出PDF、600 dpi TIFF及预览图
# ============================================================
grDevices::cairo_pdf(
file.path(OUT5F, "Fig5F.pdf"),
width = 7,
height = 7,
family = "Arial"
)
tryCatch(
draw_5F(),
finally = dev.off()
)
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
draw_5F(),
finally = dev.off()
)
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
draw_5F(),
finally = dev.off()
)
# ============================================================
# 6. 保存Source Data及检查点
# ============================================================
write.csv(
NET,
file.path(OUT5F, "CD47_SIRPG_matrix.csv")
)
checkpoint <- file.path(
CP,
paste0("SIRPG_Figure5F_native_", STAMP, ".rds")
)
saveRDS(
list(
network = NET,
significant_interactions = LR,
groups = GROUPS,
group_source = priority[1],
plotting_function = "CellChat::netVisual_circle",
directory = OUT5F,
CellChat_version = as.character(
packageVersion("CellChat")
)
),
checkpoint
)
# ============================================================
# 7. RESULT SUMMARY
# ============================================================
cat("\n========================================\n")
cat("FIGURE 5F NATIVE FIX | RESULT SUMMARY\n")
cat("========================================\n")
cat("\nGroup source:", priority[1], "\n")
print(GROUPS)
cat("\nNodes:", nrow(NET), "\n")
cat("Interactions:", sum(NET > 0), "\n")
cat("Self-loops:", sum(diag(NET) > 0), "\n")
cat("Maximum probability:", max(NET), "\n")
cat("\nReceiver strength:\n")
print(colSums(NET))
cat("\nPlot: CellChat::netVisual_circle\n")
cat("Original probabilities preserved: TRUE\n")
cat("CellChat recomputed: FALSE\n")
cat("\nOutput:", OUT5F, "\n")
cat("Checkpoint:", checkpoint, "\n")
cat("========================================\n")
shell.exec(normalizePath(OUT5F))
# ============================================================
