# Provenance: RStudio history: Step10E_015.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Plot Figure 7 and supplementary OS; initial A/B setup and corrected continuation share session state. Truncated incomplete Figure 7C expression; corrected continuation Step10E_016.R supplies it.
# SIRPG | Step 10E
# Figure 7 and supplementary survival figures
# 不重新计算统计结果
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(survival)
})
# ============================================================
# 1. 路径及检查点
# ============================================================
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT7 <- file.path(
REV, "Draft_Figures", "Figure7", STAMP
)
OUTS <- file.path(
REV, "Draft_Figures", "Supplementary", STAMP
)
SD10E <- file.path(
REV, "Source_Data", paste0("Step10E_", STAMP)
)
for (p in c(OUT7, OUTS, SD10E)) {
dir.create(p, recursive = TRUE, showWarnings = FALSE)
}
D7 <- readRDS(file.path(
CP, "SIRPG_Step10D_Fix3_20261206_134746.rds"
))
SURV7 <- readRDS(file.path(
CP, "SIRPG_Step10C_20261206_132230.rds"
))
stopifnot(
all(D7$checks),
all(SURV7$checks),
nrow(D7$TCGA_patients) == 94L,
nrow(D7$Figure7B$main_statistics) == 24L,
nrow(D7$Figure7E$statistics) == 3L,
nrow(SURV7$Cox_main_table) == 4L
)
P7 <- D7$TCGA_patients
# ============================================================
# 2. 统一原稿风格
# ============================================================
FONT <- "Arial"
COL7 <- c(
Low = "#92C5DE",
High = "#B70936",
II = "#DFA341",
III = "#B62B35",
Negative = "#4575B4",
Positive = "#B70936",
NS = "#BDBDBD"
)
SEED7 <- 4753288L
theme7 <- function(base_size = 8) {
theme_classic(
base_family = FONT,
base_size = base_size
) +
theme(
plot.title = element_text(
size = 10,
hjust = 0.5,
face = "plain"
),
plot.subtitle = element_text(
size = 8,
hjust = 0.5
),
axis.title = element_text(size = 8),
axis.text = element_text(
size = 8,
color = "black"
),
axis.line = element_line(linewidth = 0.45),
axis.ticks = element_line(linewidth = 0.35),
axis.ticks.length = grid::unit(1.5, "mm"),
legend.title = element_text(size = 8),
legend.text = element_text(size = 7),
strip.background = element_blank(),
strip.text = element_text(size = 9),
plot.tag = element_text(
size = 12,
face = "bold"
),
plot.margin = margin(5, 5, 5, 5)
)
}
format_p7 <- function(p) {
ifelse(
is.na(p),
"NA",
ifelse(
p < 0.001,
formatC(p, format = "e", digits = 2),
formatC(p, format = "f", digits = 3)
)
)
}
stars7 <- function(p) {
ifelse(
is.na(p), "",
ifelse(
p < 0.001, "***",
ifelse(
p < 0.01, "**",
ifelse(p < 0.05, "*", "")
)
)
)
}
# 单图输出：PDF + 600 dpi TIFF
save7 <- function(p, directory, name, width, height) {
ggsave(
filename = file.path(
directory, paste0(name, ".pdf")
),
plot = p,
device = grDevices::cairo_pdf,
width = width,
height = height,
units = "mm",
bg = "white",
limitsize = FALSE
)
ggsave(
filename = file.path(
directory, paste0(name, ".tif")
),
plot = p,
device = "tiff",
width = width,
height = height,
units = "mm",
dpi = 600,
compression = "lzw",
type = "cairo",
bg = "white",
limitsize = FALSE
)
}
# ============================================================
# 3. Figure 7A
# Immune checkpoint correlation heatmap
# ============================================================
M7A <- D7$Figure7A$correlation_matrix
F7A <- D7$Figure7A$FDR_matrix
stopifnot(
identical(dimnames(M7A), dimnames(F7A))
)
genes7A <- rownames(M7A)
d7A <- expand.grid(
gene_x = genes7A,
gene_y = genes7A,
stringsAsFactors = FALSE
)
d7A$rho <- as.vector(M7A)
d7A$FDR <- as.vector(F7A)
d7A$significance <- stars7(d7A$FDR)
d7A$gene_x <- factor(
d7A$gene_x,
levels = genes7A
)
d7A$gene_y <- factor(
d7A$gene_y,
levels = rev(genes7A)
)
p7A <- ggplot(
d7A,
aes(gene_x, gene_y, fill = rho)
) +
geom_tile(
color = "white",
linewidth = 0.2
) +
geom_text(
aes(label = significance),
family = FONT,
size = 1.9
) +
scale_fill_gradient2(
low = "#4575B4",
mid = "white",
high = "#B2182B",
midpoint = 0,
limits = c(-1, 1),
name = "Spearman rho"
) +
coord_equal() +
labs(
title = "Immune checkpoint correlations",
x = NULL,
y = NULL
) +
theme7() +
theme(
axis.text.x = element_text(
angle = 60,
hjust = 1,
size = 6.5,
face = "italic"
),
axis.text.y = element_text(
size = 6.5,
face = "italic"
),
axis.line = element_blank(),
axis.ticks = element_blank()
)
save7(p7A, OUT7, "Fig7A", 135, 125)
# ============================================================
# 4. Figure 7B
# Immune signature correlations
# ============================================================
d7B <- D7$Figure7B$main_statistics
# 仅简化图中显示名称
# Source Data保留完整名称
label_map7B <- c(
"Activated CD8 T cell" = "Activated CD8 T",
"Activated CD4 T cell" = "Activated CD4 T",
"Activated B cell" = "Activated B",
"Immature  B cell" = "Immature B",
"Activated dendritic cell" = "Activated DC",
"Immature dendritic cell" = "Immature DC",
"Plasmacytoid dendritic cell" = "pDC",
"Natural killer cell" = "NK",
"Natural killer T cell" = "NKT",
"CD56bright natural killer cell" = "CD56bright NK",
"CD56dim natural killer cell" = "CD56dim NK",
"Regulatory T cell" = "Treg",
"T follicular helper cell" = "Tfh",
"Type 1 T helper cell" = "Th1",
"Type 2 T helper cell" = "Th2",
"Type 17 T helper cell" = "Th17",
"Gamma delta T cell" = "Gamma delta T",
"Macrophages M2" = "M2 macrophage"
)
d7B$label <- d7B$celltype
mapped7B <- match(
d7B$celltype,
names(label_map7B)
)
has_map7B <- !is.na(mapped7B)
d7B$label[has_map7B] <-
unname(label_map7B[mapped7B[has_map7B]])
d7B$label <- factor(
d7B$label,
levels = d7B$label[order(d7B$rho)]
)
d7B$logFDR <- -log10(
pmax(d7B$FDR, .Machine$double.xmin)
)
d7B$significant <- d7B$FDR < 0.05
p7B <- ggplot(
d7B,
aes(rho, label)
) +
geom_vline(
xintercept = 0,
linetype = 2,
color = "grey65",
linewidth = 0.4
) +
geom_segment(
aes(
x = 0,
xend = rho,
yend = label
),
color = "grey85",
linewidth = 0.4
) +
geom_point(
aes(
size = logFDR,
color = rho
)
) +
scale_color_gradient2(
low = "#4575B4",
mid = "#F7F7F7",
high = "#B2182B",
midpoint = 0,
limits = c(-1, 1),
name = "Spearman rho"
) +
scale_size_continuous(
range = c(1.5, 5),
name = "-log10(FDR)"
) +
scale_x_continuous(
breaks = c(-0.25, 0, 0.25, 0.5, 0.75, 1)
) +
coord_cartesian(
xlim = c(-0.25, 1.02)
) +
labs(
title = "Immune signature correlations",
subtitle = "TCGA-ESCC (n = 94)",
x = "Spearman correlation",
y = NULL
) +
theme7() +
theme(
axis.text.y = element_text(size = 7.5)
)
save7(p7B, OUT7, "Fig7B", 120, 145)
