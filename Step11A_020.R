# Provenance: RStudio history: Step11A_020.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Positive log-link GAM; exploratory DFI/PFI plots not included in manuscript.
# SIRPG | Step 11A
# Non-negative GAM + DFI/PFI supplementary plots
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(ggplot2)
library(mgcv)
library(patchwork)
library(survival)
})
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT2 <- file.path(REV, "Draft_Figures", "Figure2", STAMP)
OUT3 <- file.path(REV, "Draft_Figures", "Figure3", STAMP)
OUTS <- file.path(REV, "Draft_Figures", "Supplementary", STAMP)
SD11A <- file.path(REV, "Source_Data", paste0("Step11A_", STAMP))
for (p in c(OUT2, OUT3, OUTS, SD11A)) {
dir.create(p, recursive = TRUE, showWarnings = FALSE)
}
# ============================================================
# 1. 恢复已完成的检查点
# ============================================================
J <- readRDS(file.path(
CP, "SIRPG_Step09D_20261206_123837.rds"
))
S10F <- readRDS(file.path(
CP, "SIRPG_Step10F_Fix2_20261206_141950.rds"
))
stopifnot(
all(J$checks),
all(S10F$checks),
isTRUE(S10F$official_md5_verified)
)
# ============================================================
# 2. 恢复原始患者分箱数据
# 不重新读取单细胞表达矩阵
# ============================================================
BIN_FILE <- file.path(
REV, "Source_Data",
"Step09D_20261206_123837",
"Fig2C_Fig3E_patient_bins.csv"
)
if (file.exists(BIN_FILE)) {
BIN <- read.csv(
BIN_FILE,
check.names = FALSE
)
} else if (exists("dyn_bin09D", envir = .GlobalEnv)) {
BIN <- as.data.frame(
get("dyn_bin09D", envir = .GlobalEnv)
)
} else {
stop("Original patient-bin data unavailable.")
}
stopifnot(
all(c(
"dataset", "unit", "gene", "PT_bin",
"cells", "PT", "mean_expression", "weight"
) %in% names(BIN)),
all(is.finite(BIN$mean_expression)),
all(BIN$mean_expression >= 0),
all(BIN$cells >= 5),
all(is.finite(BIN$PT)),
all(BIN$weight > 0)
)
GENES2 <- c(
"GZMK", "TCF7", "GZMB", "PDCD1",
"TOX", "HAVCR2", "ENTPD1", "LAG3"
)
GENES3 <- c(
"TOX", "PDCD1", "HAVCR2", "LAG3",
"TIGIT", "CTLA4", "ENTPD1"
)
GENES <- unique(c(GENES2, GENES3))
stopifnot(all(GENES %in% BIN$gene))
# ============================================================
# 3. 检查患者权重
# 保持每位患者在各基因中的总权重为1
# ============================================================
weight_audit <- aggregate(
weight ~ gene + unit,
data = BIN,
FUN = sum
)
stopifnot(
max(abs(weight_audit$weight - 1)) < 1e-6
)
# ============================================================
# 4. Gaussian GAM with log link
#
# 继承原来的：
#   k = 5
#   REML
#   patient-equal weights
#   original pseudotime
#
# 唯一模型修改：
# identity link -> log link
# ============================================================
fit_gene11A <- function(g) {
d <- BIN[BIN$gene == g, , drop = FALSE]
stopifnot(
nrow(d) == 88L,
length(unique(d$unit)) == 10L
)
fit <- mgcv::gam(
mean_expression ~ s(PT, k = 5),
data = d,
weights = weight,
family = gaussian(link = "log"),
method = "REML",
# 仅用于模型初始化，不修改实际观测值
mustart = pmax(d$mean_expression, 1e-6),
control = mgcv::gam.control(maxit = 200)
)
grid <- data.frame(
PT = seq(
min(d$PT),
max(d$PT),
length.out = 200
)
)
grid$fitted <- as.numeric(
predict(
fit,
newdata = grid,
type = "response"
)
)
grid$gene <- g
stopifnot(
isTRUE(fit$converged),
all(is.finite(grid$fitted)),
all(grid$fitted > 0)
)
delta <- diff(grid$fitted)
stats <- data.frame(
gene = g,
patients = length(unique(d$unit)),
patient_bins = nrow(d),
min_observed = min(d$mean_expression),
max_observed = max(d$mean_expression),
min_fitted = min(grid$fitted),
max_fitted = max(grid$fitted),
fitted_start = grid$fitted[1],
fitted_end = tail(grid$fitted, 1),
end_minus_start = tail(grid$fitted, 1) - grid$fitted[1],
increasing_fraction = mean(delta > 0),
decreasing_fraction = mean(delta < 0),
converged = isTRUE(fit$converged)
)
list(
model = fit,
curve = grid,
statistics = stats
)
}
FIT11A <- setNames(
lapply(GENES, fit_gene11A),
GENES
)
CURVE11A <- do.call(
rbind,
lapply(FIT11A, `[[`, "curve")
)
STATS11A <- do.call(
rbind,
lapply(FIT11A, `[[`, "statistics")
)
rownames(CURVE11A) <- NULL
rownames(STATS11A) <- NULL
# ============================================================
# 5. 检查各拟时序区间的患者覆盖率
# 防止过度解释由少量患者支持的曲线端点
# ============================================================
coverage11A <- aggregate(
unit ~ gene + PT_bin,
data = BIN,
FUN = function(x) length(unique(x))
)
names(coverage11A)[3] <- "patients"
coverage_GZMK <- coverage11A[
coverage11A$gene == "GZMK",
, drop = FALSE
]
# ============================================================
# 6. 继承原图配色和排版
# 只替换拟合曲线数据
# ============================================================
replace_curve <- function(p, genes) {
stopifnot(inherits(p, "ggplot"))
stopifnot(
all(c("gene", "PT", "fitted") %in% names(p$data))
)
d <- CURVE11A[
CURVE11A$gene %in% genes,
, drop = FALSE
]
d$gene <- factor(
d$gene,
levels = genes
)
p$data <- d
p <- p +
labs(
x = "Pseudotime",
y = "Fitted expression"
)
# 检查新图能够正常构建
invisible(ggplot_build(p))
p
}
p2C_new <- replace_curve(
J$Figure2$C, GENES2
)
p3E_new <- replace_curve(
J$Figure3E, GENES3
)
# ============================================================
# 7. 独立图件输出
# ============================================================
save11A <- function(p, dir, nm, w, h) {
ggsave(
file.path(dir, paste0(nm, ".pdf")),
plot = p,
device = grDevices::cairo_pdf,
width = w, height = h, units = "mm",
bg = "white", limitsize = FALSE
)
ggsave(
file.path(dir, paste0(nm, ".tif")),
plot = p,
device = "tiff",
width = w, height = h, units = "mm",
dpi = 600,
compression = "lzw",
type = "cairo",
bg = "white", limitsize = FALSE
)
ggsave(
file.path(dir, paste0(nm, "_preview.png")),
plot = p,
width = w, height = h, units = "mm",
dpi = 300, bg = "white"
)
}
save11A(p2C_new, OUT2, "Fig2C", 190, 95)
save11A(p3E_new, OUT3, "Fig3E", 190, 95)
# ============================================================
# 8. DFI / PFI KM curves
# 使用已保存的模型，不重新拟合
# ============================================================
KM_COL <- c(
Low = "#4575B4",
High = "#B70936"
)
theme_surv11A <- theme_classic(
base_size = 8,
base_family = "Arial"
) +
theme(
plot.title = element_text(size = 10, hjust = 0.5),
plot.subtitle = element_text(size = 8, hjust = 0.5),
axis.text = element_text(size = 8, color = "black"),
legend.position = "top",
legend.text = element_text(size = 8),
legend.title = element_blank()
)
make_endpoint_plot <- function(ep) {
A <- S10F$endpoint_results[[ep]]
stopifnot(!is.null(A$KM))
d <- A$data
s <- summary(A$KM, censored = TRUE)
stat <- A$KM_statistics
curve <- data.frame(
time = s$time,
survival = s$surv,
n_risk = s$n.risk,
n_event = s$n.event,
n_censor = s$n.censor,
group = sub("^group=", "", as.character(s$strata))
)
curve <- rbind(
data.frame(
time = 0,
survival = 1,
n_risk = c(stat$low_n, stat$high_n),
n_event = 0,
n_censor = 0,
group = c("Low", "High")
),
curve
)
curve$group <- factor(
curve$group,
levels = c("Low", "High")
)
curve <- curve[
order(curve$group, curve$time),
]
stopifnot(
!anyNA(curve$group),
all(curve$survival >= 0 & curve$survival <= 1)
)
ticks <- seq(
0,
ceiling(max(d$time_months) / 12) * 12,
by = 12
)
risk <- expand.grid(
time = ticks,
group = c("Low", "High")
)
risk$n <- mapply(
function(t, g) {
sum(
d$time_months >= t &
as.character(d$group) == g
)
},
risk$time,
risk$group
)
risk$group <- factor(
risk$group,
levels = c("High", "Low")
)
y_label <- if (ep == "DFI") {
"Disease-free interval"
} else {
"Progression-free interval"
}
pk <- ggplot(
curve,
aes(time, survival, color = group)
) +
geom_step(linewidth = 0.8) +
geom_point(
data = curve[curve$n_censor > 0, ],
shape = 3, size = 1.8
) +
scale_color_manual(
values = KM_COL,
breaks = c("Low", "High"),
labels = c("SIRPG-low", "SIRPG-high")
) +
scale_x_continuous(
breaks = ticks,
limits = range(ticks)
) +
scale_y_continuous(
limits = c(0, 1.03),
breaks = seq(0, 1, 0.25),
labels = scales::label_percent()
) +
labs(
title = paste0("TCGA-ESCC | ", ep),
subtitle = paste0(
"n = ", nrow(d),
"; Log-rank P = ",
sprintf("%.3f", stat$Logrank_P)
),
x = "Time (months)",
y = y_label
) +
theme_surv11A
pr <- ggplot(
risk,
aes(time, group, label = n, color = group)
) +
geom_text(family = "Arial", size = 2.6) +
scale_color_manual(values = KM_COL) +
scale_x_continuous(
breaks = ticks,
limits = range(ticks)
) +
labs(
title = "Number at risk",
x = NULL, y = NULL
) +
theme_surv11A +
theme(
legend.position = "none",
axis.line = element_blank(),
axis.ticks = element_blank(),
axis.text.x = element_blank(),
plot.title = element_text(size = 8, hjust = 0)
)
list(
plot = (pk / pr) +
plot_layout(heights = c(4, 1)),
curve = curve,
risk = risk
)
}
DFI11A <- make_endpoint_plot("DFI")
PFI11A <- make_endpoint_plot("PFI")
pDFIPFI <- DFI11A$plot | PFI11A$plot
save11A(DFI11A$plot, OUTS, "Survival_DFI", 105, 105)
save11A(PFI11A$plot, OUTS, "Survival_PFI", 105, 105)
save11A(pDFIPFI, OUTS, "Survival_DFI_PFI", 210, 105)
# ============================================================
# 9. 保存Source Data
# ============================================================
TABLES <- list(
Original_patient_bins = BIN,
New_GAM_curves = CURVE11A,
New_GAM_statistics = STATS11A,
Pseudotime_patient_coverage = coverage11A,
Patient_weight_audit = weight_audit,
DFI_KM_curve = DFI11A$curve,
DFI_number_at_risk = DFI11A$risk,
PFI_KM_curve = PFI11A$curve,
PFI_number_at_risk = PFI11A$risk,
DFI_PFI_Cox = S10F$Cox,
DFI_PFI_KM_statistics = S10F$KM,
DFI_landmark = S10F$DFI_landmark$statistics
)
for (nm in names(TABLES)) {
write.csv(
TABLES[[nm]],
file.path(SD11A, paste0(nm, ".csv")),
row.names = FALSE
)
}
# ============================================================
# 10. 检查与保存
# ============================================================
checks11A <- c(
all_10_genes = nrow(STATS11A) == 10L,
patient_bins_preserved = all(STATS11A$patient_bins == 88L),
ten_patients_per_gene = all(STATS11A$patients == 10L),
original_weights_preserved = max(abs(weight_audit$weight - 1)) < 1e-6,
all_GAM_converged = all(STATS11A$converged),
no_negative_predictions = all(CURVE11A$fitted >= 0),
finite_predictions = all(is.finite(CURVE11A$fitted)),
DFI_64_patients = nrow(S10F$endpoint_results$DFI$data) == 64L,
PFI_94_patients = nrow(S10F$endpoint_results$PFI$data) == 94L,
Fig2C_exported = all(file.exists(
file.path(OUT2, c("Fig2C.pdf", "Fig2C.tif"))
)),
Fig3E_exported = all(file.exists(
file.path(OUT3, c("Fig3E.pdf", "Fig3E.tif"))
)),
survival_exported = all(file.exists(
file.path(OUTS, c(
"Survival_DFI.pdf",
"Survival_DFI.tif",
"Survival_PFI.pdf",
"Survival_PFI.tif"
))
))
)
stopifnot(all(checks11A))
checkpoint11A <- file.path(
CP, paste0("SIRPG_Step11A_", STAMP, ".rds")
)
saveRDS(
list(
Figure2C = p2C_new,
Figure3E = p3E_new,
GAM_models = FIT11A,
GAM_curves = CURVE11A,
GAM_statistics = STATS11A,
patient_coverage = coverage11A,
Supplementary = list(
DFI = DFI11A,
PFI = PFI11A,
Combined = pDFIPFI
),
directories = list(
Figure2 = OUT2,
Figure3 = OUT3,
Supplementary = OUTS
),
parameters = list(
family = "Gaussian",
link = "log",
k = 5,
method = "REML",
weighting = "Equal total weight per patient"
),
source_data = SD11A,
checks = checks11A,
session = sessionInfo()
),
checkpoint11A
)
# ============================================================
# 11. RESULT SUMMARY
# ============================================================
summary11A <- capture.output({
cat("========================================\n")
cat("STEP 11A | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Revised GAM results\n")
print(
STATS11A,
row.names = FALSE,
digits = 5
)
cat("\n[2] Pseudotime bin patient coverage\n")
print(
coverage_GZMK[, c("PT_bin", "patients")],
row.names = FALSE
)
cat("\n[3] DFI and PFI results preserved\n")
print(
S10F$KM,
row.names = FALSE,
digits = 5
)
cat("\n[4] Final checks\n")
cat(
"Passed:",
sum(checks11A), "/",
length(checks11A), "\n"
)
cat("\n[5] Saved files\n")
cat("Checkpoint:", checkpoint11A, "\n")
cat("Source Data:", SD11A, "\n")
cat("Figure 2C:", OUT2, "\n")
cat("Figure 3E:", OUT3, "\n")
cat("Supplementary:", OUTS, "\n")
cat("\n[6] Preview files\n")
cat(file.path(OUT2, "Fig2C_preview.png"), "\n")
cat(file.path(OUT3, "Fig3E_preview.png"), "\n")
cat(file.path(OUTS, "Survival_DFI_PFI_preview.png"), "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary11A,
file.path(SD11A, "RESULT_SUMMARY.txt")
)
cat(paste(summary11A, collapse = "\n"), "\n")
gc(verbose = FALSE)
if (.Platform$OS.type == "windows") {
shell.exec(normalizePath(OUT2))
shell.exec(normalizePath(OUT3))
shell.exec(normalizePath(OUTS))
}
# ============================================================
