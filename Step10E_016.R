# Provenance: RStudio history: Step10E_016.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Plot Figure 7 and supplementary OS; initial A/B setup and corrected continuation share session state.
# SIRPG | Step 10E-Fix
# Figure 7C-F + survival figures + DFS audit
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
# 1. 检查前面已完成的对象及图片
# ============================================================
required <- c(
"D7", "SURV7", "P7",
"ROOT", "REV", "CP", "STAMP",
"OUT7", "OUTS", "SD10E",
"p7A", "p7B", "d7A", "d7B",
"theme7", "save7", "format_p7",
"stars7", "COL7", "FONT", "SEED7"
)
missing <- required[
!vapply(required, exists, logical(1),
envir = .GlobalEnv, inherits = FALSE)
]
if (length(missing)) {
stop("Missing objects: ", paste(missing, collapse = ", "))
}
stopifnot(
all(D7$checks),
all(SURV7$checks),
nrow(P7) == 94L,
all(file.exists(file.path(
OUT7,
c("Fig7A.pdf", "Fig7B.pdf",
"Fig7A.tif", "Fig7B.tif")
)))
)
cat("Figure 7A and 7B verified.\n")
# ============================================================
# 2. Figure 7C
# 修复双中括号语法错误
# ============================================================
stat7C_raw <- D7$Figure7C$unadjusted
stat7C_adj <- D7$Figure7C$partial_statistics[
D7$Figure7C$partial_statistics$model ==
"Activated_CD8",
, drop = FALSE
]
d7C_raw <- data.frame(
sample = P7$sample,
SIRPG = P7$SIRPG,
Exhaustion = P7$Exhaustion,
SIRPG_rank = rank(P7$SIRPG),
Exhaustion_rank = rank(P7$Exhaustion)
)
# 修复位置
d7C_adj <- D7$Figure7C$partial_models[["Activated_CD8"]]$residuals
stopifnot(
nrow(d7C_raw) == 94L,
nrow(d7C_adj) == 94L,
nrow(stat7C_adj) == 1L,
abs(cor(
d7C_adj$SIRPG_residual,
d7C_adj$Exhaustion_residual
) - stat7C_adj$rho) < 1e-8
)
p7C1 <- ggplot(
d7C_raw,
aes(SIRPG_rank, Exhaustion_rank)
) +
geom_point(
color = COL7["High"],
size = 1.65,
alpha = 0.8
) +
geom_smooth(
method = "lm",
formula = y ~ x,
color = "#303030",
fill = "grey80",
linewidth = 0.6,
se = TRUE
) +
labs(
title = "Exhaustion association",
subtitle = paste0(
"rho = ", sprintf("%.3f", stat7C_raw$rho),
"; P = ", format_p7(stat7C_raw$PValue)
),
x = "SIRPG expression rank",
y = "Exhaustion score rank"
) +
theme7()
p7C2 <- ggplot(
d7C_adj,
aes(SIRPG_residual, Exhaustion_residual)
) +
geom_hline(
yintercept = 0,
linetype = 2,
color = "grey80",
linewidth = 0.35
) +
geom_vline(
xintercept = 0,
linetype = 2,
color = "grey80",
linewidth = 0.35
) +
geom_point(
color = COL7["High"],
size = 1.65,
alpha = 0.8
) +
geom_smooth(
method = "lm",
formula = y ~ x,
color = "#303030",
fill = "grey80",
linewidth = 0.6,
se = TRUE
) +
labs(
title = "Adjusted for activated CD8",
subtitle = paste0(
"Partial rho = ",
sprintf("%.3f", stat7C_adj$rho),
"; P = ", format_p7(stat7C_adj$PValue)
),
x = "SIRPG rank residual",
y = "Exhaustion rank residual"
) +
theme7()
p7C <- p7C1 | p7C2
save7(p7C, OUT7, "Fig7C", 180, 85)
save7(p7C1, OUT7, "Fig7C_left", 90, 85)
save7(p7C2, OUT7, "Fig7C_right", 90, 85)
# ============================================================
# 3. Figure 7D
# Functional program correlations
# ============================================================
d7D <- D7$Figure7D
d7D$program_label <- factor(
d7D$program,
levels = c(
"Proliferation",
"Cytotoxicity",
"Antigen_presentation"
),
labels = c(
"Proliferation",
"Cytotoxicity",
"Antigen presentation"
)
)
d7D$predictor <- factor(
d7D$predictor,
levels = c("Exhaustion", "SIRPG")
)
d7D$label <- paste0(
sprintf("%.2f", d7D$rho),
"\n",
ifelse(
d7D$FDR < 0.05,
stars7(d7D$FDR),
"ns"
)
)
p7D <- ggplot(
d7D,
aes(program_label, predictor, fill = rho)
) +
geom_tile(
color = "white",
linewidth = 0.8
) +
geom_text(
aes(
label = label,
color = abs(rho) >= 0.65
),
family = FONT,
size = 3.1
) +
scale_color_manual(
values = c("TRUE" = "white", "FALSE" = "black"),
guide = "none"
) +
scale_fill_gradient2(
low = "#4575B4",
mid = "white",
high = "#B2182B",
midpoint = 0,
limits = c(-1, 1),
name = "Spearman rho"
) +
labs(
title = "Functional programs",
x = NULL, y = NULL
) +
theme7() +
theme(
axis.line = element_blank(),
axis.ticks = element_blank(),
axis.text.x = element_text(
angle = 25, hjust = 1, size = 7.5
)
)
save7(p7D, OUT7, "Fig7D", 115, 65)
# ============================================================
# 4. Figure 7E
# SIRPG高低表达组
# ============================================================
sig7E <- c(
"Activated CD8 T cell",
"Exhaustion",
"Regulatory T cell"
)
stat7E <- D7$Figure7E$statistics
d7E <- do.call(rbind, lapply(sig7E, function(nm) {
data.frame(
sample = P7$sample,
group = P7$group,
signature = nm,
score = P7[[nm]]
)
}))
d7E$group <- factor(
d7E$group,
levels = c("Low", "High")
)
d7E$signature <- factor(
d7E$signature,
levels = sig7E
)
panel_labels7E <- setNames(
paste0(
c("Activated CD8 T", "Exhaustion", "Treg"),
"\nFDR = ",
format_p7(
stat7E$FDR[match(sig7E, stat7E$signature)]
)
),
sig7E
)
p7E <- ggplot(
d7E,
aes(group, score, fill = group)
) +
geom_boxplot(
width = 0.58,
alpha = 0.4,
outlier.shape = NA,
linewidth = 0.45
) +
geom_point(
aes(color = group),
position = position_jitter(
width = 0.12,
height = 0,
seed = SEED7
),
size = 1.45,
alpha = 0.8
) +
scale_fill_manual(
values = COL7[c("Low", "High")]
) +
scale_color_manual(
values = COL7[c("Low", "High")]
) +
facet_wrap(
~ signature,
nrow = 1,
scales = "free_y",
labeller = as_labeller(panel_labels7E)
) +
labs(
title = "Immune programs by SIRPG expression",
subtitle = "Low (n = 47), High (n = 47)",
x = NULL,
y = "Enrichment score"
) +
theme7() +
theme(
legend.position = "none",
panel.spacing = grid::unit(5, "mm")
)
save7(p7E, OUT7, "Fig7E", 180, 85)
# ============================================================
# 5. Figure 7F
# 继承已完成的OS Cox统计
# ============================================================
d7F <- SURV7$Cox_main_table
d7F$label <- paste0(
d7F$cohort,
ifelse(d7F$adjusted_stage,
" | Stage adjusted",
" | Unadjusted"),
"\nHR ",
sprintf("%.3f", d7F$HR),
" (",
sprintf("%.3f", d7F$CI_lower),
"-",
sprintf("%.3f", d7F$CI_upper),
"); P = ",
formatC(d7F$PValue, format = "f", digits = 4)
)
d7F$label <- factor(
d7F$label,
levels = rev(d7F$label)
)
p7F <- ggplot(
d7F,
aes(HR, label, color = cohort)
) +
geom_vline(
xintercept = 1,
linetype = 2,
color = "grey55",
linewidth = 0.45
) +
geom_segment(
aes(x = CI_lower, xend = CI_upper, yend = label),
linewidth = 0.7
) +
geom_point(size = 2.8, shape = 15) +
scale_color_manual(
values = c(
"TCGA-ESCC" = "#B70936",
"GSE53625" = "#4575B4"
)
) +
scale_x_log10(
breaks = c(0.5, 0.75, 1, 1.5, 2, 3),
limits = c(0.5, 3)
) +
labs(
title = "Overall survival",
subtitle = "Continuous SIRPG expression",
x = "Hazard ratio per SD (95% CI)",
y = NULL
) +
theme7() +
theme(
legend.position = "none",
axis.line.y = element_blank(),
axis.ticks.y = element_blank(),
axis.text.y = element_text(size = 7.5)
)
save7(p7F, OUT7, "Fig7F", 170, 90)
# ============================================================
# 6. OS Kaplan-Meier curves
# 不重新拟合，读取已保存曲线
# ============================================================
KM_COL <- c(
Low = "#4575B4",
High = "#B70936"
)
make_KM_plot7 <- function(km, cohort) {
dat <- km$data
curve <- km$curve
stat <- km$result
curve$group <- sub(
"^group=", "", as.character(curve$group)
)
start <- data.frame(
cohort = cohort,
group = c("Low", "High"),
time = 0,
n_risk = c(stat$low_n, stat$high_n),
n_event = 0,
n_censor = 0,
survival = 1,
CI_lower = 1,
CI_upper = 1
)
curve <- rbind(start, curve)
curve$group <- factor(
curve$group,
levels = c("Low", "High")
)
curve <- curve[order(curve$group, curve$time), ]
stopifnot(
!anyNA(curve$group),
all(curve$survival >= 0),
all(curve$survival <= 1)
)
interval <- if (max(dat$time) > 100) 24 else 12
ticks <- seq(
0,
ceiling(max(dat$time) / interval) * interval,
by = interval
)
risk <- expand.grid(
time = ticks,
group = c("Low", "High"),
stringsAsFactors = FALSE
)
risk$n <- mapply(
function(t, g) {
sum(dat$time >= t & as.character(dat$group) == g)
},
risk$time,
risk$group
)
risk$group <- factor(
risk$group,
levels = c("High", "Low")
)
pk <- ggplot(
curve,
aes(time, survival, color = group)
) +
geom_step(linewidth = 0.8) +
geom_point(
data = curve[curve$n_censor > 0, ],
shape = 3,
size = 1.8,
stroke = 0.5
) +
scale_color_manual(
values = KM_COL,
labels = c("SIRPG-low", "SIRPG-high")
) +
scale_x_continuous(
breaks = ticks,
limits = range(ticks),
expand = expansion(mult = c(0.03, 0.03))
) +
scale_y_continuous(
limits = c(0, 1.03),
breaks = seq(0, 1, 0.25),
labels = scales::label_percent()
) +
labs(
title = cohort,
subtitle = paste0(
"Log-rank P = ",
format_p7(stat$Logrank_P)
),
x = "Time (months)",
y = "Overall survival",
color = NULL
) +
theme7() +
theme(legend.position = "top")
pr <- ggplot(
risk,
aes(time, group, label = n, color = group)
) +
geom_text(family = FONT, size = 2.6) +
scale_color_manual(values = KM_COL) +
scale_x_continuous(
breaks = ticks,
limits = range(ticks),
expand = expansion(mult = c(0.03, 0.03))
) +
labs(
title = "Number at risk",
x = NULL,
y = NULL
) +
theme7() +
theme(
legend.position = "none",
axis.line = element_blank(),
axis.ticks = element_blank(),
axis.text.x = element_blank(),
plot.title = element_text(hjust = 0, size = 8)
)
list(
plot = (pk / pr) +
plot_layout(heights = c(4, 1)),
curve = curve,
risk = risk
)
}
KM_TCGA7 <- make_KM_plot7(
SURV7$KM$TCGA, "TCGA-ESCC"
)
KM_GEO7 <- make_KM_plot7(
SURV7$KM$GSE53625, "GSE53625"
)
pS_KM <- KM_TCGA7$plot | KM_GEO7$plot
save7(KM_TCGA7$plot, OUTS, "Survival_TCGA", 105, 105)
save7(KM_GEO7$plot, OUTS, "Survival_GSE53625", 105, 105)
save7(pS_KM, OUTS, "Survival_KM_combined", 210, 105)
# ============================================================
# 7. Supplementary: corrected clinical stage
# ============================================================
dS_stage <- D7$Figure7F$patient_data
statS_stage <- D7$Figure7F$statistics
dS_stage$stage <- factor(
dS_stage$stage,
levels = c("II", "III")
)
pS_stage <- ggplot(
dS_stage,
aes(stage, positive_percent, fill = stage)
) +
geom_boxplot(
width = 0.5,
alpha = 0.35,
outlier.shape = NA,
linewidth = 0.45
) +
geom_point(
aes(color = stage),
position = position_jitter(
width = 0.08,
height = 0,
seed = SEED7
),
size = 2.3
) +
scale_fill_manual(
values = COL7[c("II", "III")]
) +
scale_color_manual(
values = COL7[c("II", "III")]
) +
scale_x_discrete(
labels = c(
"II" = "II (n = 3)",
"III" = "III (n = 4)"
)
) +
labs(
title = "SIRPG detection by TNM stage",
subtitle = paste0(
"GSE145370; P = ",
format_p7(statS_stage$PValue)
),
x = "TNM stage",
y = "SIRPG-detected CD8 T cells (%)"
) +
theme7() +
theme(legend.position = "none")
save7(
pS_stage, OUTS,
"SIRPG_corrected_stage", 90, 85
)
# ============================================================
# 8. Supplementary: partial correlation sensitivity
# ============================================================
dS_partial <- D7$Figure7C$partial_statistics
partial_labels <- c(
CD8_marker = "CD8 marker",
Pan_T_marker = "Pan-T marker",
CD8_and_Pan_T = "CD8 + Pan-T",
Activated_CD8 = "Activated CD8"
)
dS_partial$label <- unname(
partial_labels[dS_partial$model]
)
dS_partial$label <- factor(
dS_partial$label,
levels = rev(dS_partial$label)
)
dS_partial$annotation <- paste0(
sprintf("%.3f", dS_partial$rho),
"; FDR = ",
format_p7(dS_partial$FDR)
)
pS_partial <- ggplot(
dS_partial,
aes(rho, label)
) +
geom_segment(
aes(x = 0, xend = rho, yend = label),
color = "grey75",
linewidth = 0.6
) +
geom_point(
color = COL7["High"],
size = 2.8
) +
geom_text(
aes(label = annotation),
hjust = -0.15,
family = FONT,
size = 2.65
) +
scale_x_continuous(
breaks = seq(0, 1, 0.25)
) +
coord_cartesian(xlim = c(0, 1.15)) +
labs(
title = "Partial correlation sensitivity",
x = "Partial Spearman correlation",
y = NULL
) +
theme7()
save7(
pS_partial, OUTS,
"Partial_correlation_sensitivity", 155, 70
)
# ============================================================
# 9. Figure 7组图预览
# ============================================================
tag7 <- function(p, tag) {
patchwork::wrap_elements(full = p) +
labs(tag = tag) +
theme(
plot.tag = element_text(
family = FONT,
size = 12,
face = "bold"
)
)
}
FIG7 <- patchwork::wrap_plots(
A = tag7(p7A, "A"),
B = tag7(p7B, "B"),
C = tag7(p7C, "C"),
D = tag7(p7D, "D"),
E = tag7(p7E, "E"),
F = tag7(p7F, "F"),
design = "
AABB
CCCC
DDEE
FFFF
",
heights = c(1.7, 1, 0.95, 0.95)
)
preview7 <- file.path(
OUT7, "Figure7_preview.png"
)
previewKM <- file.path(
OUTS, "Survival_preview.png"
)
ggsave(
preview7,
FIG7,
width = 240,
height = 310,
units = "mm",
dpi = 300,
bg = "white",
limitsize = FALSE
)
ggsave(
previewKM,
pS_KM,
width = 210,
height = 105,
units = "mm",
dpi = 300,
bg = "white"
)
# ============================================================
# 10. 保存已完成图件及Source Data
# ============================================================
tables10E <- list(
Fig7A = d7A,
Fig7B = d7B,
Fig7C_unadjusted = d7C_raw,
Fig7C_adjusted = d7C_adj,
Fig7C_all_statistics = D7$Figure7C$partial_statistics,
Fig7D = d7D,
Fig7E = d7E,
Fig7E_statistics = stat7E,
Fig7F = d7F,
Supplementary_TCGA_KM = KM_TCGA7$curve,
Supplementary_TCGA_risk = KM_TCGA7$risk,
Supplementary_GSE53625_KM = KM_GEO7$curve,
Supplementary_GSE53625_risk = KM_GEO7$risk,
Supplementary_stage = dS_stage,
Supplementary_stage_statistics = statS_stage,
Supplementary_partial_models = dS_partial,
Cox_sensitivity = SURV7$Cox_sensitivity_table,
KM_statistics = SURV7$KM_table,
Signature_members = D7$signature_members,
Signature_coverage = D7$signature_coverage
)
for (nm in names(tables10E)) {
write.csv(
tables10E[[nm]],
file.path(SD10E, paste0(nm, ".csv")),
row.names = FALSE,
na = "NA"
)
}
expected_main <- c(
paste0("Fig7", LETTERS[1:6], ".pdf"),
paste0("Fig7", LETTERS[1:6], ".tif")
)
expected_supp <- c(
"Survival_TCGA",
"Survival_GSE53625",
"Survival_KM_combined",
"SIRPG_corrected_stage",
"Partial_correlation_sensitivity"
)
expected_supp <- c(
paste0(expected_supp, ".pdf"),
paste0(expected_supp, ".tif")
)
checks10E <- c(
original_statistics = all(D7$checks),
TCGA_patients = nrow(P7) == 94L,
immune_signatures = nrow(d7B) == 24L,
scatter_unadjusted = nrow(d7C_raw) == 94L,
scatter_adjusted = nrow(d7C_adj) == 94L,
functional_programs = nrow(d7D) == 6L,
group_comparison = nrow(d7E) == 282L,
OS_models = nrow(d7F) == 4L,
TCGA_OS_patients = nrow(SURV7$KM$TCGA$data) == 93L,
GEO_OS_patients = nrow(SURV7$KM$GSE53625$data) == 179L,
stage_patients = nrow(dS_stage) == 7L,
main_panels_saved = all(file.exists(
file.path(OUT7, expected_main)
)),
supplement_saved = all(file.exists(
file.path(OUTS, expected_supp)
)),
preview_saved = all(file.exists(
c(preview7, previewKM)
))
)
stopifnot(all(checks10E))
checkpoint10E <- file.path(
CP, paste0("SIRPG_Step10E_", STAMP, ".rds")
)
saveRDS(
list(
Figure7 = list(
A = p7A, B = p7B,
C = p7C, D = p7D,
E = p7E, F = p7F
),
Figure7C_components = list(
left = p7C1,
right = p7C2
),
combined = FIG7,
Supplementary = list(
TCGA_KM = KM_TCGA7$plot,
GSE53625_KM = KM_GEO7$plot,
KM_combined = pS_KM,
Corrected_stage = pS_stage,
Partial_sensitivity = pS_partial
),
directories = list(
Figure7 = OUT7,
Supplementary = OUTS
),
source_data = SD10E,
checks = checks10E,
session = sessionInfo()
),
checkpoint10E
)
cat("\nFigure 7 and OS figures completed.\n")
# ============================================================
# 11. DFS / DFI / PFI原始临床数据检查
# ============================================================
B10 <- readRDS(file.path(
CP, "SIRPG_Step10B_20261206_131636.rds"
))
TC <- file.path(
ROOT, "数据集", "Bulk", "TCGA-ESCC"
)
survival_path <- file.path(
TC, "TCGA-ESCA.survival.tsv.gz"
)
clinical_path <- file.path(
TC, "TCGA-ESCA.clinical.tsv.gz"
)
read_clinical10E <- function(path) {
con <- gzfile(path, open = "rt")
on.exit(close(con), add = TRUE)
read.delim(
con,
check.names = FALSE,
stringsAsFactors = FALSE,
quote = "",
comment.char = "",
na.strings = c("", "NA", "[Not Available]")
)
}
raw_survival <- read_clinical10E(survival_path)
raw_clinical <- read_clinical10E(clinical_path)
stopifnot("sample" %in% names(raw_survival))
cat("\nOriginal TCGA survival columns:\n")
print(names(raw_survival))
endpoint_pattern <- paste(
"DFS|DFI|PFI|PFS|RFS",
"recurr|relaps|progress",
"disease.?free|new.?tumor",
"follow.?up|disease.?status",
sep = "|"
)
clinical_candidates <- grep(
endpoint_pattern,
names(raw_clinical),
value = TRUE,
ignore.case = TRUE
)
# 检查相关字段的实际内容
# 不自动将复发状态与普通OS随访时间拼接
clinical_audit <- do.call(rbind, lapply(
clinical_candidates,
function(nm) {
x <- as.character(raw_clinical[[nm]])
x <- x[!is.na(x) & nzchar(trimws(x))]
data.frame(
field = nm,
nonmissing = length(x),
unique_values = length(unique(x)),
examples = paste(
head(unique(x), 5),
collapse = " | "
)
)
}
))
if (is.null(clinical_audit)) {
clinical_audit <- data.frame(
field = character(),
nonmissing = integer(),
unique_values = integer(),
examples = character()
)
}
# ============================================================
# 12. GSE53625复发相关字段检查
# ============================================================
GEOmeta <- B10$GEO_metadata
geo_audit <- do.call(rbind, lapply(
names(GEOmeta),
function(nm) {
x <- as.character(GEOmeta[[nm]])
hits <- unique(x[
!is.na(x) &
grepl(endpoint_pattern, x, ignore.case = TRUE)
])
if (
!length(hits) &&
!grepl(endpoint_pattern, nm, ignore.case = TRUE)
) {
return(NULL)
}
data.frame(
field = nm,
matching_values = length(hits),
examples = paste(
head(substr(hits, 1, 200), 5),
collapse = " | "
)
)
}
))
if (is.null(geo_audit)) {
geo_audit <- data.frame(
field = character(),
matching_values = integer(),
examples = character()
)
}
# ============================================================
# 13. 自动检查明确的生存终点字段
#
# DFS = disease-free survival
# DFI = disease-free interval
# PFI = progression-free interval
#
# 不将DFI或PFI改名为DFS
# ============================================================
endpoints <- c("DFS", "DFI", "PFI")
find_field <- function(target, fields) {
i <- which(tolower(fields) == tolower(target))
if (length(i) == 1L) {
fields[i]
} else {
NA_character_
}
}
endpoint_fields <- do.call(rbind, lapply(
endpoints,
function(ep) {
event_col <- find_field(ep, names(raw_survival))
time_col <- find_field(
paste0(ep, ".time"),
names(raw_survival)
)
data.frame(
endpoint = ep,
event_field = event_col,
time_field = time_col,
available = !is.na(event_col) & !is.na(time_col)
)
}
))
# ============================================================
# 14. 构建患者级终点数据
#
# 使用全部94位原发肿瘤患者作为起始队列
# 不要求患者必须已有有效OS记录
# 每位患者只计一次
# ============================================================
num <- function(x) {
suppressWarnings(as.numeric(as.character(x)))
}
raw_survival$patient_id <- substr(
raw_survival$sample, 1, 12
)
raw_by_patient <- split(
raw_survival,
raw_survival$patient_id
)
patient_ids <- substr(P7$sample, 1, 12)
stopifnot(
length(patient_ids) == 94L,
!anyDuplicated(patient_ids)
)
build_endpoint <- function(ep, event_col, time_col) {
result <- lapply(seq_along(patient_ids), function(i) {
d <- raw_by_patient[[patient_ids[i]]]
if (is.null(d)) {
tt <- numeric()
ee <- numeric()
} else {
tt <- unique(num(d[[time_col]]))
ee <- unique(num(d[[event_col]]))
tt <- tt[is.finite(tt)]
ee <- ee[is.finite(ee)]
}
data.frame(
endpoint = ep,
patient = patient_ids[i],
sample = P7$sample[i],
SIRPG = P7$SIRPG[i],
time_original = if (
length(tt) == 1L
) tt else NA_real_,
event = if (
length(ee) == 1L
) ee else NA_real_,
conflicting = length(tt) > 1L | length(ee) > 1L
)
})
result <- do.call(rbind, result)
result$valid <- with(
result,
is.finite(time_original) &
time_original > 0 &
event %in% c(0, 1) &
!conflicting &
is.finite(SIRPG)
)
result
}
ENDPOINT_DATA <- list()
for (i in which(endpoint_fields$available)) {
ep <- endpoint_fields$endpoint[i]
ENDPOINT_DATA[[ep]] <- build_endpoint(
ep,
endpoint_fields$event_field[i],
endpoint_fields$time_field[i]
)
}
# ============================================================
# 15. Exploratory Cox and median-split log-rank
#
# 不优化截断值
# 不根据P值挑选终点
# 时间使用原始单位，暂不转换成月
# ============================================================
run_endpoint <- function(dat) {
d <- dat[dat$valid, , drop = FALSE]
ep <- unique(dat$endpoint)
n <- nrow(d)
events <- sum(d$event == 1)
out <- data.frame(
endpoint = ep,
patients = n,
events = events,
conflicting_records = sum(dat$conflicting),
HR_per_SD = NA_real_,
CI_lower = NA_real_,
CI_upper = NA_real_,
Cox_P = NA_real_,
PH_P = NA_real_,
low_n = NA_integer_,
high_n = NA_integer_,
Logrank_P = NA_real_,
status = "Insufficient data"
)
# 事件过少时不勉强拟合模型
if (
n < 20L ||
events < 10L ||
length(unique(d$SIRPG)) < 2L
) {
return(list(statistics = out, data = d))
}
d$SIRPG_z <- as.numeric(scale(d$SIRPG))
# 该终点有效患者的表达中位数
cutoff <- median(d$SIRPG)
d$group <- factor(
ifelse(d$SIRPG > cutoff, "High", "Low"),
levels = c("Low", "High")
)
out$low_n <- sum(d$group == "Low")
out$high_n <- sum(d$group == "High")
fit <- tryCatch(
coxph(
Surv(time_original, event) ~ SIRPG_z,
data = d,
ties = "efron",
x = TRUE,
y = TRUE,
model = TRUE
),
error = function(e) e
)
if (inherits(fit, "error")) {
out$status <- conditionMessage(fit)
return(list(statistics = out, data = d))
}
s <- summary(fit)
out$HR_per_SD <- s$conf.int[
"SIRPG_z", "exp(coef)"
]
out$CI_lower <- s$conf.int[
"SIRPG_z", "lower .95"
]
out$CI_upper <- s$conf.int[
"SIRPG_z", "upper .95"
]
out$Cox_P <- s$coefficients[
"SIRPG_z", "Pr(>|z|)"
]
ph <- tryCatch(
cox.zph(fit),
error = function(e) NULL
)
if (!is.null(ph)) {
out$PH_P <- ph$table["SIRPG_z", "p"]
}
km <- NULL
lr <- NULL
if (all(table(d$group) > 0)) {
km <- survfit(
Surv(time_original, event) ~ group,
data = d
)
lr <- tryCatch(
survdiff(
Surv(time_original, event) ~ group,
data = d
),
error = function(e) NULL
)
if (!is.null(lr)) {
out$Logrank_P <- pchisq(
lr$chisq,
df = length(lr$n) - 1,
lower.tail = FALSE
)
}
}
out$status <- "Exploratory; endpoint definition pending audit"
list(
statistics = out,
data = d,
cutoff = cutoff,
Cox = fit,
PH = ph,
KM = km,
logrank = lr
)
}
ENDPOINT_RESULTS <- lapply(
ENDPOINT_DATA,
run_endpoint
)
if (length(ENDPOINT_RESULTS)) {
DFS_stats <- do.call(rbind, lapply(
ENDPOINT_RESULTS,
`[[`,
"statistics"
))
rownames(DFS_stats) <- NULL
# 对新增终点进行多重检验校正
# Cox和Log-rank分别校正
DFS_stats$Cox_FDR <- p.adjust(
DFS_stats$Cox_P,
method = "BH"
)
DFS_stats$Logrank_FDR <- p.adjust(
DFS_stats$Logrank_P,
method = "BH"
)
} else {
DFS_stats <- data.frame(
message = "No explicit DFS/DFI/PFI event-time field pairs."
)
}
# ============================================================
# 16. 保存DFS审计与探索性结果
# ============================================================
DFS_OUT <- file.path(
REV,
"Source_Data",
paste0("DFS_audit_", format(Sys.time(), "%Y%m%d_%H%M%S"))
)
dir.create(
DFS_OUT,
recursive = TRUE,
showWarnings = FALSE
)
write.csv(
endpoint_fields,
file.path(DFS_OUT, "TCGA_endpoint_fields.csv"),
row.names = FALSE
)
write.csv(
clinical_audit,
file.path(DFS_OUT, "TCGA_clinical_endpoint_audit.csv"),
row.names = FALSE
)
write.csv(
geo_audit,
file.path(DFS_OUT, "GSE53625_endpoint_audit.csv"),
row.names = FALSE
)
write.csv(
DFS_stats,
file.path(DFS_OUT, "Exploratory_survival_results.csv"),
row.names = FALSE
)
for (nm in names(ENDPOINT_DATA)) {
write.csv(
ENDPOINT_DATA[[nm]],
file.path(DFS_OUT, paste0("TCGA_", nm, "_patients.csv")),
row.names = FALSE
)
}
DFS_checkpoint <- file.path(
CP,
paste0(
"SIRPG_DFS_audit_",
format(Sys.time(), "%Y%m%d_%H%M%S"),
".rds"
)
)
saveRDS(
list(
endpoint_fields = endpoint_fields,
TCGA_clinical_audit = clinical_audit,
GEO_clinical_audit = geo_audit,
endpoint_data = ENDPOINT_DATA,
endpoint_results = ENDPOINT_RESULTS,
statistics = DFS_stats,
interpretation = paste(
"Exploratory analysis.",
"Endpoint eligibility and time units require verification.",
"DFS, DFI and PFI are not interchangeable."
),
source_data = DFS_OUT
),
DFS_checkpoint
)
# ============================================================
# 17. RESULT SUMMARY
# ============================================================
summary10E <- capture.output({
cat("========================================\n")
cat("STEP 10E-FIX | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Figure 7\n")
cat(
"Checks passed:",
sum(checks10E), "/",
length(checks10E), "\n"
)
cat(
"Figure 7 completed:",
all(checks10E), "\n"
)
cat("\n[2] Original TCGA survival fields\n")
print(names(raw_survival))
cat("\n[3] DFS / DFI / PFI availability\n")
print(endpoint_fields, row.names = FALSE)
cat("\n[4] Additional TCGA clinical fields\n")
print(clinical_audit, row.names = FALSE)
cat("\n[5] GSE53625 recurrence-related fields\n")
print(geo_audit, row.names = FALSE)
cat("\n[6] Exploratory survival results\n")
print(
DFS_stats,
row.names = FALSE,
digits = 6
)
cat("\n[7] Original OS results preserved\n")
print(
SURV7$Cox_main_table,
row.names = FALSE,
digits = 5
)
cat("\n[8] Saved files\n")
cat("Figure 7:", OUT7, "\n")
cat("Supplementary:", OUTS, "\n")
cat("Source Data:", SD10E, "\n")
cat("Figure checkpoint:", checkpoint10E, "\n")
cat("DFS checkpoint:", DFS_checkpoint, "\n")
cat("DFS Source Data:", DFS_OUT, "\n")
cat("\n[9] Preview files\n")
cat(preview7, "\n")
cat(previewKM, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary10E,
file.path(SD10E, "RESULT_SUMMARY.txt")
)
cat(paste(summary10E, collapse = "\n"), "\n")
gc(verbose = FALSE)
if (.Platform$OS.type == "windows") {
shell.exec(normalizePath(OUT7))
}
# ============================================================
