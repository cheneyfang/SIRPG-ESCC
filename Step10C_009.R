# Provenance: RStudio history: Step10C_009.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Continuous OS Cox and median KM analyses. Initial run and continuation share session state. Removed failed final KM call and console Q; corrected continuation Step10C_010.R contains replacement.
# SIRPG | Step 10C
# Overall survival analysis
# TCGA-ESCC and GSE53625
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(survival)
})
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
RD <- file.path(ROOT, "分析结果", "RData")
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
TC <- file.path(ROOT, "数据集", "Bulk", "TCGA-ESCC")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
SD10C <- file.path(
REV, "Source_Data", paste0("Step10C_", STAMP)
)
dir.create(
SD10C, recursive = TRUE, showWarnings = FALSE
)
# ============================================================
# 1. 恢复Step 10B检查点
# ============================================================
B10 <- readRDS(file.path(
CP, "SIRPG_Step10B_20261206_131636.rds"
))
stopifnot(
all(B10$checks),
!is.null(B10$TCGA_expression),
ncol(B10$TCGA_expression) == 94L,
sum(B10$TCGA_survival$valid_OS) == 93L,
!anyDuplicated(B10$TCGA_samples$patient),
identical(
colnames(B10$TCGA_expression),
B10$TCGA_survival$sample
)
)
# ============================================================
# 2. 核实TCGA TPM源文件尺度
#
# 检查全部Ensembl基因表达量之和
# 线性TPM理论总和约为1,000,000
# 不使用已经筛选过的Symbol矩阵检查总和
# ============================================================
scale_audit10C <- local({
x <- readRDS(file.path(
TC, "TCGA_ESCC_processed.rds"
))
stopifnot(
all(B10$TCGA_samples$sample %in%
colnames(x$tpm))
)
M <- as.matrix(
x$tpm[
, B10$TCGA_samples$sample,
drop = FALSE
]
)
stopifnot(
all(is.finite(M))
)
direct_sum <- colSums(M)
inverse_sum <- if (
min(M) >= 0 && max(M) < 50
) {
colSums(2^M - 1)
} else {
rep(NA_real_, ncol(M))
}
direct_error <- abs(
direct_sum - 1e6
) / 1e6
inverse_error <- abs(
inverse_sum - 1e6
) / 1e6
frac_direct <- mean(
direct_error <= 0.02
)
frac_inverse <- mean(
inverse_error <= 0.02,
na.rm = TRUE
)
sirpg_row <- which(
sub("\\.[0-9]+$", "", rownames(M)) ==
"ENSG00000089012"
)
stopifnot(length(sirpg_row) == 1L)
same_source <- isTRUE(all.equal(
as.numeric(M[sirpg_row, ]),
as.numeric(
B10$TCGA_expression["SIRPG", ]
),
tolerance = 1e-8
))
scale_call <- "Unverified source scale"
if (same_source) {
if (
frac_direct >= 0.9 &&
!isTRUE(frac_inverse >= 0.9)
) {
scale_call <- "Linear TPM supported"
} else if (
isTRUE(frac_inverse >= 0.9) &&
frac_direct < 0.9
) {
scale_call <- "Log2(TPM+1) supported"
}
}
list(
scale = scale_call,
same_SIRPG_source = same_source,
per_sample = data.frame(
sample = colnames(M),
direct_sum = direct_sum,
inverse_sum = inverse_sum,
direct_relative_error = direct_error,
inverse_relative_error = inverse_error
),
summary = data.frame(
genes = nrow(M),
samples = ncol(M),
minimum = min(M),
maximum = max(M),
median_direct_sum = median(direct_sum),
median_inverse_sum = median(
inverse_sum, na.rm = TRUE
),
fraction_direct_within_2pct = frac_direct,
fraction_inverse_within_2pct = frac_inverse,
same_SIRPG_source = same_source,
scale = scale_call
)
)
})
print(scale_audit10C$summary)
gc(verbose = FALSE)
# ============================================================
# 3. 构建TCGA患者级生存数据
# ============================================================
tcga10C <- B10$TCGA_survival
tcga10C$SIRPG_source <- as.numeric(
B10$TCGA_expression["SIRPG", ]
)
# 原稿尺度
tcga10C$SIRPG_historical <- log2(
tcga10C$SIRPG_source + 1
)
# 线性TPM：使用log2(TPM+1)
# 已log转换：直接使用源数据
# 未核实：保留源尺度，不将其标记为TPM
if (
scale_audit10C$scale ==
"Linear TPM supported"
) {
tcga10C$SIRPG_primary <-
tcga10C$SIRPG_historical
primary_scale10C <- "log2(TPM+1)"
} else {
tcga10C$SIRPG_primary <-
tcga10C$SIRPG_source
primary_scale10C <- if (
scale_audit10C$scale ==
"Log2(TPM+1) supported"
) {
"log2(TPM+1)"
} else {
"Original source expression scale"
}
}
# TCGA原始OS.time已经核实为天
# 使用原始天数进行建模
# 另保留月数用于后续KM作图
tcga10C$OS_days <- tcga10C$OS_time_original
tcga10C$OS_months <- tcga10C$OS_days / 30
tcga10C$OS <- tcga10C$OS_event
tcga10C$Stage_major <- sub(
"^Stage (IV|III|II|I)[ABC]?$",
"\\1",
trimws(as.character(tcga10C$Stage))
)
tcga10C$Stage_major[
!tcga10C$Stage_major %in%
c("I", "II", "III", "IV")
] <- NA_character_
tcga10C$Stage_bin <- ifelse(
tcga10C$Stage_major %in% c("I", "II"),
"I-II",
ifelse(
tcga10C$Stage_major %in% c("III", "IV"),
"III-IV",
NA_character_
)
)
tcga10C$Stage_bin <- factor(
tcga10C$Stage_bin,
levels = c("I-II", "III-IV")
)
tcga10C <- tcga10C[
tcga10C$valid_OS,
,
drop = FALSE
]
stopifnot(
nrow(tcga10C) == 93L,
sum(tcga10C$OS == 1) == 30L,
!anyDuplicated(tcga10C$patient),
all(substr(tcga10C$sample, 14, 15) == "01"),
all(is.finite(tcga10C$SIRPG_primary))
)
# ============================================================
# 4. 从原始GEO Metadata重建GSE53625队列
# ============================================================
gm <- B10$GEO_metadata
gp <- B10$GEO_probe_expression
get_geo_field <- function(x, field, prefix) {
stopifnot(field %in% names(x))
z <- as.character(x[[field]])
stopifnot(
all(grepl(
prefix, z,
ignore.case = TRUE
))
)
trimws(sub(
prefix, "", z,
ignore.case = TRUE
))
}
geo10C <- data.frame(
gsm = gm$gsm,
patient = get_geo_field(
gm,
"characteristics_ch1",
"^patient id:\\s*"
),
title = as.character(gm$title),
Age = as.numeric(get_geo_field(
gm,
"characteristics_ch1.1",
"^age:\\s*"
)),
Sex = get_geo_field(
gm,
"characteristics_ch1.2",
"^sex:\\s*"
),
Stage = get_geo_field(
gm,
"characteristics_ch1.9",
"^tnm stage:\\s*"
),
death = tolower(get_geo_field(
gm,
"characteristics_ch1.14",
"^death at fu:\\s*"
)),
OS_months = as.numeric(get_geo_field(
gm,
"characteristics_ch1.15",
"^survival time\\(months\\):\\s*"
)),
disease = get_geo_field(
gm,
"characteristics_ch1.16",
"^disease state:\\s*"
)
)
geo10C$tissue <- ifelse(
grepl(
"^cancer tissue from patient ",
geo10C$title,
ignore.case = TRUE
),
"Tumor",
ifelse(
grepl(
"^normal tissue from patient ",
geo10C$title,
ignore.case = TRUE
),
"Adjacent",
NA_character_
)
)
stopifnot(
nrow(geo10C) == 358L,
length(unique(geo10C$patient)) == 179L,
!anyNA(geo10C$tissue),
all(table(
geo10C$patient, geo10C$tissue
) == 1L),
all(
tolower(geo10C$disease) ==
"esophageal squamous cell carcinoma"
)
)
# 核对标题中的患者编号
title_patient <- sub(
"^.*patient\\s+",
"",
geo10C$title
)
stopifnot(
all(
sub("^ec", "", geo10C$patient) ==
title_patient
)
)
geo10C <- geo10C[
geo10C$tissue == "Tumor",
,
drop = FALSE
]
stopifnot(
all(geo10C$death %in% c("yes", "no"))
)
geo10C$OS <- as.integer(
geo10C$death == "yes"
)
geo10C$Stage_bin <- factor(
ifelse(
geo10C$Stage %in% c("I", "II"),
"I-II",
ifelse(
geo10C$Stage == "III",
"III-IV",
NA_character_
)
),
levels = c("I-II", "III-IV")
)
# ============================================================
# 5. SIRPG探针表达量
# ============================================================
probe_names10C <- c(
"23220", "45028", "97705"
)
stopifnot(
all(probe_names10C %in% rownames(gp)),
all(geo10C$gsm %in% colnames(gp))
)
gp_tumor <- gp[
probe_names10C,
geo10C$gsm,
drop = FALSE
]
stopifnot(
all(is.finite(gp_tumor))
)
# 主要分析：保持原稿三探针均值
geo10C$SIRPG_primary <- colMeans(
gp_tumor
)
# 双探针敏感性分析
geo10C$SIRPG_two_probes <- colMeans(
gp_tumor[c("23220", "45028"), , drop = FALSE]
)
# 单探针敏感性分析
for (id in probe_names10C) {
geo10C[[paste0("Probe_", id)]] <-
as.numeric(gp_tumor[id, ])
}
# ============================================================
# 6. 核对历史GSE53625临床数据及表达量
# ============================================================
old_geo <- B10$GEO_survival_metadata
j <- match(
geo10C$gsm,
old_geo$gsm
)
stopifnot(
!anyNA(j),
nrow(geo10C) == 179L,
!anyDuplicated(geo10C$patient),
sum(geo10C$OS == 1) == 106L,
all(is.finite(geo10C$OS_months)),
all(geo10C$OS_months > 0),
all(geo10C$OS == old_geo$OS[j]),
max(abs(
geo10C$OS_months -
old_geo$os_time[j]
)) < 1e-7,
max(abs(
geo10C$SIRPG_primary -
old_geo$SIRPG[j]
)) < 1e-7
)
# ============================================================
# 7. 统一Cox模型
#
# 表达值按各队列标准化
# HR表示表达增加1个SD对应的风险比
# 分期调整时沿用完整队列的标准化尺度
# ============================================================
run_cox10C <- function(
d,
expr_col,
time_col,
cohort,
analysis,
adjust_stage = FALSE
) {
stopifnot(
all(is.finite(d[[expr_col]])),
sd(d[[expr_col]]) > 0,
all(d$OS %in% c(0, 1)),
all(d[[time_col]] > 0)
)
z <- data.frame(
patient = d$patient,
time = d[[time_col]],
event = d$OS,
SIRPG_z = as.numeric(
scale(d[[expr_col]])
),
Stage_bin = d$Stage_bin
)
if (adjust_stage) {
z <- z[
complete.cases(z),
,
drop = FALSE
]
z$Stage_bin <- droplevels(z$Stage_bin)
stopifnot(
nlevels(z$Stage_bin) == 2L
)
f <- Surv(time, event) ~
SIRPG_z + Stage_bin
} else {
f <- Surv(time, event) ~ SIRPG_z
}
model <- survival::coxph(
f,
data = z,
ties = "efron",
model = TRUE,
x = TRUE,
y = TRUE
)
s <- summary(model)
ph <- tryCatch(
survival::cox.zph(
model,
transform = "km"
),
error = function(e) NULL
)
result <- data.frame(
cohort = cohort,
analysis = analysis,
expression = expr_col,
adjusted_stage = adjust_stage,
patients = model$n,
events = model$nevent,
HR = unname(
s$conf.int["SIRPG_z", "exp(coef)"]
),
CI_lower = unname(
s$conf.int["SIRPG_z", "lower .95"]
),
CI_upper = unname(
s$conf.int["SIRPG_z", "upper .95"]
),
PValue = unname(
s$coefficients["SIRPG_z", "Pr(>|z|)"]
),
PH_PValue = if (!is.null(ph)) {
unname(ph$table["SIRPG_z", "p"])
} else {
NA_real_
},
PH_global = if (!is.null(ph)) {
unname(ph$table["GLOBAL", "p"])
} else {
NA_real_
}
)
list(
result = result,
model = model,
PH = ph,
data = z
)
}
# ============================================================
# 8. 主要Cox分析
# ============================================================
cox_main10C <- list(
TCGA_univariate = run_cox10C(
tcga10C,
"SIRPG_primary",
"OS_days",
"TCGA-ESCC",
"Primary univariate"
),
TCGA_stage_adjusted = run_cox10C(
tcga10C,
"SIRPG_primary",
"OS_days",
"TCGA-ESCC",
"Stage adjusted",
adjust_stage = TRUE
),
GEO_univariate = run_cox10C(
geo10C,
"SIRPG_primary",
"OS_months",
"GSE53625",
"Primary univariate"
),
GEO_stage_adjusted = run_cox10C(
geo10C,
"SIRPG_primary",
"OS_months",
"GSE53625",
"Stage adjusted",
adjust_stage = TRUE
)
)
cox_main_table10C <- do.call(
rbind,
lapply(cox_main10C, `[[`, "result")
)
rownames(cox_main_table10C) <- NULL
# ============================================================
# 9. 表达尺度及探针敏感性分析
# ============================================================
cox_sensitivity10C <- list(
TCGA_source = run_cox10C(
tcga10C,
"SIRPG_source",
"OS_days",
"TCGA-ESCC",
"Source expression scale"
),
TCGA_historical = run_cox10C(
tcga10C,
"SIRPG_historical",
"OS_days",
"TCGA-ESCC",
"Historical expression scale"
),
GEO_two_probes = run_cox10C(
geo10C,
"SIRPG_two_probes",
"OS_months",
"GSE53625",
"Two concordant probes"
),
GEO_probe23220 = run_cox10C(
geo10C,
"Probe_23220",
"OS_months",
"GSE53625",
"Probe 23220"
),
GEO_probe45028 = run_cox10C(
geo10C,
"Probe_45028",
"OS_months",
"GSE53625",
"Probe 45028"
),
GEO_probe97705 = run_cox10C(
geo10C,
"Probe_97705",
"OS_months",
"GSE53625",
"Probe 97705"
)
)
cox_sensitivity_table10C <- do.call(
rbind,
lapply(
cox_sensitivity10C,
`[[`, "result"
)
)
rownames(cox_sensitivity_table10C) <- NULL
# GSE53625四项探针敏感性检验
# 单独报告BH校正结果
cox_sensitivity_table10C$FDR <- NA_real_
i_geo <- which(
cox_sensitivity_table10C$cohort ==
"GSE53625"
)
cox_sensitivity_table10C$FDR[i_geo] <-
p.adjust(
cox_sensitivity_table10C$PValue[i_geo],
method = "BH"
)
# ============================================================
# 10. Kaplan-Meier和Log-rank检验
#
# 固定中位数分组
# Low <= median
# High > median
# ============================================================
run_KM10C <- function(d, cohort) {
cutoff <- median(d$SIRPG_primary)
z <- data.frame(
patient = d$patient,
time = d$OS_months,
event = d$OS,
expression = d$SIRPG_primary,
group = factor(
ifelse(
d$SIRPG_primary > cutoff,
"High", "Low"
),
levels = c("Low", "High")
)
)
stopifnot(
all(is.finite(z$time)),
all(z$time > 0),
all(table(z$group) > 0)
)
fit <- survival::survfit(
Surv(time, event) ~ group,
data = z
)
lr <- survival::survdiff(
Surv(time, event) ~ group,
data = z
)
cox_binary <- survival::coxph(
Surv(time, event) ~ group,
data = z,
ties = "efron",
model = TRUE
)
cb <- summary(cox_binary)
median_OS <- fit$table[, "median"]
result <- data.frame(
cohort = cohort,
patients = nrow(z),
median_cutoff = cutoff,
low_n = sum(z$group == "Low"),
high_n = sum(z$group == "High"),
low_events = sum(
z$group == "Low" & z$event == 1
),
high_events = sum(
z$group == "High" & z$event == 1
),
low_median_OS_months = unname(
median_OS["group=Low"]
),
high_median_OS_months = unname(
median_OS["group=High"]
),
HR_high_vs_low = unname(
cb$conf.int["groupHigh", "exp(coef)"]
),
CI_lower = unname(
cb$conf.int["groupHigh", "lower .95"]
),
CI_upper = unname(
cb$conf.int["groupHigh", "upper .95"]
),
Logrank_P = pchisq(
lr$chisq,
df = length(lr$n) - 1,
lower.tail = FALSE
)
)
# 保存KM原始坐标，后续无需重新拟合
km_s <- summary(
fit, censored = TRUE
)
curve <- data.frame(
cohort = cohort,
group = as.character(km_s$strata),
time = km_s$time,
n_risk = km_s$n.risk,
n_event = km_s$n.event,
n_censor = km_s$n.censor,
survival = km_s$surv,
CI_lower = km_s$lower,
CI_upper = km_s$upper
)
list(
result = result,
data = z,
fit = fit,
logrank = lr,
curve = curve
)
}
