# Provenance: RStudio history: Step10C_010.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Continuous OS Cox and median KM analyses. Initial run and continuation share session state.
# SIRPG | Step 10C-Fix
# 修复KM中位生存时间提取错误
# 继承已经完成的Cox分析
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
library(survival)
required10C <- c(
"tcga10C",
"geo10C",
"cox_main10C",
"cox_main_table10C",
"cox_sensitivity10C",
"cox_sensitivity_table10C",
"scale_audit10C",
"primary_scale10C",
"CP", "STAMP", "SD10C"
)
missing10C <- required10C[
!vapply(required10C, exists, logical(1),
envir = .GlobalEnv, inherits = FALSE)
]
stopifnot(length(missing10C) == 0L)
stopifnot(
nrow(tcga10C) == 93L,
nrow(geo10C) == 179L,
nrow(cox_main_table10C) == 4L,
nrow(cox_sensitivity_table10C) == 6L
)
cat("Previous Cox results verified.\n")
# ============================================================
# 1. 修复KM分析函数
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
all(z$event %in% c(0, 1)),
all(is.finite(z$expression)),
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
# ----------------------------------------------------------
# 关键修复：
# 从summary(fit)$table提取中位生存时间
# 不再使用fit$table
# ----------------------------------------------------------
km_table <- summary(fit)$table
get_median <- function(group_name) {
key <- paste0("group=", group_name)
if (
is.matrix(km_table) &&
"median" %in% colnames(km_table) &&
key %in% rownames(km_table)
) {
value <- as.numeric(
km_table[key, "median"]
)
if (
length(value) == 1L &&
is.finite(value)
) {
return(value)
}
}
# 未达到中位生存时间时保留NA
return(NA_real_)
}
low_median <- get_median("Low")
high_median <- get_median("High")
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
low_median_OS_months = low_median,
high_median_OS_months = high_median,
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
# 保存KM曲线原始坐标
km_s <- summary(
fit,
censored = TRUE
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
stopifnot(
nrow(result) == 1L,
nrow(curve) > 0L
)
list(
result = result,
data = z,
fit = fit,
logrank = lr,
curve = curve,
survival_table = km_table,
binary_cox = cox_binary
)
}
# ============================================================
# 2. 重新计算两个队列KM曲线
# ============================================================
KM10C <- list(
TCGA = run_KM10C(
tcga10C,
"TCGA-ESCC"
),
GSE53625 = run_KM10C(
geo10C,
"GSE53625"
)
)
KM_table10C <- do.call(
rbind,
lapply(KM10C, `[[`, "result")
)
KM_curve10C <- do.call(
rbind,
lapply(KM10C, `[[`, "curve")
)
rownames(KM_table10C) <- NULL
rownames(KM_curve10C) <- NULL
print(KM_table10C)
# ============================================================
# 3. 临床队列信息
# ============================================================
cohort_summary10C <- data.frame(
cohort = c("TCGA-ESCC", "GSE53625"),
patients = c(
nrow(tcga10C),
nrow(geo10C)
),
events = c(
sum(tcga10C$OS),
sum(geo10C$OS)
),
median_observed_time_months = c(
median(tcga10C$OS_months),
median(geo10C$OS_months)
),
stage_I_II = c(
sum(tcga10C$Stage_bin == "I-II", na.rm = TRUE),
sum(geo10C$Stage_bin == "I-II", na.rm = TRUE)
),
stage_III_IV = c(
sum(tcga10C$Stage_bin == "III-IV", na.rm = TRUE),
sum(geo10C$Stage_bin == "III-IV", na.rm = TRUE)
),
stage_missing = c(
sum(is.na(tcga10C$Stage_bin)),
sum(is.na(geo10C$Stage_bin))
)
)
# ============================================================
# 4. 完整性检查
# ============================================================
checks10C <- c(
TCGA_93_patients =
nrow(tcga10C) == 93L,
TCGA_30_events =
sum(tcga10C$OS) == 30L,
TCGA_primary_only =
all(substr(tcga10C$sample, 14, 15) == "01"),
TCGA_unique_patients =
!anyDuplicated(tcga10C$patient),
GEO_179_patients =
nrow(geo10C) == 179L,
GEO_106_events =
sum(geo10C$OS) == 106L,
GEO_unique_patients =
!anyDuplicated(geo10C$patient),
GEO_tumor_only =
all(geo10C$tissue == "Tumor"),
four_primary_models =
nrow(cox_main_table10C) == 4L,
six_sensitivity_models =
nrow(cox_sensitivity_table10C) == 6L,
Cox_primary_HR_finite =
all(is.finite(cox_main_table10C$HR)),
Cox_sensitivity_HR_finite =
all(is.finite(cox_sensitivity_table10C$HR)),
KM_two_cohorts =
nrow(KM_table10C) == 2L,
KM_sample_totals =
all(
KM_table10C$high_n +
KM_table10C$low_n ==
KM_table10C$patients
),
KM_event_totals =
all(
KM_table10C$high_events +
KM_table10C$low_events ==
cohort_summary10C$events
),
KM_probability_valid =
all(
KM_curve10C$survival >= 0 &
KM_curve10C$survival <= 1
),
KM_logrank_finite =
all(is.finite(KM_table10C$Logrank_P))
)
print(checks10C)
stopifnot(all(checks10C))
# ============================================================
# 5. 保存Source Data
# ============================================================
tables10C <- list(
Cohort_summary =
cohort_summary10C,
TCGA_expression_scale_audit =
scale_audit10C$summary,
TCGA_expression_scale_per_sample =
scale_audit10C$per_sample,
TCGA_survival_patients =
tcga10C,
GSE53625_survival_patients =
geo10C,
Cox_primary =
cox_main_table10C,
Cox_sensitivity =
cox_sensitivity_table10C,
KM_statistics =
KM_table10C,
KM_curve_data =
KM_curve10C,
KM_TCGA_patients =
KM10C$TCGA$data,
KM_GSE53625_patients =
KM10C$GSE53625$data
)
for (nm in names(tables10C)) {
write.csv(
tables10C[[nm]],
file.path(
SD10C,
paste0(nm, ".csv")
),
row.names = FALSE,
na = "NA"
)
}
# ============================================================
# 6. 保存检查点
# ============================================================
checkpoint10C <- file.path(
CP,
paste0("SIRPG_Step10C_", STAMP, ".rds")
)
saveRDS(
list(
TCGA = tcga10C,
GSE53625 = geo10C,
cohort_summary =
cohort_summary10C,
TCGA_scale_audit =
scale_audit10C,
TCGA_primary_expression_scale =
primary_scale10C,
Cox_main =
cox_main10C,
Cox_main_table =
cox_main_table10C,
Cox_sensitivity =
cox_sensitivity10C,
Cox_sensitivity_table =
cox_sensitivity_table10C,
KM =
KM10C,
KM_table =
KM_table10C,
KM_curves =
KM_curve10C,
parameters = list(
endpoint = "Overall survival",
continuous_effect = "HR per 1 SD",
cutoff = "Median",
TCGA_time = "Days",
GSE53625_time = "Months",
GEO_primary_probe_definition =
"Mean of historical probes 23220, 45028, 97705",
GEO_probe_gene_identity_verified = FALSE
),
checks = checks10C,
source_data = SD10C,
session = sessionInfo()
),
checkpoint10C
)
# ============================================================
# 7. RESULT SUMMARY
# ============================================================
summary10C <- capture.output({
cat("========================================\n")
cat("STEP 10C | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] TCGA expression scale\n")
print(
scale_audit10C$summary,
row.names = FALSE,
digits = 5
)
cat(
"Primary expression scale:",
primary_scale10C, "\n"
)
cat("\n[2] Survival cohort summary\n")
print(
cohort_summary10C,
row.names = FALSE,
digits = 5
)
cat("\n[3] Primary Cox models: HR per SD\n")
print(
cox_main_table10C,
row.names = FALSE,
digits = 5
)
cat("\n[4] Cox sensitivity analyses\n")
print(
cox_sensitivity_table10C,
row.names = FALSE,
digits = 5
)
cat("\n[5] Median-split Kaplan-Meier\n")
print(
KM_table10C,
row.names = FALSE,
digits = 5
)
cat("\nTCGA KM survival table:\n")
print(KM10C$TCGA$survival_table)
cat("\nGSE53625 KM survival table:\n")
print(KM10C$GSE53625$survival_table)
cat("\n[6] Proportional hazards diagnostics\n")
for (nm in names(cox_main10C)) {
cat("\n", nm, "\n", sep = "")
if (!is.null(cox_main10C[[nm]]$PH)) {
print(
cox_main10C[[nm]]$PH$table
)
} else {
cat("PH diagnostic unavailable.\n")
}
}
cat("\n[7] Final checks\n")
cat(
"Passed:",
sum(checks10C), "/",
length(checks10C), "\n"
)
cat("\n[8] Saved files\n")
cat("Checkpoint:", checkpoint10C, "\n")
cat("Source Data:", SD10C, "\n")
cat(
"CSV files:",
length(list.files(
SD10C, pattern = "\\.csv$"
)),
"\n"
)
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary10C,
file.path(SD10C, "RESULT_SUMMARY.txt")
)
cat(
paste(summary10C, collapse = "\n"),
"\n"
)
gc(verbose = FALSE)
# ============================================================
