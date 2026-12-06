# Provenance: RStudio history: Step10F_017.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Exploratory DFI/PFI workflow; final Fix2 uses publisher supplement verified by MD5.
# SIRPG | Step 10F
# TCGA-CDR: DFI and PFI survival analysis
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
suppressPackageStartupMessages({
library(readxl)
library(survival)
})
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT10F <- file.path(
REV, "Source_Data", paste0("Step10F_", STAMP)
)
dir.create(OUT10F, recursive = TRUE, showWarnings = FALSE)
# ============================================================
# 1. 继承94例ESCC原发肿瘤队列
# ============================================================
D7 <- readRDS(file.path(
CP, "SIRPG_Step10D_Fix3_20261206_134746.rds"
))
B10 <- readRDS(file.path(
CP, "SIRPG_Step10B_20261206_131636.rds"
))
SURV7 <- readRDS(file.path(
CP, "SIRPG_Step10C_20261206_132230.rds"
))
stopifnot(
all(D7$checks),
all(B10$checks),
all(SURV7$checks)
)
P10F <- D7$TCGA_patients
P10F$patient <- substr(P10F$sample, 1, 12)
stopifnot(
nrow(P10F) == 94L,
!anyDuplicated(P10F$patient),
all(substr(P10F$sample, 14, 15) == "01"),
all(is.finite(P10F$SIRPG))
)
# ============================================================
# 2. 下载NCI官方TCGA-CDR
# ============================================================
CDR_DIR <- file.path(CP, "TCGA_CDR")
dir.create(
CDR_DIR,
recursive = TRUE,
showWarnings = FALSE
)
CDR_FILE <- file.path(
CDR_DIR,
"TCGA-CDR-SupplementalTableS1.xlsx"
)
CDR_URL <- paste0(
"https://api.gdc.cancer.gov/data/",
"1b5f413e-a8d1-4d10-92eb-7c4ae739ed81"
)
valid_xlsx <- function(path) {
if (!file.exists(path)) return(FALSE)
z <- tryCatch(
suppressWarnings(unzip(path, list = TRUE)),
error = function(e) NULL
)
!is.null(z) &&
"xl/workbook.xml" %in% z$Name
}
download_error <- NULL
if (!valid_xlsx(CDR_FILE)) {
cat("Downloading official TCGA-CDR...\n")
old_timeout <- getOption("timeout")
options(timeout = 120)
download_error <- tryCatch({
tmp <- paste0(CDR_FILE, ".tmp")
status <- download.file(
CDR_URL,
destfile = tmp,
mode = "wb",
method = "libcurl"
)
stopifnot(
status == 0,
valid_xlsx(tmp)
)
stopifnot(file.copy(
tmp, CDR_FILE, overwrite = TRUE
))
unlink(tmp)
NULL
}, error = function(e) {
conditionMessage(e)
}, finally = {
options(timeout = old_timeout)
})
}
# ============================================================
# 3. 自动读取临床终点及统计分析
# ============================================================
run_step10F <- function() {
if (!valid_xlsx(CDR_FILE)) {
stop(
"Official TCGA-CDR workbook unavailable: ",
download_error
)
}
sheets <- readxl::excel_sheets(CDR_FILE)
cat("\nAvailable worksheets:\n")
print(sheets)
# 自动识别包含患者编号及完整终点的工作表
required_cols <- c(
"bcr_patient_barcode",
"type",
"OS", "OS.time",
"DFI", "DFI.time",
"PFI", "PFI.time"
)
sheet_ok <- vapply(
sheets,
function(s) {
h <- readxl::read_excel(
CDR_FILE,
sheet = s,
n_max = 0
)
all(required_cols %in% names(h))
},
logical(1)
)
stopifnot(sum(sheet_ok) == 1L)
cdr_sheet <- sheets[sheet_ok]
CDR <- as.data.frame(
readxl::read_excel(
CDR_FILE,
sheet = cdr_sheet,
col_types = "text"
)
)
CDR$patient <- toupper(
trimws(CDR$bcr_patient_barcode)
)
CDR_ESCA <- CDR[
!is.na(CDR$type) & CDR$type == "ESCA",
, drop = FALSE
]
stopifnot(
nrow(CDR_ESCA) > 0L,
!anyDuplicated(CDR_ESCA$patient)
)
# ----------------------------------------------------------
# 4. 匹配已经确认的94例ESCC患者
# ----------------------------------------------------------
j <- match(
P10F$patient,
CDR_ESCA$patient
)
MATCHED <- !is.na(j)
num <- function(x) {
suppressWarnings(
as.numeric(as.character(x))
)
}
dat <- data.frame(
patient = P10F$patient,
sample = P10F$sample,
SIRPG = P10F$SIRPG,
CDR_matched = MATCHED
)
for (nm in required_cols[-c(1, 2)]) {
dat[[nm]] <- num(
CDR_ESCA[[nm]][j]
)
}
# 审计组织学信息
# 不将其他ESCA患者加入已有ESCC队列
if ("histological_type" %in% names(CDR_ESCA)) {
dat$histology <- CDR_ESCA$histological_type[j]
} else {
dat$histology <- NA_character_
}
histology_conflict <- grepl(
"adenocarcinoma",
dat$histology,
ignore.case = TRUE
)
stopifnot(!any(histology_conflict, na.rm = TRUE))
# ----------------------------------------------------------
# 5. 继承原有临床分期定义
# ----------------------------------------------------------
old_clinical <- B10$TCGA_survival
k <- match(
dat$sample,
old_clinical$sample
)
stopifnot(!anyNA(k))
dat$Stage <- as.character(
old_clinical$Stage[k]
)
stage_major <- sub(
"^Stage (IV|III|II|I)[ABC]?$",
"\\1",
trimws(dat$Stage),
ignore.case = TRUE
)
stage_major <- toupper(stage_major)
dat$Stage_bin <- factor(
ifelse(
stage_major %in% c("I", "II"),
"I-II",
ifelse(
stage_major %in% c("III", "IV"),
"III-IV",
NA_character_
)
),
levels = c("I-II", "III-IV")
)
# ----------------------------------------------------------
# 6. CDR与历史OS一致性审计
# 不覆盖已经完成的OS结果
# ----------------------------------------------------------
old_OS <- SURV7$TCGA
os_match <- match(
dat$patient,
old_OS$patient
)
dat$historical_OS <- old_OS$OS[os_match]
dat$historical_OS_days <-
old_OS$OS_days[os_match]
os_ok <- with(
dat,
OS %in% c(0, 1) &
historical_OS %in% c(0, 1) &
is.finite(OS.time) &
is.finite(historical_OS_days)
)
OS_audit <- data.frame(
compared_patients = sum(os_ok),
event_agreement = sum(
dat$OS[os_ok] ==
dat$historical_OS[os_ok]
),
identical_time = sum(
abs(
dat$OS.time[os_ok] -
dat$historical_OS_days[os_ok]
) < 1e-8
),
median_absolute_day_difference = if (
any(os_ok)
) {
median(abs(
dat$OS.time[os_ok] -
dat$historical_OS_days[os_ok]
))
} else {
NA_real_
}
)
# ----------------------------------------------------------
# 7. Cox模型
# HR per 1 SD
# ----------------------------------------------------------
run_cox <- function(d, ep, adjusted = FALSE) {
label <- if (adjusted) {
"Stage adjusted"
} else {
"Unadjusted"
}
if (adjusted) {
d <- d[!is.na(d$Stage_bin), , drop = FALSE]
d$Stage_bin <- droplevels(d$Stage_bin)
}
result <- data.frame(
endpoint = ep,
model = label,
patients = nrow(d),
events = sum(d$event),
HR = NA_real_,
CI_lower = NA_real_,
CI_upper = NA_real_,
PValue = NA_real_,
PH_P = NA_real_,
PH_global = NA_real_,
status = "Insufficient data"
)
min_events <- if (adjusted) 20L else 10L
if (
nrow(d) < 20L ||
sum(d$event) < min_events ||
length(unique(d$SIRPG_z)) < 2L
) {
return(list(
statistics = result,
model = NULL
))
}
if (adjusted && nlevels(d$Stage_bin) != 2L) {
return(list(
statistics = result,
model = NULL
))
}
f <- if (adjusted) {
Surv(time_days, event) ~ SIRPG_z + Stage_bin
} else {
Surv(time_days, event) ~ SIRPG_z
}
model_warnings <- character()
fit <- tryCatch(
withCallingHandlers(
coxph(
f,
data = d,
ties = "efron",
x = TRUE,
y = TRUE,
model = TRUE
),
warning = function(w) {
model_warnings <<- c(
model_warnings,
conditionMessage(w)
)
invokeRestart("muffleWarning")
}
),
error = function(e) e
)
if (inherits(fit, "error")) {
result$status <- conditionMessage(fit)
return(list(
statistics = result,
model = NULL
))
}
s <- summary(fit)
result$HR <-
s$conf.int["SIRPG_z", "exp(coef)"]
result$CI_lower <-
s$conf.int["SIRPG_z", "lower .95"]
result$CI_upper <-
s$conf.int["SIRPG_z", "upper .95"]
result$PValue <-
s$coefficients["SIRPG_z", "Pr(>|z|)"]
ph <- tryCatch(
cox.zph(fit),
error = function(e) NULL
)
if (!is.null(ph)) {
result$PH_P <- ph$table["SIRPG_z", "p"]
result$PH_global <- ph$table["GLOBAL", "p"]
}
result$status <- if (length(model_warnings)) {
paste(
model_warnings,
collapse = "; "
)
} else if (
all(is.finite(c(
result$HR,
result$CI_lower,
result$CI_upper,
result$PValue
)))
) {
"OK"
} else {
"Non-finite estimate"
}
list(
statistics = result,
model = fit,
PH = ph
)
}
# ----------------------------------------------------------
# 8. 各终点独立建立有效患者队列
# ----------------------------------------------------------
run_endpoint <- function(ep) {
d <- dat
d$time_days <- d[[paste0(ep, ".time")]]
d$event <- d[[ep]]
d$valid <- with(
d,
CDR_matched &
is.finite(time_days) &
time_days >= 0 &
event %in% c(0, 1) &
is.finite(SIRPG)
)
coverage <- data.frame(
endpoint = ep,
initial_patients = nrow(d),
CDR_matched = sum(d$CDR_matched),
valid_patients = sum(d$valid),
excluded = sum(!d$valid),
events = sum(d$event[d$valid] == 1),
censored = sum(d$event[d$valid] == 0),
zero_day_records = sum(
d$valid & d$time_days == 0,
na.rm = TRUE
)
)
z <- d[d$valid, , drop = FALSE]
km_stat <- data.frame(
endpoint = ep,
patients = nrow(z),
events = sum(z$event),
cutoff = NA_real_,
low_n = NA_integer_,
high_n = NA_integer_,
low_events = NA_integer_,
high_events = NA_integer_,
Logrank_P = NA_real_
)
if (
nrow(z) < 2L ||
length(unique(z$SIRPG)) < 2L
) {
return(list(
coverage = coverage,
all_patients = d,
data = z,
Cox = list(),
KM_statistics = km_stat,
KM = NULL
))
}
z$SIRPG_z <- as.numeric(scale(z$SIRPG))
# CDR原始时间单位为天
z$time_months <- z$time_days / 30.4375
# Cox主要分析
cox_results <- list(
Unadjusted = run_cox(
z, ep, adjusted = FALSE
),
Stage_adjusted = run_cox(
z, ep, adjusted = TRUE
)
)
# 固定终点有效队列的中位数
# 不进行最佳截断值搜索
cutoff <- median(z$SIRPG)
z$group <- factor(
ifelse(
z$SIRPG > cutoff,
"High",
"Low"
),
levels = c("Low", "High")
)
km_stat$cutoff <- cutoff
km_stat$low_n <- sum(z$group == "Low")
km_stat$high_n <- sum(z$group == "High")
km_stat$low_events <- sum(
z$group == "Low" & z$event == 1
)
km_stat$high_events <- sum(
z$group == "High" & z$event == 1
)
KM <- NULL
if (
all(table(z$group) > 0) &&
nrow(z) >= 20L &&
sum(z$event) >= 10L
) {
KM <- survfit(
Surv(time_months, event) ~ group,
data = z
)
lr <- tryCatch(
survdiff(
Surv(time_months, event) ~ group,
data = z
),
error = function(e) NULL
)
if (!is.null(lr)) {
km_stat$Logrank_P <- pchisq(
lr$chisq,
df = length(lr$n) - 1L,
lower.tail = FALSE
)
}
}
list(
coverage = coverage,
all_patients = d,
data = z,
Cox = cox_results,
KM_statistics = km_stat,
KM = KM
)
}
# ----------------------------------------------------------
# 9. 运行DFI和PFI
# ----------------------------------------------------------
RESULTS <- setNames(
lapply(c("DFI", "PFI"), run_endpoint),
c("DFI", "PFI")
)
COVERAGE <- do.call(
rbind,
lapply(RESULTS, `[[`, "coverage")
)
COX <- do.call(
rbind,
lapply(RESULTS, function(a) {
do.call(
rbind,
lapply(a$Cox, `[[`, "statistics")
)
})
)
KM <- do.call(
rbind,
lapply(RESULTS, `[[`, "KM_statistics")
)
rownames(COVERAGE) <- NULL
rownames(KM) <- NULL
if (!is.null(COX)) {
rownames(COX) <- NULL
# 单因素及分期校正分别作为检验族
COX$FDR <- NA_real_
for (m in unique(COX$model)) {
i <- which(COX$model == m)
COX$FDR[i] <- p.adjust(
COX$PValue[i],
method = "BH",
n = 2L
)
}
} else {
COX <- data.frame()
}
KM$FDR <- p.adjust(
KM$Logrank_P,
method = "BH",
n = 2L
)
# ----------------------------------------------------------
# 10. 完整性检查
# ----------------------------------------------------------
checks <- c(
original_94_patients =
nrow(dat) == 94L,
unique_patients =
!anyDuplicated(dat$patient),
only_original_ESCC =
identical(dat$patient, P10F$patient),
no_adenocarcinoma_conflict =
!any(histology_conflict, na.rm = TRUE),
expression_preserved =
identical(dat$SIRPG, P10F$SIRPG),
two_endpoints =
identical(names(RESULTS), c("DFI", "PFI")),
valid_event_totals =
all(
COVERAGE$events +
COVERAGE$censored ==
COVERAGE$valid_patients
),
original_OS_preserved =
all(SURV7$checks)
)
stopifnot(all(checks))
list(
source = CDR_URL,
workbook = CDR_FILE,
workbook_md5 = tools::md5sum(CDR_FILE),
worksheet = cdr_sheet,
CDR_ESCA_n = nrow(CDR_ESCA),
patients = dat,
OS_audit = OS_audit,
coverage = COVERAGE,
endpoint_results = RESULTS,
Cox = COX,
KM = KM,
checks = checks
)
}
# ============================================================
# 11. 执行并保存
# ============================================================
error10F <- NULL
RESULT10F <- tryCatch(
run_step10F(),
error = function(e) {
error10F <<- conditionMessage(e)
NULL
}
)
checkpoint10F <- file.path(
CP, paste0("SIRPG_Step10F_", STAMP, ".rds")
)
if (!is.null(RESULT10F)) {
saveRDS(RESULT10F, checkpoint10F)
tables <- list(
TCGA_CDR_matched_patients = RESULT10F$patients,
OS_consistency_audit = RESULT10F$OS_audit,
Endpoint_coverage = RESULT10F$coverage,
DFI_PFI_Cox = RESULT10F$Cox,
DFI_PFI_KM = RESULT10F$KM
)
for (nm in names(tables)) {
write.csv(
tables[[nm]],
file.path(OUT10F, paste0(nm, ".csv")),
row.names = FALSE
)
}
for (ep in c("DFI", "PFI")) {
write.csv(
RESULT10F$endpoint_results[[ep]]$data,
file.path(
OUT10F,
paste0(ep, "_valid_patients.csv")
),
row.names = FALSE
)
}
}
# ============================================================
# 12. RESULT SUMMARY
# ============================================================
summary10F <- capture.output({
cat("========================================\n")
cat("STEP 10F | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Data source\n")
cat("Workbook valid:", valid_xlsx(CDR_FILE), "\n")
cat("Source:", CDR_URL, "\n")
if (!is.null(RESULT10F)) {
cat(
"Worksheet:",
RESULT10F$worksheet, "\n"
)
cat(
"CDR ESCA patients:",
RESULT10F$CDR_ESCA_n, "\n"
)
cat(
"Matched original ESCC:",
sum(RESULT10F$patients$CDR_matched),
"/ 94\n"
)
cat("\n[2] Histology audit\n")
print(table(
RESULT10F$patients$histology,
useNA = "ifany"
))
cat("\n[3] OS consistency audit\n")
print(
RESULT10F$OS_audit,
row.names = FALSE
)
cat("\n[4] Endpoint coverage\n")
print(
RESULT10F$coverage,
row.names = FALSE
)
cat("\n[5] Cox results: HR per SD\n")
print(
RESULT10F$Cox,
row.names = FALSE,
digits = 6
)
cat("\n[6] Median-split KM results\n")
print(
RESULT10F$KM,
row.names = FALSE,
digits = 6
)
cat("\n[7] Final checks\n")
cat(
"Passed:",
sum(RESULT10F$checks), "/",
length(RESULT10F$checks), "\n"
)
cat("\n[8] Saved files\n")
cat("Checkpoint:", checkpoint10F, "\n")
cat("Source Data:", OUT10F, "\n")
} else {
cat("\nAnalysis completed: FALSE\n")
cat("Error:", error10F, "\n")
cat(
"\nRequired workbook path:\n",
CDR_FILE, "\n"
)
cat("Previous results preserved: TRUE\n")
}
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary10F,
file.path(OUT10F, "RESULT_SUMMARY.txt")
)
cat(paste(summary10F, collapse = "\n"), "\n")
gc(verbose = FALSE)
# ============================================================
