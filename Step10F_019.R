# Provenance: RStudio history: Step10F_019.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Exploratory DFI/PFI workflow; final Fix2 uses publisher supplement verified by MD5.
# SIRPG | Step 10F-Fix2
# Original publication supplement + DFI/PFI
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
library(readxl)
library(survival)
stopifnot(
exists("run_step10F"),
exists("verify_CDR"),
exists("P10F")
)
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT10F <- file.path(
REV, "Source_Data",
paste0("Step10F_Fix2_", STAMP)
)
dir.create(
OUT10F, recursive = TRUE, showWarnings = FALSE
)
# 1. 原始论文补充材料
URLS <- c(
Cell = paste0(
"https://ars.els-cdn.com/content/image/",
"1-s2.0-S0092867418302290-mmc1.xlsx"
),
PMC = paste0(
"https://pmc.ncbi.nlm.nih.gov/articles/",
"instance/6066282/bin/",
"NIHMS978596-supplement-1.xlsx"
)
)
source_used10F <- "Local verified workbook"
download_log10F <- character()
if (!verify_CDR(CDR_FILE)) {
old_timeout <- getOption("timeout")
options(timeout = 45)
for (nm in names(URLS)) {
cat("Trying:", nm, "\n")
tmp <- tempfile(fileext = ".xlsx")
status <- tryCatch(
download.file(
URLS[[nm]],
destfile = tmp,
mode = "wb",
method = "libcurl",
quiet = TRUE
),
error = function(e) conditionMessage(e)
)
if (verify_CDR(tmp)) {
stopifnot(file.copy(
tmp, CDR_FILE, overwrite = TRUE
))
source_used10F <- URLS[[nm]]
download_log10F <- c(
download_log10F,
paste(nm, "SUCCESS: official MD5 matched")
)
unlink(tmp)
break
}
download_log10F <- c(
download_log10F,
paste(nm, "FAILED:", status)
)
unlink(tmp)
}
options(timeout = old_timeout)
}
# 2. 正式分析
RESULT10F <- NULL
error10F <- NULL
landmark_stats <- data.frame()
if (verify_CDR(CDR_FILE)) {
RESULT10F <- tryCatch({
CDR_URL <- source_used10F
audit_cdr <- as.data.frame(
readxl::read_excel(
CDR_FILE,
sheet = "TCGA-CDR",
col_types = "text"
)
)
stopifnot(
"Redaction" %in% names(audit_cdr)
)
matched_cdr <- audit_cdr[
audit_cdr$bcr_patient_barcode %in%
P10F$patient,
, drop = FALSE
]
cat("\nRedaction audit:\n")
print(table(
matched_cdr$Redaction,
useNA = "ifany"
))
redaction <- tolower(
trimws(matched_cdr$Redaction)
)
clear_status <- c(
"", "no", "not redacted",
"false", "0"
)
flagged <- !is.na(redaction) &
!redaction %in% clear_status
stopifnot(!any(flagged))
# 继承原有DFI和PFI分析函数
res <- run_step10F()
res$official_md5_verified <- TRUE
res$download_source <- source_used10F
res
}, error = function(e) {
error10F <<- conditionMessage(e)
NULL
})
} else {
error10F <- "Original publication downloads failed verification."
}
# 3. DFI 90-day landmark敏感性分析
# 仅纳入90天后仍生存且未发生DFI事件、
# 仍处于随访中的患者
# 从第90天重新计算随访时间
if (!is.null(RESULT10F)) {
d <- RESULT10F$endpoint_results$DFI$data
landmark <- d[
is.finite(d$OS.time) &
d$OS.time >= 90 &
d$time_days > 90,
, drop = FALSE
]
landmark$time_landmark <-
landmark$time_days - 90
landmark_stats <- data.frame(
endpoint = "DFI_90day_landmark",
patients = nrow(landmark),
events = sum(landmark$event),
HR = NA_real_,
CI_lower = NA_real_,
CI_upper = NA_real_,
PValue = NA_real_,
PH_P = NA_real_,
status = "Insufficient data"
)
landmark_fit <- NULL
if (
nrow(landmark) >= 20L &&
sum(landmark$event) >= 10L &&
length(unique(landmark$SIRPG)) > 1L
) {
# 保持DFI主分析的标准化尺度
landmark$SIRPG_z <- (
landmark$SIRPG - mean(d$SIRPG)
) / sd(d$SIRPG)
landmark_fit <- tryCatch(
coxph(
Surv(time_landmark, event) ~ SIRPG_z,
data = landmark,
ties = "efron",
x = TRUE
),
error = function(e) e
)
if (inherits(landmark_fit, "coxph")) {
s <- summary(landmark_fit)
landmark_stats$HR <-
s$conf.int[1, "exp(coef)"]
landmark_stats$CI_lower <-
s$conf.int[1, "lower .95"]
landmark_stats$CI_upper <-
s$conf.int[1, "upper .95"]
landmark_stats$PValue <-
s$coefficients[1, "Pr(>|z|)"]
ph <- tryCatch(
cox.zph(landmark_fit),
error = function(e) NULL
)
if (!is.null(ph)) {
landmark_stats$PH_P <- ph$table[1, "p"]
}
landmark_stats$status <- "Exploratory sensitivity"
} else {
landmark_stats$status <-
conditionMessage(landmark_fit)
landmark_fit <- NULL
}
}
RESULT10F$DFI_landmark <- list(
data = landmark,
statistics = landmark_stats,
model = landmark_fit
)
# 4. 保存全部结果
checkpoint10F <- file.path(
CP,
paste0("SIRPG_Step10F_Fix2_", STAMP, ".rds")
)
saveRDS(RESULT10F, checkpoint10F)
tables <- list(
Matched_patients = RESULT10F$patients,
OS_audit = RESULT10F$OS_audit,
Endpoint_coverage = RESULT10F$coverage,
Cox_results = RESULT10F$Cox,
KM_results = RESULT10F$KM,
DFI_90day_landmark = landmark_stats,
DFI_landmark_patients = landmark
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
file.path(OUT10F, paste0(ep, "_patients.csv")),
row.names = FALSE
)
}
}
# 5. RESULT SUMMARY
summary10F <- capture.output({
cat("========================================\n")
cat("STEP 10F-FIX2 | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Data verification\n")
cat("Verified:", verify_CDR(CDR_FILE), "\n")
cat("Source:", source_used10F, "\n")
cat(download_log10F, sep = "\n")
if (!is.null(RESULT10F)) {
cat("\n[2] Patient matching\n")
cat(
"Matched:",
sum(RESULT10F$patients$CDR_matched),
"/ 94\n"
)
print(RESULT10F$OS_audit)
cat("\n[3] Endpoint coverage\n")
print(RESULT10F$coverage, row.names = FALSE)
cat("\n[4] Cox results\n")
print(
RESULT10F$Cox,
row.names = FALSE,
digits = 6
)
cat("\n[5] Kaplan-Meier results\n")
print(
RESULT10F$KM,
row.names = FALSE,
digits = 6
)
cat("\n[6] DFI 90-day landmark\n")
print(
landmark_stats,
row.names = FALSE,
digits = 6
)
cat("\n[7] Final checks\n")
print(RESULT10F$checks)
cat("\nCheckpoint:", checkpoint10F, "\n")
} else {
cat("\nAnalysis completed: FALSE\n")
cat("Error:", error10F, "\n")
cat("Previous results preserved: TRUE\n")
}
cat("\nSource Data:", OUT10F, "\n")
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
