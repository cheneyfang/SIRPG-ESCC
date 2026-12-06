# Provenance: RStudio history: Step10F_018.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Exploratory DFI/PFI workflow; final Fix2 uses publisher supplement verified by MD5.
# SIRPG | Step 10F-Fix
# TCGA-CDR mirror download + official MD5 verification
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
library(readxl)
library(survival)
stopifnot(exists("run_step10F"))
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT10F <- file.path(
REV, "Source_Data",
paste0("Step10F_Fix_", STAMP)
)
CDR_DIR <- file.path(CP, "TCGA_CDR")
dir.create(OUT10F, recursive = TRUE, showWarnings = FALSE)
dir.create(CDR_DIR, recursive = TRUE, showWarnings = FALSE)
CDR_FILE <- file.path(
CDR_DIR,
"TCGA-CDR-SupplementalTableS1.xlsx"
)
# ============================================================
# 1. 官方文件校验信息
# ============================================================
OFFICIAL_MD5 <- "a4591b2dcee39591f59e5e25a6ce75fa"
OFFICIAL_SIZE <- 2945129
OFFICIAL_URL <- paste0(
"https://api.gdc.cancer.gov/data/",
"1b5f413e-a8d1-4d10-92eb-7c4ae739ed81"
)
MANIFEST_URL <- paste0(
"https://gdc.cancer.gov/system/files/public/file/",
"PanCan-Clinical_Open_GDC-Manifest_1.txt"
)
verify_CDR <- function(path) {
if (!file.exists(path)) return(FALSE)
isTRUE(file.info(path)$size == OFFICIAL_SIZE) &&
identical(
unname(tools::md5sum(path)),
OFFICIAL_MD5
)
}
# ============================================================
# 2. 备用下载地址
# ============================================================
URLS <- c(
GitHub = paste0(
"https://raw.githubusercontent.com/",
"kathrynleung/gdcdata/master/",
"TCGA-CDR-SupplementalTableS1.xlsx"
),
HuggingFace = paste0(
"https://huggingface.co/datasets/",
"gabrielaltay/tcga-pancanatlas-cdr/",
"resolve/main/source/",
"TCGA-CDR-SupplementalTableS1.xlsx"
),
GitHub_download = paste0(
"https://github.com/kathrynleung/gdcdata/",
"raw/refs/heads/master/",
"TCGA-CDR-SupplementalTableS1.xlsx"
)
)
source_used10F <- "Previously cached verified file"
download_log10F <- character()
# ============================================================
# 3. 自动下载并校验
# ============================================================
if (!verify_CDR(CDR_FILE)) {
old_timeout <- getOption("timeout")
options(timeout = 60)
for (nm in names(URLS)) {
cat("\nTrying:", nm, "\n")
tmp <- tempfile(
tmpdir = CDR_DIR,
fileext = ".xlsx"
)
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
tmp,
CDR_FILE,
overwrite = TRUE
))
source_used10F <- URLS[[nm]]
download_log10F <- c(
download_log10F,
paste(nm, "SUCCESS: official MD5 matched")
)
unlink(tmp)
break
}
actual_md5 <- if (file.exists(tmp)) {
unname(tools::md5sum(tmp))
} else {
"File unavailable"
}
download_log10F <- c(
download_log10F,
paste(
nm,
"FAILED;",
"status:", status,
"MD5:", actual_md5
)
)
unlink(tmp)
}
options(timeout = old_timeout)
}
writeLines(
download_log10F,
file.path(OUT10F, "Download_log.txt")
)
# ============================================================
# 4. 文件完整性及临床终点检查
# ============================================================
RESULT10F <- NULL
error10F <- NULL
if (verify_CDR(CDR_FILE)) {
cat("\nOfficial MD5 verification: PASS\n")
CDR_URL <- source_used10F
download_error <- NULL
RESULT10F <- tryCatch({
# 检查是否存在被撤回的患者记录
audit_cdr <- as.data.frame(
readxl::read_excel(
CDR_FILE,
sheet = "TCGA-CDR",
col_types = "text"
)
)
stopifnot(
all(c(
"bcr_patient_barcode",
"type",
"DFI", "DFI.time",
"PFI", "PFI.time",
"Redaction"
) %in% names(audit_cdr))
)
audit_match <- audit_cdr[
audit_cdr$bcr_patient_barcode %in%
P10F$patient,
,
drop = FALSE
]
redacted <- !is.na(audit_match$Redaction) &
grepl(
"redacted",
audit_match$Redaction,
ignore.case = TRUE
)
cat(
"Redacted ESCC patients:",
sum(redacted), "\n"
)
if (any(redacted)) {
stop(
"Redacted cases found; ",
"endpoint eligibility requires correction."
)
}
# 继承上一轮完整统计函数
# 不重新制定纳入标准或统计方法
result <- run_step10F()
result$official_source <- OFFICIAL_URL
result$official_manifest <- MANIFEST_URL
result$download_source <- source_used10F
result$official_md5_verified <- TRUE
result$redacted_patients <- sum(redacted)
result$checks <- c(
result$checks,
official_file_size =
file.info(CDR_FILE)$size == OFFICIAL_SIZE,
official_md5_matched =
verify_CDR(CDR_FILE),
no_redacted_patients =
!any(redacted)
)
stopifnot(all(result$checks))
result
}, error = function(e) {
error10F <<- conditionMessage(e)
NULL
})
} else {
error10F <- paste(
"All mirror downloads failed",
"or the official MD5 did not match."
)
}
# ============================================================
# 5. 保存统计结果
# ============================================================
checkpoint10F <- file.path(
CP,
paste0("SIRPG_Step10F_Fix_", STAMP, ".rds")
)
if (!is.null(RESULT10F)) {
saveRDS(
RESULT10F,
checkpoint10F
)
tables10F <- list(
TCGA_CDR_matched_patients =
RESULT10F$patients,
OS_consistency_audit =
RESULT10F$OS_audit,
Endpoint_coverage =
RESULT10F$coverage,
DFI_PFI_Cox =
RESULT10F$Cox,
DFI_PFI_KM =
RESULT10F$KM
)
for (nm in names(tables10F)) {
write.csv(
tables10F[[nm]],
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
# 6. RESULT SUMMARY
# ============================================================
summary10F <- capture.output({
cat("========================================\n")
cat("STEP 10F-FIX | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Official data verification\n")
cat(
"Verified:", verify_CDR(CDR_FILE), "\n"
)
cat("Download source:", source_used10F, "\n")
if (file.exists(CDR_FILE)) {
cat(
"File size:", file.info(CDR_FILE)$size, "\n"
)
cat(
"MD5:",
unname(tools::md5sum(CDR_FILE)),
"\n"
)
}
if (length(download_log10F)) {
cat(download_log10F, sep = "\n")
}
if (!is.null(RESULT10F)) {
cat("\n[2] Cohort matching\n")
cat(
"Matched ESCC patients:",
sum(RESULT10F$patients$CDR_matched),
"/ 94\n"
)
cat(
"Redacted patients:",
RESULT10F$redacted_patients, "\n"
)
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
cat("\n[5] DFI and PFI Cox analysis\n")
print(
RESULT10F$Cox,
row.names = FALSE,
digits = 6
)
cat("\n[6] Median-split KM analysis\n")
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
