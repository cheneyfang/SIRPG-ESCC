# Provenance: RStudio history: Step10D_013.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Bulk scoring and immune-signature recovery; use final Fix3 checkpoint. Earlier signature attempts are not final.
# SIRPG | Step 10D-Fix2
# Inspect actual immune signature workbook
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
library(readxl)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
REF <- file.path(
CP, "Immune_reference",
"Aging_204802_TableS7.xlsx"
)
stopifnot(file.exists(REF))
# 1. 读取全部工作表
sheets <- readxl::excel_sheets(REF)
WORKBOOK10DF2 <- setNames(
lapply(sheets, function(s) {
as.data.frame(
readxl::read_excel(
REF,
sheet = s,
col_names = FALSE,
col_types = "text",
.name_repair = "unique"
)
)
}),
sheets
)
# 2. 生成表格结构审计
sheet_audit10DF2 <- do.call(
rbind,
lapply(names(WORKBOOK10DF2), function(s) {
x <- WORKBOOK10DF2[[s]]
data.frame(
sheet = s,
rows = nrow(x),
columns = ncol(x),
nonempty_cells = sum(
!is.na(as.matrix(x)) &
trimws(as.matrix(x)) != ""
)
)
})
)
# 3. 检查关键细胞类型及基因所在位置
keyword <- paste(
"CD8|CD4|Treg|regulatory|activated",
"SIRPG|PDCD1|CD8A|CD8B|FOXP3",
"macrophage|neutrophil|metagene",
sep = "|"
)
keyword_hits10DF2 <- lapply(
WORKBOOK10DF2,
function(x) {
m <- as.matrix(x)
hit <- which(
matrix(
grepl(
keyword,
as.character(m),
ignore.case = TRUE
),
nrow = nrow(m),
ncol = ncol(m)
),
arr.ind = TRUE
)
data.frame(
row = hit[, 1],
column = hit[, 2],
content = substr(m[hit], 1, 300)
)
}
)
# 4. 保存原始表格内容
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
OUT10DF2 <- file.path(
REV, "Source_Data",
paste0("Step10D_Fix2_", STAMP)
)
dir.create(
OUT10DF2,
recursive = TRUE,
showWarnings = FALSE
)
for (i in seq_along(WORKBOOK10DF2)) {
write.csv(
WORKBOOK10DF2[[i]],
file.path(
OUT10DF2,
paste0("Raw_sheet_", i, ".csv")
),
row.names = FALSE,
na = ""
)
}
checkpoint10DF2 <- file.path(
CP,
paste0("SIRPG_Step10D_Fix2_", STAMP, ".rds")
)
saveRDS(
list(
source = REF,
workbook = WORKBOOK10DF2,
sheet_audit = sheet_audit10DF2,
keyword_hits = keyword_hits10DF2,
md5 = tools::md5sum(REF)
),
checkpoint10DF2
)
# ============================================================
# 5. RESULT SUMMARY
# ============================================================
summary10DF2 <- capture.output({
cat("========================================\n")
cat("STEP 10D-FIX2 | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Workbook structure\n")
cat("File size:", file.info(REF)$size, "bytes\n")
print(sheet_audit10DF2, row.names = FALSE)
for (s in names(WORKBOOK10DF2)) {
x <- WORKBOOK10DF2[[s]]
cat("\n[2] Sheet:", s, "\n")
cat("\nFirst 6 rows:\n")
for (i in seq_len(min(6L, nrow(x)))) {
cat("ROW", i, "\n")
for (j in seq_len(min(35L, ncol(x)))) {
v <- as.character(x[i, j])
if (!is.na(v) && nzchar(trimws(v))) {
cat(
"Column", j, ":",
substr(v, 1, 250), "\n"
)
}
}
}
cat("\n[3] Keyword matches\n")
print(
head(keyword_hits10DF2[[s]], 35),
row.names = FALSE
)
cat("\n[4] Nonempty entries per column\n")
print(
colSums(
!is.na(x) & x != ""
)
)
}
cat("\n[5] Saved files\n")
cat("Checkpoint:", checkpoint10DF2, "\n")
cat("Source Data:", OUT10DF2, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary10DF2,
file.path(OUT10DF2, "RESULT_SUMMARY.txt")
)
cat(
paste(summary10DF2, collapse = "\n"),
"\n"
)
# ============================================================
