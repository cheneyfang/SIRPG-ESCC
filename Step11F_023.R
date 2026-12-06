# Provenance: RStudio history: Step11F_023.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Archive audit before manual assembly; historical figure panel labels, not the final assembled panel numbering.
# SIRPG | Step 11F
# Final figure archive - Native CellChat version
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
DRAFT <- file.path(REV, "Draft_Figures")
FINAL <- file.path(REV, "Final_Figures")
ORIGINAL <- file.path(ROOT, "分析结果", "Figure", "Main")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
AUDIT <- file.path(REV, "Archive_Audit", STAMP)
dir.create(AUDIT, recursive = TRUE, showWarnings = FALSE)
folders <- c(paste0("Figure", 1:7), "Supplementary")
for (nm in folders) {
dir.create(
file.path(FINAL, nm),
recursive = TRUE,
showWarnings = FALSE
)
}
# ============================================================
# 1. 锁定最终原生CellChat Figure 5F
# ============================================================
if (!exists("checkpoint5F") ||
!file.exists(checkpoint5F)) {
candidates <- list.files(
CP,
pattern = "^SIRPG_Figure5F_native_final_fix_.*\\.rds$",
full.names = TRUE
)
stopifnot(length(candidates) == 1L)
checkpoint5F <- candidates[1]
}
NATIVE5F <- readRDS(checkpoint5F)
stopifnot(
NATIVE5F$function_used == "CellChat::netVisual_circle",
nrow(NATIVE5F$network) == 12L,
sum(NATIVE5F$network > 0) == 22L,
sum(diag(NATIVE5F$network) > 0) == 2L,
all(file.exists(file.path(
NATIVE5F$directory,
c("Fig5F.pdf", "Fig5F.tif")
)))
)
cat("Native Figure 5F confirmed:\n")
cat(NATIVE5F$directory, "\n")
# ============================================================
# 2. 建立最终Panel来源清单
# ============================================================
PLAN <- data.frame(
figure = character(),
panel = character(),
directory = character(),
source = character(),
output = character()
)
D <- function(fig, stamp) {
file.path(DRAFT, paste0("Figure", fig), stamp)
}
add <- function(fig, panel, directory,
source = paste0("Fig", fig, panel),
output = paste0("Fig", fig, panel)) {
PLAN <<- rbind(
PLAN,
data.frame(
figure = paste0("Figure", fig),
panel = panel,
directory = directory,
source = source,
output = output
)
)
}
# Figure 1
add(1, "A", file.path(ORIGINAL, "1"), "Figure1A_UMAP")
add(1, "B", file.path(ORIGINAL, "1"), "Figure1B_DotPlot")
add(1, "C", file.path(ORIGINAL, "1"), "Figure1C_TNK_UMAP")
add(1, "D", D(1, "20261206_120353"))
# Figure 2
add(2, "A", D(2, "20261206_142738"))
add(2, "B", D(2, "20261206_143107"))
add(2, "C", D(2, "20261206_142255"))
add(2, "D", D(2, "20261206_142738"))
add(2, "E", D(2, "20261206_123837"))
add(2, "F", D(2, "20261206_123837"))
# Figure 3
add(3, "A", D(3, "20261206_143107"))
for (p in c("B", "C", "D")) {
add(3, p, D(3, "20261206_115942"))
}
add(3, "E", D(3, "20261206_142255"))
# Figure 4 已定稿，不修改
# Figure 5
for (p in LETTERS[1:4]) {
add(5, p, D(5, "20261206_011310"))
}
add(5, "E", D(5, "20261206_142738"))
# 关键修改：只使用原生CellChat版本
add(5, "F", NATIVE5F$directory)
# Figure 6
add(
6, "A",
file.path(DRAFT, "Figure6", "Original_Fig6A"),
"Fig6A_UMAP", "Fig6A_UMAP"
)
add(
6, "A",
file.path(DRAFT, "Figure6", "Original_Fig6A"),
"Fig6A_Marker_dotplot", "Fig6A_Marker_dotplot"
)
for (p in LETTERS[2:6]) {
add(6, p, D(6, "20261206_011310"))
}
# Figure 7
for (p in LETTERS[1:5]) {
add(7, p, D(7, "20261206_135214"))
}
add(7, "F", D(7, "20261206_142738"))
# ============================================================
# 3. 文件匹配与安全复制
# ============================================================
normalise <- function(x) {
sub("^figure", "fig", tolower(x))
}
find_file <- function(directory, stem, format) {
ff <- list.files(directory, full.names = TRUE)
pattern <- if (format == "pdf") {
"\\.pdf$"
} else {
"\\.tiff?$"
}
ff <- ff[grepl(pattern, ff, ignore.case = TRUE)]
ff[
normalise(tools::file_path_sans_ext(basename(ff))) ==
normalise(stem)
]
}
same_file <- function(a, b) {
file.exists(a) &&
file.exists(b) &&
identical(
unname(tools::md5sum(a)),
unname(tools::md5sum(b))
)
}
copy_safe <- function(src, dst) {
if (length(src) != 1L) {
return("MISSING_OR_AMBIGUOUS")
}
if (!file.exists(src) || file.info(src)$size <= 0) {
return("INVALID_SOURCE")
}
if (file.exists(dst)) {
if (same_file(src, dst)) {
return("IDENTICAL")
}
return("CONFLICT_NOT_OVERWRITTEN")
}
if (!file.copy(src, dst, overwrite = FALSE)) {
return("COPY_FAILED")
}
if (same_file(src, dst)) {
"COPIED"
} else {
"CHECKSUM_FAILED"
}
}
# ============================================================
# 4. 若已经归档旧5F，先备份旧版本
# 其他正式Panel一律不覆盖
# ============================================================
BACKUP5F <- file.path(AUDIT, "Previous_Figure5F")
dir.create(
BACKUP5F,
recursive = TRUE,
showWarnings = FALSE
)
for (ext in c("pdf", "tif")) {
src <- file.path(
NATIVE5F$directory,
paste0("Fig5F.", ext)
)
dst <- file.path(
FINAL, "Figure5",
paste0("Fig5F.", ext)
)
if (file.exists(dst) && !same_file(src, dst)) {
backup <- file.path(BACKUP5F, basename(dst))
stopifnot(file.copy(dst, backup, overwrite = FALSE))
stopifnot(same_file(dst, backup))
# 旧文件备份验证后才移出正式目录
stopifnot(unlink(dst) == 0)
}
}
# ============================================================
# 5. 原图PDF转换为600 dpi TIFF
# 不安装任何新R包
# ============================================================
convert_tiff <- function(pdf, tif) {
if (file.exists(tif)) return("EXISTING_TIFF")
if (!file.exists(pdf)) return("PDF_MISSING")
if (!requireNamespace("pdftools", quietly = TRUE) ||
!requireNamespace("png", quietly = TRUE)) {
return("CONVERSION_PACKAGE_UNAVAILABLE")
}
tryCatch({
stopifnot(pdftools::pdf_info(pdf)$pages == 1L)
tmp <- tempfile(fileext = ".png")
on.exit(unlink(tmp), add = TRUE)
pdftools::pdf_convert(
pdf,
format = "png",
pages = 1,
filenames = tmp,
dpi = 600,
verbose = FALSE
)
im <- png::readPNG(tmp)
grDevices::tiff(
tif,
width = dim(im)[2],
height = dim(im)[1],
units = "px",
res = 600,
compression = "lzw",
bg = "white"
)
tryCatch({
grid::grid.newpage()
grid::grid.raster(
im,
width = grid::unit(1, "npc"),
height = grid::unit(1, "npc"),
interpolate = FALSE
)
}, finally = dev.off())
"CONVERTED_600_DPI"
}, error = function(e) {
paste("CONVERSION_FAILED:", conditionMessage(e))
})
}
# ============================================================
# 6. 执行归档
# ============================================================
archive_one <- function(fig, panel, directory, source, output) {
dest <- file.path(FINAL, fig)
pdf_src <- find_file(directory, source, "pdf")
tif_src <- find_file(directory, source, "tif")
pdf_dst <- file.path(dest, paste0(output, ".pdf"))
tif_dst <- file.path(dest, paste0(output, ".tif"))
pdf_status <- copy_safe(pdf_src, pdf_dst)
tif_status <- if (length(tif_src) == 1L) {
copy_safe(tif_src, tif_dst)
} else if (
length(tif_src) == 0L &&
pdf_status %in% c("COPIED", "IDENTICAL")
) {
convert_tiff(pdf_dst, tif_dst)
} else {
"MISSING_OR_AMBIGUOUS"
}
data.frame(
figure = fig,
panel = panel,
name = output,
source_directory = directory,
PDF_status = pdf_status,
TIFF_status = tif_status,
PDF_ready = file.exists(pdf_dst) &&
file.info(pdf_dst)$size > 0,
TIFF_ready = file.exists(tif_dst) &&
file.info(tif_dst)$size > 0
)
}
MAIN <- do.call(
rbind,
lapply(seq_len(nrow(PLAN)), function(i) {
z <- PLAN[i, ]
archive_one(
z$figure, z$panel,
z$directory, z$source, z$output
)
})
)
# ============================================================
# 7. 独立子Panel归档
# ============================================================
archive_components <- function(fig, panel, directory) {
ff <- list.files(
directory,
pattern = "\\.pdf$",
ignore.case = TRUE
)
stems <- tools::file_path_sans_ext(ff)
keep <- startsWith(
normalise(stems),
tolower(paste0("Fig", fig, panel, "_"))
)
stems <- stems[keep]
if (!length(stems)) return(NULL)
do.call(rbind, lapply(stems, function(nm) {
archive_one(
paste0("Figure", fig),
panel,
directory,
nm,
sub("^Figure", "Fig", nm)
)
}))
}
COMPONENTS <- rbind(
archive_components(5, "C", D(5, "20261206_011310")),
archive_components(7, "C", D(7, "20261206_135214"))
)
# ============================================================
# 8. 补充图归档
# OS保留，DFI/PFI不进入正式图件
# ============================================================
S7 <- file.path(DRAFT, "Supplementary", "20261206_135214")
S2 <- file.path(DRAFT, "Supplementary", "20261206_123837")
SUPP_PLAN <- data.frame(
directory = c(
rep(S7, 5),
rep(D(1, "20261206_120353"), 2)
),
stem = c(
"Survival_TCGA",
"Survival_GSE53625",
"Survival_KM_combined",
"SIRPG_corrected_stage",
"Partial_correlation_sensitivity",
"Fig1E",
"Fig1F"
)
)
s2_stems <- tools::file_path_sans_ext(
list.files(S2, pattern = "\\.pdf$", ignore.case = TRUE)
)
s2_stems <- s2_stems[
grepl("TCR|Hallmark", s2_stems, ignore.case = TRUE)
]
if (length(s2_stems)) {
SUPP_PLAN <- rbind(
SUPP_PLAN,
data.frame(
directory = S2,
stem = s2_stems
)
)
}
stopifnot(
!any(grepl("DFI|PFI", SUPP_PLAN$stem, ignore.case = TRUE))
)
SUPP <- do.call(rbind, lapply(
seq_len(nrow(SUPP_PLAN)),
function(i) {
z <- SUPP_PLAN[i, ]
archive_one(
"Supplementary",
z$stem,
z$directory,
z$stem,
z$stem
)
}
))
# ============================================================
# 9. 核查38个主图Panel
# ============================================================
EXPECTED <- c(4, 6, 5, 5, 6, 6, 6)
PANEL_CHECK <- do.call(rbind, lapply(1:7, function(fig) {
ff <- list.files(file.path(FINAL, paste0("Figure", fig)))
stems <- normalise(
tools::file_path_sans_ext(ff)
)
do.call(rbind, lapply(
LETTERS[seq_len(EXPECTED[fig])],
function(p) {
prefix <- tolower(paste0("Fig", fig, p))
keep <- stems == prefix |
startsWith(stems, paste0(prefix, "_"))
npdf <- sum(
keep & grepl("\\.pdf$", ff, ignore.case = TRUE)
)
ntif <- sum(
keep & grepl("\\.tiff?$", ff, ignore.case = TRUE)
)
required <- if (fig == 6 && p == "A") 2L else 1L
data.frame(
Figure = paste0("Figure", fig),
Panel = p,
PDF = npdf,
TIFF = ntif,
PDF_ready = npdf >= required,
TIFF_ready = ntif >= required
)
}
))
}))
stopifnot(nrow(PANEL_CHECK) == 38L)
native_verified <- all(vapply(
c("pdf", "tif"),
function(ext) {
same_file(
file.path(NATIVE5F$directory, paste0("Fig5F.", ext)),
file.path(FINAL, "Figure5", paste0("Fig5F.", ext))
)
},
logical(1)
))
# ============================================================
# 10. Source Data及文件清单
# ============================================================
ALL_ARCHIVE <- rbind(MAIN, COMPONENTS, SUPP)
PROBLEMS <- ALL_ARCHIVE[
!ALL_ARCHIVE$PDF_ready |
!ALL_ARCHIVE$TIFF_ready |
grepl("CONFLICT|FAILED|INVALID|MISSING|UNAVAILABLE",
ALL_ARCHIVE$PDF_status) |
grepl("CONFLICT|FAILED|INVALID|MISSING|UNAVAILABLE",
ALL_ARCHIVE$TIFF_status),
, drop = FALSE
]
all_files <- list.files(
FINAL,
pattern = "\\.(pdf|tiff?)$",
recursive = TRUE,
full.names = TRUE,
ignore.case = TRUE
)
MANIFEST <- data.frame(
file = all_files,
bytes = file.info(all_files)$size,
md5 = unname(tools::md5sum(all_files))
)
source_dirs <- list.dirs(
file.path(REV, "Source_Data"),
recursive = FALSE
)
SOURCE_INDEX <- data.frame(
directory = basename(source_dirs),
path = source_dirs
)
# 保存仍待核对的补图文件清单
# 不自动将历史版本纳入正式补图
SUPP_INVENTORY <- list.files(
file.path(DRAFT, "Supplementary"),
pattern = "\\.pdf$",
recursive = TRUE,
full.names = TRUE
)
TABLES <- list(
Final_panel_plan = PLAN,
Archive_results = ALL_ARCHIVE,
Panel_check = PANEL_CHECK,
Archive_problems = PROBLEMS,
Final_manifest = MANIFEST,
Source_Data_index = SOURCE_INDEX,
Supplementary_inventory = data.frame(
file = SUPP_INVENTORY
)
)
for (nm in names(TABLES)) {
write.csv(
TABLES[[nm]],
file.path(AUDIT, paste0(nm, ".csv")),
row.names = FALSE
)
}
write.csv(
NATIVE5F$network,
file.path(AUDIT, "Final_Fig5F_CellChat_matrix.csv")
)
checkpoint11F <- file.path(
CP, paste0("SIRPG_Step11F_", STAMP, ".rds")
)
saveRDS(
list(
plan = PLAN,
archive = ALL_ARCHIVE,
panel_check = PANEL_CHECK,
problems = PROBLEMS,
manifest = MANIFEST,
native_5F_verified = native_verified,
native_5F_checkpoint = checkpoint5F,
source_index = SOURCE_INDEX,
final_directory = FINAL,
audit_directory = AUDIT,
survival_figures = "OS only"
),
checkpoint11F
)
# ============================================================
# 11. RESULT SUMMARY
# ============================================================
RESULT <- capture.output({
cat("========================================\n")
cat("STEP 11F | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Final panel completeness\n")
print(PANEL_CHECK, row.names = FALSE)
cat(
"\nPDF ready:",
sum(PANEL_CHECK$PDF_ready), "/ 38\n"
)
cat(
"TIFF ready:",
sum(PANEL_CHECK$TIFF_ready), "/ 38\n"
)
cat("\n[2] Native CellChat Figure 5F\n")
cat("Verified:", native_verified, "\n")
cat("Nodes:", nrow(NATIVE5F$network), "\n")
cat("Interactions:", sum(NATIVE5F$network > 0), "\n")
cat("\n[3] Supplementary figures\n")
print(
SUPP[, c("name", "PDF_ready", "TIFF_ready")],
row.names = FALSE
)
cat("\n[4] Archive problems\n")
if (nrow(PROBLEMS)) {
print(
PROBLEMS[, c(
"figure", "name",
"PDF_status", "TIFF_status"
)],
row.names = FALSE
)
} else {
cat("None\n")
}
cat("\n[5] Final status\n")
cat("Figure 4 modified: FALSE\n")
cat("New statistical analyses: FALSE\n")
cat("Survival figures: OS only\n")
cat("DFI/PFI source data retained: TRUE\n")
cat(
"Main archive complete:",
all(PANEL_CHECK$PDF_ready) &&
all(PANEL_CHECK$TIFF_ready) &&
native_verified &&
nrow(PROBLEMS) == 0L,
"\n"
)
cat("\nFinal directory:", FINAL, "\n")
cat("Archive audit:", AUDIT, "\n")
cat("Checkpoint:", checkpoint11F, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
RESULT,
file.path(AUDIT, "RESULT_SUMMARY.txt")
)
cat(paste(RESULT, collapse = "\n"), "\n")
shell.exec(normalizePath(FINAL))
# ============================================================
