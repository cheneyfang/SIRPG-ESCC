# Provenance: RStudio history: Step10D_012.R
# Status: Recovered RStudio history / not rerun after path cleanup
# Note: Bulk scoring and immune-signature recovery; use final Fix3 checkpoint. Earlier signature attempts are not final.
# SIRPG | Step 10D-Fix
# Recover immune signatures and complete Figure 7
# ============================================================
options(stringsAsFactors = FALSE, width = 200)
ROOT <- normalizePath(Sys.getenv("SIRPG_ROOT", unset = "."), winslash = "/", mustWork = TRUE)
REV <- file.path(ROOT, "分析结果", "Biology_revision")
CP <- file.path(REV, "checkpoints")
STAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")
SD10DF <- file.path(
REV, "Source_Data",
paste0("Step10D_Fix_", STAMP)
)
dir.create(SD10DF, recursive = TRUE, showWarnings = FALSE)
# ============================================================
# 1. Restore completed analyses
# ============================================================
B10 <- readRDS(file.path(
CP, "SIRPG_Step10B_20261206_131636.rds"
))
D10 <- readRDS(file.path(
CP, "SIRPG_Step10D_20261206_133100.rds"
))
stopifnot(
all(B10$checks),
all(D10$checks)
)
X <- as.matrix(B10$TCGA_expression)
stopifnot(
ncol(X) == 94L,
nrow(X) == 36127L,
identical(colnames(X), colnames(D10$scores)),
identical(colnames(X), D10$TCGA_patients$sample),
all(is.finite(X)),
"SIRPG" %in% rownames(X)
)
SIRPG <- as.numeric(X["SIRPG", ])
rv <- apply(X, 1, var)
Xscore <- X[
rownames(X) != "SIRPG" &
is.finite(rv) & rv > 0,
,
drop = FALSE
]
stopifnot(nrow(Xscore) == 34935L)
EXH <- D10$signature_members$gene[
D10$signature_members$signature == "Exhaustion" &
D10$signature_members$used
]
stopifnot(
length(EXH) == 8L,
!"SIRPG" %in% EXH
)
# ============================================================
# 2. Reference cell-type names
# ============================================================
CELL_TYPES <- c(
"Activated B cell",
"Activated CD4 T cell",
"Activated CD8 T cell",
"Central memory CD4 T cell",
"Central memory CD8 T cell",
"Effector memory CD4 T cell",
"Effector memory CD8 T cell",
"Gamma delta T cell",
"Immature B cell",
"Memory B cell",
"Regulatory T cell",
"T follicular helper cell",
"Type 1 T helper cell",
"Type 2 T helper cell",
"Type 17 T helper cell",
"Activated dendritic cell",
"CD56bright natural killer cell",
"CD56dim natural killer cell",
"Eosinophil",
"Immature dendritic cell",
"Macrophage",
"Mast cell",
"Monocyte",
"Myeloid-derived suppressor cell",
"Natural killer cell",
"Natural killer T cell",
"Neutrophil",
"Plasmacytoid dendritic cell"
)
normalise_label <- function(x) {
x <- tolower(trimws(as.character(x)))
x <- gsub("memeory", "memory", x, fixed = TRUE)
x <- gsub("[^a-z0-9]", "", x)
x
}
label_map <- setNames(
CELL_TYPES,
normalise_label(CELL_TYPES)
)
label_map["mdsc"] <- "Myeloid-derived suppressor cell"
label_map["treg"] <- "Regulatory T cell"
label_map["tfh"] <- "T follicular helper cell"
label_map["th1"] <- "Type 1 T helper cell"
label_map["th2"] <- "Type 2 T helper cell"
label_map["th17"] <- "Type 17 T helper cell"
label_map["nk"] <- "Natural killer cell"
label_map["nkt"] <- "Natural killer T cell"
canonical_cell <- function(x) {
unname(label_map[normalise_label(x)])
}
# ============================================================
# 3. Download secondary published source
# ============================================================
URLS <- c(
Publisher = paste0(
"https://cdn.aging-us.com/article/204802/",
"supplementary/SD8/0/",
"aging-v15i12-204802-supplementary-material-SD8.xlsx"
),
PMC = paste0(
"https://pmc.ncbi.nlm.nih.gov/articles/",
"instance/10333070/bin/",
"aging-15-204802-s008.xlsx"
)
)
REF_DIR <- file.path(CP, "Immune_reference")
dir.create(REF_DIR, recursive = TRUE, showWarnings = FALSE)
ref_file <- file.path(
REF_DIR, "Aging_204802_TableS7.xlsx"
)
valid_xlsx <- function(path) {
if (!file.exists(path)) return(FALSE)
z <- tryCatch(
utils::unzip(path, list = TRUE),
error = function(e) NULL,
warning = function(w) NULL
)
!is.null(z) &&
"xl/workbook.xml" %in% z$Name
}
download_log <- character()
source_used <- "Local cached supplementary workbook"
if (!valid_xlsx(ref_file)) {
old_timeout <- getOption("timeout")
options(timeout = 45)
for (nm in names(URLS)) {
cat("Trying:", nm, "\n")
tmp <- tempfile(
tmpdir = REF_DIR, fileext = ".xlsx"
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
if (valid_xlsx(tmp)) {
file.copy(tmp, ref_file, overwrite = TRUE)
unlink(tmp)
source_used <- URLS[[nm]]
download_log <- c(
download_log, paste(nm, "SUCCESS")
)
break
}
download_log <- c(
download_log,
paste(nm, "FAILED:", paste(status, collapse = " "))
)
unlink(tmp)
}
options(timeout = old_timeout)
}
writeLines(
download_log,
file.path(SD10DF, "Download_log.txt")
)
# ============================================================
# 4. Parse Excel workbook
# Supports long table and wide gene-set columns
# ============================================================
recover_reference <- function(path) {
stopifnot(valid_xlsx(path))
if (!requireNamespace("readxl", quietly = TRUE)) {
stop("readxl is not available.")
}
sheets <- readxl::excel_sheets(path)
extracted <- list()
symbol_ok <- function(x) {
!is.na(x) &
grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", x) &
grepl("[A-Za-z]", x)
}
for (sheet in sheets) {
raw <- readxl::read_excel(
path,
sheet = sheet,
col_names = FALSE,
col_types = "text",
.name_repair = "minimal"
)
M <- as.matrix(raw)
if (!length(M)) next
M[] <- trimws(M)
cat(
"\nSheet:", sheet,
"Dimensions:", dim(M), "\n"
)
print(
M[
seq_len(min(5L, nrow(M))),
seq_len(min(8L, ncol(M))),
drop = FALSE
]
)
# --------------------------------------------------------
# Format A: long table
# gene symbol + cell-type label
# --------------------------------------------------------
cell_counts <- vapply(
seq_len(ncol(M)),
function(j) {
sum(!is.na(canonical_cell(M[, j])))
},
integer(1)
)
if (max(cell_counts) >= 100L) {
cc <- which.max(cell_counts)
cell_labels <- canonical_cell(M[, cc])
for (gg in setdiff(seq_len(ncol(M)), cc)) {
genes <- M[, gg]
# Require actual symbols in the TCGA expression matrix
# to identify the gene column
valid_rows <- !is.na(cell_labels) &
symbol_ok(genes)
matched_n <- sum(
genes[valid_rows] %in% rownames(X)
)
if (matched_n >= 300L) {
extracted[[paste0(sheet, "_long_", gg)]] <-
unique(data.frame(
gene = genes[valid_rows],
celltype = cell_labels[valid_rows]
))
}
}
}
# --------------------------------------------------------
# Format B: wide table
# One column for each immune signature
# --------------------------------------------------------
for (rr in seq_len(min(10L, nrow(M)))) {
labels <- canonical_cell(M[rr, ])
if (sum(!is.na(labels)) < 20L) next
if (rr == nrow(M)) next
cols <- which(!is.na(labels))
z <- do.call(rbind, lapply(
cols,
function(j) {
genes <- M[
seq(rr + 1L, nrow(M)), j
]
genes <- genes[symbol_ok(genes)]
data.frame(
gene = genes,
celltype = labels[j]
)
}
))
extracted[[paste0(sheet, "_wide_", rr)]] <-
unique(z)
}
}
if (!length(extracted)) {
stop("No recognizable immune-signature table.")
}
extraction_audit <- do.call(
rbind,
lapply(
names(extracted),
function(nm) {
z <- extracted[[nm]]
data.frame(
extraction = nm,
memberships = nrow(z),
celltypes = length(unique(z$celltype)),
matched_genes = sum(z$gene %in% rownames(X)),
activated_CD8 = sum(
z$celltype == "Activated CD8 T cell"
),
SIRPG_in_reference = any(z$gene == "SIRPG")
)
}
)
)
write.csv(
extraction_audit,
file.path(SD10DF, "Extraction_audit.csv"),
row.names = FALSE
)
print(extraction_audit, row.names = FALSE)
valid <- vapply(
extracted,
function(z) {
nrow(z) == 782L &&
setequal(z$celltype, CELL_TYPES) &&
sum(
z$celltype == "Activated CD8 T cell"
) == 26L &&
any(
z$gene == "SIRPG" &
z$celltype == "Central memory CD4 T cell"
)
},
logical(1)
)
if (!any(valid)) {
saveRDS(
extracted,
file.path(SD10DF, "Unverified_extractions.rds")
)
stop(
"The recovered table does not match ",
"the expected reference structure."
)
}
candidates <- extracted[valid]
tab <- candidates[[1]]
tab <- tab[
order(tab$celltype, tab$gene),
]
rownames(tab) <- NULL
# If several parser candidates pass,
# require identical membership
for (z in candidates) {
stopifnot(
setequal(
paste(z$celltype, z$gene),
paste(tab$celltype, tab$gene)
)
)
}
tab
}
# Preserve diagnostic output even when recovery fails
recovery_error <- NULL
ref <- tryCatch(
recover_reference(ref_file),
error = function(e) {
recovery_error <<- conditionMessage(e)
NULL
}
)
# ============================================================
# 5. Main analysis
# Only run when reference checks pass
# ============================================================
complete_immune_analysis <- function(ref) {
RAW_SETS <- split(ref$gene, ref$celltype)
RAW_SETS <- lapply(RAW_SETS, unique)
CLEAN_SETS <- lapply(
RAW_SETS, setdiff, y = "SIRPG"
)
SETS <- lapply(
CLEAN_SETS, intersect, y = rownames(Xscore)
)
coverage <- data.frame(
signature = names(SETS),
original_genes = lengths(RAW_SETS),
SIRPG_removed = vapply(
RAW_SETS,
function(z) as.integer("SIRPG" %in% z),
integer(1)
),
matched_genes = lengths(SETS),
coverage_percent =
100 * lengths(SETS) / lengths(CLEAN_SETS)
)
coverage$eligible <-
coverage$matched_genes >= 5L &
coverage$coverage_percent >= 70
print(coverage, row.names = FALSE)
SETS <- SETS[
coverage$signature[coverage$eligible]
]
stopifnot(
all(c(
"Activated CD8 T cell",
"Regulatory T cell"
) %in% names(SETS))
)
# ----------------------------------------------------------
# Same rank-integrated ssGSEA as Step 10D
# ----------------------------------------------------------
R <- apply(
Xscore, 2, rank,
ties.method = "average"
)
dimnames(R) <- dimnames(Xscore)
rank_total <- colSums(R)
score_one <- function(genes) {
rr <- R[
match(genes, rownames(R)),
,
drop = FALSE
]
w <- rr^0.25
colSums(rr * w) / colSums(w) -
(rank_total - colSums(rr)) /
(nrow(R) - nrow(rr))
}
immune_scores <- t(vapply(
SETS,
score_one,
numeric(ncol(Xscore))
))
colnames(immune_scores) <- colnames(Xscore)
# Retain completed scores without recalculating them
scores <- rbind(D10$scores, immune_scores)
stopifnot(
!anyDuplicated(rownames(scores)),
identical(colnames(scores), colnames(X)),
all(is.finite(scores))
)
# ----------------------------------------------------------
# Figure 7B: all eligible immune signatures
# ----------------------------------------------------------
cor_one <- function(y) {
fit <- suppressWarnings(
cor.test(
SIRPG,
as.numeric(y),
method = "spearman",
exact = FALSE
)
)
data.frame(
n = length(y),
rho = unname(fit$estimate),
PValue = fit$p.value
)
}
statB <- do.call(rbind, lapply(
rownames(immune_scores),
function(nm) {
cbind(
celltype = nm,
cor_one(immune_scores[nm, ])
)
}
))
statB$FDR <- p.adjust(
statB$PValue, method = "BH"
)
statB <- statB[order(-statB$rho), ]
# Original framework: 17 representative immune signatures
# plus the independently defined exhaustion program
MAIN7B <- c(
"Activated CD8 T cell",
"Effector memory CD8 T cell",
"Exhaustion",
"Regulatory T cell",
"Activated CD4 T cell",
"T follicular helper cell",
"Type 1 T helper cell",
"Type 2 T helper cell",
"Type 17 T helper cell",
"Natural killer cell",
"Activated B cell",
"Macrophage",
"Myeloid-derived suppressor cell",
"Activated dendritic cell",
"Plasmacytoid dendritic cell",
"Neutrophil",
"Monocyte",
"Mast cell"
)
missing_main <- setdiff(
MAIN7B, rownames(scores)
)
if (length(missing_main)) {
stop(
"Missing main signatures: ",
paste(missing_main, collapse = ", ")
)
}
statB_main <- do.call(rbind, lapply(
MAIN7B,
function(nm) {
cbind(
celltype = nm,
cor_one(scores[nm, ])
)
}
))
statB_main$FDR <- p.adjust(
statB_main$PValue, method = "BH"
)
# ----------------------------------------------------------
# Figure 7C: partial Spearman
# ----------------------------------------------------------
partial_rank <- function(y, control, label) {
d <- data.frame(
x = rank(SIRPG),
y = rank(as.numeric(y)),
z = rank(as.numeric(control))
)
fx <- lm(x ~ z, data = d)
fy <- lm(y ~ z, data = d)
rx <- residuals(fx)
ry <- residuals(fy)
r <- cor(rx, ry)
df <- nrow(d) - fx$rank - 1L
p <- 2 * pt(
abs(r) * sqrt(df / (1 - r^2)),
df = df,
lower.tail = FALSE
)
list(
result = data.frame(
n = nrow(d),
controls = label,
rho = r,
df = df,
PValue = p
),
residuals = data.frame(
SIRPG_residual = rx,
Exhaustion_residual = ry
)
)
}
active_genes <- SETS[["Activated CD8 T cell"]]
overlap <- intersect(active_genes, EXH)
active_nonoverlap <- setdiff(
active_genes, EXH
)
stopifnot(length(active_nonoverlap) >= 5L)
active_clean_score <- score_one(
active_nonoverlap
)
score_exh <- scores["Exhaustion", ]
partial_models <- D10$Figure7C$partial_models
partial_models$Activated_CD8 <- partial_rank(
score_exh,
scores["Activated CD8 T cell", ],
"Activated_CD8"
)
partial_models$Activated_CD8_no_overlap <- partial_rank(
score_exh,
active_clean_score,
"Activated_CD8_no_overlap"
)
partial_stats <- do.call(rbind, lapply(
names(partial_models),
function(nm) {
cbind(
model = nm,
partial_models[[nm]]$result
)
}
))
rownames(partial_stats) <- NULL
# Expanded family of five adjustment models
partial_stats$FDR <- p.adjust(
partial_stats$PValue,
method = "BH"
)
# ----------------------------------------------------------
# Figure 7E
# Inherit original 94-patient median split
# ----------------------------------------------------------
GROUP <- D10$TCGA_patients$group
stopifnot(
sum(GROUP == "Low") == 47L,
sum(GROUP == "High") == 47L
)
statE <- do.call(rbind, lapply(
c(
"Activated CD8 T cell",
"Exhaustion",
"Regulatory T cell"
),
function(nm) {
lo <- scores[nm, GROUP == "Low"]
hi <- scores[nm, GROUP == "High"]
w <- wilcox.test(
hi, lo,
exact = FALSE,
correct = TRUE
)
data.frame(
signature = nm,
low_n = length(lo),
high_n = length(hi),
low_mean = mean(lo),
high_mean = mean(hi),
low_median = median(lo),
high_median = median(hi),
median_difference =
median(hi) - median(lo),
PValue = w$p.value
)
}
))
statE$FDR <- p.adjust(
statE$PValue, method = "BH"
)
# ----------------------------------------------------------
# Gene set documentation
# ----------------------------------------------------------
members <- do.call(rbind, lapply(
names(RAW_SETS),
function(nm) {
g <- RAW_SETS[[nm]]
data.frame(
signature = nm,
gene = g,
source = paste0(
"Aging 2023 Table S7; ",
"Charoentong-derived signatures"
),
removed_SIRPG = g == "SIRPG",
in_expression_background =
g %in% rownames(Xscore),
used = g %in% SETS[[nm]]
)
}
))
overlaps <- do.call(rbind, lapply(
names(SETS),
function(nm) {
g <- intersect(SETS[[nm]], EXH)
data.frame(
signature = nm,
signature_size = length(SETS[[nm]]),
exhaustion_overlap = length(g),
overlapping_genes = paste(g, collapse = ";"),
contains_SIRPG = "SIRPG" %in% SETS[[nm]]
)
}
))
# ----------------------------------------------------------
# Update checkpoint without modifying completed panels
# ----------------------------------------------------------
OUT <- D10
OUT$scores <- scores
for (nm in rownames(immune_scores)) {
OUT$TCGA_patients[[nm]] <-
as.numeric(immune_scores[nm, ])
}
OUT$TCGA_patients$Activated_CD8_no_overlap <-
active_clean_score
OUT$immune_reference <- list(
table = ref,
original_reference_DOI =
"10.1016/j.celrep.2016.12.019",
secondary_reference_DOI =
"10.18632/aging.204802",
source = source_used,
workbook = ref_file,
md5 = unname(tools::md5sum(ref_file)),
structural_checks_passed = TRUE,
exact_original_membership_verified = FALSE
)
OUT$immune_reference_error <- NULL
OUT$immune_ready <-
length(SETS) == 28L
OUT$signature_coverage <- rbind(
D10$signature_coverage, coverage
)
OUT$signature_members <- rbind(
D10$signature_members, members
)
OUT$signature_overlap <- rbind(
D10$signature_overlap, overlaps
)
OUT$Figure7B$statistics <- statB
OUT$Figure7B$main_statistics <- statB_main
OUT$Figure7C$partial_models <- partial_models
OUT$Figure7C$partial_statistics <- partial_stats
OUT$Figure7C$activated_CD8_overlap <- overlap
OUT$Figure7C$activated_CD8_nonoverlap_genes <-
active_nonoverlap
OUT$Figure7E$statistics <- statE
OUT$checks <- c(
D10$checks,
reference_782_memberships = nrow(ref) == 782L,
reference_28_celltypes = length(RAW_SETS) == 28L,
main_18_signatures = nrow(statB_main) == 18L,
three_group_comparisons = nrow(statE) == 3L,
five_partial_models = nrow(partial_stats) == 5L,
SIRPG_not_used = !any(
OUT$signature_members$used &
OUT$signature_members$gene == "SIRPG"
),
original_scores_preserved = identical(
OUT$scores[rownames(D10$scores), ],
D10$scores
),
original_Fig7A_preserved = identical(
OUT$Figure7A, D10$Figure7A
),
original_Fig7D_preserved = identical(
OUT$Figure7D, D10$Figure7D
),
original_Fig7F_preserved = identical(
OUT$Figure7F, D10$Figure7F
)
)
stopifnot(all(OUT$checks))
OUT$source_data <- SD10DF
tables <- list(
Reference_immune_memberships = ref,
Signature_coverage = OUT$signature_coverage,
Signature_members = OUT$signature_members,
Signature_overlap = OUT$signature_overlap,
Fig7B_all_immune_signatures = statB,
Fig7B_main_18_signatures = statB_main,
Fig7C_partial_correlations = partial_stats,
Fig7E_group_comparisons = statE,
TCGA_patient_scores = OUT$TCGA_patients,
Activated_CD8_no_overlap_genes = data.frame(
gene = active_nonoverlap
)
)
for (nm in names(tables)) {
write.csv(
tables[[nm]],
file.path(SD10DF, paste0(nm, ".csv")),
row.names = FALSE,
na = "NA"
)
}
OUT
}
RESULT10DF <- NULL
analysis_error <- NULL
if (!is.null(ref)) {
RESULT10DF <- tryCatch(
complete_immune_analysis(ref),
error = function(e) {
analysis_error <<- conditionMessage(e)
NULL
}
)
}
# ============================================================
# 6. Save checkpoint
# ============================================================
checkpoint10DF <- file.path(
CP,
paste0("SIRPG_Step10D_Fix_", STAMP, ".rds")
)
if (!is.null(RESULT10DF)) {
saveRDS(RESULT10DF, checkpoint10DF)
} else {
saveRDS(
list(
reference = ref,
recovery_error = recovery_error,
analysis_error = analysis_error,
download_log = download_log,
source_data = SD10DF
),
file.path(
SD10DF,
"Immune_recovery_diagnostic.rds"
)
)
}
# ============================================================
# 7. RESULT SUMMARY
# Only copy this section
# ============================================================
summary10DF <- capture.output({
cat("========================================\n")
cat("STEP 10D-FIX | RESULT SUMMARY\n")
cat("========================================\n")
cat("\n[1] Reference recovery\n")
cat("Workbook:", ref_file, "\n")
cat("Workbook valid:", valid_xlsx(ref_file), "\n")
cat("Source:", source_used, "\n")
cat("Reference recovered:", !is.null(ref), "\n")
if (length(download_log)) {
cat(download_log, sep = "\n")
}
if (!is.null(recovery_error)) {
cat("Recovery error:", recovery_error, "\n")
}
if (!is.null(analysis_error)) {
cat("Analysis error:", analysis_error, "\n")
}
if (!is.null(RESULT10DF)) {
cat("\n[2] Signature coverage\n")
print(
RESULT10DF$signature_coverage,
row.names = FALSE,
digits = 4
)
cat("\n[3] Figure 7B: main 18 signatures\n")
print(
RESULT10DF$Figure7B$main_statistics,
row.names = FALSE,
digits = 5
)
cat("\n[4] Figure 7C: partial Spearman\n")
print(
RESULT10DF$Figure7C$partial_statistics,
row.names = FALSE,
digits = 6
)
cat("\nActivated CD8 / exhaustion overlap:\n")
print(
RESULT10DF$Figure7C$activated_CD8_overlap
)
cat("\n[5] Figure 7E: median split\n")
print(
RESULT10DF$Figure7E$statistics,
row.names = FALSE,
digits = 5
)
cat("\n[6] Final checks\n")
cat(
"Passed:",
sum(RESULT10DF$checks), "/",
length(RESULT10DF$checks), "\n"
)
cat(
"All 28 immune signatures eligible:",
RESULT10DF$immune_ready, "\n"
)
cat(
"Main Figure 7 statistics complete:",
all(RESULT10DF$checks), "\n"
)
cat("\n[7] Saved files\n")
cat("Checkpoint:", checkpoint10DF, "\n")
} else {
cat("\nAnalysis completed: FALSE\n")
cat(
"Previous Step 10D results preserved: TRUE\n"
)
cat(
"Required local workbook path:\n",
ref_file, "\n"
)
}
cat("Source Data:", SD10DF, "\n")
cat("\n========================================\n")
cat("END OF RESULT SUMMARY\n")
cat("========================================\n")
})
writeLines(
summary10DF,
file.path(SD10DF, "RESULT_SUMMARY.txt")
)
cat(
paste(summary10DF, collapse = "\n"),
"\n"
)
gc(verbose = FALSE)
# ============================================================
