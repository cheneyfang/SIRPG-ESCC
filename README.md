# SIRPG-ESCC transcriptomic analysis

Manuscript: *Integrative single-cell and bulk transcriptomic analysis links SIRPG expression to exhaustion-associated T-cell states in esophageal squamous cell carcinoma*.

**Release scope: recovered analysis code (partial reproducibility archive).** This archive contains recoverable historical and revised R scripts. Some code was recovered from RStudio history rather than an original source file. Scripts have been organized and local identifying project paths replaced; the revised analyses have not been independently rerun. The original preprocessing/doublet-removal and exact CD8 state annotation pipeline are not fully recoverable. Core revised steps 04C, 05B/05C, 06C and 08A and parts of the final Figure 4–6 plotting workflow remain missing as complete source files. This release does not contain every script used for the manuscript and does not provide an end-to-end reproducibility pipeline. See `docs/workflow.md` and `docs/script_inventory.tsv`.

## Data
GEO: GSE145370 and GSE196756 (patient-level discovery); GSE160269 and GSE203115 (cross-cohort assessment); GSE188900 (reference atlas); GSE53625 (OS). TCGA-ESCA via GDC (primary ESCC samples only). The integrated expression objects and checkpoints required by the recovered scripts are not distributed in this archive. See Methods for eligibility, normalization and statistical details. Original input datasets are available from their public repositories. The immune gene-set reference is Supplementary Table 7 of DOI 10.18632/aging.204802; clinical endpoints are from the TCGA-CDR (DOI 10.1016/j.cell.2018.02.052).

## Layout and use
- `legacy/`: historical preparation/plotting scripts and a historical integration excerpt from the original records. Earlier analyses do not represent the revised results.
- `recovered_console/`: fragments of early revision steps recovered from console logs.
- `revision/`: recovered later analysis scripts in chronological order. Several Fix scripts are continuations and depend on preceding session objects. Some scripts require exact saved checkpoint filenames and timestamped output folders. Do not source all scripts in a loop.
- `docs/`: provenance, limitations, dependency notes, and verified bulk signature definitions.

Before using the scripts, set `SIRPG_ROOT` to a local analysis data directory containing the original project structure (including the existing `分析结果/RData`, `分析结果/Biology_revision/checkpoints`, and `数据集` paths). Example in R: `Sys.setenv(SIRPG_ROOT = "path/to/project")`. Set package libraries according to the local R installation. Historical scripts may create output directories or install packages; inspect before running. No raw data, private history, manuscript files, or large model objects are included. Some scripts depend on saved objects rather than reprocessing raw GEO files. The actual historical checkpoint timestamps are retained to identify inputs; paths must be adapted if regenerating those checkpoints.

## Software
Revision: R 4.5.2, Seurat 5.4.0, SeuratObject 5.3.0, Matrix 1.7-4, edgeR 4.8.2, limma 3.66.0, statmod 1.5.1, CellChat 2.2.0.9001, slingshot 2.18.0, SingleCellExperiment 1.32.0, mgcv 1.9.3, msigdbr 26.1.0. Original integration also used batchelor. Other dependencies include ggplot2, dplyr, tidyr, patchwork, scales, survival, readxl and openxlsx. These versions are from historical execution records, not a validated lockfile.

## Scientific interpretation
The corrected stage comparisons use three stage II and four stage III GSE145370 tumors. The revised 72-gene screen is exploratory and post hoc; the earlier stage-driven screen is superseded. Inference treats patients as biological replicates where feasible. CellChat and pseudotime results are descriptive and do not establish functional signaling or lineage direction. The additional cohorts share the integrated atlas annotations; they did not contribute to the revised candidate ranking.

This release omits duplicate and superseded recovery attempts from the private review archive. Historical scripts are retained separately for provenance. No reuse license is specified.
