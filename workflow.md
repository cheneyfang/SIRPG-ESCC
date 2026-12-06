# Workflow and remaining gaps

## Final figure mapping

- Figure 1A–C: inherited atlas and T/NK annotations; historical integration excerpt and legacy F1 are available, but exact historical annotation decision rules are not fully recovered. Figure 1D and S1: Step09A.
- Figure 2A–F and S2: Step09B, 09C, 09D initial + continuation, 11A (log-link GAM), 11B/11C layout. Step09D also depends on the Step04C checkpoint for cycle-related objects. The old Figure 3E was incorporated into final Figure 2C.
- Figure 3A–D: Step08B and Step11C layout. Step08A final network inference script not recovered. Its final network checkpoint is required.
- Figure 4A–E: Step02B and Step03B fragments; final Step06C candidate screen and plotting source not recovered. Original stage-driven screen is not the final method.
- Figure 5A–H: Steps04C and 08A, final Step07B plot code not recovered. Step08B contains communication plotting; Step11C native circle corresponds to final Figure 5H (historical name Figure5F). Old Figure5C was split into final 5C–E; old D/E/F became F/G/H.
- Figure 6A–F: inherited dataset annotation, Step05B/05C patient/sample recovery and validation, Step07B plotting; these final scripts remain missing.
- Figure 7A–F and S3: Step10B, 10C + Fix, 10D with final Fix3, 10E initial A/B + corrected continuation, 11B layout. Step10F/Fix/Fix2 provides exploratory DFI/PFI (not included as plotted manuscript endpoints).
- Supplementary Tables S1–S4: Step12A_026.R. Confirm actual workbook audit and gene sets before publication. The earlier Step12A variant is omitted.
- Step11F archive and Step11G TIFF conversion are historical output-management steps, not inference. Manual manuscript panel assembly/renumbering followed these steps.

## Important dependencies and execution caveats

Step09D_006.R, Step10C_010.R, Step10E_016.R, Step10F_018.R, Step10F_019.R and portions of Step11C depend on existing in-memory objects from preceding scripts. Some preceding scripts originally stopped with an error and were continued interactively; a clean-session source() workflow has not been validated. The code archive includes chronology, not an automated pipeline. For Step10C and Step10E, the incomplete original final call was removed before the subsequent correction; the original statistical formulas are unchanged. The mixed Step11C original is omitted from this release; its recovered segments remain dependent on successful network preparation and may require running setup and correction separately.

Step10D initially tried a different immune-signature source; the published result uses the final Fix3 data (Aging Table S7, 24 source signatures, 23 retained). The exact six custom functional/marker gene sets are documented in `bulk_function_signatures.tsv` from Step10D_011.R. Do not use superseded immune signature extraction as the published result.

## Missing source code and unavailable inputs

The final revision source for Step04C (patient-specific exhaustion regression and exact single-cell score implementation), Step05B/05C (sample/identity recovery and validation), Step06C (final 72-gene ranking), Step08A (final pooled tumor CellChat inference), and portions of Step07A/07B/figure assembly has not been recovered. Historical console fragments cover part of Step01A–04A but are not verified standalone. The original doublet removal method and precise cell-state annotation rules are unavailable. The locked input Seurat objects and intermediate checkpoints are not bundled. Final checkpoint names are referenced in source files. These limitations restrict the extent to which the published results can be reproduced from the present release. No reconstructed replacement is represented as originally executed code.

## Version and privacy audit

The supplied local history audit reported 26 of 27 extracted scripts parsed in R; one incomplete Figure7C expression failed. This archive truncates the incomplete continuation and documents it. The modified scripts have not been re-parsed or rerun in R here. Original local root paths and the original investigator-specific output directory are replaced by configurable paths. Original full histories and audit paths are not included. Static inspection does not guarantee the absence of sensitive information; author review is required.
