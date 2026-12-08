# NUMBERS · every reported number, with status and source

Version 4 · 8 December 2026 (v2 adds M14, M15; v3 adds M16, R6; v4 adds the audit A1–A14, protein input X1–X5, confirmation F1–F6 and the ProtST correction R7–R10). Every number reported in RESULTS.md and in the forthcoming write-up comes from this file. Paths are relative to the repository root. All accuracies are balanced accuracy on the historical test split unless stated otherwise; chance is 50%. Intervals are 95% percentile bootstrap over gene groups, stratified by class and paired across arms.

## Status labels

| Label | Meaning |
| --- | --- |
| **PRE** | Pre-registered. Phase 0 (P1–P7): protocol v0.4 (`supplementary/preregistration/PROTOCOLLO-v0.4.md`, SHA-256 `89d170ff…`) and freeze `6c9cdbea…` (`supplementary/preregistration/freeze.json`) were fixed before the single opening of the test split (`supplementary/phase0/test-opened.json`). The freeze was recorded in a private versioned store, not in a public registry. The confirmation experiment (F1–F6) was registered publicly; see its section. |
| **POST-F** | Post-hoc, but the variation and the endpoint were frozen before scoring the already-opened test split. |
| **EXPL** | Exploratory. Chosen or first computed after the test split was opened, with no freeze before scoring. |

## Cohort

| ID | Quantity | Value | Source |
| --- | --- | ---: | --- |
| C1 | Gene groups, total | 2,189 | `cohort.jsonl` |
| C2 | Source / development / test groups | 765 / 548 / 876 | `supplementary/cohort-construction/split-counts.json` |
| C3 | Test groups, mitochondrion / nucleus | 120 / 756 | same |
| C4 | Source split: calibration pairs / support pool | 320 / 445 | `cohort.jsonl` (`source_role`) |
| C5 | Supports available per class after calibration hold-out | 58 / 387 | `supplementary/multilayer/procrustes-test.json` |
| C6 | ProtST-eligible test groups (≤1,022 aa), mito / nuc | 759 (114 / 645), coverage 86.64% | `protst-comparison.json` |
| C7 | ProtST-eligible development groups, mito / nuc | 466 (73 / 393) | same |
| C8 | Calibration pairs usable by both models | 283 of 320 (34 proteins >1,022 aa, 3 texts >512 tokens) | `matched-rotation-results.json` |

## Phase 0 · pre-registered primary (block 20, first 384 nt, 16 supports, 20 seeds) · PRE

| ID | Quantity | Value | Source |
| --- | --- | ---: | --- |
| P1 | Text → DNA, true labels | 48.83% | `supplementary/phase0/test-metrics.json` |
| P2 | Text → DNA, shuffled labels | 49.91% | same |
| P3 | **Primary endpoint: true − shuffled** | **−1.08 pp [−2.31, +0.22]** | same |
| P4 | Practical-relevance threshold, fixed in advance | +5 pp | `supplementary/preregistration/freeze.json` |
| P5 | Text → text / DNA → DNA / DNA → text | 68.75% / 55.49% / 51.53% | `supplementary/phase0/test-metrics.json` |
| P6 | Uncentred text → DNA, true − shuffled | −0.52 pp [−1.09, +0.01] | same |
| P7 | Development cheap baselines: text length / nucleotide frequencies (384 nt) | 57.13% / 54.12% | `supplementary/cohort-construction/development-metrics.json` |

## Phase 0b · full CDS, same design · POST-F (freeze `d567b4f3…`)

| ID | Quantity | Value | Source |
| --- | --- | ---: | --- |
| B1 | Text → DNA, true / shuffled labels | 50.32% / 49.00% | `supplementary/phase0b/test-metrics.json` |
| B2 | True − shuffled | +1.33 pp [+0.31, +2.37] | same |
| B3 | Text → text / DNA → DNA / DNA → text | 68.75% / 57.51% / 53.36% | same |
| B4 | Development nucleotide-frequency baseline, full CDS | 56.09% | `supplementary/phase0b/development-comparison.json` |
| B5 | Development DNA → DNA above that baseline | 0.9 pp | same |

## Multilayer rotation analysis · few-shot (16 supports, rank-32 PCA, 320 calibration pairs, full CDS)

Block 40 was selected on development by the max–min of the two within-modality scores (POST-F). All other blocks and the maximum are EXPL.

| ID | Quantity | Value | Status | Source |
| --- | --- | ---: | --- | --- |
| M1 | Block 40, rotation with matched pairs | 57.32% | POST-F | `supplementary/multilayer/procrustes-test.json` |
| M2 | Block 40, mean of 20 shuffled-pair rotations | 50.27% | POST-F | same |
| M3 | **Block 40, rotation − shuffled** | **+7.05 pp [+2.66, +11.19]** | POST-F | same |
| M4 | Block 40, direct in rank-32 subspace | 47.20% | POST-F | same |
| M5 | Block 40, rotation − direct rank-32 | +10.12 pp [+4.15, +15.70] | POST-F | same |
| M6 | Block 40, direct at full dimension, full CDS / 384 nt | 47.82% / 47.52%; Δ +0.30 pp [−1.20, +1.81] | POST-F | `supplementary/multilayer/cross-test.json`, `supplementary/multilayer/procrustes-test.json` |
| M7 | Development within-modality at block 40: text → text / full CDS → full CDS | 71.95% / 57.07% | POST-F | `supplementary/multilayer/within-development.json` |
| M14 | Within-modality level proposed for interpreting a cross-modal null (both modalities) | 70% | POST-F (protocol v0.7, written before the reanalysis) | `supplementary/reanalysis/PROTOCOLLO-RIANALISI-v0.7.md`, step 2 |
| M15 | Full CDS length range in the cohort | 384–16,791 nt | POST-F | Phase 0b README, `cohort.jsonl` |
| M8 | Rotation − shuffled, blocks 5 / 10 / 20 / 30 | +10.41 [+5.49, +15.10] / +12.96 [+8.58, +17.05] / +11.12 [+7.71, +14.47] / +10.46 [+6.71, +14.21] pp | EXPL | `supplementary/multilayer/procrustes-test.json` |
| M9 | Highest observed test score (block 10, rotation) | 62.59% | EXPL | same |
| M10 | Full CDS − 384 nt after rotation, block 30 / block 40 | +8.80 pp [+4.53, +13.10] / +2.76 pp [−0.66, +6.17] | EXPL | `supplementary/multilayer/paired-length-by-layer.json` |
| M11 | Identity retrieval Recall@1, text → DNA, block 40: matched / shuffled (chance 6.25%) | 8.11% / 5.96%; Δ +2.14 pp [+0.45, +3.93] | EXPL | `supplementary/multilayer/procrustes-test.json` |
| M12 | Best identity retrieval (block 30, text → DNA) | 9.59% | EXPL | same |
| M13 | Second text view, block 40, direct, 483 groups: UniProt / RefSeq | 58.04% / 51.84%; RefSeq − UniProt −6.20 pp [−8.68, −3.57] | EXPL | `supplementary/multilayer/refseq-cross.json` |
| M16 | Blocks 5 / 10 / 20 / 30, full CDS: direct rank-32 · matched rotation · shuffled mean | 56.71 · 59.54 · 49.13 / 56.08 · 62.59 · 49.63 / 50.01 · 61.99 · 50.87 / 50.95 · 61.04 · 50.58 % | EXPL | `supplementary/multilayer/procrustes-test.json` |

## Zero-shot track (class names only, block 40, full CDS) · EXPL

| ID | Quantity | Value | Source |
| --- | --- | ---: | --- |
| Z1 | Native cosine, all 876 test groups | 50.00% (every sequence assigned to nucleus) | `coatl-zero-shot.json` |
| Z2 | Development: three prompt formats, native cosine | 50.00% each; class names kept by tie-break | same |
| Z3 | Rotation on 320 pairs, 876 groups | 56.09% [51.55, 60.31] | same |
| Z4 | Mean of 20 shuffled-pair rotations, 876 groups | 48.40% | same |
| Z5 | **Rotation − shuffled, 876 groups** | **+7.70 pp [+1.81, +13.16]** | same |
| Z6 | Recall after rotation, mitochondrion / nucleus | 72.50% / 39.68% | same |
| Z7 | Direct in rank-32 subspace, 876 groups | 43.37% | same |
| Z8 | Development: rotation / shuffled | 61.24% / 46.46% | same |

Z3 (56.09%) and B4 (56.09%) are the same to two decimals by coincidence: Z3 is a test score, B4 a development baseline. Do not juxtapose them without saying so.

## Coatl-1 vs ProtST-ESM-1b on the 759 eligible test groups · EXPL · ProtST values superseded by R7–R10

ProtST receives the translated protein; Coatl-1 receives the full CDS. Both use the class names `Mitochondrion` and `Nucleus`.

| ID | Quantity | Value | Source |
| --- | --- | ---: | --- |
| R1 | ProtST native, class names | 57.15% (recall 71.05 / 43.26) | `protst-comparison.json` |
| R2 | ProtST native, structured prompt `SUBCELLULAR LOCATION:` | 53.44%; structured − names −3.72 pp [−8.46, +1.00] | same |
| R3 | ProtST development, names / structured | 58.77% / 60.10% | same |
| R4 | Coatl-1 rotation on 320 pairs, 759 groups | 55.81%; ProtST − Coatl-1 +1.35 pp [−5.03, +7.56] | same |
| R5 | Coatl-1 native / rank-32 direct / shuffled, 759 groups | 50.00% / 42.90% / 48.42% | same |
| R6 | 759 groups, recall mito / nuc and ProtST − method, pp [95% CI]: Coatl-1 native · rank-32 direct · rotation (320) · shuffled | 0.00/100.00, +7.15 [+2.46, +11.75] · 21.93/63.88, +14.25 [+7.98, +20.37] · 74.56/37.05, +1.35 [−5.03, +7.56] · 41.49/55.35, +8.73 [+3.88, +13.45] | `protst-comparison.json`, `RESULTS.md` |

## Matched calibration: both models rotated on the same 283 pairs, 759 groups · EXPL

| ID | Quantity | ProtST | Coatl-1 | ProtST gain − Coatl-1 gain | Source |
| --- | --- | ---: | ---: | ---: | --- |
| K1 | Native cosine | 57.15% | 50.00% | | `matched-rotation-results.json` |
| K2 | Rank 32, no rotation | 57.96% | 44.01% | | same |
| K3 | Rank 32, matched rotation | 55.38% | 56.17% | | same |
| K4 | Rank 32, mean of 20 shuffled rotations | 52.47% | 48.84% | | same |
| K5 | Rotation − rank-32 identity | −2.58 [−7.02, +1.86] | +12.16 [+3.66, +20.16] | −14.74 [−23.85, −5.40] | same |
| K6 | Rotation − shuffled | +2.91 [−2.15, +7.69] | +7.33 [+2.82, +11.62] | −4.42 [−11.33, +2.52] | same |
| K7 | Rotation − native | −1.77 [−6.34, +2.61] | +6.17 [+1.68, +10.50] | −7.94 [−14.42, −1.44] | same |

## Which Coatl-1 zero-shot rotation number to use

Three rotation scores exist because the arms differ in cohort and calibration set, not because of a discrepancy:

| ID | Groups | Calibration pairs | Score | Use it for |
| --- | ---: | ---: | ---: | --- |
| Z3 | 876 | 320 | 56.09% | Coatl-1 alone, full cohort. **Headline zero-shot number.** |
| R4 | 759 | 320 | 55.81% | Coatl-1 rotation vs ProtST native on the same groups |
| K3 | 759 | 283 | 56.17% | Rotating both models on identical pairs |

## Known numerical differences

| Item | Values | Explanation |
| --- | --- | --- |
| Block 20, full CDS, rotation | 62.03% / +11.17 pp (Mac MPS vectors, `runs/fase0-cds-intera/REPORT-BLOCCO-20.md`) vs 61.99% / +11.12 pp (A10 CUDA vectors) | Same checkpoint, code and inputs, different hardware. Cross-device check on shared vectors: minimum cosine >0.999997, maximum relative L2 <0.0064 (`supplementary/multilayer/procrustes-freeze.json`). The preprint uses the CUDA values, which cover all five blocks. |
| Direct baseline | 47.20% (rank 32, M4) vs 47.82% (full dimension, M6) | Different spaces. Say which one you mean. |

## Composition and readout audit · historical test, block 40, full CDS, 876 groups · EXPL

Written in `supplementary/audit/PROTOCOL.md` after the historical test had been opened. All rows are exploratory. Few-shot = 16 supports per class, 20 draws, 320 calibration pairs.

| ID | Quantity | Value | Source |
| --- | --- | ---: | --- |
| A1 | Composition features, separate rank-32 PCAs: matched / shuffled; matched − shuffled | 61.10% / 50.63%; +10.47 pp [+6.37, +14.59] | `supplementary/audit/historical.json` |
| A2 | Coatl-1 CDS embeddings, same separate-PCA design: matched / shuffled; matched − shuffled | 58.04% / 50.35%; +7.69 pp [+3.31, +11.85] | same |
| A3 | (Coatl-1 − composition) in matched − shuffled gain, separate PCAs | −2.78 pp [−6.74, +1.07] | same |
| A4 | CDS embeddings residualized on composition, joint PCA: matched / shuffled; matched − shuffled | 50.80% / 49.85%; +0.95 pp [−2.66, +4.46] | same |
| A5 | Joint-PCA Coatl-1, ridge map / regularized CCA, matched | 56.18% / 59.80% | same |
| A6 | Matched AUROC: Coatl-1 joint / separate / composition / residualized | 0.621 / 0.651 / 0.685 / 0.515 | same, `auc-intervals.json` |
| A7 | Zero-shot: joint Coatl-1 rotation / composition rotation; difference in gains over shuffled | 56.09% / 51.53%; +4.58 pp [−0.70, +9.89] | `historical.json` |
| A8 | 999 pairing permutations, one-sided p for joint-PCA few-shot matched | 0.022 | `historical.json` |
| A9 | Two-level bootstrap (calibration pairs and test groups, 20 shuffled refits per draw), matched − shuffled 95% interval; one shuffled refit per draw | +2.11 to +11.37 pp; −0.82 to +17.28 pp | `calibration-bootstrap.json` |
| A10 | AUROC: prefix primary readout; zero-shot native; zero-shot rank-32; few-shot rank-32 | 0.475 [0.462, 0.489]; 0.520 [0.464, 0.575]; 0.417 [0.364, 0.470]; 0.461 [0.435, 0.487] | `auc-intervals.json` |
| A11 | Native zero-shot threshold chosen on development, test accuracy | 50.77% | `native-threshold.json` |
| A12 | Composition without log length / k-mers and codons only, matched | 59.36% / 62.92% | `length-controls.json` |
| A13 | Coatl-1 with linear length effects removed from both views, matched | 54.82% | `length-controls.json` |
| A14 | Linear probes on 445 supports (balanced accuracy, AUROC): Coatl-1 text / MiniLM / TF-IDF / Coatl-1 CDS / composition / CDS length / text length | 83.87 (0.917) / 83.20 (0.902) / 64.88 (0.879) / 53.02 (0.592) / 68.68 (0.792) / 61.85 / 62.55 | `linear-probes.json` |
| A15 | Ridge / CCA: shuffled means; matched AUROC | 50.38% / 51.40%; 0.604 / 0.636 | `historical.json` |
| A16 | Within development CDS-length quartiles, matched AUROC range: Coatl-1 / composition; flipped-sign AUROC of zero-shot rank-32 (descriptive) | 0.472–0.659 / 0.469–0.726; 0.583 | `historical.json`, `auc-intervals.json` |

## Coatl-1 with protein input · same checkpoint, block 40, 876 groups · EXPL

| ID | Quantity | Value | Source |
| --- | --- | ---: | --- |
| X1 | Few-shot, protein: native / rank-32 identity / matched / shuffled | 51.64% / 47.25% / 68.07% / 48.45% | `supplementary/audit/linear-probes.json` |
| X2 | **Protein − CDS, matched few-shot** | **+10.75 pp [+6.15, +15.55]** | same |
| X3 | Zero-shot, protein: native / rank-32 / matched / shuffled; protein − CDS matched | 49.14% / 41.09% / 60.89% / 48.42%; +4.80 pp [−1.52, +11.16] | same |
| X4 | Linear probe on protein (AUROC) | 84.19% (0.920) | same |
| X5 | Few-shot matched AUROC, protein | 0.760 | same |
| X6 | AUROC, protein: few-shot native / identity / shuffled; zero-shot native / rank-32 / matched / shuffled | 0.662 / 0.487 / 0.479; 0.500 / 0.365 / 0.644 / 0.469 | `linear-probes.json` |

## Prospective confirmation: secreted vs cytosol · PRE (public)

Protocol and input/label hashes published before scoring: gist revision `25d7aac8…`, created 2026-12-08 13:26 UTC (`supplementary/audit/confirmation/registration.json`). This is the only publicly timestamped pre-registration. 120 supports (60 per class), 222 test groups (111 per class), same 320 historical anchors.

| ID | Quantity | Value | Source |
| --- | --- | ---: | --- |
| F1 | **Primary: Coatl-1 joint PCA, matched − shuffled** | **−0.61 pp [−6.61, +5.32]** (50.20% vs 50.81%) | `supplementary/audit/confirmation/results.json` |
| F2 | Coatl-1 native / direct rank-32 | 50.00% / 53.45% | same |
| F3 | Coatl-1 separate PCAs, matched / shuffled; matched − shuffled | 50.95% / 50.72%; +0.23 pp [−5.57, +5.88] | same |
| F4 | Composition, separate PCAs, matched / shuffled; matched − shuffled | 58.22% / 52.67%; +5.55 pp [+1.08, +10.02] | same |
| F5 | Pre-specified composition contrast (Coatl-1 − composition gain) | −5.32 pp [−10.84, +0.11] | same |
| F6 | Readability gate: within-CDS linear probe (gate 70%) / composition probe | 56.31% (gate not met) / 71.17% | same |
| F7 | Matched AUROC: Coatl-1 joint / separate / composition | 0.535 / 0.553 / 0.610 | `confirmation/results.json` |

## ProtST backend correction · EXPL

The ProtST text encoder on Apple MPS without padding gave unstable embeddings for short prompts. With protein vectors fixed, CPU (padded or not) and MPS with masked padding agree. **R1, R2, R3 and the ProtST column of K1–K7 use the unstable backend and are superseded for any claim about ProtST.** Use R7–R9.

| ID | Quantity | Value | Source |
| --- | --- | ---: | --- |
| R7 | ProtST native, CPU text, 759 groups: class names / structured prompt (AUROC) | 69.46% (0.839) / 81.09% (0.925) | `supplementary/audit/protst-prompt-margins.json` |
| R8 | Predictions changed vs the MPS-unpadded run: names / structured | 301 / 343 of 759 groups | same |
| R9 | ProtST, CPU text, 283-pair rotation: rank-32 identity / matched / shuffled; matched − identity; matched − shuffled | 72.00% / 61.70% / 53.04%; −10.30 pp [−14.22, −6.76]; +8.66 pp [+4.12, +13.07] | `supplementary/audit/protst-cpu-rotation.json` |
| R10 | ProtST (CPU) − Coatl-1: native; after rotation; difference in matched − shuffled gains | +19.46 pp [+16.52, +22.12]; +5.53 pp [−0.51, +11.57]; +1.33 pp [−4.92, +7.29] | same |
| R11 | MPS-unpadded AUROC, names / structured (superseded) | 0.613 / 0.617 | `protst-prompt-margins.json` |
| R12 | 283-pair track AUROC (MPS backend): ProtST native / rank-32 / rotated; Coatl-1 native / rank-32 / rotated; shuffled ProtST / Coatl-1 | 0.613 / 0.597 / 0.554; 0.528 / 0.422 / 0.582; 0.520 / 0.480 | `multilayer-margins.json` |
| R13 | CPU vs MPS cosine on the 283 calibration descriptions, minimum | >0.9999999 | `protst-prompt-margins.json` |
