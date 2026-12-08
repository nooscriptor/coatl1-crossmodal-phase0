# Coatl-1 · historical test results

Frozen checkpoint `f479fd5eee0bde941bcf6ba5b76d3cc308556dd4`. Accuracy is balanced; chance is 50%. Intervals are 95% paired bootstrap intervals over test groups, stratified by class. Every number here is listed, with its source file, in [NUMBERS.md](NUMBERS.md).

**Status labels.** **PRE**: pre-registered, fixed before the single opening of the test split. **POST-F**: post-hoc, frozen before the already-opened test split was scored. **EXPL**: exploratory, chosen or computed after the test split was opened.

## Pre-registered primary result · PRE

Block 20, first 384 nt, 16 supports per class, 20 seeds, 876 test groups. The endpoint is text → DNA with true support labels minus permuted labels. The +5-point practical threshold was fixed in advance.

| Condition | Text → DNA | True − permuted, pp (95% CI) |
| --- | ---: | ---: |
| 384 nt, true labels · PRE | 48.83% | −1.08 (−2.31 to +0.22) |
| 384 nt, permuted labels · PRE | 49.91% | |
| Full CDS, true labels · POST-F | 50.32% | +1.33 (+0.31 to +2.37) |
| Full CDS, permuted labels · POST-F | 49.00% | |

The pre-registered test found no direct transfer. Within modality, text → text reached 68.75% and DNA → DNA 55.49%. [Protocol v0.4](supplementary/preregistration/PROTOCOLLO-v0.4.md) · [Freeze](supplementary/preregistration/freeze.json) · [Opening record](supplementary/phase0/test-opened.json) · [Metrics](supplementary/phase0/test-metrics.json) · [Full-CDS metrics](supplementary/phase0b/test-metrics.json) · [Full-CDS freeze](supplementary/phase0b/freeze.json)

## Rotation and zero-shot, full CDS, block 40, 876 groups

Block 40 was selected on development before scoring (POST-F). The zero-shot rows are EXPL.

| Condition | Accuracy | Status |
| --- | ---: | --- |
| Few-shot, direct in rank 32 | 47.20% | POST-F |
| Few-shot, Procrustes on 320 matched pairs | 57.32% | POST-F |
| Few-shot, mean of 20 shuffled-pair fits | 50.27% | POST-F |
| Zero-shot, native direct cosine | 50.00% | EXPL |
| Zero-shot, direct in rank 32 | 43.37% | EXPL |
| Zero-shot, Procrustes on 320 matched pairs | 56.09% | EXPL |
| Zero-shot, mean of 20 shuffled-pair fits | 48.40% | EXPL |

Few-shot matched minus shuffled was +7.05 points (95% CI +2.66 to +11.19). The rotation exceeded shuffled pairings at all five measured blocks (EXPL). The highest observed score, 62.59% at block 10, was identified on the test split and is not the headline. [All blocks](supplementary/multilayer/procrustes-test.json) · [Block selection on development](supplementary/multilayer/within-development.json) · [Rotation freeze](supplementary/multilayer/procrustes-freeze.json)

Zero-shot recall after rotation was 72.50% for mitochondrion and 39.68% for nucleus. The paired advantage over shuffled pairs was 7.70 percentage points, with a stratified bootstrap 95% interval of +1.81 to +13.16 points. On 548 development groups the three uncalibrated prompt formats all scored 50%. The class-name format won the tie and was the only format evaluated on the historical test. Comparisons among zero-shot and few-shot estimates have no paired interval yet. The zero-shot rotation score is 56.09% on all 876 groups, 55.81% on the 759 ProtST-eligible groups and 56.17% when calibrated on the 283 pairs usable by both models; the arms differ in test subset and calibration set. The 56.09% zero-shot score coincides to two decimals with an unrelated development baseline on nucleotide frequencies.

> **Backend correction.** On the same protein vectors, CPU text and masked-padded MPS text agree at 69.46% with class names and 81.09% with the structured prompt. The 57.15% and 53.44% below reproduce the historical unpadded-MPS text path. With CPU text and 283 common calibration pairs, ProtST gives 72.00% at rank 32 without rotation, 61.70% after rotation and 53.04% with shuffled pairings. [Prompt backend audit](supplementary/audit/protst-prompt-margins.json) · [CPU-text calibration and intervals](supplementary/audit/protst-cpu-rotation.json).

## ProtST–ESM‑1b · Historical test on matched groups

Both models were scored on exactly the same 759 human gene groups (114 mitochondrial, 645 nuclear) using the class references `Mitochondrion` and `Nucleus`. ProtST received the translated amino-acid sequence and Coatl-1 received its full coding DNA. The Coatl-1 rotation used 320 separate text–DNA pairs without task labels.

| Method | Sequence input | Balanced accuracy | Mitochondrial recall | Nuclear recall | ProtST minus method, pp (95% CI) |
| --- | --- | ---: | ---: | ---: | ---: |
| ProtST–ESM‑1b · class names | Amino acids | 57.15% | 71.05% | 43.26% | — |
| Coatl-1 · native direct | Coding DNA | 50.00% | 0.00% | 100.00% | +7.15 (+2.46 to +11.75) |
| Coatl-1 · rank-32 direct | Coding DNA | 42.90% | 21.93% | 63.88% | +14.25 (+7.98 to +20.37) |
| Coatl-1 · matched-pair rotation | Coding DNA | 55.81% | 74.56% | 37.05% | +1.35 (-5.03 to +7.56) |
| Coatl-1 · shuffled pairs (20-fit mean) | Coding DNA | 48.42% | 41.49% | 55.35% | +8.73 (+3.88 to +13.45) |

Test coverage was 759/876 (86.64%), including 114/120 mitochondrial and 645/756 nuclear groups. Development coverage was 466/548 (85.04%), including 73/75 mitochondrial and 393/473 nuclear groups. Both ProtST formats returned predictions for every eligible group. On development, class-name ProtST scored 58.77% balanced accuracy with recalls of 71.23% (mitochondrial) and 46.31% (nuclear).

Intervals are pointwise 95% percentile bootstrap intervals from 10,000 paired, class-stratified gene-group resamples (seed 20261208). The shuffled control uses mean group-level correctness across 20 fixed fits in each draw. These intervals describe variation across evaluation groups. The historical test is exploratory. **ProtST may have seen the test labels in pretraining.** Its pretraining corpus, ProtDescribe, pairs Swiss-Prot sequences with text fields that include subcellular location, and our labels come from Swiss-Prot localization annotations. We did not audit this overlap, so ProtST is a reference point and not a clean baseline. Different inputs and pretraining histories also prevent attribution of any difference to one training choice.

### ProtST with the structured prompt

The structured format prepends `SUBCELLULAR LOCATION:` to each class name and uses the same translated sequences. [Prompt design in the ProtST paper, appendix B.3](https://proceedings.mlr.press/v202/xu23t/xu23t.pdf#page=15).

| Split | Groups | Balanced accuracy | Mitochondrial recall | Nuclear recall | Structured minus class names, pp [95% CI] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Development | 466 | 60.10% | 83.56% | 36.64% | +1.33 [-4.34, +7.27] |
| Test | 759 | 53.44% | 68.42% | 38.45% | -3.72 [-8.46, +1.00] |

### Reproduction

The eight-example smoke run and the full benchmark ran locally with Apple MPS, float32 and a batch size of two. The full run took 360 seconds including model load and reached a 14.37 GB peak process footprint. The minimum reported system-wide free percentage was 20%. macOS swap usage was 5.26 GiB at startup and 6.38 GiB at exit. No managed compute was used.

[ProtST predictions and pinned configuration](protst-results.json) · [Paired metrics](protst-comparison.json) · [Coatl-1 predictions](coatl-zero-shot.json) · [Smoke run](protst-smoke.json) · [Runtime and memory log](protst-run.log) · [Reproduction commands](README.md)

## Matched calibration in both models

Both models use the same 283 intact UniProt functional descriptions, paired with the corresponding amino-acid sequence for ProtST and coding DNA for Coatl‑1. The calibrations use no task labels. We excluded 34 original calibration sequences above the ProtST protein limit and three more descriptions above its text limit. Test predictions use just the two class names, on the same 759 eligible groups (114 mitochondrial, 645 nuclear). The calibration and test groups are disjoint.

| Condition | ProtST balanced accuracy | Coatl‑1 balanced accuracy |
| --- | ---: | ---: |
| Native cosine | 57.15% | 50.00% |
| Rank 32, no rotation | 57.96% | 44.01% |
| Rank 32, matched-pair rotation | 55.38% | 56.17% |
| Rank 32, 20 shuffled rotations (mean) | 52.47% | 48.84% |

| Change, pp [95% paired CI] | ProtST | Coatl‑1 | ProtST gain minus Coatl‑1 gain |
| --- | ---: | ---: | ---: |
| Rotation minus rank-32 identity | -2.58 [-7.02, +1.86] | +12.16 [+3.66, +20.16] | -14.74 [-23.85, -5.40] |
| Rotation minus shuffled rotations | +2.91 [-2.15, +7.69] | +7.33 [+2.82, +11.62] | -4.42 [-11.33, +2.52] |
| Rotation minus native cosine | -1.77 [-6.34, +2.61] | +6.17 [+1.68, +10.50] | -7.94 [-14.42, -1.44] |

Intervals use 10,000 paired, class-stratified bootstrap draws of the test groups. Within each draw, the shuffled control averages correctness across the 20 fixed maps. The rank-32 identity contrast isolates the added rotation within that projected space. The native contrast measures the effect of replacing native scoring with the whole calibration procedure. Both are retrospective estimates.

The repeated runs changed 0 archived native predictions for ProtST and 0 for Coatl‑1. The protein extraction took 292 seconds including model load and reached a 5.90 GB peak process footprint. The minimum reported system-wide free percentage was 43%. We reran all ProtST text projections without padding in 13 seconds after observing that padding changed short-prompt outputs. Inference used the Apple GPU and local model caches.

[Results, recalls and predictions by group](matched-rotation-results.json) · [Protein run log](protst-rotation-run.log) · [Text re-extraction log](protst-rotation-text.log) · [Reproduction commands](README.md)

## Composition and signed-margin audit

The same 320 calibration pairs, 445 support groups, and 876 historical test groups give 57.32% balanced accuracy for the joint rank-32 Coatl-1 rotation and 50.27% for shuffled pairing. With separate rank-32 PCAs, the composition target gives 61.10% against 58.04% for Coatl-1 embeddings. The Coatl-1 minus composition difference in matched-minus-shuffled gains is −2.78 points (95% CI −6.74 to +1.07). Regressing the measured composition out of CDS embeddings decreases the joint rotated score to 50.80%.

The original 384-nt readout has AUROC 0.475. Native zero-shot reaches 0.520 (95% CI 0.464–0.575), and a threshold chosen on development takes the test balanced accuracy to 50.77%. Rank-32 zero-shot without a map ranks the labels in the opposite direction overall (AUROC 0.417), while rotation gives 0.565. The fixed sign was retained.

Across 999 shuffled maps, the historical matched calibration has a one-sided permutation p-value of 0.022. The paired two-level interval refitting the matched and 20 shuffled maps on resampled calibration pairs and resampling test groups was +2.11 to +11.37 points. Ridge reached 56.18% and regularized CCA 59.80% in the few-shot comparison, with matched-capacity shuffled baselines. Length alone yielded 61.85% from CDS lengths and 62.55% from text lengths via fixed supervised linear probes. All length-stratum counts and metrics are reported.

[Historical metrics and controls](supplementary/audit/historical.json) · [AUROC intervals](supplementary/audit/auc-intervals.json) · [Five-depth AUROC](supplementary/audit/multilayer-margins.json) · [Two-level bootstrap](supplementary/audit/calibration-bootstrap.json) · [Audit inventory](supplementary/audit/README.md)

### Coatl-1 with amino-acid inputs

We kept the checkpoint, block, calibration and evaluation groups fixed and replaced each coding sequence with its complete translated protein.

| Mode, score | Protein native | Protein rank-32 identity | Protein matched | Protein shuffled | Protein minus CDS, matched pp [95% CI] |
| --- | ---: | ---: | ---: | ---: | ---: |
| Few-shot accuracy | 51.64% | 47.25% | 68.07% | 48.45% | +10.75 [+6.15, +15.55] |
| Few-shot AUROC | 0.662 | 0.487 | 0.760 | 0.479 | — |
| Zero-shot accuracy | 49.14% | 41.09% | 60.89% | 48.42% | +4.80 [-1.52, +11.16] |
| Zero-shot AUROC | 0.500 | 0.365 | 0.644 | 0.469 | — |

The fixed all-support linear probe on Coatl-1 proteins reached 84.19% balanced accuracy and AUROC 0.920.

[Protein transfer, linear probe metrics and margins](supplementary/audit/linear-probes.json).

### Prospectively registered secreted-versus-cytosolic property

We used 120 support groups and 222 evaluation groups, selected from independent components with no link to the historical cohort. Calibration reused the frozen historical 320 anchors. [Public protocol and immutable revision](https://gist.github.com/EbrahimAbdelwahed/b3fc82a9e46eac6785ddbb3d93f42e37/25d7aac8ebf412aa05ca1fe50630e6cad8693124).

| Confirmation arm | Matched accuracy | Shuffled accuracy | Matched AUROC | Matched − shuffled, pp [95% CI] |
| --- | ---: | ---: | ---: | ---: |
| Coatl-1, joint PCA | 50.20% | 50.81% | 0.535 | -0.61 [-6.61, +5.32] |
| Coatl-1, separate PCAs | 50.95% | 50.72% | 0.553 | +0.23 [-5.57, +5.88] |
| Composition, separate PCAs | 58.22% | 52.67% | 0.610 | +5.55 [+1.08, +10.02] |

The joint Coatl-1 native score was 50.00%. The primary matched-minus-shuffled interval spans zero. The separate-PCA difference in gains (Coatl-1 minus composition) was -5.32 [-10.84, +0.11] points. The within-CDS probe reached 56.31%, below the prespecified 70% readability gate. The supervised composition probe reached 71.17%. The new evaluation therefore gives no confirmation of the pairing effect for Coatl-1 and leaves the broader encoder-level question open. The composition comparator itself carries signal on the new property.

[Confirmation results and provenance](supplementary/audit/confirmation/results.json).
