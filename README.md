# Coatl-1 · text-to-DNA transfer, Phase 0 benchmark and audit (v0.1)

The benchmark tests whether class references derived from text classify held-out human coding sequences by the localization of their protein product. The two classes are mitochondrion and nucleus. The evaluation follows the similarity-based classification setup of [ProtST on DeepLoc](https://proceedings.mlr.press/v202/xu23t/xu23t.pdf), with a separate calibration track and a matched amino-acid baseline.

## Findings at a glance

Every number below is listed with its source file and status in [NUMBERS.md](NUMBERS.md). PRE = pre-registered; POST-F = post-hoc, frozen before scoring; EXPL = exploratory.

| Analysis | Result | Status |
| --- | --- | --- |
| Text prototypes → DNA, native embeddings, 384 nt, block 20, 876 test genes | 48.83% vs 49.91% with permuted labels; gain −1.08 pp [−2.31, +0.22], below the +5 pp threshold | PRE |
| Label-free orthogonal rotation on 320 text–DNA pairs, full CDS, block 40 | 57.32% vs 50.27% with shuffled pairs; +7.05 pp [+2.66, +11.19] | POST-F |
| Same rotation from text to nucleotide composition (k-mers, codons, GC, length) | 61.10%, at least as high as the CDS embeddings (58.04%) at equal projection; CDS embeddings with composition regressed out: 50.80% | EXPL |
| Same checkpoint and rotation with the translated protein | 68.07%; protein − CDS +10.75 pp [+6.15, +15.55] | EXPL |
| Confirmation on a new property (secreted vs cytosolic, 222 new genes), protocol published before scoring | rotation − shuffled −0.61 pp [−6.61, +5.32]; the CDS readability gate (70%) was not met (56.31%), so this null is weakly informative; composition gained +5.55 pp [+1.08, +10.02] | PRE |
| ProtST-ESM-1b reference, 759 genes, class names, CPU text encoder | 69.46% (an earlier 57.15% came from an unstable unpadded MPS text path) | EXPL |

On the historical task, the rotation's gain on DNA is not distinguishable from what sequence composition provides, while the protein view of the same checkpoint carries much more of the signal. Where in the model and in which sequence view to measure is the open question, and it deserves further exploration: a task where the DNA view is readable (≥70% within modality), balanced classes, a larger confirmation set and a composition control fixed in advance.

## Data

`cohort.jsonl` is the historical Coatl-1 cohort prepared from [UniProtKB/Swiss-Prot 2026_04](https://sparql.uniprot.org/.well-known/void) functional descriptions and experimentally supported localizations and [MANE Select GRCh38 v1.5](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/) coding sequences. Credit the UniProt Consortium and retain [UniProt attribution and CC BY 4.0 terms](https://www.uniprot.org/help/license) for the adapted annotations. The data contain accession identifiers, groups, partitions, labels, cleaned functional text, full CDS, translated protein, sequence digests and evidence codes. Labels are 0 for mitochondrion and 1 for nucleus. The historical test labels are included for reproduction. The prospective secreted-versus-cytosolic evaluation has a separate [publicly timestamped protocol](https://gist.github.com/EbrahimAbdelwahed/b3fc82a9e46eac6785ddbb3d93f42e37/25d7aac8ebf412aa05ca1fe50630e6cad8693124).

The source partition marks 320 calibration groups separately from the support pool. Calibration uses their paired views. The text and DNA classifiers use labeled examples from the remaining source pool. The original task uses 16 supports per class and 20 seeds. The exploratory ProtST comparison uses the translated protein on groups of at most 1,022 residues. It retains 466 development groups and 759 historical test groups. In the test subset there are 114 mitochondrial and 645 nuclear groups. Cohort construction: Swiss-Prot entries with experimental (ECO:0000269) localization to exactly one of the two compartments, function text cleaned of compartment terms, names and identifiers, MANE Select CDS with exact translation, and homology grouping with MMseqs2 (≥30% identity, ≥80% coverage). census, split counts, leakage checks and the text audit are in [supplementary/cohort-construction](supplementary/cohort-construction/).

## Evaluation

- The zero-shot track uses two natural-language class references. The primary comparison uses the class names Mitochondrion and Nucleus for both models. Evaluate the structured ProtST prompt separately, without selecting a prompt on the historical test.
- For Coatl-1, report direct cosine similarity in native space, direct cosine within a shared rank-32 projection, orthogonal Procrustes estimated without task labels, and the mean of 20 fits with pairings permuted. Keep the same groups and text for each arm.
- ProtST-ESM-1b takes the matching amino-acid sequence and uses the joint checkpoint's protein and text projections. Report it as a protein-input reference. Re-score Coatl-1 on the identical subset for the comparison.
- Report balanced accuracy, class recalls, coverage and paired intervals on exactly the same groups. The 95% percentile bootstrap resamples groups within each class, sharing draws across methods. Shuffled-pair fits contribute mean correctness per group across the 20 fixed fits. Report the full Coatl-1 cohort separately.

See [RESULTS.md](RESULTS.md) for scores and artifact links.

## Environment

The benchmark uses the [pinned Coatl-1 environment](supplementary/preregistration/requirements.lock.txt) with Python 3.13, Torch 2.8.0 and Transformers 4.57.1. ProtST inference uses float32 on Apple MPS (M1 Pro, 14 GPU cores, 16 GiB unified memory). The [ProtST checkpoint](https://huggingface.co/mila-intel/ProtST-esm1b/tree/e8f6eb2) and the two tokenizers are separate runtime dependencies. SHA-256 of the checkpoint weight file is `c28e06b09d10277ef24cccfb72d8189b7125288c01afb661bb8b5dfb432682e1`. Full revision hashes are in the runner and prediction output. The [run log](protst-run.log) records the macOS and hardware versions, elapsed time, memory pressure samples and swap usage.

## Layout and scope

- `cohort.jsonl`, predictions, vectors and comparison outputs: this directory.
- `NUMBERS.md`: every reported number with its status (pre-registered, post-hoc frozen, exploratory) and source file.
- `supplementary/audit/`: the composition, readout and protein audit and the prospective confirmation, with their own [README](supplementary/audit/README.md).
- `supplementary/preregistration/`: protocol v0.4, the freeze whose digest it matches, and the pinned environment.
- `supplementary/phase0/`, `supplementary/phase0b/`: aggregate test metrics, opening records and the full-CDS freeze.
- `supplementary/multilayer/`: aggregate results of the rotation reanalysis across blocks, the rotation freeze and the RefSeq comparison.
- `supplementary/reanalysis/`: the reanalysis protocol v0.7.

Protocol and reanalysis documents are in Italian, as written at the time; their digests are part of the record, so they are released unchanged. The additional text-source pilots and their inputs are outside this release.

`compare_protst.py` and `compare_rotations.py` need only NumPy and regenerate `protst-comparison.json` and `matched-rotation-results.json` byte for byte from the released files. `rotation.py` holds the calibration code. `run_protst.py` needs the pinned ProtST checkpoint. `run_coatl_zero_shot.py` and `export_cohort.py` need the Coatl-1 weights at the pinned revision ([Recension/Coatl-1](https://huggingface.co/Recension/Coatl-1/tree/f479fd5eee0bde941bcf6ba5b76d3cc308556dd4)) and the original extraction workspace, which is not part of this release; the vectors they produced are released.

## License and attribution

Code is released under the MIT License. Data derived from UniProtKB are released under CC BY 4.0, as required by the [UniProt license](https://www.uniprot.org/help/license); credit the UniProt Consortium. MANE Select sequences come from NCBI RefSeq. Coatl-1 is distributed by Recension under Apache-2.0 and ProtST-ESM-1b by its authors; neither model is redistributed here. See [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff).

Verify the release with `shasum -a 256 -c SHA256SUMS` from this directory. The checksums cover every file in this repository. Embedding caches of the audit are kept locally and are not included; the released score margins are enough to check the reported metrics. From this repository root, `python -m unittest discover -v` runs the release tests and `python compare_rotations.py --out /tmp/matched.json` regenerates the matched-calibration results with NumPy only. The commands below assume the release sits at `publication-v0.1/` inside the original workspace. From a workspace root with a fresh copy of the inputs, run the reference as follows. The output files must be new.

```sh
coatl_python=runs/ac61764a-448a-4234-901a-251d27effa0c/.venv/bin/python
"$coatl_python" -B -m unittest discover -s publication-v0.1 -v
"$coatl_python" -B publication-v0.1/run_protst.py --device mps --batch-size 2 --smoke --out /tmp/protst-smoke.json
"$coatl_python" -B publication-v0.1/run_protst.py --device mps --batch-size 2 --out publication-v0.1/protst-results.json
"$coatl_python" -B publication-v0.1/compare_protst.py --out publication-v0.1/protst-comparison.json
```

The ProtST runner evaluates the class-name and structured prompts on the same sequences and saves predictions by ID for paired scoring. The smoke run uses the shortest and longest example of each class in each split. By default the runner reads local model caches. Add `--download` to the smoke command on a network-enabled Mac to populate them. The full run used `HF_HUB_OFFLINE=1` after downloading the dependencies.

To regenerate Coatl-1 zero-shot predictions on the full and matched cohorts, run `run_coatl_zero_shot.py --out PATH` with the pinned workspace environment and local Coatl-1 weights on Apple MPS. The output path must be new. All archived Coatl-1 metrics and predictions reproduced exactly when the rank-32 direct and 20 shuffled-pair predictions were added.

## Matched calibration of both models

The follow-up fits each model on the same historical source pairs and uses only the class names at prediction time. Of the original 320 calibration pairs, 34 protein sequences exceed 1,022 residues and three additional descriptions exceed 512 ProtST text tokens including CLS. The remaining 283 pairs are used intact, in identical order. The 759 historical test groups are disjoint from these pairs. The follow-up reports native cosine, shared rank-32 projection, matched-pair rotation and 20 fixed shuffled rotations. Group-paired bootstrap intervals quantify the gain over the rank-32 identity and shuffled controls, the change from native cosine and the difference in gains between models.

```sh
coatl_python=runs/ac61764a-448a-4234-901a-251d27effa0c/.venv/bin/python
HF_HUB_OFFLINE=1 "$coatl_python" -B publication-v0.1/run_protst.py --device mps --rotation-vectors --smoke --out /tmp/protst-rotation-smoke.npz
HF_HUB_OFFLINE=1 "$coatl_python" -B publication-v0.1/run_protst.py --device mps --rotation-vectors --out publication-v0.1/protst-rotation-vectors.npz
"$coatl_python" -B publication-v0.1/run_coatl_zero_shot.py --match-calibration publication-v0.1/protst-rotation-vectors.npz --out publication-v0.1/coatl-rotation-vectors.npz
"$coatl_python" -B publication-v0.1/compare_rotations.py --out publication-v0.1/matched-rotation-results.json
```

These follow-up vectors are local caches used to reproduce the fit and to avoid repeating inference. ProtST pads protein inputs to multiples of 64 with an attention mask over the original residues and special tokens. Text is encoded one input at a time without padding, as in the direct benchmark. The optional `--reuse-proteins PATH` takes the protein vectors from a previous complete extraction for this cohort and recomputes only text vectors.

## Composition and signed-margin audit

See [the audit inventory and reproduction commands](supplementary/audit/README.md). Historical audits reuse the opened test. The additional property has its own publicly timestamped protocol and split.
