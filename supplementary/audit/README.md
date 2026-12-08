# Coatl-1 localization audit

[Historical audit protocol](PROTOCOL.md) · [Prospective confirmation protocol](CONFIRMATION.md) · [Public registration and immutable revision](confirmation/registration.json).

The historical audit reuses the already-opened 876-group test. Its composition comparator is aligned from text using the same paired source groups and support draws as the encoder. It includes a like-for-like projection using a separate rank-32 PCA per modality. AUROC uses signed mitochondrial-minus-nuclear scores. Reported CIs and shuffle distributions are paired by evaluation group unless the description says the calibration pairs are also resampled.

## Evidence

| Artifact | Contents |
| --- | --- |
| [historical.json](historical.json) and `historical.npz` | Matched, direct and shuffled arms, composition and residuals, ridge, CCA, 999 permutations, length strata and individual score margins |
| [archived-margins.json](archived-margins.json) and `archived-margins.npz` | AUROC and signed margins for the original block-20 384-nt and full-CDS readouts |
| [multilayer-margins.json](multilayer-margins.json) and `multilayer-margins.npz` | All five depths and two lengths, plus the 283-pair Coatl/ProtST class-name runs |
| [protst-prompt-margins.json](protst-prompt-margins.json) | CPU and MPS prompt measurements at fixed protein vectors |
| [protst-cpu-rotation.json](protst-cpu-rotation.json) | ProtST rotation fitted on 283 CPU text projections with paired Coatl-1 comparison |
| [auc-intervals.json](auc-intervals.json) | Selected group-bootstrap intervals for margin AUROC |
| [length-controls.json](length-controls.json) | Composition without length and Coatl-1 residualized on length |
| [native-threshold.json](native-threshold.json) | Development-only threshold selection and historical-test evaluation |
| [calibration-bootstrap.json](calibration-bootstrap.json) | Uncertainty with resampled alignment pairs and test groups, refitting all 20 shuffled maps per draw |
| [linear-probes.json](linear-probes.json) and `linear-probes.npz` | Coatl-1 protein transfer and linear probes trained on 445 supports |
| [confirmation/registration.json](confirmation/registration.json) | Timestamp and immutable public protocol revision |
| [confirmation/results.json](confirmation/results.json) and `confirmation/results.npz` | Prospective cohort estimates and margins |

## Reproduce the historical audit

Run from the workspace root with the pinned Coatl-1 Python and the original validated cache shards. The additional wheel versions are in `requirements.txt`. We installed them into a temporary Python path without changing the existing environment. Feature extraction requires the cached Coatl-1 revision and MiniLM checkpoint, `sentence-transformers/all-MiniLM-L6-v2@1110a243fdf4706b3f48f1d95db1a4f5529b4d41`. All models run offline in the pinned environment.

```sh
a=publication-v0.1/supplementary/audit
coatl_python=runs/ac61764a-448a-4234-901a-251d27effa0c/.venv/bin/python
"$coatl_python" -m pip install --no-deps --target /tmp/coatl-audit-deps -r "$a/requirements.txt"
export PYTHONPATH=/tmp/coatl-audit-deps
export VECLIB_MAXIMUM_THREADS=4 OPENBLAS_NUM_THREADS=2
"$coatl_python" -B -m unittest discover -s "$a" -v
"$coatl_python" -B "$a/run_audit.py" --robustness --out "$a/historical.json"
"$coatl_python" -B "$a/archived_margins.py"
"$coatl_python" -B "$a/multilayer_margins.py"
HF_HUB_OFFLINE=1 "$coatl_python" -B "$a/protst_prompt_margins.py"
HF_HUB_OFFLINE=1 "$coatl_python" -B "$a/protst_cpu_rotation.py"
"$coatl_python" -B "$a/auc_intervals.py" > "$a/auc-intervals.json"
"$coatl_python" -B "$a/native_threshold.py"
"$coatl_python" -B "$a/length_controls.py"
"$coatl_python" -B "$a/calibration_bootstrap.py"
HF_HUB_OFFLINE=1 "$coatl_python" -B "$a/embed_audit.py" --views minilm --out "$a/local-vectors"
"$coatl_python" -B "$a/probes.py" --vectors "$a/local-vectors" --out "$a/linear-probes-early.json"
"$coatl_python" -B "$a/historical_proteins.py" prepare
HF_HUB_OFFLINE=1 "$coatl_python" -B "$a/embed_audit.py" --cohort "$a/protein-source-test.jsonl" --views protein --out "$a/local-vectors-source-test"
"$coatl_python" -B "$a/historical_proteins.py" score
"$coatl_python" -B "$a/plot_audit.py"
```

Use new output paths or run from a clean copy. Before running the early probes in a clean reproduction, ensure their input cache contains MiniLM only. The original extraction initially included development proteins, so the final run reused the 1,178 completed calibration, support and test vectors. In a clean reproduction, `prepare` can start without the previous protein cache. The `embed_audit.py` caches are restartable. They are kept on the Mac and omitted from the release checksum inventory because the delivered score margins are sufficient to audit the reported metrics.

## Confirmation

`build_confirmation.py` reconstructs the cohort from the local Swiss-Prot/MANE records and MMseqs2. Keep the three original locked manifests and `registration.json`. The external record contains the protocol and SHA-256 commitments, with group-level data stored locally. Inference uses only `inputs.jsonl`. Once the two complete caches exist, `score_confirmation.py` validates the commitments before reading the test labels and writes a new score file.

```sh
HF_HUB_OFFLINE=1 "$coatl_python" -B "$a/embed_audit.py" --cohort "$a/confirmation/inputs.jsonl" --views text cds --out "$a/confirmation/vectors"
"$coatl_python" -B "$a/score_confirmation.py"
```
