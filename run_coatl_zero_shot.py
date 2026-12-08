"""Reproduce the Coatl-1 frozen zero-shot run from verified workspace caches."""
import argparse
from pathlib import Path
from types import SimpleNamespace
from hashlib import sha256
import json, sys, gc
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "runs/cinque-fonti"))
from embed_text import restore, pooled_outputs
from cohort import OLD, fit_partition, read
from score import evaluation_bank, matrix, normalize, balanced, stratified_interval
from procrustes import calibrate

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("--out", type=Path, required=True)
cli.add_argument("--match-calibration", type=Path, help="Reuse the exact calibration and test ordering from ProtST vectors")
args = cli.parse_args()

formats = {
    "name": ("Mitochondrion", "Nucleus"),
    "sentence": ("A protein located in the mitochondrion.", "A protein located in the nucleus."),
    "field": ("SUBCELLULAR LOCATION: Mitochondrion", "SUBCELLULAR LOCATION: Nucleus"),
}
device = torch.device("mps")
checkpoint = OLD / "raw/coatl"
tokenizer = restore.CoatlTokenizer.from_pretrained(checkpoint, local_files_only=True)
model = restore.load_model(checkpoint, device, torch.bfloat16)
vectors = {}
with torch.inference_mode():
    for name, descriptions in formats.items():
        if args.match_calibration and name != "name":
            continue
        encoded = [restore.encode(text, tokenizer) for text in descriptions]
        ids, mask = restore.batch_inputs(encoded, tokenizer.pad_token_id, device)
        vectors[name] = pooled_outputs(model, ids, mask)[40].cpu().numpy().astype(np.float64)
del model, ids, mask
gc.collect()
torch.mps.empty_cache()
print(f"{2 * len(vectors)} prompts encoded at block 40.", flush=True)
base = ROOT / "runs/fase0-cds-intera/local"
rows = read(base / "cohort.json")
config = SimpleNamespace(cache=sorted((base / "attempt-3/shards").glob("*.npz")),
    bridge_cache=sorted((base / "resume/shards").glob("*.npz")),
    bridge_profile=base / "resume/profile-bridge.json", split="test")
cache, _ = evaluation_bank(config, rows)
fit, _ = fit_partition([r for r in rows if r["split"] == "source"])
if args.match_calibration:
    with np.load(args.match_calibration) as reference:
        anchor_ids, test_ids = reference["anchor_ids"].tolist(), reference["test_ids"].tolist()
    cohort_file = Path(__file__).with_name("cohort.jsonl")
    release = {row["id"]: row for line in cohort_file.read_text().splitlines() if (row := json.loads(line))}
    fit_by_id = {r["id"]: r for r in fit}
    test_by_id = {r["id"]: r for r in rows if r["split"] == "test"}
    matched_fit = [fit_by_id[key] for key in anchor_ids]
    matched_test = [test_by_id[key] for key in test_ids]
    if len(anchor_ids) != 283 or len(test_ids) != 759 or not all(
        row["text"] == release[row["id"]]["text"] and row["full"] == release[row["id"]]["cds"]
        for row in matched_fit + matched_test
    ):
        raise ValueError("The Coatl-1 vectors differ from the frozen cohort")
    anchor = matrix(matched_fit, ("text", "full"), cache, 40)
    test = matrix(matched_test, ("full",), cache, 40)["full"]
    with args.out.open("xb") as output:
        np.savez_compressed(output, anchor_ids=anchor_ids, test_ids=test_ids,
                            anchor_text=anchor["text"], anchor_sequence=anchor["full"],
                            reference=vectors["name"], test_sequence=test,
                            metadata=json.dumps({"checkpoint": restore.REVISION, "block": 40,
                                "cohort_sha256": sha256(cohort_file.read_bytes()).hexdigest(),
                                "prompts": formats["name"]}))
    raise SystemExit(0)
anchor = matrix(fit, ("text", "full"), cache, 40)
project, maps = calibrate(anchor["text"], anchor["full"])
assert np.isfinite(np.stack(list(vectors.values()))).all()

def accuracy(hits, labels):
    return dict(balanced_accuracy=float(balanced(hits, labels)),
                recall=[float(np.mean(hits[labels == k])) for k in (0, 1)],
                ci95=list(stratified_interval(hits.astype(float), labels)))

results = {}
selected = None
for scope, split in (("development", "development"), ("test", "test"), ("protst_matched_test", "test")):
    group = [r for r in rows if r["split"] == split]
    if scope == "protst_matched_test":
        group = [r for r in group if len(r["full"]) // 3 - 1 <= 1022]
    dna = matrix(group, ("full",), cache, 40)["full"]
    labels = np.asarray([r["label"] for r in group])
    direct = {name: accuracy((normalize(dna) @ normalize(vec).T).argmax(axis=1) == labels, labels)
              for name, vec in vectors.items() if selected is None or name == selected}
    if selected is None:
        selected = max(direct, key=lambda n: direct[n]["balanced_accuracy"])
    text, cds = project(vectors[selected], dna)
    scores = np.einsum("nd,adf,qf->aqn", text, maps, cds, optimize=True)
    hits = scores.argmax(axis=2) == labels
    results[scope] = dict(split=split, count=len(group), class_counts=np.bincount(labels).tolist(),
        selected=selected, direct=direct, direct_pca=accuracy(hits[0], labels),
        aligned=accuracy(hits[1], labels),
        shuffled_mean=float(balanced(hits[2:].mean(axis=0), labels)),
        aligned_minus_shuffled_ci95=list(stratified_interval(hits[1]-hits[2:].mean(axis=0), labels)),
        native_predictions=dict(zip((r["id"] for r in group), (normalize(dna) @ normalize(vectors[selected]).T).argmax(axis=1).tolist(), strict=True)),
        aligned_predictions=dict(zip((r["id"] for r in group), scores[1].argmax(axis=1).tolist(), strict=True)))
    if scope == "protst_matched_test":
        ids = [r["id"] for r in group]
        results[scope]["pca_predictions"] = dict(zip(ids, scores[0].argmax(axis=1).tolist(), strict=True))
        results[scope]["shuffled_predictions"] = dict(zip(ids, scores[2:].argmax(axis=2).T.tolist(), strict=True))

with args.out.open("x") as output:
    json.dump({"checkpoint": restore.REVISION, "block": 40, "formats":formats, "results":results}, output, indent=2)
    output.write("\n")
