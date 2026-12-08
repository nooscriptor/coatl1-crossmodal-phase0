"""Restrict the historical protein extraction to the calibration, support and test groups."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

from run_audit import (HERE, RELEASE, ROOT, RANK, archive, evaluate_margins, measure,
                       project, project_basis, score_maps, supports)
from probes import linear_probe, vector_cache
from score import normalize, stratified_interval

SCOPE = HERE / "protein-source-test.jsonl"
CACHE = HERE / "local-vectors-source-test"
OLD_CACHE = HERE / "local-vectors/protein"

def prepare():
    rows = (RELEASE / "cohort.jsonl").read_text().splitlines()
    selected_lines = [line for line in rows if json.loads(line)["split"] != "development"]
    records = [json.loads(line) for line in selected_lines]
    assert len(records) == 1641
    selected = {row["id"] for row in records}
    with SCOPE.open("x") as stream:
        stream.write("\n".join(selected_lines) + "\n")

    prior = sha256((RELEASE / "cohort.jsonl").read_bytes()).hexdigest()
    retained = {}
    if OLD_CACHE.is_dir():
        meta = json.loads((OLD_CACHE / "identity.json").read_text())
        if meta["cohort"] != prior or meta["smoke"] or meta["view"] != "protein":
            raise ValueError("The previous cache has the wrong provenance")
        for file in sorted(OLD_CACHE.glob("chunk-*.npz")):
            with np.load(file) as data:
                for key, vector in zip(data["ids"], data["vectors"], strict=True):
                    if key not in selected:
                        continue
                    if key in retained:
                        raise ValueError("Historical cache contains duplicate group IDs")
                    retained[key] = vector

    sys.path.insert(0, str(ROOT / "runs/cinque-fonti"))
    from embed_text import restore, OLD
    tokenizer = restore.CoatlTokenizer.from_pretrained(OLD / "raw/coatl", local_files_only=True)
    identity = {"cohort": sha256(SCOPE.read_bytes()).hexdigest(), "view": "protein",
                "revision": restore.REVISION, "device": "mps", "smoke": False,
                "maximum_tokens": max(len(restore.encode(row["protein"], tokenizer)) for row in records)}
    path = CACHE / "protein"
    path.mkdir(parents=True)
    (path / "identity.json").write_text(json.dumps(identity, indent=2) + "\n")
    for start in range(0, len(retained), 64):
        ids = list(retained)[start:start + 64]
        np.savez_compressed(path / f"chunk-{start // 64:04d}.npz",
                            ids=np.asarray(ids), vectors=np.stack([retained[k] for k in ids]))
    (CACHE / "reuse.json").write_text(json.dumps({"original_cohort": prior, "scope": identity["cohort"],
        "prior_groups_reused": len(retained), "required_groups": len(records)}, indent=2) + "\n")
    print(f"Retained {len(retained)} of {len(records)} necessary vectors", flush=True)

def score():
    fit, support, test, _, cached = archive()
    rows = fit + support + test
    n, m = len(fit), len(support)
    sup, tst = slice(n, n + m), slice(n + m, None)
    source_y, target_y = (np.array([r["label"] for r in part]) for part in (support, test))
    ids = [row["id"] for row in rows]
    protein = vector_cache(CACHE / "protein", sha256(SCOPE.read_bytes()).hexdigest(), ids)
    with np.load(RELEASE / "coatl-rotation-vectors.npz") as original:
        prompts = original["reference"]
    with np.load(HERE / "linear-probes-early.npz") as partial:
        raw = {name: partial[name] for name in partial.files}
    if not np.array_equal(raw["ids"], ids[n+m:]) or not np.array_equal(raw["labels"], target_y):
        raise ValueError("Test order differs from the earlier linear probes")
    result = json.loads((HERE / "linear-probes-early.json").read_text())
    result["protein_scope"] = json.loads((CACHE / "reuse.json").read_text())
    f = normalize(protein)
    raw["protein"] = linear_probe(f[sup], source_y, f[tst], target_y)
    result["linear_probe"]["protein"] = {k: v for k, v in evaluate_margins(raw["protein"], target_y).items()
                                           if not k.startswith("per_")}
    text = cached["text"][:len(rows)]
    x, y = project(text, protein, n, True)
    a, b = text[:n], protein[:n]
    basis = project_basis(np.concatenate((a - a.mean(0), b - b.mean(0))), RANK)
    refs = np.concatenate((supports(x[sup], source_y), ((prompts - a.mean(0)) @ basis)[None]))
    margins = score_maps(x[:n], y[:n], refs, y[tst])
    native = np.concatenate((supports(text[sup], source_y), normalize(prompts)[None]))
    margins["native"] = (native[:, 0] - native[:, 1]) @ f[tst].T
    result["protein_transfer"] = {}
    with np.load(HERE / "historical.npz") as historical:
        assert np.array_equal(historical["ids"], raw["ids"])
        for mode, region in (("few_shot", slice(None, -1)), ("zero_shot", slice(-1, None))):
            metrics, observations = measure({name: values[..., region, :] for name, values in margins.items()}, target_y)
            cds = evaluate_margins(historical["coatl_joint_matched"][region], target_y)
            delta = observations["matched"]["per_group_correctness"] - cds["per_group_correctness"]
            metrics["matched_protein_minus_cds"] = {"delta": float(
                (delta[target_y == 0].mean() + delta[target_y == 1].mean()) / 2),
                "ci95": stratified_interval(delta, target_y)}
            result["protein_transfer"][mode] = metrics
    raw.update({"protein_" + key: values for key, values in margins.items()})
    with (HERE / "linear-probes.json").open("x") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    np.savez_compressed(HERE / "linear-probes.npz", **raw)

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("phase", choices=("prepare", "score"))
    args = cli.parse_args()
    (prepare if args.phase == "prepare" else score)()
