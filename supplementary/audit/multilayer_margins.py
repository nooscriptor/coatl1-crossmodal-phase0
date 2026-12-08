"""Audit signed margins for the archived five-block and matched ProtST arms."""
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np

from run_audit import (HERE, RELEASE, ROOT, evaluate_margins, project, score_maps, supports)
from cohort import fit_partition, read
from procrustes import identity_order
from score import LAYERS, evaluation_bank, matrix, normalize

def measures(values, labels):
    return {arm: {k: v for k, v in evaluate_margins(score, labels).items() if not k.startswith("per_")}
            for arm, score in values.items()}

def historical():
    base = ROOT / "runs/fase0-cds-intera/local"
    rows = read(base / "cohort.json")
    fit, support = fit_partition(identity_order([row for row in rows if row["split"] == "source"]))
    test = identity_order([row for row in rows if row["split"] == "test"])
    source_y, labels = [np.array([row["label"] for row in records]) for records in (support, test)]
    cache, _ = evaluation_bank(SimpleNamespace(cache=sorted((base / "attempt-3/shards").glob("*.npz")),
        bridge_cache=sorted((base / "resume/shards").glob("*.npz")), bridge_profile=base / "resume/profile-bridge.json",
        split="test"), rows)
    n, m = len(fit), len(support)
    sup, tst = slice(n, n + m), slice(n + m, None)
    all_scores = {}
    stats = {}
    for layer in LAYERS:
        print(f"Margins for block {layer}", flush=True)
        vectors = matrix(fit + support + test, ("text", "dna", "full"), cache, layer)
        stats[str(layer)] = {}
        for view in ("dna", "full"):
            text, sequence = vectors["text"], vectors[view]
            x, z = project(text, sequence, n, True)
            values = score_maps(x[:n], z[:n], supports(x[sup], source_y), z[tst])
            source_text = text - text[sup].mean(0)
            seq = sequence - sequence[sup].mean(0)
            refs = supports(source_text[sup], source_y)
            values["centered_native"] = (refs[:, 0] - refs[:, 1]) @ normalize(seq[tst]).T
            stats[str(layer)][view] = measures(values, labels)
            all_scores.update({f"{layer}_{view}_{arm}": v.astype(np.float32) for arm, v in values.items()})
    return stats, {"ids": np.array([row["id"] for row in test]), "labels": labels, **all_scores}

def matching():
    rows = [json.loads(line) for line in (RELEASE / "cohort.jsonl").read_text().splitlines()]
    targets = {row["id"]: row["label"] for row in rows if row["split"] == "test" and row["protst_eligible"]}
    result = {}
    for model in ("protst", "coatl"):
        with np.load(RELEASE / f"{model}-rotation-vectors.npz") as file:
            ids = file["test_ids"].tolist()
            assert set(ids) == set(targets)
            labels = np.array([targets[key] for key in ids])
            text, sequence, prompts, test = (file[key].astype(float) for key in
                                              ("anchor_text", "anchor_sequence", "reference", "test_sequence"))
            n = len(text)
            x, y = project(np.concatenate((text, prompts)), np.concatenate((sequence, test)), n, True)
            values = score_maps(x[:n], y[:n], x[n:][None], y[n:])
            r = normalize(prompts)
            values["native"] = ((r[0] - r[1]) @ normalize(test).T)[None]
            result[model] = measures(values, labels)
    return result

if __name__ == "__main__":
    stats, raw = historical()
    with (HERE / "multilayer-margins.json").open("x") as handle:
        json.dump({"historical": stats, "matched_283_pairs_prompt_names": matching()}, handle, indent=2)
        handle.write("\n")
    np.savez_compressed(HERE / "multilayer-margins.npz", **raw)
