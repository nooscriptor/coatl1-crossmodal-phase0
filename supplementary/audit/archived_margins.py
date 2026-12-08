"""Recompute signed margins in the original prefix and full-CDS block-20 analyses."""
import json
from pathlib import Path

import numpy as np

from run_audit import HERE, ROOT, evaluate_margins
from procrustes import archive_cache
from analysis import BOOTSTRAP_SEED, SEEDS, normalize, prototypes, support_orders

def run():
    old = ROOT / "runs/ac61764a-448a-4234-901a-251d27effa0c"
    source = json.loads((old / "results/source-records.json").read_text())
    test = json.loads((old / "custody/test-records.json").read_text())
    src_y, test_y = [np.array([row["label"] for row in rows]) for rows in (source, test)]
    orders = list(support_orders(src_y))
    archive = {"test_ids": np.array([row["id"] for row in test]), "labels": test_y}
    results = {}
    for view, name in (("dna", "prefix_384"), ("full", "full_cds")):
        cache, _ = archive_cache(full=view == "full")
        raw = {f"{split}_{mode}": np.stack([cache[r["id"]][mode] for r in rows]).astype(float)
               for split, rows in (("source", source), ("test", test)) for mode in ("text", view)}
        supply, target = {}, {}
        for mode in ("text", view):
            center = raw["source_" + mode].mean(0)
            supply[mode] = normalize(raw["source_" + mode] - center)
            target[mode] = normalize(raw["test_" + mode] - center)
        results[name] = {}
        for a, b in (("text", view), (view, view), ("text", "text"), (view, "text")):
            values = []
            for seed, order in zip(SEEDS, orders, strict=True):
                selected = np.concatenate([part[:16] for part in order])
                assigned = src_y[selected]
                permuted = np.random.default_rng([seed, 16, BOOTSTRAP_SEED]).permutation(assigned)
                proto = [prototypes(supply[a][selected], labels) for labels in (assigned, permuted)]
                values.append([(p[0] - p[1]) @ target[b].T for p in proto])
            values = np.asarray(values).transpose(1, 0, 2)
            result = {}
            for mode, margin in zip(("true_labels", "shuffled_labels"), values, strict=True):
                stats = evaluate_margins(margin, test_y)
                result[mode] = {k: v for k, v in stats.items() if not k.startswith("per_")}
                archive[f"{name}_{a}_{b}_{mode}"] = margin
            results[name][f"{a}_to_{b}"] = result
    (HERE / "archived-margins.json").write_text(json.dumps(results, indent=2) + "\n")
    np.savez_compressed(HERE / "archived-margins.npz", **archive)

if __name__ == "__main__":
    run()
