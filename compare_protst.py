"""Recompute coverage, recalls and paired differences on the frozen cohort."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


BOOTSTRAP_SEED = 20261208
BOOTSTRAP_DRAWS = 10000
HERE = Path(__file__).resolve().parent


def correctness(predictions, labels):
    if predictions.keys() != labels.keys():
        raise ValueError(f"Prediction IDs differ: {len(labels.keys() - predictions.keys())} missing, "
                         f"{len(predictions.keys() - labels.keys())} unexpected")
    predicted = np.asarray([predictions[key] for key in labels])
    observed = np.asarray(list(labels.values()))
    if not np.isin(predicted, (0, 1)).all():
        raise ValueError("Invalid prediction class")
    if predicted.ndim == 1:
        return (predicted == observed).astype(float)
    return (predicted == observed[:, None]).mean(axis=1)


def paired_interval(diff, labels):
    diff, labels = np.asarray(diff), np.asarray(labels)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    distribution = np.zeros(BOOTSTRAP_DRAWS)
    for label in (0, 1):
        values = diff[labels == label]
        draws = rng.integers(len(values), size=(BOOTSTRAP_DRAWS, len(values)))
        distribution += values[draws].mean(axis=1) / 2
    return np.quantile(distribution, (0.025, 0.975)).tolist()


def summarize(hits, labels, total):
    recall = {k: float(hits[labels == k].mean()) for k in (0, 1)}
    return {"n": len(labels), "eligible_n": len(labels), "historical_n": total,
            "eligible_coverage": 1.0, "historical_coverage": len(labels) / total,
            "class_counts": np.bincount(labels, minlength=2).tolist(), "recall": recall,
            "balanced_accuracy": sum(recall.values()) / 2}


def compare(cohort_path, protst_path, coatl_path):
    protst = json.loads(protst_path.read_text())
    coatl = json.loads(coatl_path.read_text())
    cohort = cohort_path.read_bytes()
    cohort_digest = sha256(cohort).hexdigest()
    if protst["cohort_sha256"] != cohort_digest or protst["smoke"]:
        raise ValueError("Expected complete predictions for the frozen cohort")
    rows = [json.loads(line) for line in cohort.splitlines()]
    if len({r["id"] for r in rows}) != len(rows) or len({r["group"] for r in rows}) != len(rows):
        raise ValueError("The frozen data must have one row per ID and group")
    all_metrics = {}
    all_differences = {}
    for split in ("development", "test"):
        subset = [r for r in rows if r["split"] == split]
        label_by_id = {r["id"]: r["label"] for r in subset if r["protst_eligible"]}
        labels = np.asarray(list(label_by_id.values()))
        predictions = {
            f"protst_{name}": protst["results"][split][name]["predictions"]
            for name in ("names", "structured")
        }
        if split == "test":
            matched = coatl["results"]["protst_matched_test"]
            if matched["selected"] != "name" or coatl["formats"]["name"] != protst["prompts"]["names"]:
                raise ValueError("The class-name prompts differ")
            if {len(p) for p in matched["shuffled_predictions"].values()} != {20}:
                raise ValueError("Expected 20 shuffled fits per test group")
            predictions.update({
                "coatl_native": matched["native_predictions"],
                "coatl_rank32": matched["pca_predictions"],
                "coatl_rotated": matched["aligned_predictions"],
                "coatl_shuffled": matched["shuffled_predictions"],
            })
        hits = {name: correctness(pred, label_by_id) for name, pred in predictions.items()}
        metrics = {name: summarize(value, labels, len(subset)) for name, value in hits.items()}
        if split == "test":
            expected = {
                "coatl_native": matched["direct"]["name"]["balanced_accuracy"],
                "coatl_rank32": matched["direct_pca"]["balanced_accuracy"],
                "coatl_rotated": matched["aligned"]["balanced_accuracy"],
                "coatl_shuffled": matched["shuffled_mean"],
            }
            for name, value in expected.items():
                if not np.isclose(metrics[name]["balanced_accuracy"], value, atol=1e-12, rtol=0):
                    raise ValueError(f"Archived Coatl-1 metric does not reproduce: {name}")
        all_metrics[split] = metrics
        pairs = [("protst_structured", "protst_names")]
        if split == "test":
            pairs.extend(("protst_names", name) for name in hits if name.startswith("coatl_"))
        all_differences[split] = {
            f"{left}_minus_{right}": {
                "balanced_accuracy_difference": metrics[left]["balanced_accuracy"] - metrics[right]["balanced_accuracy"],
                "ci95": paired_interval(hits[left] - hits[right], labels),
            }
            for left, right in pairs
        }
    return {
        "cohort_sha256": cohort_digest, "protst_results_sha256": sha256(protst_path.read_bytes()).hexdigest(),
        "coatl_results_sha256": sha256(coatl_path.read_bytes()).hexdigest(), "class_names": ["Mitochondrion", "Nucleus"],
        "bootstrap": {"seed": BOOTSTRAP_SEED, "draws": BOOTSTRAP_DRAWS, "stratified": True, "unit": "group",
                      "interval": "95% percentile, pointwise", "shuffled": "mean correctness across 20 fixed fits"},
        "metrics": all_metrics, "differences": all_differences,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    output = compare(HERE / "cohort.jsonl", HERE / "protst-results.json", HERE / "coatl-zero-shot.json")
    with args.out.open("x") as handle:
        json.dump(output, handle, indent=2)
        handle.write("\n")
