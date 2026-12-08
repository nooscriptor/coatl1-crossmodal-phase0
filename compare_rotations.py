"""Use identical label-free paired calibration to evaluate ProtST and Coatl-1."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from compare_protst import BOOTSTRAP_DRAWS, BOOTSTRAP_SEED, correctness, paired_interval, summarize
from rotation import N_SHUFFLE, RANK, SHUFFLE_SEED, calibrate, normalize

HERE = Path(__file__).resolve().parent


def validate_ids(left, right, test):
    if list(left) != list(right) or len(set(left)) != len(left) or len(set(test)) != len(test):
        raise ValueError("Calibration IDs must be unique and identically ordered, and test IDs unique")
    if set(left) & set(test):
        raise ValueError("Calibration and test IDs overlap")


def rotation_scores(anchor_text, anchor_sequence, reference, test_sequence, rank=RANK):
    anchor_text, anchor_sequence, reference, test_sequence = (
        np.asarray(matrix, dtype=np.float64) for matrix in (anchor_text, anchor_sequence, reference, test_sequence)
    )
    if not all(np.isfinite(matrix).all() for matrix in (anchor_text, anchor_sequence, reference, test_sequence)):
        raise ValueError("All vectors must be finite")
    project, maps = calibrate(anchor_text, anchor_sequence, rank=rank)
    text, sequence = project(reference, test_sequence)
    predictions = np.einsum("nd,adf,qf->aqn", text, maps, sequence, optimize=True).argmax(axis=2)
    return {
        "native": (normalize(test_sequence) @ normalize(reference).T).argmax(axis=1),
        "projected": predictions[0],
        "rotated": predictions[1],
        "shuffled": predictions[2:].T,
    }


def estimate(diff, labels):
    return {"difference": float((diff[labels == 0].mean() + diff[labels == 1].mean()) / 2),
            "ci95": paired_interval(diff, labels)}


def compare():
    cohort = HERE / "cohort.jsonl"
    digest = sha256(cohort.read_bytes()).hexdigest()
    rows = [json.loads(line) for line in cohort.read_text().splitlines()]
    by_id = {row["id"]: row for row in rows}
    eligible = {row["id"] for row in rows if row["split"] == "test" and row["protst_eligible"]}
    eligible_calibration = {row["id"] for row in rows if row["source_role"] == "calibration"
                            and row["protst_eligible"]}
    old_protst = json.loads((HERE / "protst-results.json").read_text())["results"]["test"]["names"]["predictions"]
    old_coatl = json.loads((HERE / "coatl-zero-shot.json").read_text())["results"]["protst_matched_test"]["native_predictions"]
    with np.load(HERE / "protst-rotation-vectors.npz") as protst, np.load(HERE / "coatl-rotation-vectors.npz") as coatl:
        test_ids = protst["test_ids"].tolist()
        anchor_ids = protst["anchor_ids"].tolist()
        validate_ids(anchor_ids, coatl["anchor_ids"].tolist(), test_ids)
        if set(eligible) != set(test_ids) or test_ids != coatl["test_ids"].tolist():
            raise ValueError("Frozen test IDs must match both vector files in the same order")
        if len(anchor_ids) != 283 or not set(anchor_ids) <= eligible_calibration:
            raise ValueError("The fixed common calibration cohort was not used")
        if {by_id[key]["group"] for key in test_ids} & {by_id[key]["group"] for key in anchor_ids}:
            raise ValueError("Calibration and test groups overlap")
        label_by_id = {key: by_id[key]["label"] for key in test_ids}
        labels = np.asarray(list(label_by_id.values()))
        results, gains = {}, {}
        for name, vectors, archived in (("protst", protst, old_protst), ("coatl", coatl, old_coatl)):
            metadata = json.loads(str(vectors["metadata"]))
            if metadata["cohort_sha256"] != digest or metadata["prompts"] != ["Mitochondrion", "Nucleus"]:
                raise ValueError("Cohort or test references differ")
            predictions = {arm: dict(zip(test_ids, values.tolist(), strict=True))
                           for arm, values in rotation_scores(*(vectors[key] for key in
                               ("anchor_text", "anchor_sequence", "reference", "test_sequence"))).items()}
            hits = {arm: correctness(pred, label_by_id) for arm, pred in predictions.items()}
            gains[name] = {f"rotated_minus_{arm}": hits["rotated"] - hits[arm]
                           for arm in ("native", "projected", "shuffled")}
            results[name] = {
                "metadata": metadata,
                "native_disagreements_with_archived_run": sum(
                    predictions["native"][key] != archived[key] for key in test_ids),
                "metrics": {arm: summarize(values, labels, sum(row["split"] == "test" for row in rows))
                            for arm, values in hits.items()},
                "gains": {arm: estimate(values, labels) for arm, values in gains[name].items()},
                "predictions": predictions,
            }
    return {
        "cohort_sha256": digest, "rank": RANK, "shuffle_count": N_SHUFFLE,
        "shuffle_seed": SHUFFLE_SEED, "bootstrap_seed": BOOTSTRAP_SEED,
        "bootstrap_draws": BOOTSTRAP_DRAWS, "interval": "95% percentile, paired by group, class stratified",
        "anchor_count": len(anchor_ids), "test_count": len(test_ids), "anchor_ids": anchor_ids,
        "results": results,
        "protst_minus_coatl_gains": {arm: estimate(gains["protst"][arm] - gains["coatl"][arm], labels)
                                     for arm in gains["protst"]},
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    result = compare()
    with args.out.open("x") as output:
        json.dump(result, output, indent=2)
        output.write("\n")
