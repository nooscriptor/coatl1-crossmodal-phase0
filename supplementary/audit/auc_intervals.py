"""Stratified bootstrap for fixed signed-margin rankings."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 2026120807
DRAWS = 5000

def run(root):
    output = {}
    files = (
        ("historical.npz", {
            "coatl_native_zero": ("coatl_joint_native", slice(-1, None)),
            "coatl_rank32_zero": ("coatl_joint_direct", slice(-1, None)),
            "coatl_rank32_few": ("coatl_joint_direct", slice(None, -1)),
            "coatl_rotated_zero": ("coatl_joint_matched", slice(-1, None)),
            "coatl_rotated_few": ("coatl_joint_matched", slice(None, -1)),
            "composition_rotated_few": ("composition_matched", slice(None, -1)),
        }),
        ("archived-margins.npz", {
            "original_prefix": ("prefix_384_text_dna_true_labels", slice(None)),
            "original_prefix_shuffled": ("prefix_384_text_dna_shuffled_labels", slice(None)),
        }),
    )
    for file, experiments in files:
        with np.load(root / file) as cache:
            labels = cache["labels"]
            rng = np.random.default_rng(SEED)
            weights = []
            for label in (0, 1):
                n = np.count_nonzero(labels == label)
                weights.append(rng.multinomial(n, np.full(n, 1 / n), size=DRAWS).astype(float) / n)
            w0, w1 = weights
            for name, (field, subset) in experiments.items():
                scores = cache[field][subset].astype(float)
                differences = scores[:, labels == 0, None] - scores[:, None, labels == 1]
                matrix = ((differences > 0) + (differences == 0) * .5).mean(0)
                values = ((w0 @ matrix) * w1).sum(1)
                output[name] = {"auroc": float(matrix.mean()),
                                "ci95": np.quantile(values, [.025, .975]).tolist()}
    return {"bootstrap_draws": DRAWS, "seed": SEED, "results": output}

if __name__ == "__main__":
    print(json.dumps(run(HERE), indent=2))
