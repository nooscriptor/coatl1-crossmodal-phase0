"""Check whether picking a native zero-shot threshold on development helps."""
import json
import numpy as np
from sklearn.metrics import roc_curve

from run_audit import HERE, RELEASE, archive, evaluate_margins
from score import normalize

def run():
    fit, support, test, dev, matrix = archive()
    test_start = len(fit) + len(support)
    dev_start = test_start + len(test)
    with np.load(RELEASE / "coatl-rotation-vectors.npz") as file:
        c = normalize(file["reference"])
    native = (c[0] - c[1]) @ normalize(matrix["full"][test_start:]).T
    dev_y = np.array([r["label"] for r in dev])
    test_y = np.array([r["label"] for r in test])
    dev_margin, test_margin = native[dev_start - test_start:], native[:len(test)]
    fpr, tpr, centers = roc_curve(dev_y == 0, dev_margin, drop_intermediate=False)
    score = tpr - fpr
    candidates = np.flatnonzero(score == score.max())
    threshold = float(min(centers[candidates], key=abs))
    results = {"selected_on": "development", "threshold": threshold, "results": {}}
    for split, labels, margins in (("development", dev_y, dev_margin), ("test", test_y, test_margin)):
        results["results"][split] = {}
        for case, values in (("zero_threshold", margins), ("dev_threshold", margins - threshold)):
            m = evaluate_margins(values[None], labels)
            results["results"][split][case] = {k: v for k, v in m.items() if not k.startswith("per_")}
    return results

if __name__ == "__main__":
    with (HERE / "native-threshold.json").open("x") as handle:
        json.dump(run(), handle, indent=2)
        handle.write("\n")
