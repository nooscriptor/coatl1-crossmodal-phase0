"""Re-estimate the 283-pair ProtST fit with the CPU text encoder."""
import json
import numpy as np
import torch

from protst_prompt_margins import load_encoder
from run_audit import (HERE, RELEASE, balanced, measure, normalize, project, score_maps, stratified_interval)

def run():
    model, tokenizer = load_encoder()
    rows = {r["id"]: r for line in (RELEASE / "cohort.jsonl").read_text().splitlines() if (r := json.loads(line))}
    with np.load(RELEASE / "protst-rotation-vectors.npz") as vec:
        ids = vec["test_ids"].tolist()
        targets = np.array([rows[key]["label"] for key in ids])
        refs = ["Mitochondrion", "Nucleus"]
        texts = [rows[key]["text"] for key in vec["anchor_ids"]] + refs
        encoded = tokenizer(texts, add_special_tokens=False)["input_ids"]
        estimated = []
        with torch.inference_mode():
            for ids_ in encoded:
                ids_ = torch.tensor([[tokenizer.cls_token_id, *ids_]])
                estimated.append(model(ids_, attention_mask=torch.ones_like(ids_))["text_feature"].numpy()[0])
        x = np.stack(estimated).astype(float)
        y = np.concatenate((vec["anchor_sequence"], vec["test_sequence"])).astype(float)
        n = len(vec["anchor_ids"])
        text, target = project(x, y, n, True)
        values = score_maps(text[:n], target[:n], text[n:][None], target[n:])
        ref = normalize(x[n:])
        values["native"] = ((ref[0] - ref[1]) @ normalize(y[n:]).T)[None]
        stats, observed = measure(values, targets)
        measurements = {"metrics": stats, "n": len(ids), "calibration": n, "anchor_cosine_quantiles":
                        np.quantile((normalize(x[:n]) * normalize(vec["anchor_text"])).sum(1),
                                    [0, .05, .5, 1]).tolist()}
    coatl = json.loads((RELEASE / "matched-rotation-results.json").read_text())["results"]["coatl"]["predictions"]
    ca = {arm: (np.array([pred[key] for key in ids]).reshape(len(ids), -1) == targets[:, None]).mean(1)
          for arm, pred in coatl.items()}
    for key, delta in (
        ("protst_native_minus_coatl_native", observed["native"]["per_group_correctness"] - ca["native"]),
        ("protst_rotated_minus_coatl_rotated", observed["matched"]["per_group_correctness"] - ca["rotated"]),
        ("protst_minus_coatl_matched_minus_shuffled",
         observed["matched"]["per_group_correctness"] - observed["shuffled"]["per_group_correctness"] -
         (ca["rotated"] - ca["shuffled"])),
    ):
        measurements[key] = {"delta": float(balanced(delta, targets)),
                             "ci95": stratified_interval(delta, targets)}
    return measurements, {"ids": np.array(ids), "labels": targets, **values}

if __name__ == "__main__":
    metrics, raw = run()
    with (HERE / "protst-cpu-rotation.json").open("x") as handle:
        json.dump(metrics, handle, indent=2)
        handle.write("\n")
    np.savez_compressed(HERE / "protst-cpu-rotation.npz", **raw)
