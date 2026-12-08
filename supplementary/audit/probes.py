"""Fixed linear readout ceilings and Coatl-1's protein-input comparator."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression

from run_audit import (HERE, RELEASE, ROOT, N_SHUFFLE, RANK, archive, composition, evaluate_margins,
                       measure, project, project_basis, score_maps, standardized_comp, supports)
from score import normalize, stratified_interval

def vector_cache(directory, digest, ids):
    metadata = json.loads((directory / "identity.json").read_text())
    if metadata["cohort"] != digest or metadata["smoke"]:
        raise ValueError("Cache does not cover the frozen input cohort")
    output = {}
    for file in sorted(directory.glob("chunk-*.npz")):
        with np.load(file) as rows:
            if output.keys() & set(rows["ids"]):
                raise ValueError("Duplicate cached IDs")
            output.update(zip(rows["ids"], rows["vectors"], strict=True))
    if output.keys() != set(ids):
        raise ValueError(f"{directory.name}: missing {len(set(ids) - output.keys())} or unexpected vectors")
    return np.stack([output[ident] for ident in ids]).astype(np.float64)

def linear_probe(train, train_y, test, test_y):
    classifier = LogisticRegression(C=1, class_weight="balanced", max_iter=5000, random_state=0)
    classifier.fit(train, train_y)
    return -classifier.decision_function(test)[None]

def historical(vectors, output):
    fit, support, test, dev, cached = archive()
    rows = fit + support + test + dev
    cohort = RELEASE / "cohort.jsonl"
    digest = sha256(cohort.read_bytes()).hexdigest()
    n, m, q = len(fit), len(support), len(test)
    sup, tst = slice(n, n + m), slice(n + m, n + m + q)
    ty, qy = (np.array([r["label"] for r in part]) for part in (support, test))
    ids = [row["id"] for row in rows]
    comp = standardized_comp(np.stack([composition(r["full"]) for r in rows]), n)
    text = [r["text"] for r in support]
    vocab = TfidfVectorizer(ngram_range=(1, 2), min_df=2, sublinear_tf=True)
    vocab_train = vocab.fit_transform(text)
    result = {"cohort": digest, "support": len(support), "test": len(test), "linear_probe": {}}
    raw = {"ids": np.array([r["id"] for r in test]), "labels": qy}
    raw["bag_of_words"] = linear_probe(vocab_train, ty, vocab.transform([r["text"] for r in test]), qy)
    matrices = {"coatl_text": cached["text"], "coatl_cds": cached["full"],
                "composition": comp, "seq_length": comp[:, -1:], "text_length": np.log1p(
                    np.array([len(row["text"]) for row in rows])[:, None])}
    for view in ("minilm", "protein"):
        if (vectors / view).exists():
            matrices[view] = vector_cache(vectors / view, digest, ids)
    for name, value in matrices.items():
        if name in {"coatl_text", "coatl_cds", "minilm", "protein"}:
            value = normalize(value)
        raw[name] = linear_probe(value[sup], ty, value[tst], qy)
    for name, margins in raw.items():
        if name not in ("ids", "labels"):
            metric = evaluate_margins(margins, qy)
            result["linear_probe"][name] = {k: v for k, v in metric.items() if not k.startswith("per_")}
    if "protein" in matrices:
        with np.load(RELEASE / "coatl-rotation-vectors.npz") as original:
            prompts = original["reference"]
        x, y = project(cached["text"], matrices["protein"], n, True)
        tx, py = cached["text"][:n], matrices["protein"][:n]
        basis = project_basis(np.concatenate((tx - tx.mean(0), py - py.mean(0))), RANK)
        few = supports(x[sup], ty)
        refs = np.concatenate((few, ((prompts - tx.mean(0)) @ basis)[None]))
        margins = score_maps(x[:n], y[:n], refs, y[tst])
        native = np.concatenate((supports(cached["text"][sup], ty), normalize(prompts)[None]))
        margins["native"] = (native[:, 0] - native[:, 1]) @ normalize(matrices["protein"][tst]).T
        result["protein_transfer"] = {}
        for mode, region in (("few_shot", slice(None, -1)), ("zero_shot", slice(-1, None))):
            metrics, observations = measure({name: values[..., region, :] for name, values in margins.items()}, qy)
            with np.load(HERE / "historical.npz") as historical:
                assert np.array_equal(historical["ids"], raw["ids"])
                cds = evaluate_margins(historical["coatl_joint_matched"][region], qy)
                delta = observations["matched"]["per_group_correctness"] - cds["per_group_correctness"]
                metrics["matched_protein_minus_cds"] = {"delta": float(
                    (delta[qy == 0].mean() + delta[qy == 1].mean()) / 2),
                    "ci95": stratified_interval(delta, qy)}
            result["protein_transfer"][mode] = metrics
        raw.update({"protein_" + key: values for key, values in margins.items()})
    with output.open("x") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    np.savez_compressed(output.with_suffix(".npz"), **raw)

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--vectors", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    historical(args.vectors, args.out)
