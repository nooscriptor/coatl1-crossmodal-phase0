"""Score the fixed confirmation once after verifying the public protocol commitment."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from run_audit import (HERE, archive, composition, evaluate_margins, measure,
                       project, score_maps, standardized_comp, supports)
from score import normalize, stratified_interval
from probes import linear_probe, vector_cache

def read_lines(path):
    return [json.loads(line) for line in path.read_text().splitlines()]

def verify_lock(lock, registration):
    urls = json.loads(registration.read_text())
    if not urls["revision_url"].startswith("https://gist.github.com/"):
        raise ValueError("The fixed public registration URL is missing")
    if urls["lock_sha256"] != sha256(lock.read_bytes()).hexdigest():
        raise ValueError("The public lock differs from the local lock")
    for line in lock.read_text().splitlines():
        checksum, relative = line.split("  ", 1)
        if sha256((HERE / relative).read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Frozen file changed: {relative}")
    return urls["revision_url"]

def run(directory):
    output = directory / "results.json"
    if output.exists():
        raise ValueError("Confirmation already scored")
    registered_at = verify_lock(HERE / "CONFIRMATION-SHA256SUMS", directory / "registration.json")
    input_path = directory / "inputs.jsonl"
    rows = read_lines(input_path)
    by_id = {row["id"]: row for row in rows}
    digest = sha256(input_path.read_bytes()).hexdigest()
    fit, _, _, _, historic = archive()
    anchors = len(fit)
    ids = list(by_id)
    vectors = {view: dict(zip(ids, vector_cache(directory / "vectors" / view, digest, ids), strict=True))
               for view in ("text", "cds")}
    support, test = [read_lines(directory / name) for name in ("support.jsonl", "test-labels.jsonl")]
    if {r["group"] for r in support} & {r["group"] for r in test}:
        raise ValueError("Confirmation partitions overlap")
    combined = support + test
    src = slice(anchors, anchors + len(support))
    tgt = slice(anchors + len(support), None)
    train_y, y = [np.array([row["label"] for row in partition]) for partition in (support, test)]
    text, cds = (np.concatenate((historic[historical][:anchors],
                                 np.stack([vectors[view][row["id"]] for row in combined])))
                 for historical, view in (("text", "text"), ("full", "cds")))
    comp = standardized_comp(np.stack([composition(value) for value in
        [r["full"] for r in fit] + [by_id[r["id"]]["cds"] for r in combined]]), anchors)
    results, hits = {}, {}
    archive_data = {"ids": np.array([r["id"] for r in test]), "labels": y}
    for name, sequence, joint in (("coatl_joint", cds, True), ("coatl_separate", cds, False),
                                   ("composition", comp, False)):
        x, z = project(text, sequence, anchors, joint)
        scores = score_maps(x[:anchors], z[:anchors], supports(x[src], train_y), z[tgt])
        if name == "coatl_joint":
            native = supports(text[src], train_y)
            scores["native"] = (native[:, 0] - native[:, 1]) @ normalize(cds[tgt]).T
        results[name], hits[name] = measure(scores, y)
        archive_data.update({f"{name}_{key}": values for key, values in scores.items()})
    delta = (hits["coatl_separate"]["matched"]["per_group_correctness"]
             - hits["coatl_separate"]["shuffled"]["per_group_correctness"]
             - hits["composition"]["matched"]["per_group_correctness"]
             + hits["composition"]["shuffled"]["per_group_correctness"])
    results["composition_contrast"] = {"delta": float((delta[y == 0].mean() + delta[y == 1].mean()) / 2),
                                        "ci95": stratified_interval(delta, y)}
    results["linear_probe"] = {}
    for name, values in (("coatl_cds", normalize(cds)), ("composition", comp)):
        scores = linear_probe(values[src], train_y, values[tgt], y)
        results["linear_probe"][name] = {k: v for k, v in evaluate_margins(scores, y).items()
                                           if not k.startswith("per_")}
        archive_data["probe_" + name] = scores
    results["within_cds_gate_passed"] = results["linear_probe"]["coatl_cds"]["balanced_accuracy"] >= .70
    with output.open("x") as handle:
        json.dump({"registration": registered_at, "cohort_sha256": digest, "support": len(support),
                   "test": len(test), "test_counts": np.bincount(y).tolist(), "results": results}, handle, indent=2)
        handle.write("\n")
    np.savez_compressed(output.with_suffix(".npz"), **archive_data)

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cohort-dir", type=Path, default=HERE / "confirmation")
    args = cli.parse_args()
    run(args.cohort_dir)
