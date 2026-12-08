"""Reproduce the historical contrasts and audit composition, margins and fit stability."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np
from scipy.linalg import eigh
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1]
ROOT = RELEASE.parent
sys.path.insert(0, str(ROOT / "runs/fase0-cds-intera"))
from cohort import fit_partition, read
from procrustes import SHUFFLE_SEED, identity_order, orthogonal
from score import balanced, evaluation_bank, matrix, nested_supports, normalize, prototypes, stratified_interval

RANK = 32
N_SHUFFLE = 20

def composition(cds):
    codes = np.frombuffer(cds.encode("ascii"), dtype=np.uint8)
    lut = np.full(256, -1, dtype=int)
    lut[list(b"ACGT")] = range(4)
    bases = lut[codes]
    if len(bases) < 6 or len(bases) % 3 or (bases < 0).any():
        raise ValueError("Expected complete unambiguous CDS")
    triplets = 16 * bases[:-2] + 4 * bases[1:-1] + bases[2:]
    four = 4 * triplets[:-1] + bases[3:]
    counts = [np.bincount(ids, minlength=n) / len(ids)
              for ids, n in ((triplets, 64), (four, 256), (triplets[::3], 64))]
    gc = (bases == 1) | (bases == 2)
    return np.concatenate([*counts, [gc.mean(), gc[2::3].mean(), np.log(len(bases))]])

def standardized_comp(values, n):
    center = values[:n].mean(0)
    scale = values[:n].std(0)
    weights = np.repeat(1 / np.sqrt([64, 256, 64, 1, 1, 1]), [64, 256, 64, 1, 1, 1])
    return (values - center) / np.where(scale > 0, scale, 1) * weights

def project_basis(centered, rank):
    gram = centered @ centered.T
    values, vectors = eigh(gram, subset_by_index=(len(gram) - rank, len(gram) - 1))
    if values[0] <= values[-1] * 1e-12:
        raise ValueError("Insufficient independent dimensions")
    return centered.T @ (vectors[:, ::-1] / np.sqrt(values[::-1]))

def project(text, sequence, n, joint):
    x = text - text[:n].mean(0)
    y = sequence - sequence[:n].mean(0)
    if joint:
        bx = by = project_basis(np.concatenate((x[:n], y[:n])), RANK)
    else:
        bx, by = (project_basis(view[:n], RANK) for view in (x, y))
    return x @ bx, y @ by

def get_map(a, b, method):
    if method == "orthogonal":
        return orthogonal(a, b)
    aa, bb = a.T @ a, b.T @ b
    ridge = lambda covariance: covariance + np.eye(len(covariance)) * .1 * np.trace(covariance) / len(covariance)
    if method == "ridge":
        return np.linalg.solve(ridge(aa), a.T @ b)
    def inverse_root(c):
        eigenvalues, vectors = eigh(ridge(c))
        return (vectors / np.sqrt(eigenvalues)) @ vectors.T
    ax, bx = inverse_root(aa), inverse_root(bb)
    u, _, vt = np.linalg.svd(ax @ a.T @ b @ bx, full_matrices=False)
    return ax @ u, bx @ vt.T

def pairs(n, count):
    for i in range(count):
        yield np.random.default_rng([SHUFFLE_SEED, i]).permutation(n)

def evaluate_margins(margins, labels):
    positive = labels == 0
    predicted = margins >= 0  # ties go to the first class, as in argmax
    hits = predicted == positive
    recall = np.stack((hits[..., positive].mean(-1), hits[..., ~positive].mean(-1)), axis=-1)
    n0, n1 = positive.sum(), (~positive).sum()
    auc = (rankdata(margins, axis=-1)[..., positive].sum(-1) - n0 * (n0 + 1) / 2) / (n0 * n1)
    accuracy = recall.mean(-1)
    return {"balanced_accuracy": float(accuracy.mean()), "auroc": float(auc.mean()),
            "recall": recall.reshape(-1, 2).mean(0).tolist(),
            "per_margin_accuracy": accuracy, "per_margin_auc": auc,
            "per_group_correctness": hits.reshape(-1, len(labels)).mean(0)}

def score_maps(a, b, references, queries, method="orthogonal", count=N_SHUFFLE):
    n = len(a)
    refs, query = normalize(references.reshape(-1, references.shape[-1])).reshape(references.shape), normalize(queries)
    direct = (refs[:, 0] - refs[:, 1]) @ query.T
    maps = [get_map(a, b, method)]
    maps.extend(get_map(a, b[ids], method) for ids in pairs(n, count))
    if method == "cca":
        x, y = (np.stack(m) for m in zip(*maps, strict=True))
        tx = np.einsum("spd,mdf->mspf", refs, x)
        ty = np.einsum("qd,mdf->mqf", query, y)
        tx /= np.maximum(np.linalg.norm(tx, axis=-1, keepdims=True), 1e-12)
        ty /= np.maximum(np.linalg.norm(ty, axis=-1, keepdims=True), 1e-12)
        scores = np.einsum("msd,mqd->msq", tx[:, :, 0] - tx[:, :, 1], ty)
    else:
        tx = np.einsum("spd,mdf->mspf", refs, np.stack(maps))
        if method == "ridge":
            tx /= np.maximum(np.linalg.norm(tx, axis=-1, keepdims=True), 1e-12)
        scores = (tx[:, :, 0] - tx[:, :, 1]) @ query.T
    return {"direct": direct, "matched": scores[0], "shuffled": scores[1:]}

def supports(x, labels):
    orders = [np.concatenate([part[:16] for part in order]) for order in nested_supports(labels)]
    return np.stack([prototypes(normalize(x[idx]), labels[idx]) for idx in orders])

def measure(margins, labels):
    reports = {arm: evaluate_margins(values, labels) for arm, values in margins.items()}
    result = {arm: {k: v for k, v in report.items() if not k.startswith("per_")}
              for arm, report in reports.items()}
    if "matched" in reports:
        for comparison in ("direct", "shuffled"):
            delta = reports["matched"]["per_group_correctness"] - reports[comparison]["per_group_correctness"]
            result["matched_minus_" + comparison] = {
                "delta": float(balanced(delta, labels)), "ci95": stratified_interval(delta, labels)}
    return result, reports

def archive():
    base = ROOT / "runs/fase0-cds-intera/local"
    rows = read(base / "cohort.json")
    source = identity_order([row for row in rows if row["split"] == "source"])
    fit, support = fit_partition(source)
    dev = identity_order([row for row in rows if row["split"] == "development"])
    test = identity_order([row for row in rows if row["split"] == "test"])
    cache, _ = evaluation_bank(SimpleNamespace(cache=sorted((base / "attempt-3/shards").glob("*.npz")),
        bridge_cache=sorted((base / "resume/shards").glob("*.npz")), bridge_profile=base / "resume/profile-bridge.json",
        split="test"), rows)
    values = matrix(fit + support + test + dev, ("text", "full"), cache, 40)
    return fit, support, test, dev, values

def run(output, robustness):
    fit, support, test, dev, vectors = archive()
    n, m, q = len(fit), len(support), len(test)
    source_y = np.array([row["label"] for row in support])
    labels = np.array([row["label"] for row in test])
    text, dna = vectors["text"], vectors["full"]
    comp = standardized_comp(np.stack([composition(row["full"]) for row in fit + support + test + dev]), n)
    c = comp[:n]
    fitted = c.T @ np.linalg.solve(c @ c.T + np.eye(n), dna[:n] - dna[:n].mean(0))
    residual = dna - comp @ fitted
    with np.load(RELEASE / "coatl-rotation-vectors.npz") as cached:
        prompts = cached["reference"]
    assert (n, m, q) == (320, 445, 876)
    result = {"calibration": n, "support": m, "test": q, "rank": RANK, "few_shot": {}, "zero_shot": {}}
    raw = {"ids": np.array([r["id"] for r in test]), "labels": labels}
    few_hits, zero_hits = {}, {}
    for name, sequence, joint, method in (
        ("coatl_joint", dna, True, "orthogonal"), ("coatl_separate", dna, False, "orthogonal"),
        ("composition", comp, False, "orthogonal"), ("coatl_residual", residual, True, "orthogonal"),
        ("linear", dna, True, "ridge"), ("cca", dna, True, "cca"),
    ):
        x, y = project(text, sequence, n, joint)
        reference = supports(x[n:n + m], source_y)
        raw_text = prompts - text[:n].mean(0)
        if joint:
            basis = project_basis(np.concatenate((text[:n] - text[:n].mean(0),
                                                  sequence[:n] - sequence[:n].mean(0))), RANK)
        else:
            basis = project_basis(text[:n] - text[:n].mean(0), RANK)
        query = y[n + m:n + m + q]
        margins = score_maps(x[:n], y[:n], np.concatenate((reference, (raw_text @ basis)[None])), query, method)
        if name == "coatl_joint":
            native_few = supports(text[n:n + m], source_y)
            native_target = normalize(dna[n + m:n + m + q])
            refs = np.concatenate((native_few, normalize(prompts)[None]))
            margins["native"] = (refs[:, 0] - refs[:, 1]) @ native_target.T
        few = {arm: value[..., :-1, :] for arm, value in margins.items()}
        zero = {arm: value[..., -1:, :] for arm, value in margins.items()}
        result["few_shot"][name], few_hits[name] = measure(few, labels)
        result["zero_shot"][name], zero_hits[name] = measure(zero, labels)
        raw.update({f"{name}_{arm}": v.astype(np.float32) for arm, v in margins.items()})
        print(name, {k: round(v["balanced_accuracy"], 4) for k, v in result["few_shot"][name].items()
                     if "balanced_accuracy" in v}, flush=True)

    for mode, reports in (("few_shot", few_hits), ("zero_shot", zero_hits)):
        result[mode]["contrasts"] = {}
        for dna_arm in ("coatl_joint", "coatl_separate", "coatl_residual"):
            left, right = reports[dna_arm], reports["composition"]
            a, b = [item["matched"]["per_group_correctness"] for item in (left, right)]
            gain = a - b - left["shuffled"]["per_group_correctness"] + right["shuffled"]["per_group_correctness"]
            result[mode]["contrasts"][dna_arm + "_minus_composition"] = {
                "absolute": float(balanced(a - b, labels)), "absolute_ci95": stratified_interval(a - b, labels),
                "gain_difference": float(balanced(gain, labels)), "gain_ci95": stratified_interval(gain, labels)}

    if robustness:
        result["robustness"] = robust(text, dna, labels, source_y, n, m, q, test, dev, raw)
    output.write_text(json.dumps(result, indent=2) + "\n")
    np.savez_compressed(output.with_suffix(".npz"), **raw)

def robust(text, dna, labels, source_y, n, m, q, test, dev, raw):
    x, y = project(text, dna, n, True)
    prototype = supports(x[n:n + m], source_y)
    query = y[n + m:n + m + q]
    reference = normalize(prototype.reshape(-1, RANK)).reshape(prototype.shape)
    contrast = reference[:, 0] - reference[:, 1]
    unit = normalize(query)
    observed = evaluate_margins(raw["coatl_joint_matched"][:-1], labels)["balanced_accuracy"]
    perm = []
    for ids in pairs(n, 999):
        margin = contrast @ orthogonal(x[:n], y[:n][ids]) @ unit.T
        hits = (margin >= 0) == (labels == 0)
        perm.append(float(balanced(hits, labels).mean()))
    pvalue = (1 + sum(value >= observed - 1e-12 for value in perm)) / (len(perm) + 1)
    print("999 permutations complete; refitting PCA and map in calibration bootstrap.", flush=True)
    by_label = [np.flatnonzero(labels == label) for label in (0, 1)]
    center = np.eye(n) - np.full((n, n), 1 / n)
    raw_fit = np.concatenate((text[:n], dna[:n]))
    gram = raw_fit @ raw_fit.T
    raw_support = text[n:n + m]
    raw_query = dna[n + m:n + m + q]
    sx, sy = raw_support @ raw_fit.T, raw_query @ raw_fit.T
    rng = np.random.default_rng(2026120805)
    boot = []
    for iteration in range(500):
        sample = rng.integers(n, size=n)
        ids = np.concatenate((sample, sample + n))
        g = gram[np.ix_(ids, ids)]
        g[:n] = center @ g[:n]
        g[n:] = center @ g[n:]
        g[:, :n] = g[:, :n] @ center
        g[:, n:] = g[:, n:] @ center
        ev, u = eigh(g, subset_by_index=(2 * n - RANK, 2 * n - 1))
        weights = u / np.sqrt(ev)
        p = g @ weights
        block = gram[np.ix_(ids, ids)]
        wx = np.concatenate((center @ weights[:n], center @ weights[n:]))
        sxp = (sx[:, ids] - block[:n].mean(0)) @ wx
        syp = (sy[:, ids] - block[n:].mean(0)) @ wx
        r = supports(sxp, source_y)
        dx = r[:, 0] - r[:, 1]
        qy = normalize(syp)
        matched = dx @ orthogonal(p[:n], p[n:]) @ qy.T
        shuffled_ids = rng.permutation(n)
        shuffled = dx @ orthogonal(p[:n], p[n:][shuffled_ids]) @ qy.T
        delta = ((matched >= 0) == (labels == 0)).mean(0) - ((shuffled >= 0) == (labels == 0)).mean(0)
        boot.append(float(np.mean([delta[rng.choice(group, size=len(group))].mean() for group in by_label])))
        if (iteration + 1) % 100 == 0:
            print(f"Calibration bootstrap {iteration + 1}/500", flush=True)

    design = [
        np.searchsorted(np.quantile([len(row["full"]) for row in dev], [.25, .5, .75]),
                        [len(row["full"]) for row in test]),
        np.searchsorted(np.quantile([len(row["text"]) for row in dev], [.25, .5, .75]),
                        [len(row["text"]) for row in test]),
    ]
    stratified = {}
    for label, assignment in zip(("cds", "text", "joint"), (*design, 4 * design[0] + design[1]), strict=True):
        cells = {}
        for value in np.unique(assignment):
            mask = assignment == value
            counts = np.bincount(labels[mask], minlength=2)
            cell = {"counts": counts.tolist()}
            if counts.min() >= 3:
                for key in ("coatl_joint_matched", "coatl_joint_native", "composition_matched", "coatl_residual_matched"):
                    scores = evaluate_margins(raw[key][:-1, mask], labels[mask])
                    cell[key] = {field: scores[field] for field in ("balanced_accuracy", "auroc")}
            cells[str(value)] = cell
        stratified[label] = cells
    return {"shuffled_distribution": perm, "permutation_p_one_sided": pvalue,
            "permutation_quantiles": np.quantile(perm, [.025, .5, .975]).tolist(),
            "bootstrap_draws": boot, "bootstrap_calibration_and_test_ci95": np.quantile(boot, [.025, .975]).tolist(),
            "bootstrap_control": "one independent random partner map per outer draw",
            "length_strata": stratified}

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--robustness", action="store_true")
    args = cli.parse_args()
    if args.out.exists():
        cli.error("--out must be a new path")
    run(args.out, args.robustness)
