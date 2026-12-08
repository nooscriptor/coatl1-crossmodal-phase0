"""Refit PCA and 20 shuffled fits per draw to match the main estimand."""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh

from run_audit import HERE, RANK, N_SHUFFLE, archive, supports
from score import normalize

DRAWS = 500
SEED = 2026120808

def run():
    fit, support, test, _, values = archive()
    n, m, q = len(fit), len(support), len(test)
    ty, y = [np.array([row["label"] for row in rows]) for rows in (support, test)]
    text, cds = values["text"], values["full"]
    raw_fit = np.concatenate((text[:n], cds[:n]))
    gram = raw_fit @ raw_fit.T
    left = text[n:n + m] @ raw_fit.T
    right = cds[n + m:n + m + q] @ raw_fit.T
    groups = [np.flatnonzero(y == label) for label in (0, 1)]
    rng = np.random.default_rng(SEED)
    values = []
    for _ in range(DRAWS):
        idx = rng.integers(n, size=n)
        stacked = np.concatenate((idx, idx + n))
        raw_gram = gram[np.ix_(stacked, stacked)]
        block = raw_gram.reshape(2, n, 2, n)
        centered = (block - block.mean(1, keepdims=True) - block.mean(3, keepdims=True)
                    + block.mean((1, 3), keepdims=True)).reshape(2 * n, 2 * n)
        eigenvalues, eigenvectors = eigh(centered, subset_by_index=(2 * n - RANK, 2 * n - 1))
        weights = eigenvectors / np.sqrt(eigenvalues)
        p = centered @ weights
        cweights = weights.reshape(2, n, RANK)
        cweights = (cweights - cweights.mean(1, keepdims=True)).reshape(2 * n, RANK)
        xs = (left[:, stacked] - raw_gram[:n].mean(0)) @ cweights
        yq = (right[:, stacked] - raw_gram[n:].mean(0)) @ cweights
        references = supports(xs, ty)
        refs = references[:, 0] - references[:, 1]
        query = normalize(yq)
        permutations = np.stack([np.arange(n)] + [rng.permutation(n) for _ in range(N_SHUFFLE)])
        pairs = p[:n].T @ p[n:][permutations]
        u, _, vh = np.linalg.svd(pairs, full_matrices=False)
        margins = (refs @ (u @ vh)) @ query.T
        hits = ((margins >= 0) == (y == 0)).mean(axis=1)
        delta = hits[0] - hits[1:].mean(0)
        values.append(float(np.mean([delta[rng.choice(g, len(g))].mean() for g in groups])))
        if len(values) % 100 == 0:
            print(f"Matched-estimand bootstrap {len(values)}/{DRAWS}", flush=True)
    return {"draws": DRAWS, "seed": SEED, "shuffles_per_draw": N_SHUFFLE,
            "ci95": np.quantile(values, [.025, .975]).tolist(), "distribution": values}

if __name__ == "__main__":
    with (HERE / "calibration-bootstrap.json").open("x") as handle:
        json.dump(run(), handle, indent=2)
        handle.write("\n")
