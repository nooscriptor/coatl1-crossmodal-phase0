"""Label-free orthogonal Procrustes calibration used in the Coatl-1 analyses.

Vendored verbatim in behaviour from runs/fase0-cds-intera/procrustes.py (calibrate,
orthogonal) and runs/ac61764a-448a-4234-901a-251d27effa0c/analysis.py (normalize),
so that the release can be re-scored without the original workspace.
"""
import numpy as np

RANK = 32
N_SHUFFLE = 20
SHUFFLE_SEED = 2026120604


def normalize(x):
    norms = np.linalg.norm(x, axis=1, keepdims=True)
    if not np.all(np.isfinite(norms)):
        raise ValueError("Embedding or prototype contains non-finite elements")
    return x / np.where(norms > 0, norms, 1)


def orthogonal(a, b):
    u, _, v = np.linalg.svd(a.T @ b, full_matrices=False)
    return u @ v


def calibrate(x, y, rank=RANK, normalize_fit=False):
    """Fit a shared rank-`rank` PCA on centred paired vectors and an orthogonal map x -> y.

    Returns a projection function and a stack of maps: identity, the matched-pair map,
    then N_SHUFFLE maps fitted after permuting the partners with fixed seeds.
    """
    xm, ym = x.mean(axis=0), y.mean(axis=0)
    xc, yc = x - xm, y - ym
    common = np.concatenate((xc, yc))
    u, s, _ = np.linalg.svd(common @ common.T, full_matrices=False, hermitian=True)
    if s[rank - 1] <= 1e-12 * s[0]:
        raise ValueError("Insufficient independent dimensions for the fixed common PCA")
    basis = common.T @ u[:, :rank] / np.sqrt(s[:rank])
    a, b = xc @ basis, yc @ basis
    if normalize_fit:
        a, b = normalize(a), normalize(b)
    transforms = [np.eye(rank), orthogonal(a, b)]
    for i in range(N_SHUFFLE):
        rng = np.random.default_rng([SHUFFLE_SEED, i])
        transforms.append(orthogonal(a, b[rng.permutation(len(b))]))

    def project(p, q):
        return normalize((p - xm) @ basis), normalize((q - ym) @ basis)

    return project, np.stack(transforms)
