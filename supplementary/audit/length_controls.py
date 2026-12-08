"""Sensitivity checks that separate length from the composition features."""
import json
import numpy as np
from run_audit import HERE, archive, composition, measure, project, score_maps, standardized_comp, supports

def run():
    fit, support, test, dev, vectors = archive()
    n, m = len(fit), len(support)
    sup, tst = slice(n, n + m), slice(n + m, n + m + len(test))
    source_y, y = [np.array([r["label"] for r in rows]) for rows in (support, test)]
    text, cds = vectors["text"], vectors["full"]
    comp = standardized_comp(np.stack([composition(row["full"]) for row in fit + support + test + dev]), n)
    log_cds = comp[:, -1:]
    log_text = np.log([len(row["text"]) for row in fit + support + test + dev])[:, None]
    log_text -= log_text[:n].mean(0)
    def residual(matrix, length):
        return matrix - length @ np.linalg.lstsq(length[:n], matrix[:n] - matrix[:n].mean(0), rcond=None)[0]
    results = {}
    for name, a, b, joint in (
        ("composition_without_length", text, comp[:, :-1], False),
        ("composition_kmers_and_codons_only", text, comp[:, :384], False),
        ("coatl_remove_cds_length", text, residual(cds, log_cds), True),
        ("coatl_remove_both_view_lengths", residual(text, log_text), residual(cds, log_cds), True),
    ):
        x, z = project(a, b, n, joint)
        scores = score_maps(x[:n], z[:n], supports(x[sup], source_y), z[tst])
        results[name], _ = measure(scores, y)
    return results

if __name__ == "__main__":
    with (HERE / "length-controls.json").open("x") as handle:
        json.dump(run(), handle, indent=2)
        handle.write("\n")
