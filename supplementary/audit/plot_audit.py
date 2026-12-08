"""Render the principal historical comparisons for the canonical report."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
def run():
    data = json.loads((HERE / "historical.json").read_text())["few_shot"]
    methods = [
        ("Composizione", "composition"),
        ("Coatl-1, PCA separate", "coatl_separate"),
        ("Coatl-1, PCA congiunta", "coatl_joint"),
        ("Coatl-1, composizione rimossa", "coatl_residual"),
    ]
    fig, axis = plt.subplots(figsize=(8.5, 3.4), layout="constrained")
    fig.patch.set_facecolor("#fafaf5")
    axis.set_facecolor("#fafaf5")
    for pos, (name, key) in enumerate(methods):
        metrics = data[key]
        matched = metrics["matched"]["balanced_accuracy"] * 100
        mixed = metrics["shuffled"]["balanced_accuracy"] * 100
        axis.plot([mixed, matched], [pos, pos], color="#bbc5bd", lw=2, zorder=1)
        axis.scatter(mixed, pos, color="#786f58", s=45, zorder=2,
                     label="Coppie mescolate" if pos == 0 else None)
        axis.scatter(matched, pos, color="#126c59", s=60, zorder=3,
                     label="Coppie vere" if pos == 0 else None)
        axis.annotate(f"{matched:.2f}%".replace(".", ","), (matched, pos),
                      xytext=(8, 0), textcoords="offset points", va="center", color="#174b3c", fontsize=9)
    axis.invert_yaxis()
    axis.set(yticks=list(range(len(methods))), yticklabels=[x[0] for x in methods],
             xlim=(47, 66), xlabel="Accuratezza bilanciata (%)")
    axis.axvline(50, color="#998671", ls=":", lw=1, zorder=0)
    axis.set_xticks([48, 50, 54, 58, 62, 66])
    axis.legend(loc="upper center", bbox_to_anchor=(.5, 1.20), ncols=2, frameon=False, fontsize=9)
    for edge in ("top", "right", "left"):
        axis.spines[edge].set_visible(False)
    axis.spines["bottom"].set_color("#a1a99e")
    axis.tick_params(axis="both", colors="#263730", length=0)
    fig.savefig(HERE / "confronto-composizione.png", dpi=180)

if __name__ == "__main__":
    run()
