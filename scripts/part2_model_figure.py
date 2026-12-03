"""Plot both Part 2 models on their native scales for each matched relaxation start."""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def main(root):
    data = pd.read_csv(root / "results/part2/two_template/model_contrasts.csv")
    data = data.query("comparison == 'top' and reference == 'bottom' and rep >= 0")
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.7), layout="constrained")
    models = [
        ("farrel_benchmark_delta", "Farrel-derived benchmark", "Score difference (lower favors top)"),
        ("methyl_burial_delta_A2", "Methyl burial", "Area difference in Å² (higher favors top)"),
    ]
    for ax, (field, name, label) in zip(axes, models):
        for x, (template, frame) in enumerate(data.groupby("template")):
            values = frame.sort_values("rep")[field]
            ax.scatter([x + (j-3.5)*0.035 for j in range(len(values))], values, color="#286885")
            ax.plot([x-0.18, x+0.18], [values.mean()]*2, color="#263746")
        ax.axhline(0, c="gray", lw=0.8, ls="--")
        ax.set(xticks=[0, 1], xticklabels=["5EDN", "5EF6"], xlim=(-0.5, 1.5),
               xlabel="Starting crystal", ylabel=label, title=name)
        ax.spines[["right", "top"]].set_visible(False)
    fig.suptitle("HOXB13 top-only minus bottom-only methylation")
    fig.savefig(root / "docs/figures/part2_models.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main(Path(__file__).resolve().parents[1])
