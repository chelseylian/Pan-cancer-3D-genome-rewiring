#!/usr/bin/env python3
"""Python/matplotlib renderer for the tolerant/strict loop Jaccard heatmap."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

HERE = Path("output/4.loop/HiNT_CNV/04_reanalysis")
TAB = HERE / "08.tables"
FIG = HERE / "07.figures"
MATRIX_FILES = [
    ("A  ±1 bin tolerant Jaccard", "loop_jaccard_tolerant_matrix.tsv"),
    ("B  Exact-coordinate strict Jaccard", "loop_jaccard_strict_matrix.tsv"),
]
META = pd.read_csv(HERE / "00.audit/cell_line_name_mapping.tsv", sep="\t")
FIXED_MIN, FIXED_MAX = 0.0, 0.35
CMAP_NAME = "coolwarm"


def runs(values):
    values = list(values)
    starts = [0]
    for i in range(1, len(values)):
        if values[i] != values[i - 1]:
            starts.append(i)
    ends = starts[1:] + [len(values)]
    return [(starts[i], ends[i], values[starts[i]]) for i in range(len(starts))]


def broad_group(c):
    if c == "Control":
        return "Control"
    if c in {"BRCA", "GBM", "NSCLC", "OS", "OV", "PAAD", "PRAD"}:
        return "Solid tumor"
    return "Hematologic tumor"


mats = []
for title, filename in MATRIX_FILES:
    x = pd.read_csv(TAB / filename, sep="\t", index_col=0)
    x = x.apply(pd.to_numeric, errors="coerce")
    mats.append((title, x))

cells = mats[0][1].index.tolist()
meta = META.set_index("cell_raw").loc[cells]
cancers = meta["cancer"].tolist()
broad = [broad_group(x) for x in cancers]
cancer_runs = runs(cancers)
broad_runs = runs(broad)

fig, axes = plt.subplots(1, 2, figsize=(13.5, 8.8), constrained_layout=False)
cmap = plt.get_cmap(CMAP_NAME).copy()
norm = Normalize(vmin=FIXED_MIN, vmax=FIXED_MAX)

for panel, ((title, x), ax) in enumerate(zip(mats, axes)):
    arr = x.to_numpy(float).copy()
    # Lower triangle only; diagonal is excluded from the color scale.
    ax.set_facecolor("white")

    # Draw each heatmap cell as an independent PDF vector object.  This is
    # intentionally not imshow/pcolormesh: every colored cell can be selected
    # and edited independently in Illustrator/Adobe Acrobat.
    n = arr.shape[0]
    for i in range(n):
        for j in range(n):
            if i < j:
                continue
            value = arr[i, j]
            if i == j or not np.isfinite(value):
                facecolor = "white"
                edgecolor = "#D9D9D9" if i == j else "white"
            else:
                facecolor = cmap(norm(value))
                edgecolor = "white"
            ax.add_patch(
                Rectangle(
                    (j - 0.5, i - 0.5),
                    1.0,
                    1.0,
                    facecolor=facecolor,
                    edgecolor=edgecolor,
                    linewidth=0.12,
                    antialiased=False,
                )
            )
    ax.set_title(title, fontsize=12, fontweight="bold", pad=72)
    ax.set_xticks(np.arange(len(cells)))
    ax.set_yticks(np.arange(len(cells)))
    ax.set_xticklabels(cells, rotation=90, ha="center", va="top", fontsize=5)
    if panel == 0:
        ax.set_yticklabels(cells, fontsize=5)
    else:
        ax.set_yticklabels([])
    ax.tick_params(axis="both", length=0, pad=2)

    # Thin lines separate cancer blocks; thick lines separate broad classes.
    for start, end, _ in cancer_runs[:-1]:
        k = end - 0.5
        ax.axvline(k, color="#4A4A4A", linewidth=0.55)
        ax.axhline(k, color="#4A4A4A", linewidth=0.55)
    for start, end, _ in broad_runs[:-1]:
        k = end - 0.5
        ax.axvline(k, color="black", linewidth=1.15)
        ax.axhline(k, color="black", linewidth=1.15)

    # Cancer labels and broad class labels above each square matrix.
    for start, end, label in cancer_runs:
        ax.text(
            (start + end - 1) / 2,
            -3.0,
            label,
            ha="center",
            va="bottom",
            rotation=35,
            fontsize=6.5,
            fontweight="bold",
            clip_on=False,
        )
    for start, end, label in broad_runs:
        ax.text(
            (start + end - 1) / 2,
            -5.0,
            label,
            ha="center",
            va="bottom",
            fontsize=8.5,
            fontweight="bold",
            clip_on=False,
        )

    ax.set_xlim(-0.5, len(cells) - 0.5)
    ax.set_ylim(len(cells) - 0.5, -0.5)

fig.subplots_adjust(left=0.085, right=0.90, bottom=0.085, top=0.82, wspace=0.035)
cax = fig.add_axes([0.925, 0.35, 0.018, 0.32])
cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
cb.set_label("Loop Jaccard", fontsize=10)
cb.set_ticks([0, 0.1, 0.2, 0.3])
cb.ax.tick_params(labelsize=8, length=2)

out_pdf = FIG / "Figure_G_tolerant_strict_loop_jaccard_heatmap.pdf"
out_png = FIG / "Figure_G_tolerant_strict_loop_jaccard_heatmap.png"
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
fig.savefig(out_png, dpi=600, bbox_inches="tight", facecolor="white")
plt.close(fig)
print(f"saved {out_pdf}")
print(f"saved {out_png}")
