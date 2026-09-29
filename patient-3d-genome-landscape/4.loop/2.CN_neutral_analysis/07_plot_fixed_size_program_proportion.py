#!/usr/bin/env python3
"""Plot the strict CN-neutral replacement for the fixed-size program figure."""

from pathlib import Path
import gzip
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update(
    {
        "font.family": "Liberation Sans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
    }
)
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE = Path(
    "results/patient-3d-genome-landscape/4.loop/"
    "HiNT_CNV/analysis/cross_cancer/res_100kb/HiNT_official_0.3/"
    "redrawn_exact_original_style/strict_CN_neutral_FigureJ"
)
gene = pd.read_csv(HERE / "gene_matched_null_iterations.tsv.gz", sep="\t")
loop = pd.read_csv(HERE / "loop_level_null_iterations.tsv.gz", sep="\t")
observed_summary = pd.read_csv(HERE / "strict_observed_set_summary.tsv", sep="\t")
observed_row = observed_summary.loc[
    observed_summary["set_or_program"].eq("Pan_oncogenic")
].iloc[0]
observed_hits = int(observed_row["observed_hits"])
observed_n = int(observed_row["observed_common_n"])
observed = observed_hits / observed_n

# The strict null files contain the shared DEG count and pan-oncogenic hit count
# for every iteration. The plotted quantity is the same fixed-size proportion
# used by the original supplementary figure: program hits / shared DEG set size.
gene_prop = gene["oncogenic_hits"] / gene["intersection_n"].replace(0, np.nan)
loop_prop = loop["oncogenic_hits"] / loop["intersection_n"].replace(0, np.nan)
gene_prop = gene_prop.replace([np.inf, -np.inf], np.nan).dropna()
loop_prop = loop_prop.replace([np.inf, -np.inf], np.nan).dropna()

fig, ax = plt.subplots(figsize=(6.3, 4.4))
colors = {
    "DEG-matched permutation null": "#EFB4B7",
    "CN-neutral loop-level null": "#F8D8B5",
}
for label, values in [
    ("DEG-matched permutation null", gene_prop),
    ("CN-neutral loop-level null", loop_prop),
]:
    ax.hist(
        values,
        bins=45,
        density=True,
        histtype="stepfilled",
        alpha=0.68,
        color=colors[label],
        edgecolor=colors[label],
        label=label,
    )
ax.axvline(
    observed,
    color="black",
    ls="--",
    lw=1.1,
    label=f"Observed CN-neutral {observed_hits}/{observed_n}",
)
ax.set_title(
    "Sensitivity of pan-oncogenic-program enrichment\nunder fixed-size CN-neutral permutation",
    fontsize=11,
    fontweight="bold",
)
ax.set_xlabel("Proportion of shared genes assigned to oncogenic programs")
ax.set_ylabel("Relative frequency across permutations")
ax.set_xlim(0, 1)
ax.legend(frameon=False, loc="upper center", fontsize=8)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
with PdfPages(HERE / "Supplementary_fixed_size_program_proportion.pdf") as pdf:
    pdf.savefig(fig, bbox_inches="tight")
fig.savefig(
    HERE / "Supplementary_fixed_size_program_proportion.png",
    dpi=600,
    bbox_inches="tight",
)
pd.DataFrame(
    {
        "model": ["DEG-matched permutation null"] * len(gene_prop)
        + ["CN-neutral loop-level null"] * len(loop_prop),
        "proportion": list(gene_prop) + list(loop_prop),
    }
).to_csv(
    HERE / "strict_fixed_size_program_proportion_samples.tsv", sep="\t", index=False
)
plt.close(fig)
