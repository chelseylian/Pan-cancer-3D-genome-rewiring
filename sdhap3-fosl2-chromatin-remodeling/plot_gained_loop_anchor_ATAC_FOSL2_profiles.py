#!/usr/bin/env python3
"""Combine gained-loop anchor ATAC and FOSL2 signal profiles."""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "pdf.use14corefonts": False,
        "axes.unicode_minus": False,
    }
)
import matplotlib.pyplot as plt

# Absolute input/output paths requested for this combined figure.
ATAC_SUMMARY = Path(
    "sdhap3_ov_hic/0.analysis/2.hic_atac/"
    "1.anchor_ATAC_raw_signal_profile/anchor_ATAC_raw_signal_profile/"
    "anchor_ATAC_raw_signal_profile_summary.tsv"
)
FOSL2_SUMMARY = Path(
    "sdhap3_ov_hic/0.analysis/3.hic_fosl2/"
    "1.anchor_FOSL2_raw_signal_profile/anchor_FOSL2_raw_signal_profile/"
    "anchor_FOSL2_raw_signal_profile_summary.tsv"
)
OUTPUT_DIR = Path(
    "sdhap3_ov_hic/0.analysis/3.hic_fosl2/"
    "1.anchor_FOSL2_raw_signal_profile/anchor_FOSL2_raw_signal_profile"
)


def load_profile(path, signal_column, group="Gained loops"):
    """Read one profile summary and retain the gained-loop records."""
    if not path.exists():
        raise FileNotFoundError(path)
    table = pd.read_csv(path, sep="\t")
    required = {"Loop_group", "Sample", "Bin_offset", "N", signal_column, "SEM"}
    missing = required - set(table.columns)
    if missing:
        raise ValueError(f"{path} is missing columns: {sorted(missing)}")
    table = table[table["Loop_group"].eq(group)].copy()
    table["Bin_offset"] = pd.to_numeric(table["Bin_offset"], errors="coerce")
    table[signal_column] = pd.to_numeric(table[signal_column], errors="coerce")
    table["SEM"] = pd.to_numeric(table["SEM"], errors="coerce")
    table["N"] = pd.to_numeric(table["N"], errors="coerce")
    return table.dropna(subset=["Bin_offset", signal_column, "SEM"])


def plot_panel(ax, table, signal_column, ylabel, title, colors):
    """Plot Control and SDHAP3-OE mean +/- SEM curves in one panel."""
    for sample, label, color in [
        ("Control", "Control", colors[0]),
        ("SDHAP3-OE", "SDHAP3-OE", colors[1]),
    ]:
        subset = table[table["Sample"].eq(sample)].sort_values("Bin_offset")
        if subset.empty:
            raise ValueError(f"No {sample} data found for {title}")
        x = subset["Bin_offset"].to_numpy(float)
        y = subset[signal_column].to_numpy(float)
        sem = subset["SEM"].to_numpy(float)
        n_anchor = int(subset["N"].max())
        ax.plot(
            x,
            y,
            marker="o",
            linewidth=2,
            label=f"{label} (n={n_anchor:,})",
            color=color,
        )
        ax.fill_between(x, y - sem, y + sem, color=color, alpha=0.20)

    ax.axvline(0, color="#555555", linestyle=":", linewidth=1, alpha=0.75)
    ax.set_xticks(np.arange(-5, 6))
    ax.set_xlabel("Distance from loop anchor (10-kb bins)")
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontweight="bold")
    ax.legend(frameon=False, loc="best")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)


def main():
    atac = load_profile(ATAC_SUMMARY, "Mean_ATAC")
    fosl2 = load_profile(FOSL2_SUMMARY, "Mean_FOSL2")

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), sharex=True)
    plot_panel(
        axes[0],
        atac,
        "Mean_ATAC",
        "ATAC-seq signal (RPKM)",
        "Gained-loop anchor ATAC profile",
        ["#4B6388", "#D9233F"],
    )
    plot_panel(
        axes[1],
        fosl2,
        "Mean_FOSL2",
        "FOSL2 CUT&Tag signal (RPKM)",
        "Gained-loop anchor FOSL2 profile",
        ["#4B6388", "#D9233F"],
    )

    fig.suptitle(
        "Gained-loop anchor profiles: ATAC-seq and FOSL2",
        fontsize=15,
        fontweight="bold",
        y=1.01,
    )
    fig.text(
        0.5,
        0.01,
        "Curves show mean signal; shaded areas show ± SEM",
        ha="center",
        fontsize=10,
    )
    fig.tight_layout(rect=[0, 0.04, 1, 0.96])

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    pdf = OUTPUT_DIR / "gained_loop_anchor_ATAC_FOSL2_profile_combined.pdf"
    png = OUTPUT_DIR / "gained_loop_anchor_ATAC_FOSL2_profile_combined.png"
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    fig.savefig(png, dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved PDF: {pdf}")
    print(f"Saved PNG: {png}")


if __name__ == "__main__":
    main()
