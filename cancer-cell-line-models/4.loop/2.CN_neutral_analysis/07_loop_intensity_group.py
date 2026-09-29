#!/usr/bin/env python3
"""CN-neutral pooled loop-intensity analysis for pan-cancer cell lines."""

from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

ROOT = Path("data/pan_cancer_hic_analysis/pan_cancer_cell_line/0.analysis/3.loop")
NEUTRAL = Path("output/4.loop/HiNT_CNV/03_CN_neutral_loops")
OUT = Path("output/4.loop/HiNT_CNV/06_loop_metrics")
OUT.mkdir(parents=True, exist_ok=True)
GROUP_FILE = ROOT / "cell_group.csv"
ORDER = ["Control", "BRCA", "GBM", "NSCLC", "OS", "OV", "PRAD", "LAML", "MCL", "T_ALL"]
COLORS = {
    "Control": "#c0c0c0",
    "BRCA": "#F79A19",
    "GBM": "#FFE52A",
    "NSCLC": "#C35050",
    "OS": "#6C8FD6",
    "OV": "#F49AC2",
    "PRAD": "#9f7856",
    "LAML": "#94C973",
    "MCL": "#CFE3C1",
    "T_ALL": "#59AC77",
}
NAMES = [
    "chr1",
    "x1",
    "x2",
    "chr2",
    "y1",
    "y2",
    "name",
    "score",
    "strand1",
    "strand2",
    "color",
    "observed",
    "expectedBL",
    "expectedDonut",
    "expectedH",
    "expectedV",
    "fdrBL",
    "fdrDonut",
    "fdrH",
    "fdrV",
    "numCollapsed",
    "centroid1",
    "centroid2",
    "radius",
]


def norm(x):
    return re.sub(r"[^A-Za-z0-9]", "", str(x)).upper()


def group(x):
    return (
        "T_ALL"
        if str(x).strip().replace("-", "_").replace(" ", "_").upper()
        in ("T_ALL", "TALL")
        else str(x).strip()
    )


def read(path):
    d = pd.read_csv(
        path, sep="\t", comment="#", header=None, names=NAMES, engine="python"
    )
    d = d[d.chr1.astype(str) == d.chr2.astype(str)].copy()
    x = pd.to_numeric(d.observed, errors="coerce")
    x = x[np.isfinite(x) & (x > 0)]
    return x.to_numpy()


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.empty(len(p))
    q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def sig(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    g = pd.read_csv(
        GROUP_FILE, header=None, names=["cell_line", "group"], encoding="utf-8-sig"
    )
    g["group"] = g.group.map(group)
    dirs = {norm(p.name): p for p in NEUTRAL.iterdir() if p.is_dir()}
    data = {}
    rows = []
    unmatched = []
    for _, r in g.iterrows():
        p = dirs.get(norm(r.cell_line))
        if p is None or not (p / "merged_loops.bedpe").exists():
            unmatched.append(
                {
                    "cell_line": r.cell_line,
                    "group": r.group,
                    "reason": "CN-neutral loop file not found",
                }
            )
            continue
        v = read(p / "merged_loops.bedpe")
        data.setdefault(r.group, []).extend(v)
        rows += [
            {
                "cell_line": r.cell_line,
                "group": r.group,
                "intensity_mode": "observed",
                "loop_intensity": x,
            }
            for x in v
        ]
    groups = [x for x in ORDER if x in data]
    pd.DataFrame(rows).to_csv(
        OUT / "all_CN_neutral_loop_intensity_by_group.tsv", sep="\t", index=False
    )
    pd.DataFrame(unmatched).to_csv(
        OUT / "unmatched_cell_lines.tsv", sep="\t", index=False
    )
    control = np.asarray(data["Control"], float)
    stats = []
    tests = []
    for x in groups:
        v = np.asarray(data[x], float)
        stats.append(
            {
                "group": x,
                "display_group": "T-ALL" if x == "T_ALL" else x,
                "n_loops": len(v),
                "mean_intensity": v.mean(),
                "median_intensity": np.median(v),
                "std_intensity": v.std(ddof=1),
                "q25_intensity": np.percentile(v, 25),
                "q75_intensity": np.percentile(v, 75),
            }
        )
        if x != "Control":
            u, p = mannwhitneyu(control, v, alternative="two-sided")
            cm = control.mean()
            vm = v.mean()
            pooled = np.sqrt((control.var(ddof=1) + v.var(ddof=1)) / 2)
            tests.append(
                {
                    "group": "T-ALL" if x == "T_ALL" else x,
                    "internal_group": x,
                    "n_control_loops": len(control),
                    "n_cancer_loops": len(v),
                    "control_mean": cm,
                    "cancer_mean": vm,
                    "fold_change_cancer_control": vm / cm,
                    "percent_upregulation_vs_control": (vm - cm) / cm * 100,
                    "log2_fold_change": np.log2(vm + 1) - np.log2(cm + 1),
                    "direction": (
                        "up" if vm > cm else "down" if vm < cm else "no_change"
                    ),
                    "U_statistic": u,
                    "P_value": p,
                    "Cohens_d": (vm - cm) / pooled if pooled > 0 else np.nan,
                    "significance": sig(p),
                }
            )
    st = pd.DataFrame(stats)
    te = pd.DataFrame(tests)
    te["BH_FDR"] = bh(te.P_value.values)
    te["FDR_significance"] = te.BH_FDR.map(sig)
    st.to_csv(OUT / "CN_neutral_loop_intensity_statistics_by_group.csv", index=False)
    te.to_csv(OUT / "CN_neutral_loop_intensity_tests_vs_control.csv", index=False)
    vals = [np.asarray(data[x], float) for x in groups]
    labels = [f"{'T-ALL' if x=='T_ALL' else x}\n(n={len(data[x])})" for x in groups]
    cut = np.percentile(np.concatenate(vals), 95)
    plot = [np.clip(v, None, cut) for v in vals]
    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "Arial"})
    fig, ax = plt.subplots(figsize=(14, 8), facecolor="white")
    box = ax.boxplot(
        plot,
        positions=range(len(groups)),
        labels=labels,
        patch_artist=True,
        widths=0.6,
        showfliers=True,
        medianprops={"color": "white", "linewidth": 1.4},
        boxprops={"linewidth": 0},
        whiskerprops={"color": "#666666", "linewidth": 1},
        capprops={"color": "#666666", "linewidth": 0},
        flierprops={
            "marker": "o",
            "markerfacecolor": "black",
            "markeredgecolor": "black",
            "markersize": 2,
            "alpha": 0.55,
        },
    )
    for b, x in zip(box["boxes"], groups):
        b.set_facecolor(COLORS.get(x, "#BDBDBD"))
        b.set_edgecolor(COLORS.get(x, "#BDBDBD"))
    ax.set_title(
        "Loop Intensity Distribution: Control vs Cancer Types\n"
        "HiNT CN-neutral loops (100 kb; |log2 ratio| < 0.3)",
        fontsize=16,
        fontweight="bold",
        pad=18,
    )
    ax.set_ylabel("Loop Intensity (observed)", fontsize=13)
    ax.tick_params(axis="y", labelsize=11)
    ax.tick_params(axis="x", length=0)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)
    plt.tight_layout()
    fig.savefig(
        OUT / "loop_intensity_boxplots_group_HiNT_CN_neutral_100kb.pdf",
        dpi=600,
        bbox_inches="tight",
    )
    fig.savefig(
        OUT / "loop_intensity_boxplots_group_HiNT_CN_neutral_100kb.png",
        dpi=600,
        bbox_inches="tight",
    )
    plt.close(fig)
    with open(OUT / "loop_intensity_CN_neutral_upregulation_vs_control.txt", "w") as f:
        f.write(
            "CN-neutral loop intensity analysis\n==================================\n"
        )
        f.write(
            "Input: original merged_loops.bedpe after removal of loops whose anchors overlap the 100-kb HiNT relative-CNV mask (official |log2 ratio| >= 0.3). Intensity is observed, matching the original group script.\n"
        )
        f.write(
            "Within each group, all valid cis-loop intensities were pooled. Cancer upregulation = (cancer mean - Control mean) / Control mean * 100. P values are two-sided Mann-Whitney U tests; BH-FDR is across the nine cancer-group comparisons.\n\n"
        )
        f.write(te.to_string(index=False))
        f.write("\n")


if __name__ == "__main__":
    main()
