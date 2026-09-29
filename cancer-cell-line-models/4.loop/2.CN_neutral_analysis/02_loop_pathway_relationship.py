#!/usr/bin/env python3
"""Figure H: tolerant loop similarity versus functional pathway similarity.

Uses existing ±10 kb tolerant loop Jaccard values and the corrected pathway
scores based on all loop-associated genes. No randomization is performed.
Control lines are retained in the loop table, but their cancer-control pairs
are excluded from the Spearman plot because no control DEG reference exists.
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Embed editable TrueType text in PDF/SVG. Liberation Sans is the installed,
# metrically compatible Arial substitute on this system and is recognized by
# Adobe as an editable TrueType font.
plt.rcParams.update(
    {
        "font.family": "Liberation Sans",
        "font.sans-serif": ["Liberation Sans", "Arial", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
)

HERE = Path("output/4.loop/HiNT_CNV/04_reanalysis")
TAB = HERE / "08.tables"
FIG = HERE / "07.figures"
LOOP = pd.read_csv(TAB / "pairwise_loop_similarity_tolerant_recomputed.tsv", sep="\t")
ENRICH = pd.read_csv(
    TAB / "cell_line_pathway_enrichment_associated_genes.tsv", sep="\t"
)

SOLID = {"BRCA", "GBM", "NSCLC", "OS", "OV", "PRAD"}
HEM = {"LAML", "MCL", "T-ALL"}
COLORS = {
    "Same cancer type": "#4575B4",
    "Different cancer type": "#D73027",
    "Cancer-control": "#1A9850",
}


def broad(cancer):
    if cancer in SOLID:
        return "Solid"
    if cancer in HEM:
        return "Hematologic"
    return "Control"


def category(row):
    if row.cancer_a == row.cancer_b:
        return "Same cancer type"
    if row.cancer_a == "Control" or row.cancer_b == "Control":
        return "Cancer-control"
    return "Different cancer type"


def pathway_scores():
    # One score per cell line and predefined pathway; all pathways are shared.
    return ENRICH.pivot(index="cell_line", columns="pathway", values="score")


def spearman(a, b):
    x = pd.Series(a, dtype=float)
    y = pd.Series(b, dtype=float)
    if x.nunique() < 2 or y.nunique() < 2:
        return np.nan
    return float(x.rank().corr(y.rank()))


def ols_partial_r2(y, x, controls):
    """Incremental R2 and x coefficient after fixed pair-level controls."""
    y = np.asarray(y, float)
    x = np.asarray(x, float)
    c = np.asarray(controls, float)
    reduced = np.column_stack([np.ones(len(y)), c])
    full = np.column_stack([reduced, x])
    b0 = np.linalg.lstsq(reduced, y, rcond=None)[0]
    b1 = np.linalg.lstsq(full, y, rcond=None)[0]
    sse0 = np.sum((y - reduced @ b0) ** 2)
    sse1 = np.sum((y - full @ b1) ** 2)
    partial = (sse0 - sse1) / sse0 if sse0 > 0 else np.nan
    return float(b1[-1]), float(partial), float(sse0), float(sse1)


def qap_statistics(result, scores, n_perm=10000, seed=20260903):
    """QAP/Mantel-style node-label permutation preserving dyadic dependence."""
    valid = result["pathway_score_spearman_associated"].notna()
    q = result.loc[valid].copy()
    nodes = list(scores.index)
    node_index = {x: i for i, x in enumerate(nodes)}
    ia = np.array([node_index[x] for x in q.cell_a])
    ib = np.array([node_index[x] for x in q.cell_b])
    pathway_matrix = scores.loc[nodes].T.corr(method="spearman").to_numpy()
    ymat = (pathway_matrix + 1.0) / 2.0
    x = q.tolerant_jaccard.to_numpy(float)
    y = q.pathway_similarity_01.to_numpy(float)
    obs_rho = float(pd.Series(x).corr(pd.Series(y), method="spearman"))
    same_cancer = q.same_cancer.astype(int).to_numpy()
    same_lineage = q.same_lineage.astype(int).to_numpy()
    controls = np.column_stack([same_cancer, same_lineage])
    beta, partial_r2, _, _ = ols_partial_r2(y, x, controls)
    rng = np.random.default_rng(seed)
    rho_null = np.empty(n_perm)
    partial_null = np.empty(n_perm)
    # Store pooled null pathway similarities for a prespecified 95th-percentile
    # threshold without using the observed y distribution.
    null_values = np.empty(n_perm * len(q), dtype=float)
    for i in range(n_perm):
        perm = rng.permutation(len(nodes))
        yp = ymat[perm[ia], perm[ib]]
        null_values[i * len(q) : (i + 1) * len(q)] = yp
        rho_null[i] = pd.Series(x).corr(pd.Series(yp), method="spearman")
        _, partial_null[i], _, _ = ols_partial_r2(yp, x, controls)
    rho_p = (1 + np.sum(np.abs(rho_null) >= abs(obs_rho))) / (n_perm + 1)
    partial_p = (1 + np.sum(partial_null >= partial_r2)) / (n_perm + 1)
    threshold = float(np.quantile(null_values, 0.95))
    return {
        "n_valid_pairs": len(q),
        "n_permutations": n_perm,
        "seed": seed,
        "qap_spearman_rho": obs_rho,
        "qap_spearman_p_two_sided": rho_p,
        "ols_controlled_beta_loop_jaccard": beta,
        "controlled_partial_R2": partial_r2,
        "qap_partial_R2_p_one_sided": partial_p,
        "pathway_similarity_null_95th_percentile": threshold,
        "rho_null": rho_null,
        "partial_null": partial_null,
    }


def main():
    scores = pathway_scores()
    rows = []
    for _, row in LOOP.iterrows():
        a, b = row.cell_a, row.cell_b
        value = np.nan
        if a in scores.index and b in scores.index:
            value = spearman(scores.loc[a], scores.loc[b])
        out = row.to_dict()
        out.update(
            {
                "pair_category": category(row),
                "lineage_pair": f"{broad(row.cancer_a)}–{broad(row.cancer_b)}",
                "pathway_score_spearman_associated": value,
                "pathway_similarity_01": (
                    (value + 1.0) / 2.0 if np.isfinite(value) else np.nan
                ),
            }
        )
        rows.append(out)
    result = pd.DataFrame(rows)
    # Pair-level covariates are defined from the original cell-line labels.
    result["same_cancer"] = result["cancer_a"].eq(result["cancer_b"])
    result["same_lineage"] = result["lineage_a"].eq(result["lineage_b"])
    result["low_loop_high_pathway"] = False
    valid = result["pathway_score_spearman_associated"].notna()
    xmed = result.loc[valid, "tolerant_jaccard"].median()
    ymed = result.loc[valid, "pathway_similarity_01"].median()
    result.loc[valid, "low_loop_high_pathway"] = (
        result.loc[valid, "tolerant_jaccard"] < xmed
    ) & (result.loc[valid, "pathway_similarity_01"] > ymed)
    result.to_csv(
        TAB / "pairwise_loop_tolerant_pathway_relationship_associated_genes.tsv",
        sep="\t",
        index=False,
    )

    summary = []
    for label, q in [
        ("all_990_pairs", result),
        ("pathway_score_valid_pairs", result[valid]),
        (
            "low_loop_high_pathway_valid_pairs",
            result[valid & result.low_loop_high_pathway],
        ),
    ]:
        summary.append(
            {
                "set": label,
                "n_pairs": len(q),
                "proportion_of_all_990": len(q) / len(result),
                "proportion_of_valid_pairs": (
                    len(q) / valid.sum() if valid.sum() else np.nan
                ),
            }
        )
    q = result[valid]
    summary.extend(
        [
            {
                "set": "valid_pair_spearman",
                "n_pairs": len(q),
                "proportion_of_all_990": np.nan,
                "proportion_of_valid_pairs": np.nan,
                "value": q["tolerant_jaccard"].corr(
                    q["pathway_score_spearman_associated"], method="spearman"
                ),
            },
            {
                "set": "all_990_cancer_control_pairs_without_pathway_score",
                "n_pairs": int((~valid).sum()),
                "proportion_of_all_990": int((~valid).sum()) / len(result),
                "proportion_of_valid_pairs": np.nan,
            },
        ]
    )
    pd.DataFrame(summary).to_csv(
        TAB / "Figure_H_loop_pathway_relationship_summary.tsv", sep="\t", index=False
    )

    qap = qap_statistics(result, scores, n_perm=10000, seed=20260903)
    q1 = float(q.tolerant_jaccard.quantile(0.25))
    low = q[q.tolerant_jaccard <= q1]
    low_median = float(low.pathway_similarity_01.median())
    low_high_prop = float(
        (
            low.pathway_similarity_01 > qap["pathway_similarity_null_95th_percentile"]
        ).mean()
    )
    qap_summary = pd.DataFrame(
        [{k: v for k, v in qap.items() if k not in {"rho_null", "partial_null"}}]
    )
    qap_summary["low_loop_q1"] = q1
    qap_summary["low_loop_n_pairs"] = len(low)
    qap_summary["low_loop_pathway_similarity_median"] = low_median
    qap_summary["low_loop_pathway_similarity_above_null95_proportion"] = low_high_prop
    qap_summary.to_csv(TAB / "Figure_H_QAP_statistics.tsv", sep="\t", index=False)
    pd.DataFrame(
        {
            "qap_null_rho": qap["rho_null"],
            "qap_null_controlled_partial_R2": qap["partial_null"],
        }
    ).to_csv(TAB / "Figure_H_QAP_null_distribution.tsv", sep="\t", index=False)

    # The scatter panel is square; the lower panel is the marginal density of
    # the tolerant loop Jaccard values and shares the same 0–1 x-axis.
    # Keep the scatter and marginal density together on the left, with a
    # dedicated right-hand annotation column so no statistical text overlays
    # the data. The scatter itself remains square.
    fig = plt.figure(figsize=(11.6, 8.2))
    grid_spec = fig.add_gridspec(
        2,
        2,
        height_ratios=[5.2, 1.35],
        width_ratios=[5.9, 3.0],
        hspace=0.10,
        wspace=0.10,
        left=0.08,
        right=0.98,
        top=0.96,
        bottom=0.10,
    )
    ax = fig.add_subplot(grid_spec[0, 0])
    density_ax = fig.add_subplot(grid_spec[1, 0], sharex=ax)
    note_ax = fig.add_subplot(grid_spec[:, 1])
    note_ax.axis("off")
    for label in ["Different cancer type", "Same cancer type", "Cancer-control"]:
        q = result[valid & result.pair_category.eq(label)]
        if len(q):
            ax.scatter(
                q.tolerant_jaccard,
                q.pathway_similarity_01,
                s=26,
                alpha=0.58,
                linewidths=0.25,
                edgecolors="white",
                color=COLORS[label],
                label=label,
                zorder=3,
            )

    # Regression lines for same-cancer and different-cancer pairs only.
    line_x = np.linspace(
        result.loc[valid, "tolerant_jaccard"].min(),
        result.loc[valid, "tolerant_jaccard"].max(),
        100,
    )
    for label, style in [("Same cancer type", "-"), ("Different cancer type", "--")]:
        q = result[valid & result.pair_category.eq(label)]
        if len(q) >= 3 and q.tolerant_jaccard.nunique() > 1:
            coef = np.polyfit(q.tolerant_jaccard, q.pathway_similarity_01, 1)
            ax.plot(
                line_x,
                np.polyval(coef, line_x),
                color=COLORS[label],
                linewidth=1.8,
                linestyle=style,
                zorder=4,
            )

    ax.axvspan(0, q1, color="#F4A261", alpha=0.13, zorder=0)
    ax.axvline(q1, color="#B5651D", linewidth=1.0, linestyle="--", zorder=1)
    ax.axvline(xmed, color="#555555", linewidth=1.0, linestyle=":", zorder=1)
    ax.axhline(ymed, color="#555555", linewidth=1.0, linestyle=":", zorder=1)
    ax.fill_between(
        [result.loc[valid, "tolerant_jaccard"].min(), xmed],
        ymed,
        result.loc[valid, "pathway_similarity_01"].max(),
        color="#FEE8C8",
        alpha=0.28,
        zorder=0,
    )

    rho = result.loc[valid, "tolerant_jaccard"].corr(
        result.loc[valid, "pathway_score_spearman_associated"], method="spearman"
    )
    n_left_upper = int(result.loc[valid, "low_loop_high_pathway"].sum())
    n_valid = int(valid.sum())
    n_missing = len(result) - n_valid
    ax.set_title("")
    ax.set_xlabel("")
    ax.set_ylabel("Pathway similarity\n[(Spearman ρ + 1) / 2]", fontsize=10)
    ax.set_xlim(0, 0.5)
    ax.set_ylim(0, 1)
    ax.set_box_aspect(1)
    ax.grid(axis="both", color="#E5E5E5", linewidth=0.6, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=10)
    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=COLORS["Same cancer type"],
            markeredgecolor="white",
            markersize=7,
            label="Same cancer type",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=COLORS["Different cancer type"],
            markeredgecolor="white",
            markersize=7,
            label="Different cancer type",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=COLORS["Cancer-control"],
            markeredgecolor="white",
            markersize=7,
            label="Cancer-control",
        ),
        Line2D(
            [0],
            [0],
            color="#555555",
            linestyle=":",
            linewidth=1.2,
            label="Pairwise medians",
        ),
        Line2D(
            [0],
            [0],
            color="#F4A261",
            linewidth=7,
            alpha=0.35,
            label="Lowest loop-overlap quartile",
        ),
    ]

    def kde(values, grid):
        values = np.asarray(values, dtype=float)
        values = values[np.isfinite(values)]
        if len(values) < 2:
            return np.zeros_like(grid)
        bandwidth = 1.06 * values.std(ddof=1) * len(values) ** (-1 / 5)
        bandwidth = max(float(bandwidth), 0.006)
        z = (grid[:, None] - values[None, :]) / bandwidth
        return np.exp(-0.5 * z * z).sum(axis=1) / (
            len(values) * bandwidth * np.sqrt(2 * np.pi)
        )

    density_ax.set_facecolor("white")
    density_grid = np.linspace(0, 0.5, 600)
    all_density = kde(result.loc[valid, "tolerant_jaccard"], density_grid)
    density_ax.fill_between(
        density_grid,
        0,
        all_density,
        color="#BDBDBD",
        alpha=0.35,
        label="All valid pairs",
    )
    for label in ["Different cancer type", "Same cancer type", "Cancer-control"]:
        q = result[valid & result.pair_category.eq(label)]
        if len(q):
            density_ax.plot(
                density_grid,
                kde(q.tolerant_jaccard, density_grid),
                color=COLORS[label],
                linewidth=1.4,
                alpha=0.9,
            )
    density_ax.axvline(q1, color="#B5651D", linewidth=1.0, linestyle="--")
    density_ax.axvline(xmed, color="#555555", linewidth=1.0, linestyle=":")
    density_ax.set_xlim(0, 0.5)
    density_ax.set_ylabel("Density", fontsize=9)
    density_ax.set_xlabel("±10 kb tolerant loop Jaccard", fontsize=10)
    density_ax.tick_params(axis="both", labelsize=8)
    density_ax.grid(axis="x", color="#E5E5E5", linewidth=0.5)
    density_ax.spines["top"].set_visible(False)
    density_ax.spines["right"].set_visible(False)
    density_ax.spines["left"].set_visible(False)
    density_ax.text(
        0.02,
        0.92,
        "Marginal distribution of loop Jaccard",
        transform=density_ax.transAxes,
        fontsize=8.5,
        color="#555555",
        ha="left",
        va="top",
    )
    # All figure-level explanatory text is placed in the right-hand blank
    # column. Axis labels remain on their respective axes for readability.
    note_ax.text(
        0.02,
        0.98,
        "Low loop overlap is compatible\nwith preserved pathway similarity",
        ha="left",
        va="top",
        fontsize=13,
        fontweight="bold",
        color="#222222",
        wrap=True,
    )
    note_ax.text(
        0.02,
        0.78,
        f"QAP / controlled association\n\n"
        f"Valid pairs: {n_valid}/{len(result)}\n"
        f"QAP Spearman ρ = {qap['qap_spearman_rho']:.3f}\n"
        f"QAP P = {qap['qap_spearman_p_two_sided']:.4g}\n\n"
        f"Controlled loop effect β = {qap['ols_controlled_beta_loop_jaccard']:.3f}\n"
        f"Partial R² = {qap['controlled_partial_R2']:.4f}\n"
        f"QAP P = {qap['qap_partial_R2_p_one_sided']:.4g}",
        ha="left",
        va="top",
        fontsize=10,
        color="#222222",
    )
    note_ax.text(
        0.02,
        0.47,
        f"Lowest loop-overlap quartile\n\n"
        f"n = {len(low)}; Jaccard ≤ {q1:.3f}\n"
        f"Median pathway similarity = {low_median:.3f}\n"
        f"Above null 95th percentile\n"
        f"({qap['pathway_similarity_null_95th_percentile']:.3f}): {low_high_prop:.1%}",
        ha="left",
        va="top",
        fontsize=10,
        color="#7A4A12",
        bbox=dict(
            boxstyle="round,pad=0.45",
            facecolor="#FFF8EF",
            edgecolor="#D9A66A",
            alpha=0.94,
        ),
    )
    note_ax.legend(
        handles=handles,
        loc="lower left",
        bbox_to_anchor=(0.02, 0.16),
        fontsize=9.5,
        frameon=True,
        framealpha=0.95,
        borderpad=0.55,
        labelspacing=0.65,
        handlelength=2.0,
    )
    note_ax.text(
        0.02,
        0.02,
        "Dashed colored line: lowest-quartile cutoff\n"
        "Dotted gray lines: pairwise medians\n"
        "Shaded region: lowest loop-overlap quartile\n\n"
        f"{n_missing} cancer–control pairs omitted because no\n"
        "matched Control DEG reference exists.",
        ha="left",
        va="bottom",
        fontsize=8.5,
        color="#555555",
    )
    fig.savefig(
        FIG / "Figure_H_loop_pathway_relationship_revised.pdf",
        bbox_inches="tight",
        facecolor="white",
    )
    fig.savefig(
        FIG / "Figure_H_loop_pathway_relationship_revised.png",
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
    )
    plt.close(fig)
    print(f"saved {FIG / 'Figure_H_loop_pathway_relationship_revised.pdf'}")
    print(f"saved {FIG / 'Figure_H_loop_pathway_relationship_revised.png'}")
    print(
        f"all_pairs={len(result)} valid_pairs={n_valid} missing_pathway={n_missing} qap_rho={qap['qap_spearman_rho']:.6f} qap_p={qap['qap_spearman_p_two_sided']:.6g} partial_R2={qap['controlled_partial_R2']:.6f} low_q1={q1:.6f} low_median={low_median:.6f} low_above_null95={low_high_prop:.6f}"
    )


if __name__ == "__main__":
    main()
