import os
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import bioframe
import cooler
import cooltools
from matplotlib import rcParams
from scipy import stats

# ============================================================
# ============================================================
warnings.filterwarnings("ignore")

plt.style.use("default")
rcParams["font.family"] = "sans-serif"
rcParams["font.sans-serif"] = ["Arial"]
rcParams["axes.edgecolor"] = "#595959"
rcParams["axes.linewidth"] = 1.5


# ============================================================
# ============================================================

resolution = 10000

distance_range = (0, 100000)

folder = "data/cancer-cell-line-models/cool/10kb"

output_dir = "output/1.interaction_decay/contact_probability"
os.makedirs(output_dir, exist_ok=True)


# ============================================================
# ============================================================
#
#

sample_to_cancer = {
    # control
    "GM12878_10kb": "Control",
    # breast cancer
    "BT549_10kb": "Breast_cancer",
    # 'MCF7_10kb': 'Breast_cancer',
    # 'T47D_10kb': 'Breast_cancer',
    # pancreatic cancer
    "Capan1_10kb": "Pancreatic_cancer",
    # 'PANC1_10kb': 'Pancreatic_cancer',
    # leukemia
    "HL_60_10kb": "Leukemia",
    # osteosarcoma
    "MG63_10kb": "Osteosarcoma",
    # lung cancer
    "NCI_H1975_10kb": "Lung_cancer",
    # 'A549_10kb': 'Lung_cancer',
    # 'NCI_H1299_10kb': 'Lung_cancer',
    # glioblastoma
    "U118_MG_10kb": "Glioblastoma",
    # 'U87_10kb': 'Glioblastoma',
}


# ============================================================
# ============================================================

selected_cancer_types = [
    "Control",
    "Breast_cancer",
    "Pancreatic_cancer",
    "Leukemia",
    "Osteosarcoma",
    "Lung_cancer",
    "Glioblastoma",
]

custom_colors = {
    "Control": "#c0c0c0",
    "Breast_cancer": "#F2BA02",
    "Pancreatic_cancer": "#A77198",
    "Leukemia": "#7DC14F",
    "Osteosarcoma": "#4874CB",
    "Lung_cancer": "#C45050",
    "Glioblastoma": "#F7941D",
}

selected_samples = list(sample_to_cancer.keys())


# ============================================================
# ============================================================

available_samples = [
    os.path.splitext(f)[0] for f in os.listdir(folder) if f.endswith(".cool")
]

print("Available samples in folder:")
print(available_samples)

print("\nSelected samples found in folder:")
print([s for s in selected_samples if s in available_samples])

print("\nSelected samples missing from folder:")
print([s for s in selected_samples if s not in available_samples])


# ============================================================
# ============================================================

all_data = []

hg19_chromsizes = bioframe.fetch_chromsizes("hg19")
hg19_centromeres = bioframe.fetch_centromeres("hg19")
hg19_arms = bioframe.make_chromarms(hg19_chromsizes, hg19_centromeres)

for filename in os.listdir(folder):

    if not filename.endswith(".cool"):
        continue

    cell_line = os.path.splitext(filename)[0]

    if cell_line not in selected_samples:
        continue

    file_path = os.path.join(folder, filename)
    cancer_type = sample_to_cancer[cell_line]

    print(f"\nProcessing: {cell_line}")
    print(f"Cancer type: {cancer_type}")

    try:
        clr = cooler.Cooler(file_path)

        view_df = hg19_arms[hg19_arms.chrom.isin(clr.chromnames)]

        cvd_inter = cooltools.expected_cis(
            clr=clr, view_df=view_df, smooth=True, aggregate_smoothed=True, nproc=10
        )

        mask = (
            (cvd_inter["dist_bp"] >= distance_range[0])
            & (cvd_inter["dist_bp"] <= distance_range[1])
            & (~np.isnan(cvd_inter["balanced.avg.smoothed.agg"]))
        )

        selected_data = cvd_inter.loc[mask, "balanced.avg.smoothed.agg"]

        print(f"Found {len(selected_data)} data points in range")

        if len(selected_data) > 0:
            all_data.append(
                pd.DataFrame(
                    {
                        "cell_line": cell_line,
                        "cancer_type": cancer_type,
                        "contact_prob": selected_data.values,
                    }
                )
            )
        else:
            print(f"Warning: No valid data in distance range for {cell_line}")

    except Exception as e:
        print(f"Error processing {cell_line}: {str(e)}")


# ============================================================
# ============================================================

if not all_data:
    raise ValueError("No valid data found for any selected sample!")

combined_df = pd.concat(all_data, ignore_index=True)

print("\nSummary statistics by cell line:")
print(combined_df.groupby("cell_line")["contact_prob"].describe())

print("\nSummary statistics by cancer type:")
print(combined_df.groupby("cancer_type")["contact_prob"].describe())

print("\nCell lines included in each cancer type:")
print(
    combined_df[["cell_line", "cancer_type"]]
    .drop_duplicates()
    .groupby("cancer_type")["cell_line"]
    .apply(list)
)

combined_output_file = os.path.join(
    output_dir,
    f"combined_contact_probability_by_cancer_type_{distance_range[0]//1000}-{distance_range[1]//1000}kb.tsv",
)
combined_df.to_csv(combined_output_file, sep="\t", index=False)

print(f"\nCombined data saved to: {combined_output_file}")


# ============================================================
# ============================================================

control_group = "Control"

if control_group not in combined_df["cancer_type"].unique():
    raise ValueError(f"Control group '{control_group}' not found in combined_df!")

control_data = combined_df.loc[
    combined_df["cancer_type"] == control_group, "contact_prob"
]

stat_results = pd.DataFrame(
    columns=["Comparison", "U_statistic", "p_value", "p_adjusted"]
)

available_cancer_types = combined_df["cancer_type"].unique().tolist()

plot_groups = [g for g in selected_cancer_types if g in available_cancer_types]

extra_groups = [g for g in available_cancer_types if g not in plot_groups]
plot_groups = plot_groups + extra_groups

experimental_groups = [g for g in plot_groups if g != control_group]

for group in experimental_groups:

    exp_data = combined_df.loc[combined_df["cancer_type"] == group, "contact_prob"]

    if len(exp_data) == 0:
        print(f"Warning: No data for {group}, skipped.")
        continue

    # Mann-Whitney U test
    u_stat, p_value = stats.mannwhitneyu(
        control_data, exp_data, alternative="two-sided"
    )

    stat_results = pd.concat(
        [
            stat_results,
            pd.DataFrame(
                {
                    "Comparison": [f"{control_group} vs {group}"],
                    "U_statistic": [u_stat],
                    "p_value": [p_value],
                    "p_adjusted": [np.nan],
                }
            ),
        ],
        ignore_index=True,
    )

if len(stat_results) > 0:
    stat_results["p_adjusted"] = stats.false_discovery_control(
        stat_results["p_value"], method="bh"
    )

print("\nPairwise comparison results by cancer type:")
print(stat_results)

stats_output_file = os.path.join(
    output_dir,
    f"statistical_results_by_cancer_type_vs_control_{distance_range[0]//1000}-{distance_range[1]//1000}kb.tsv",
)
stat_results.to_csv(stats_output_file, sep="\t", index=False)

print(f"\nStatistical results saved to: {stats_output_file}")


# ============================================================
# ============================================================

plt.figure(figsize=(6.5, 8), facecolor="white")
ax = plt.gca()

data = []
labels = []

for group in plot_groups:

    group_df = combined_df[combined_df["cancer_type"] == group]
    group_data = group_df["contact_prob"]

    n_cell_lines = group_df["cell_line"].nunique()
    n_points = len(group_data)

    data.append(group_data)

    labels.append(
        f"{group.replace('_', ' ')}\n" f"cell lines={n_cell_lines}\n" f"n={n_points}"
    )

box = ax.boxplot(
    data,
    positions=range(len(plot_groups)),
    labels=labels,
    patch_artist=True,
    widths=0.5,
    showfliers=True,
    flierprops=dict(
        marker="o", color="gray", markersize=3, markerfacecolor="gray", alpha=0.6
    ),
    medianprops={"color": "white", "linewidth": 1.5},
    whiskerprops={"color": "#595959", "linewidth": 1},
    capprops={"linewidth": 0},
)

for patch, group in zip(box["boxes"], plot_groups):

    color = custom_colors.get(group, "#999999")

    patch.set_facecolor(color)
    patch.set_edgecolor(color)
    patch.set_linewidth(1.5)
    patch.set_alpha(0.9)


# ============================================================
# ============================================================

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_color("#595959")
ax.spines["bottom"].set_color("#595959")

ax.set_ylabel("Contact Probability", fontsize=12)

ax.set_title(
    f"Contact Probability Distribution by Cancer Type\n"
    f"({distance_range[0]//1000}-{distance_range[1]//1000} kb)",
    fontsize=13,
    pad=12,
)

ax.set_xticks(range(len(plot_groups)))
ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=9)
ax.tick_params(axis="y", labelsize=10)

ax.set_yscale("log")

ax.set_ylim(bottom=1e-4, top=1e-1)


# ============================================================
# ============================================================

y_max = ax.get_ylim()[1]
y_step = y_max * 0.05

control_x = plot_groups.index(control_group)

sig_count = 0

for group in experimental_groups:

    if group not in plot_groups:
        continue

    result_row = stat_results[
        stat_results["Comparison"] == f"{control_group} vs {group}"
    ]

    if result_row.empty:
        continue

    p_adj = result_row.iloc[0]["p_adjusted"]

    if p_adj < 0.001:
        sig_symbol = "***"
    elif p_adj < 0.01:
        sig_symbol = "**"
    elif p_adj < 0.05:
        sig_symbol = "*"
    else:
        continue

    group_x = plot_groups.index(group)

    sig_count += 1
    line_y = y_max + sig_count * y_step

    ax.plot([control_x, group_x], [line_y, line_y], color="black", lw=1.2)

    ax.text(
        (control_x + group_x) / 2,
        line_y + y_step * 0.15,
        sig_symbol,
        ha="center",
        va="bottom",
        color="black",
        fontsize=12,
    )

ax.set_ylim(top=y_max + (sig_count + 2) * y_step)


# ============================================================
# ============================================================

plt.tight_layout()

output_file = os.path.join(
    output_dir,
    f"contact_prob_boxplot_by_cancer_type_{distance_range[0]//1000}-{distance_range[1]//1000}kb.pdf",
)

plt.savefig(output_file, dpi=300, bbox_inches="tight")
plt.close()

print(f"\nPlot saved to: {output_file}")
