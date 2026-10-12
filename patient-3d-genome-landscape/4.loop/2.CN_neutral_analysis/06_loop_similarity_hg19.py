#!/usr/bin/env python3
"""Complete-link, one-loop-per-cancer position groups and set-based Jaccard."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collections import Counter
from itertools import combinations
import argparse, hashlib, json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update(
    {"font.family": "Liberation Sans", "pdf.fonttype": 42, "axes.unicode_minus": False}
)
import matplotlib.pyplot as plt

from workflow_paths import RESULT_ROOT as ROOT, SIMILARITY_ROOT as OUT, LIFTOVER_ROOT

CANCERS = ["NSCLC", "BRCA", "LAML"]
COORD = ["chr1", "x1", "x2", "chr2", "y1", "y2"]
TC = ["x1", "x2", "y1", "y2"]
TOL = 10000
SOURCES = {
    c: ROOT / f"03_CN_neutral_loops/{c}/res_100kb/CN_neutral_differential_loops.bedpe"
    for c in ["BRCA", "NSCLC"]
}
SOURCES["LAML"] = LIFTOVER_ROOT / "LAML_CN_neutral_differential_loops_hg19_valid.bedpe"


def markdown(frame):
    rows = [list(frame.columns), ["---"] * len(frame.columns)] + frame.astype(
        str
    ).values.tolist()
    return "\n".join("| " + " | ".join(r) + " |" for r in rows)


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def load():
    rows = []
    audit = []
    for cancer in CANCERS:
        frame = pd.read_csv(SOURCES[cancer], sep="\t")
        seen = {}
        duplicates = []
        invalid = []
        for idx, r in enumerate(frame.itertuples(), 1):
            a = (str(r.chr1), int(r.x1), int(r.x2))
            b = (str(r.chr2), int(r.y1), int(r.y2))
            if not (a[2] > a[1] >= 0 and b[2] > b[1] >= 0):
                invalid.append(
                    {
                        "cancer": cancer,
                        "original_row_1based": idx,
                        **dict(zip(COORD, a + b)),
                        "reason": "nonpositive_anchor_length_or_negative_start",
                    }
                )
                continue
            swapped = a > b
            if swapped:
                a, b = b, a
            key = a + b
            sid = r.loop_id if cancer == "LAML" else f"{cancer}_loop_{idx:06d}"
            if key in seen:
                duplicates.append(
                    {
                        "cancer": cancer,
                        "source_loop_id": sid,
                        "retained_loop_id": seen[key],
                    }
                )
                continue
            seen[key] = sid
            rows.append(
                {
                    "cancer": cancer,
                    "source_loop_id": sid,
                    "original_row_1based": idx,
                    **dict(zip(COORD, key)),
                    "anchors_swapped_for_matching": swapped,
                }
            )
        pd.DataFrame(
            invalid, columns=["cancer", "original_row_1based", *COORD, "reason"]
        ).to_csv(OUT / f"{cancer}_invalid_input_intervals.tsv", sep="\t", index=False)
        pd.DataFrame(
            duplicates, columns=["cancer", "source_loop_id", "retained_loop_id"]
        ).to_csv(OUT / f"{cancer}_canonical_duplicate_rows.tsv", sep="\t", index=False)
        audit.append(
            {
                "cancer": cancer,
                "genome": "hg19",
                "source_file": str(SOURCES[cancer]),
                "raw_loop_n": len(frame),
                "invalid_interval_n": len(invalid),
                "canonical_duplicate_n": len(duplicates),
                "analyzed_loop_n": len(seen),
                "source_collapsed_loop_n": int(
                    (
                        frame.chr1.eq(frame.chr2)
                        & frame.x1.eq(frame.y1)
                        & frame.x2.eq(frame.y2)
                    ).sum()
                ),
                "source_sha256": sha(SOURCES[cancer]),
            }
        )
    data = (
        pd.DataFrame(rows)
        .sort_values(COORD + ["cancer", "source_loop_id"])
        .reset_index(drop=True)
    )
    data.insert(0, "node_id", np.arange(len(data)))
    data.to_csv(
        OUT / "normalized_hg19_input_loops.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    pd.DataFrame(audit).to_csv(OUT / "input_audit.tsv", sep="\t", index=False)
    return data, audit


def match(data):
    coords = data[TC].to_numpy(dtype=np.int64)
    labels = data.cancer.to_numpy()
    edges = []
    for _, indices in data.groupby(["chr1", "chr2"]).groups.items():
        ids = np.asarray(indices)
        tree = cKDTree(coords[ids])
        for i, j in tree.query_pairs(TOL, p=np.inf, output_type="ndarray"):
            i, j = int(ids[i]), int(ids[j])
            if labels[i] == labels[j]:
                continue
            d = np.abs(coords[i] - coords[j])
            edges.append((int(d.max()), int(d.sum()), i, j))
    edges.sort()
    parent = np.arange(len(data))
    members = {i: [i] for i in range(len(data))}
    edge_rows = []

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = int(parent[i])
        return i

    for maximum, total, i, j in edges:
        a, b = find(i), find(j)
        if a == b:
            decision = "already_same_group"
        elif len(set(labels[members[a] + members[b]])) < len(members[a] + members[b]):
            decision = "rejected_same_cancer_competition"
        elif np.ptp(coords[members[a] + members[b]], axis=0).max() > TOL:
            decision = "rejected_non_complete_link"
        else:
            decision = "merged"
            lo, hi = min(a, b), max(a, b)
            parent[hi] = lo
            members[lo] = sorted(members[lo] + members[hi])
            del members[hi]
        edge_rows.append(
            {
                "node1": i,
                "node2": j,
                "cancer1": labels[i],
                "cancer2": labels[j],
                "loop_id1": data.iloc[i].source_loop_id,
                "loop_id2": data.iloc[j].source_loop_id,
                "max_boundary_offset_bp": maximum,
                "sum_boundary_offset_bp": total,
                "decision": decision,
            }
        )
    edge_df = pd.DataFrame(
        edge_rows,
        columns=[
            "node1",
            "node2",
            "cancer1",
            "cancer2",
            "loop_id1",
            "loop_id2",
            "max_boundary_offset_bp",
            "sum_boundary_offset_bp",
            "decision",
        ],
    )
    edge_df.to_csv(
        OUT / "all_tolerance_candidate_edges.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    groups = []
    long = []
    for k, ids in enumerate(sorted(members.values(), key=lambda x: min(x)), 1):
        group_id = f"position_group_{k:06d}"
        patterns = {labels[i]: i for i in ids}
        spread = int(np.ptp(coords[ids], axis=0).max())
        assert spread <= TOL
        # Medoid represents a real member; never merge intervals or change input coordinates.
        cost = [np.abs(coords[ids] - coords[i]).sum() for i in ids]
        rep = ids[int(np.argmin(cost))]
        record = {
            "position_group_id": group_id,
            "pattern": "".join(str(int(c in patterns)) for c in CANCERS),
            "member_n": len(ids),
            "maximum_member_pair_offset_bp": spread,
            "representative_cancer": labels[rep],
            "representative_loop_id": data.iloc[rep].source_loop_id,
            **{"representative_" + c: data.iloc[rep][c] for c in COORD},
        }
        record.update({c: int(c in patterns) for c in CANCERS})
        groups.append(record)
        for i in ids:
            long.append({"position_group_id": group_id, **data.iloc[i].to_dict()})
    group = pd.DataFrame(groups)
    membership = pd.DataFrame(long)
    group.to_csv(OUT / "position_groups.tsv", sep="\t", index=False)
    membership.to_csv(
        OUT / "position_group_membership.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    assert len(membership) == len(data) and membership.node_id.is_unique
    assert (
        membership.groupby("position_group_id")
        .cancer.nunique()
        .eq(membership.groupby("position_group_id").size())
        .all()
    )
    return group, edge_df


def tables(groups, audit):
    counts = groups.groupby("pattern").size().to_dict()
    patterns = ["111", "110", "101", "011", "100", "010", "001"]
    upset = pd.DataFrame(
        [
            {
                "pattern": p,
                **{c: int(p[i]) for i, c in enumerate(CANCERS)},
                "position_group_n": counts.get(p, 0),
            }
            for p in patterns
        ]
    )
    upset.to_csv(OUT / "UpSet_intersection_counts.tsv", sep="\t", index=False)
    sets = {c: set(groups.loc[groups[c].eq(1), "position_group_id"]) for c in CANCERS}
    assert all(len(sets[a["cancer"]]) == a["analyzed_loop_n"] for a in audit)
    matrix = pd.DataFrame(np.eye(3), index=CANCERS, columns=CANCERS)
    pairs = []
    for a, b in combinations(CANCERS, 2):
        inter = len(sets[a] & sets[b])
        union = len(sets[a] | sets[b])
        j = inter / union
        matrix.loc[a, b] = matrix.loc[b, a] = j
        pairs.append(
            {
                "cancer1": a,
                "cancer2": b,
                "n1": len(sets[a]),
                "n2": len(sets[b]),
                "intersection_n": inter,
                "union_n": union,
                "jaccard": j,
            }
        )
    matrix.to_csv(OUT / "Diff_loop_Jaccard_matrix.tsv", sep="\t", index_label="cancer")
    pd.DataFrame(pairs).to_csv(
        OUT / "Diff_loop_Jaccard_pairwise_summary.tsv", sep="\t", index=False
    )
    return matrix, upset


def plot(matrix, upset):
    values = matrix.to_numpy()
    mask = np.tri(3, k=-1, dtype=bool)
    vmax = max(values[mask].max(), 0.01)
    fig, ax = plt.subplots(figsize=(5.8, 5.1))
    cmap = plt.get_cmap("Blues").copy()
    cmap.set_bad("white")
    im = ax.imshow(np.ma.masked_where(~mask, values), cmap=cmap, vmin=0, vmax=vmax)
    for i in range(3):
        ax.text(i, i, "1.000", ha="center", va="center", fontsize=11, color="#666666")
        for j in range(i):
            ax.text(
                j,
                i,
                f"{values[i,j]:.4f}",
                ha="center",
                va="center",
                fontsize=12,
                color="white" if values[i, j] > vmax * 0.55 else "#222222",
            )
    ax.set_xticks(range(3), CANCERS, fontsize=11)
    ax.set_yticks(range(3), CANCERS, fontsize=11)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title(
        "CN-neutral Diff loop Jaccard\nhg19; anchor offset ≤10 kb",
        fontweight="bold",
        fontsize=12,
        pad=18,
    )
    cb = fig.colorbar(im, ax=ax, shrink=0.68, pad=0.08)
    cb.set_label("Jaccard (pairwise cells)")
    fig.tight_layout()
    fig.savefig(OUT / "Diff_loop_Jaccard_triangle_heatmap.pdf", bbox_inches="tight")
    fig.savefig(
        OUT / "Diff_loop_Jaccard_triangle_heatmap.png", dpi=400, bbox_inches="tight"
    )
    plt.close(fig)
    # Classic UpSet: exclusive intersections above, connected membership dots below, set sizes at left.
    fig = plt.figure(figsize=(11, 6.8))
    gs = fig.add_gridspec(
        2, 2, width_ratios=[2.3, 7], height_ratios=[3.2, 1.8], hspace=0.07, wspace=0.04
    )
    top = fig.add_subplot(gs[0, 1])
    dots = fig.add_subplot(gs[1, 1], sharex=top)
    left = fig.add_subplot(gs[1, 0], sharey=dots)
    patterns = upset.pattern.tolist()
    x = np.arange(7)
    n = upset.position_group_n.to_numpy()
    colors = [
        "#7B3294" if p == "111" else "#4C78A8" if p.count("1") == 2 else "#888888"
        for p in patterns
    ]
    top.bar(x, n, color=colors, width=0.65)
    for i, k in enumerate(n):
        top.text(
            i,
            k + max(n.max() * 0.015, 1),
            f"{k:,}",
            ha="center",
            va="bottom",
            fontsize=10,
        )
    top.set_ylabel("Exclusive position-group count")
    top.set_ylim(0, n.max() * 1.15 + 1)
    top.tick_params(axis="x", bottom=False, labelbottom=False)
    top.spines[["top", "right", "bottom"]].set_visible(False)
    for row in range(3):
        if row % 2 == 0:
            dots.axhspan(row - 0.45, row + 0.45, color="#f2f2f2", zorder=0)
    for i, p in enumerate(patterns):
        active = [j for j, b in enumerate(p) if b == "1"]
        dots.scatter([i] * 3, range(3), s=45, c="#d4d4d4", zorder=1)
        dots.scatter([i] * len(active), active, s=55, c=colors[i], zorder=3)
        if len(active) > 1:
            dots.plot(
                [i, i], [min(active), max(active)], color=colors[i], lw=2, zorder=2
            )
    dots.set_xticks(x, patterns, fontsize=10)
    dots.set_yticks(range(3), CANCERS, fontsize=11)
    dots.yaxis.tick_right()
    dots.tick_params(length=0, pad=8)
    dots.set_ylim(2.6, -0.6)
    dots.set_xlim(-0.65, 6.65)
    for sp in dots.spines.values():
        sp.set_visible(False)
    totals = [int((upset[c] * upset.position_group_n).sum()) for c in CANCERS]
    left.barh(range(3), totals, height=0.5, color="#4C78A8")
    left.invert_xaxis()
    left.tick_params(axis="y", left=False, labelleft=False)
    left.set_xlabel("Loop set size")
    left.spines[["top", "left", "right"]].set_visible(False)
    for row, total in enumerate(totals):
        left.text(
            total + max(totals) * 0.025,
            row,
            f"{total:,}",
            ha="right",
            va="center",
            fontsize=9,
        )
    left.set_xlim(max(totals) * 1.28, 0)
    fig.suptitle(
        "CN-neutral Diff loop positional overlap\nhg19; both anchors within 10 kb; one loop per cancer per group",
        fontweight="bold",
        fontsize=12,
        y=0.98,
    )
    fig.subplots_adjust(top=0.85, left=0.06, right=0.9, bottom=0.09)
    fig.savefig(OUT / "Diff_loop_position_overlap_UpSet_10kb.pdf", bbox_inches="tight")
    fig.savefig(
        OUT / "Diff_loop_position_overlap_UpSet_10kb.png", dpi=400, bbox_inches="tight"
    )
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    parser = argparse.ArgumentParser()
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if args.plot_only:
        plot(
            pd.read_csv(OUT / "Diff_loop_Jaccard_matrix.tsv", sep="\t", index_col=0),
            pd.read_csv(
                OUT / "UpSet_intersection_counts.tsv", sep="\t", dtype={"pattern": str}
            ),
        )
        return
    data, audit = load()
    groups, edges = match(data)
    matrix, upset = tables(groups, audit)
    plot(matrix, upset)
    params = {
        "genome": "hg19",
        "cancer_order": CANCERS,
        "tolerance_bp": TOL,
        "matching": "both chromosomes agree after anchor canonicalization; all four start/end absolute differences <=10000",
        "group_algorithm": "deterministic shortest-edge greedy complete-link, at most one loop per cancer per group",
        "edge_priority": "max four-boundary offset, sum offset, coordinate-sorted node IDs",
        "nontransitive_tolerance": "all member pairs must meet tolerance; connected components are not used",
        "ambiguity": "competing matches resolved greedily; not claimed maximum-cardinality or unique biological assignment; decisions retained",
        "jaccard": "intersection/union of shared position_group_ID sets, same groups as UpSet",
        "deduplication": "exact six-coordinate duplicates after unordered-anchor canonicalization only; same-cancer nearby loops are not collapsed",
        "source_filter": "current BRCA/NSCLC CN-neutral Diff loops, malformed/empty BED anchors explicitly excluded; LAML valid hg19 liftOver only; no extra DEG or FDR filter",
        "source_collapsed_loops": "BRCA/NSCLC native zero-span loops retained and counted in input audit; LAML used existing QC-valid set",
        "input_audit": audit,
        "candidate_edge_n": len(edges),
        "edge_decisions": edges.decision.value_counts().to_dict(),
        "position_group_n": len(groups),
        "sha256": {str(p): sha(p) for p in [*SOURCES.values(), Path(__file__)]},
    }
    (OUT / "analysis_parameters.json").write_text(json.dumps(params, indent=2) + "\n")
    pair = pd.read_csv(OUT / "Diff_loop_Jaccard_pairwise_summary.tsv", sep="\t")
    text = (
        "# 三癌种CNV-neutral Diff loop位置相似性：hg19、10kb容差\n\nLAML使用父目录已通过liftOver质控的有效hg19 loop；BRCA、NSCLC使用项目03_CN_neutral_loops各自100kb目录下当前原生hg19 CNV-neutral Diff loop。100kb为CNV筛选分辨率，位置容差为10kb。原始loop保留全部，无额外DEG/显著性过滤。输入数、哈希与原始塌缩loop数量见input_audit.tsv。NSCLC原始2786条中1条包含长度0的anchor（chr17:0-0），另存invalid_input_intervals.tsv并排除，不修改成虚构区间；有效位置分析输入2785条。\n\n## 匹配与统计\n\n- anchor可交换，先按(chr,start,end)规范化两侧顺序。不对hg19坐标强制取整为10kb网格，不扩展anchor。\n- 染色体对相同，并且两端的start、end四个边界偏移均≤10000bp（包含边界），才产生候选匹配。\n- 距离最小优先的确定性greedy匹配，每组每癌种最多一条loop；共享组三条中任意两条均满足10kb容差（complete-link）。避免一对多重复计数、避免通过传递连接把超出容差的loop归成三癌种共有。不是全局最大匹配，歧义时结果依赖明确的优先规则，全部候选边及取舍保存在all_tolerance_candidate_edges.tsv.gz。\n- 每个原始规范化loop恰好属于一个position_group。各癌种set为其所属group ID集合。Jaccard=共同group数/并集group数；Jaccard和UpSet使用完全相同的组。UpSet柱为互斥的七类，不是包含三癌种共有的非互斥pair计数。pattern位顺序NSCLC、BRCA、LAML。\n- 仅去掉同癌种内交换anchor后完全同坐标的重复项；同癌种近邻loop保持独立。BRCA/NSCLC原始跨度0的loop保留，LAML此前liftover QC已剔除该类；数据范围差异记录于audit，不隐瞒。\n\n## Jaccard结果\n\n"
        + markdown(pair)
        + "\n\n## UpSet结果\n\n"
        + markdown(upset)
        + "\n\n三角热图仅对下三角pair值使用色阶，对角线1.000单独文字显示。彩色范围在colorbar明确标示，未经标准化Jaccard原值保存在矩阵。\n\n主图为Diff_loop_Jaccard_triangle_heatmap.pdf/png和Diff_loop_position_overlap_UpSet_10kb.pdf/png。normalized_hg19_input_loops.tsv.gz、position_groups.tsv及position_group_membership.tsv.gz保存所有坐标、ID和配对。\n\n复现：`python "
        + str(Path(__file__))
        + "`\n\n仅重画：同一命令加`--plot-only`。\n"
    )
    (OUT / "README.md").write_text(text)
    print(pair.to_string(index=False))
    print(upset.to_string(index=False))
    print(
        json.dumps(
            {
                "inputs": {a["cancer"]: a["analyzed_loop_n"] for a in audit},
                "groups": len(groups),
                "edges": len(edges),
                "decisions": params["edge_decisions"],
            }
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
