#!/usr/bin/env python3
"""Annotate direct-gene biotypes within original anchors of current neutral loops."""

import argparse
import bisect
from collections import Counter
from datetime import datetime
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import re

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
import pandas as pd
from gene_annotation_sources import ROOT, SOURCE

from workflow_paths import BIOTYPE_ROOT as OUT, BIOTYPE_GTF

CANCERS = ("BRCA", "LAML", "NSCLC")
COORD = ("chr1", "x1", "x2", "chr2", "y1", "y2")
ATTR = re.compile(r'(gene_name|gene_type|gene_biotype) "([^"]+)"')


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def gtf_reference(path):
    biotypes, rows, alternatives = {}, [], {}
    with path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attributes = dict(ATTR.findall(fields[8]))
            name = attributes.get("gene_name")
            if not name:
                continue
            biotype = attributes.get("gene_type") or attributes.get(
                "gene_biotype", "unknown"
            )
            biotypes.setdefault(name, biotype)
            alternatives.setdefault(name, set()).add(biotype)
            chrom = "chr" + fields[0].removeprefix("chr")
            tss = int(fields[3] if fields[6] == "+" else fields[4])
            rows.append((chrom, tss, name))
    conflicts = {
        name: sorted(values) for name, values in alternatives.items() if len(values) > 1
    }
    return biotypes, rows, conflicts


def plot(summary):
    fig, ax = plt.subplots(figsize=(6.8, 5.5))
    bottom = [0.0, 0.0, 0.0]
    for category, label, color in (
        ("protein_coding", "Protein-coding", "#4C78A8"),
        ("non_protein_coding", "Other (non-protein-coding)", "#F58518"),
    ):
        rows = [
            summary.loc[summary.cancer.eq(c) & summary.biotype.eq(category)].iloc[0]
            for c in CANCERS
        ]
        heights = [row.share_among_annotated_direct_genes * 100 for row in rows]
        ax.bar(
            range(3),
            heights,
            bottom=bottom,
            width=0.58,
            color=color,
            edgecolor="white",
            linewidth=0.8,
            label=label,
        )
        for x, row, b, h in zip(range(3), rows, bottom, heights):
            ax.text(
                x,
                b + h / 2,
                f"{int(row.direct_loop_genes):,}\n{h:.1f}%",
                ha="center",
                va="center",
                color="white",
                fontsize=11,
                fontweight="bold",
            )
        bottom = [b + h for b, h in zip(bottom, heights)]
    totals = [
        int(summary.loc[summary.cancer.eq(c), "annotated_direct_genes"].iloc[0])
        for c in CANCERS
    ]
    ax.set_xticks(range(3), [f"{c}\n(n={n:,} genes)" for c, n in zip(CANCERS, totals)])
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel("Percentage of annotated direct genes (%)")
    ax.set_title(
        "Biotypes of genes targeted by CN-neutral Diff loops\nTSS within original anchors (no expansion)",
        fontsize=11,
        fontweight="bold",
        pad=16,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        ncol=2,
        fontsize=10,
    )
    fig.subplots_adjust(left=0.14, right=0.98, top=0.86, bottom=0.25)
    fig.savefig(OUT / "direct_loop_biotype_100pct_stacked_bar.pdf", bbox_inches="tight")
    fig.savefig(
        OUT / "direct_loop_biotype_100pct_stacked_bar.png", dpi=600, bbox_inches="tight"
    )
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    parser = argparse.ArgumentParser()
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if args.plot_only:
        plot(pd.read_csv(OUT / "direct_loop_biotype_summary.tsv", sep="\t"))
        return
    OUT.mkdir(parents=True, exist_ok=True)
    cache, summary, audits, gene_rows, loop_rows, anchor_rows = {}, [], [], [], [], []
    sources = {Path(__file__)}
    for cancer in CANCERS:
        gtf = BIOTYPE_GTF[cancer]
        if gtf not in cache:
            cache[gtf] = gtf_reference(gtf)
        biotypes, gtf_rows, conflicts = cache[gtf]
        if cancer == "LAML":
            reference_rows = gtf_rows
        else:
            ref = pd.read_csv(
                SOURCE[cancer],
                sep="\t",
                usecols=["seqnames", "start", "end", "strand", "type", "gene_name"],
            )
            ref = ref.loc[
                ref.type.eq("gene")
                & ref.gene_name.notna()
                & ~ref.gene_name.isin(["", "NA"])
            ]
            ref["tss"] = ref.start.where(ref.strand.eq("+"), ref.end).astype(int)
            reference_rows = list(zip(ref.seqnames, ref.tss, ref.gene_name))
        index = {}
        for chrom, tss, name in reference_rows:
            index.setdefault(chrom, []).append((tss, name))
        for chrom in index:
            index[chrom].sort()
        positions = {
            chrom: [row[0] for row in records] for chrom, records in index.items()
        }
        loop_path = (
            ROOT
            / f"03_CN_neutral_loops/{cancer}/res_100kb/CN_neutral_differential_loops.bedpe"
        )
        loops = pd.read_csv(loop_path, sep="\t")
        assert not loops.duplicated(list(COORD)).any()
        membership = {}
        anchor_cache = {}
        annotated_loops = 0
        for loop_id, row in enumerate(loops.itertuples(index=False)):
            keys = (
                tuple(getattr(row, k) for k in COORD[:3]),
                tuple(getattr(row, k) for k in COORD[3:]),
            )
            assigned = []
            for anchor_id, (chrom, start, end) in enumerate(keys, 1):
                key = (chrom, int(start), int(end))
                if key not in anchor_cache:
                    pos = positions.get(chrom, [])
                    left, right = bisect.bisect_left(
                        pos, int(start)
                    ), bisect.bisect_right(pos, int(end))
                    hits = {
                        name.strip().rstrip(".")
                        for _, name in index.get(chrom, [])[left:right]
                        if name.strip()
                    }
                    anchor_cache[key] = hits
                    anchor_rows.append(
                        dict(
                            cancer=cancer,
                            chrom=chrom,
                            start=start,
                            end=end,
                            window_bp=0,
                            gene_symbols=",".join(sorted(hits)),
                            gene_n=len(hits),
                        )
                    )
                hits = anchor_cache[key]
                assigned.append(",".join(sorted(hits)) or ".")
                for gene in hits:
                    membership.setdefault(gene, set()).add((loop_id, anchor_id))
            annotated_loops += any(x != "." for x in assigned)
            loop_rows.append(
                dict(
                    cancer=cancer,
                    loop_id=loop_id,
                    **{k: getattr(row, k) for k in COORD},
                    anchor1_genes=assigned[0],
                    anchor2_genes=assigned[1],
                )
            )
        direct = set(membership)
        known = {
            gene
            for gene in direct
            if gene in biotypes and biotypes[gene] not in ("", "unknown")
        }
        unknown = direct - known
        counts = Counter(
            (
                "protein_coding"
                if biotypes[g] == "protein_coding"
                else "non_protein_coding"
            )
            for g in known
        )
        assert sum(counts.values()) == len(known) > 0
        for label in ("protein_coding", "non_protein_coding"):
            summary.append(
                dict(
                    cancer=cancer,
                    biotype=label,
                    direct_loop_genes=counts[label],
                    share_among_annotated_direct_genes=counts[label] / len(known),
                    percentage=100 * counts[label] / len(known),
                    annotated_direct_genes=len(known),
                    unknown_direct_genes=len(unknown),
                    cn_neutral_loops=len(loops),
                )
            )
        for gene in sorted(direct):
            bt = biotypes.get(gene, "unknown")
            label = (
                "unknown"
                if gene not in known
                else (
                    "protein_coding" if bt == "protein_coding" else "non_protein_coding"
                )
            )
            gene_rows.append(
                dict(
                    cancer=cancer,
                    gene_name=gene,
                    gene_biotype=bt,
                    category=label,
                    loop_n=len({x[0] for x in membership[gene]}),
                    anchor_instance_n=len(membership[gene]),
                    symbol_biotype_conflict=gene in conflicts,
                )
            )
        audits.append(
            dict(
                cancer=cancer,
                genome_build="hg38" if cancer == "LAML" else "hg19",
                loop_source=str(loop_path),
                TSS_annotation_source=str(SOURCE[cancer]),
                biotype_source=str(gtf),
                window_bp=0,
                cn_neutral_loops=len(loops),
                loops_with_targeted_gene=annotated_loops,
                all_direct_gene_symbols=len(direct),
                annotated_direct_gene_symbols=len(known),
                unknown_symbols=len(unknown),
                targeted_symbols_with_biotype_conflict=len(direct & set(conflicts)),
            )
        )
        sources.update([loop_path, SOURCE[cancer], gtf])
        print(
            cancer,
            "loops",
            len(loops),
            "direct symbols",
            len(direct),
            "biotypes",
            dict(counts),
            "unknown",
            len(unknown),
            flush=True,
        )
    summary = pd.DataFrame(summary)
    for _, sub in summary.groupby("cancer"):
        assert abs(sub.percentage.sum() - 100) < 1e-8
    pd.DataFrame(loop_rows).to_csv(
        OUT / "CN_neutral_targeted_no_flank_loop_annotation.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    pd.DataFrame(anchor_rows).to_csv(
        OUT / "unique_anchor_targeted_no_flank_annotation.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    pd.DataFrame(gene_rows).to_csv(
        OUT / "direct_gene_biotype_annotations.tsv", sep="\t", index=False
    )
    pd.DataFrame(audits).to_csv(
        OUT / "input_and_annotation_audit.tsv", sep="\t", index=False
    )
    summary.to_csv(OUT / "direct_loop_biotype_summary.tsv", sep="\t", index=False)
    plot(summary)
    parameters = dict(
        created=datetime.now().isoformat(),
        scope="current 100kb HiNT CN-neutral Diff loops",
        method="gene-symbol biotype method from direct_loop_biotype_pie_gencode_build_specific, revised to original anchors without expansion; stacked-bar display",
        window_bp=0,
        TSS="gene feature start on + strand; end on - strand; source-coordinate convention retained",
        query="anchor_start <= TSS <= anchor_end",
        deduplication="gene symbol per cancer, combining both anchors and all loops",
        biotype="exact protein_coding vs all other known types; unrecognized symbols excluded from denominator",
        denominator="unique direct gene symbols with biotype annotation",
        expression_filter="none; DE status not required",
        duplicate_symbol_biotype_rule="first gene record in build-specific GTF, matching the prior analysis",
        gene_symbols_without_names="excluded, matching the prior gene-symbol method",
        liftover=False,
        input_sha256={str(p): sha(p) for p in sorted(sources)},
        validation="passed: unique input loops, gene categories sum to 100%, complete provenance",
    )
    (OUT / "analysis_parameters.json").write_text(
        json.dumps(parameters, indent=2) + "\n"
    )
    lines = [
        "# 当前 CN-neutral Diff loop 直接关联基因的类型比例",
        "",
        "沿用 direct_loop_biotype_pie_gencode_build_specific/direct_loop_biotype_pie.pdf 的基因类型统计方法；按用户修订取消 anchor 外扩，使用三癌种百分比堆叠柱状图。",
        "输入为当前 100 kb HiNT CNV 筛选后的 Diff loop，不重新调用 loop；100 kb 是 CNV 分辨率，loop anchor 通常为 10 kb。",
        "正链 gene start、负链 gene end 为 TSS；TSS 在任一原始 anchor 的 [start,end] 范围内即为直接关联；不外扩上下游。",
        "BRCA/NSCLC TSS 使用 hg19 gtf_new.bed，biotype 使用 GENCODE v19 GTF；LAML 二者均使用 Homo_sapiens.GRCh38.104.gtf。",
        "合并所有 loop 两端后按 gene symbol 去重；有 gene_id 但没有 gene symbol 的记录不纳入，与原饼图相同。",
        "protein_coding 与其他已知类型二分，无法匹配 biotype 的 symbol 不进入比例分母；同名不同类型采用 GTF 第一条记录，与原分析一致。",
        "不筛选 DEG、表达量或 gene log2FC；不进行 liftOver。当前 input_and_annotation_audit.tsv 记录实际 loop 数与未知类型数。",
        "",
        "| 癌种 | CN-neutral loop | Protein-coding | 其他类型 | 比例分母 | 未知类型 |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for cancer in CANCERS:
        sub = summary.loc[summary.cancer.eq(cancer)].reset_index(drop=True)
        cells = [
            f"{int(sub.direct_loop_genes.iloc[i]):,} ({sub.percentage.iloc[i]:.2f}%)"
            for i in range(2)
        ]
        lines.append(
            f"| {cancer} | {int(sub.cn_neutral_loops.iloc[0]):,} | {' | '.join(cells)} | {int(sub.annotated_direct_genes.iloc[0]):,} | {int(sub.unknown_direct_genes.iloc[0])} |"
        )
    lines.extend(
        [
            "",
            "本图以基因为单位；与按 loop 两端分类的 Diff_loop_anchor_pair_gene_type 分母不同。",
            "输出包含一张三癌种堆叠图（PDF、600 dpi PNG）、比例表、唯一 gene symbol 类型与 loop 关联数、逐 loop/anchor 注释、输入审计与 SHA256。",
            "重跑：`python 4.loop/2.CN_neutral_analysis/05_direct_loop_biotypes.py`（CNV 项目根目录）。",
        ]
    )
    (OUT / "README.md").write_text("\n".join(lines) + "\n")
    print(summary.to_string(index=False))
    print("Output:", OUT)


if __name__ == "__main__":
    main()
