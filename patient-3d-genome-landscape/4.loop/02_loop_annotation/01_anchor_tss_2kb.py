#!/usr/bin/env python3
"""Classify original unique anchors by overlap with protein-coding TSS ±2 kb."""
from pathlib import Path
import argparse
import importlib.util
import json
import re
import subprocess

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.paths import ANCHOR_TSS_ROOT

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = ANCHOR_TSS_ROOT
PREFIX = "anchor_region_protein_coding_TSS_2kb"
FLANK = 2000
CANCERS = ["NSCLC", "BRCA", "LAML"]
spec = importlib.util.spec_from_file_location("original_anchor_analysis", OUT / "analyze_anchor_regions.py")
original = importlib.util.module_from_spec(spec)
spec.loader.exec_module(original)
ATTR = re.compile(r'(gene_id|gene_name|gene_type|gene_biotype) "([^"]+)"')


def output(suffix):
    return OUT / (PREFIX + suffix)


def reference(build):
    records = []
    with original.GTF[build].open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = dict(ATTR.findall(fields[8]))
            if (attrs.get("gene_type") or attrs.get("gene_biotype")) != "protein_coding":
                continue
            if fields[6] not in ("+", "-"):
                raise ValueError("Unexpected gene strand")
            chrom = "chr" + fields[0].removeprefix("chr")
            # Convert the strand-specific GTF TSS to a zero-based position.
            tss = int(fields[3] if fields[6] == "+" else fields[4]) - 1
            records.append(dict(chrom=chrom, start=max(0, tss-FLANK), end=tss+FLANK,
                                tss_0based=tss, strand=fields[6],
                                gene_id=attrs.get("gene_id", ""), gene_name=attrs.get("gene_name", "")))
    genes = pd.DataFrame(records)
    genes.to_csv(output(f"_{build}_gene_TSS_windows.tsv"), sep="\t", index=False)
    union = pd.DataFrame(original.merge(genes[["chrom", "start", "end"]].itertuples(index=False, name=None)), columns=["chrom", "start", "end"])
    bed = output(f"_{build}_TSS_window_union.bed")
    union.to_csv(bed, sep="\t", index=False, header=False)
    index = {c: g[["start", "end"]].to_numpy(int) for c, g in union.groupby("chrom")}
    return index, bed, dict(build=build, protein_coding_gene_records=len(genes), union_intervals=len(union), gtf=str(original.GTF[build]), gtf_sha256=original.sha(original.GTF[build]))


def plot():
    summary = pd.read_csv(output("_summary.tsv"), sep="\t")
    plt.rcParams.update({"font.family": "Liberation Sans", "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, ax = plt.subplots(figsize=(7.2, 5.8))
    bottom = np.zeros(3)
    for category, color, label in [
        ("coding_TSS_2kb_overlap", "#bda6ce", "Coding: protein-coding TSS ±2 kb overlap"),
        ("other_no_coding_TSS_2kb_overlap", "#bfa28c", "Other: no protein-coding TSS ±2 kb overlap"),
    ]:
        rows = summary[summary.region_class.eq(category)].set_index("cancer").loc[CANCERS]
        heights = rows.percentage.to_numpy()
        ax.bar(range(3), heights, bottom=bottom, width=.60, color=color, edgecolor="white", linewidth=.8, label=label)
        for x, n, value, base in zip(range(3), rows.n_anchors, heights, bottom):
            ax.text(x, base+value/2, f"{n:,}\n({value:.2f}%)", ha="center", va="center", fontsize=11)
        bottom += heights
    totals = [int(summary.loc[summary.cancer.eq(c), "total_valid_unique_anchors"].iloc[0]) for c in CANCERS]
    ax.set_xticks(range(3), [f"{c}\n(n={n:,} anchors)" for c,n in zip(CANCERS, totals)])
    ax.set_ylim(0, 100)
    ax.set_yticks(np.arange(0, 101, 20))
    ax.set_ylabel("Percentage of unique loop anchors (%)", fontsize=12)
    ax.set_title("CN-neutral Diff-loop anchor regions\nOriginal anchors; protein-coding gene TSS ±2 kb", fontsize=12, pad=15)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(.5,-.15), ncol=1, fontsize=10)
    fig.subplots_adjust(bottom=.25, top=.85, left=.12, right=.98)
    for ext in ["pdf", "png"]:
        fig.savefig(output(f"_100pct_stacked_bar.{ext}"), dpi=600, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if args.plot_only:
        plot()
        return
    # Reuse the original anchor IDs and deduplication, retaining the same denominator.
    before = {p: original.sha(p) for p in OUT.iterdir() if p.is_file() and not p.name.startswith(PREFIX) and p.name != Path(__file__).name}
    params = json.loads((OUT / "analysis_parameters.json").read_text())
    for path, expected in params["source_sha256"].items():
        assert original.sha(Path(path)) == expected, f"Original loop source changed: {path}"
    refs = {build: reference(build) for build in ["hg19", "hg38"]}
    summaries, audits, annotations = [], [], []
    for cancer in CANCERS:
        source = OUT / f"{cancer}_unique_anchor_region_annotations.tsv"
        table = pd.read_csv(source, sep="\t")
        columns = ["cancer", "genome_build", "chrom", "start", "end", "anchor_id", "source_anchor_instances"]
        table = table[columns].copy()
        assert not table.duplicated(["chrom", "start", "end"]).any()
        assert (table.end > table.start).all() and (table.start >= 0).all()
        index, union_bed, _ = refs[original.BUILD[cancer]]
        table["coding_TSS_window_overlap_bp"] = [original.bp(index, *r) for r in table[["chrom", "start", "end"]].itertuples(index=False, name=None)]
        table["region_class"] = np.where(table.coding_TSS_window_overlap_bp.gt(0), "coding_TSS_2kb_overlap", "other_no_coding_TSS_2kb_overlap")
        anchor_bed = OUT / f"{cancer}_valid_unique_original_anchors.bed"
        checked = subprocess.run(["bedtools", "coverage", "-a", str(anchor_bed), "-b", str(union_bed)], check=True, capture_output=True, text=True)
        rows = [r.split("\t") for r in checked.stdout.splitlines()]
        assert [r[3] for r in rows] == table.anchor_id.tolist()
        np.testing.assert_array_equal([int(r[5]) for r in rows], table.coding_TSS_window_overlap_bp)
        for category in ["coding_TSS_2kb_overlap", "other_no_coding_TSS_2kb_overlap"]:
            count = int(table.region_class.eq(category).sum())
            summaries.append(dict(cancer=cancer, genome_build=original.BUILD[cancer], region_class=category, n_anchors=count, total_valid_unique_anchors=len(table), percentage=100*count/len(table)))
        table.to_csv(output(f"_{cancer}_annotations.tsv"), sep="\t", index=False)
        annotations.append(table)
        audits.append(dict(cancer=cancer, valid_unique_anchors=len(table), source_table_sha256=original.sha(source), original_anchor_coordinates_preserved=True, bedtools_coverage="passed"))
        print(cancer, len(table), "anchors; coding", int(table.coding_TSS_window_overlap_bp.gt(0).sum()), flush=True)
    summary = pd.DataFrame(summaries)
    summary.to_csv(output("_summary.tsv"), sep="\t", index=False)
    pd.concat(annotations).to_csv(output("_all_annotations.tsv.gz"), sep="\t", index=False, compression="gzip")
    plot()
    assert all(original.sha(p)==value for p,value in before.items())
    report = dict(flank_bp=FLANK, anchor_expansion_bp=0,
                  classification="At least 1 bp overlap with protein-coding gene-level TSS window; otherwise other",
                  coordinates="GTF + start-1 / - end-1 for zero-based TSS; BED [max(0,TSS-2000),TSS+2000), 4000 bp before lower-bound clipping",
                  denominator="Original valid unique anchors per cancer; original invalid anchors excluded; no merging across unequal anchors",
                  other_definition="No protein-coding TSS ±2 kb overlap; this is not a non-CDS or noncoding-gene classification",
                  references=[r[2] for r in refs.values()], audits=audits,
                  original_files_unchanged=True, loop_source_sha256=params["source_sha256"], script_sha256=original.sha(Path(__file__)))
    output("_parameters.json").write_text(json.dumps(report, indent=2)+"\n")
    output("_README.md").write_text("# 原始anchor与protein-coding基因TSS上下游2 kb的重叠分类\n\n输入为去除HiNT CNV影响后的Diff loops。沿用原分析的有效去重anchor及ID，原anchor不外扩；BRCA/NSCLC使用hg19 GENCODE v19，LAML使用hg38 GRCh38.104。仅提取protein_coding的gene记录，以正链start、负链end确定TSS，并转换为0-based坐标。窗口为[max(0,TSS-2000),TSS+2000)，BED半开区间，共4000 bp（染色体起点处截断）。\n\n原anchor与任意上述窗口至少重叠1 bp归Coding，其余归Other。Other仅表示不符合这项TSS关联定义，并不代表整个anchor都在非编码区。分母为每癌种原始有效去重anchor数，保持不变。逐anchor重叠碱基数已用bedtools coverage核验。\n\n重算：python analyze_anchor_protein_coding_TSS_2kb.py\n仅重画：同命令加 --plot-only。需保留原analyze_anchor_regions.py、原anchor注释表与BED、原参数文件以及其记录的输入和GTF文件。原CDS结果保留。\n")
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
