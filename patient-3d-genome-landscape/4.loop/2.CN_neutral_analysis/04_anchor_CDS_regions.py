#!/usr/bin/env python3
"""Unique original CN-neutral Diff-loop anchors classified by genomic CDS overlap."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import argparse, hashlib, json, re, subprocess
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from workflow_paths import RESULT_ROOT as ROOT, CDS_ROOT as OUT, BIOTYPE_GTF

CANCERS = ["NSCLC", "BRCA", "LAML"]
GTF = {"hg19": BIOTYPE_GTF["BRCA"], "hg38": BIOTYPE_GTF["LAML"]}
BUILD = {"NSCLC": "hg19", "BRCA": "hg19", "LAML": "hg38"}
ATTR = re.compile(r'(?:^|;)\s*(gene_type|gene_biotype) "([^"]+)"')


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def merge(regions):
    out = []
    for c, s, e in sorted(set(regions)):
        if not out or c != out[-1][0] or s > out[-1][2]:
            out.append([c, s, e])
        else:
            out[-1][2] = max(e, out[-1][2])
    return out


def reference(build):
    raw = []
    chroms = set()
    with GTF[build].open() as f:
        for line in f:
            if line.startswith("#"):
                continue
            v = line.rstrip("\n").split("\t")
            if len(v) != 9:
                continue
            c = "chr" + v[0].removeprefix("chr")
            chroms.add(c)
            if v[2] != "CDS":
                continue
            attrs = dict(ATTR.findall(v[8]))
            biotype = attrs.get("gene_type") or attrs.get("gene_biotype")
            if biotype == "protein_coding":
                raw.append((c, int(v[3]) - 1, int(v[4])))
    t = pd.DataFrame(merge(raw), columns=["chrom", "start", "end"])
    path = OUT / f"{build}_protein_coding_CDS_union.bed"
    t.to_csv(path, sep="\t", index=False, header=False)
    idx = {c: g[["start", "end"]].to_numpy(dtype=int) for c, g in t.groupby("chrom")}
    return (
        idx,
        chroms,
        dict(
            build=build,
            gtf=str(GTF[build]),
            CDS_records=len(raw),
            unique_CDS_records=len(set(raw)),
            union_intervals=len(t),
            gtf_sha256=sha(GTF[build]),
            union_sha256=sha(path),
        ),
    )


def bp(index, c, s, e):
    t = index.get(c)
    if t is None:
        return 0
    j = np.searchsorted(t[:, 0], e, side="left")
    i = np.searchsorted(t[:, 1], s, side="right")
    return int(np.maximum(0, np.minimum(e, t[i:j, 1]) - np.maximum(s, t[i:j, 0])).sum())


def plot():
    s = pd.read_csv(OUT / "anchor_region_classification_summary.tsv", sep="\t")
    plt.rcParams.update(
        {"font.family": "Liberation Sans", "pdf.fonttype": 42, "ps.fonttype": 42}
    )
    fig, ax = plt.subplots(figsize=(7.2, 5.8))
    bottom = np.zeros(3)
    for category, color, label in [
        ("coding_CDS_overlap", "#bda6ce", "Coding (CDS overlap)"),
        ("noncoding_no_CDS_overlap", "#bfa28c", "Noncoding (no CDS overlap)"),
    ]:
        rows = s[s.region_class.eq(category)].set_index("cancer").loc[CANCERS]
        h = rows.percentage.to_numpy()
        ax.bar(
            range(3),
            h,
            bottom=bottom,
            width=0.60,
            color=color,
            edgecolor="white",
            linewidth=0.8,
            label=label,
        )
        for x, n, v, b in zip(range(3), rows.n_anchors, h, bottom):
            ax.text(
                x,
                b + v / 2,
                f"{n:,}\n({v:.2f}%)",
                ha="center",
                va="center",
                fontsize=11,
            )
        bottom += h
    totals = [
        int(s[s.cancer.eq(c)].total_valid_unique_anchors.iloc[0]) for c in CANCERS
    ]
    ax.set_xticks(
        range(3), [f"{c}\n(n={n:,} anchors)" for c, n in zip(CANCERS, totals)]
    )
    ax.set_ylim(0, 100)
    ax.set_yticks(np.arange(0, 101, 20))
    ax.set_ylabel("Percentage of unique loop anchors (%)", fontsize=12)
    ax.set_title(
        "CN-neutral Diff-loop anchor regions\nOriginal intervals; ≥1 bp CDS overlap; no expansion",
        fontsize=12,
        pad=15,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.15),
        ncol=2,
        fontsize=10,
    )
    fig.subplots_adjust(bottom=0.23, top=0.85, left=0.12, right=0.98)
    for ext in ["pdf", "png"]:
        fig.savefig(
            OUT / f"anchor_region_CDS_coding_noncoding_100pct_stacked_bar.{ext}",
            dpi=600,
            bbox_inches="tight",
        )
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    ap = argparse.ArgumentParser()
    ap.add_argument("--plot-only", action="store_true")
    args = ap.parse_args()
    if args.plot_only:
        plot()
        return
    before = {str(p): sha(p) for p in OUT.parent.iterdir() if p.is_file()}
    refs = {}
    refaudit = []
    for build in ["hg19", "hg38"]:
        idx, chroms, audit = reference(build)
        refs[build] = (idx, chroms)
        refaudit.append(audit)
        print("CDS reference ready:", build, audit["union_intervals"], flush=True)
    summary = []
    audits = []
    validation = []
    allanchors = []
    sourcehash = {}
    for cancer in CANCERS:
        path = (
            ROOT
            / f"03_CN_neutral_loops/{cancer}/res_100kb/CN_neutral_differential_loops.bedpe"
        )
        sourcehash[str(path)] = sha(path)
        loops = pd.read_csv(path, sep="\t")
        instances = []
        for i, r in enumerate(loops.itertuples(index=False)):
            for side, c, s, e in [(1, r.chr1, r.x1, r.x2), (2, r.chr2, r.y1, r.y2)]:
                c = "chr" + str(c).removeprefix("chr")
                s, e = int(s), int(e)
                instances.append(
                    dict(
                        cancer=cancer,
                        loop_id=f"{cancer}_L{i+1:06d}",
                        source_row_1based=i + 1,
                        anchor_side=side,
                        chrom=c,
                        start=s,
                        end=e,
                        valid_coordinates=0 <= s < e,
                    )
                )
        inst = pd.DataFrame(instances)
        unique = (
            inst[["chrom", "start", "end", "valid_coordinates"]]
            .drop_duplicates()
            .sort_values(["chrom", "start", "end"])
            .reset_index(drop=True)
        )
        unique["anchor_id"] = [f"{cancer}_A{i+1:06d}" for i in range(len(unique))]
        inst = inst.merge(
            unique[["chrom", "start", "end", "anchor_id"]],
            on=["chrom", "start", "end"],
            validate="many_to_one",
        )
        inst.to_csv(
            OUT / f"{cancer}_loop_to_unique_anchor_mapping.tsv.gz",
            sep="\t",
            index=False,
            compression="gzip",
        )
        invalid = unique[~unique.valid_coordinates]
        invalid.to_csv(OUT / f"{cancer}_invalid_anchors.tsv", sep="\t", index=False)
        t = unique[unique.valid_coordinates].copy()
        idx, chroms = refs[BUILD[cancer]]
        t.insert(0, "cancer", cancer)
        t.insert(1, "genome_build", BUILD[cancer])
        t["length_bp"] = t.end - t.start
        t["chrom_present_in_reference"] = t.chrom.isin(chroms)
        assert (
            t.chrom_present_in_reference.all()
        ), f"{cancer}: chromosome missing from annotation"
        t["CDS_overlap_bp"] = [
            bp(idx, *r)
            for r in t[["chrom", "start", "end"]].itertuples(index=False, name=None)
        ]
        t["CDS_overlap_fraction"] = t.CDS_overlap_bp / t.length_bp
        t["region_class"] = np.where(
            t.CDS_overlap_bp.gt(0), "coding_CDS_overlap", "noncoding_no_CDS_overlap"
        )
        t["source_anchor_instances"] = t.anchor_id.map(inst.anchor_id.value_counts())
        assert (
            not t.duplicated(["chrom", "start", "end"]).any()
            and t.CDS_overlap_bp.between(0, t.length_bp).all()
        )
        assert int(t.source_anchor_instances.sum()) == int(inst.valid_coordinates.sum())
        t.to_csv(
            OUT / f"{cancer}_unique_anchor_region_annotations.tsv",
            sep="\t",
            index=False,
        )
        allanchors.append(t)
        original = OUT / f"{cancer}_valid_unique_original_anchors.bed"
        t[["chrom", "start", "end", "anchor_id"]].to_csv(
            original, sep="\t", index=False, header=False
        )
        # Independent validation of every anchor and overlap-base count.
        result = subprocess.run(
            [
                "bedtools",
                "coverage",
                "-a",
                str(original),
                "-b",
                str(OUT / f"{BUILD[cancer]}_protein_coding_CDS_union.bed"),
            ],
            check=True,
            text=True,
            capture_output=True,
        )
        lines = [r.split("\t") for r in result.stdout.splitlines()]
        assert [r[3] for r in lines] == t.anchor_id.tolist()
        np.testing.assert_array_equal(
            [int(r[5]) for r in lines], t.CDS_overlap_bp.to_numpy()
        )
        for cls in ["coding_CDS_overlap", "noncoding_no_CDS_overlap"]:
            sub = t[t.region_class.eq(cls)]
            summary.append(
                dict(
                    cancer=cancer,
                    genome_build=BUILD[cancer],
                    region_class=cls,
                    n_anchors=len(sub),
                    total_valid_unique_anchors=len(t),
                    percentage=len(sub) / len(t) * 100,
                )
            )
            sub[["chrom", "start", "end", "anchor_id"]].to_csv(
                OUT / f"{cancer}_{cls}.bed", sep="\t", header=False, index=False
            )
        audits.append(
            dict(
                cancer=cancer,
                genome_build=BUILD[cancer],
                source=str(path),
                n_loops=len(loops),
                anchor_instances=len(inst),
                valid_anchor_instances=int(inst.valid_coordinates.sum()),
                invalid_anchor_instances=int((~inst.valid_coordinates).sum()),
                unique_anchors_before_QC=len(unique),
                valid_unique_anchors=len(t),
                invalid_unique_anchors=len(invalid),
                duplicate_valid_anchor_instances_removed=int(
                    inst.valid_coordinates.sum() - len(t)
                ),
                min_anchor_bp=int(t.length_bp.min()),
                median_anchor_bp=float(t.length_bp.median()),
                max_anchor_bp=int(t.length_bp.max()),
            )
        )
        validation.append(
            dict(
                cancer=cancer,
                all_valid_unique_anchors_checked=len(t),
                independent_bedtools_coverage="passed",
                all_overlap_bp_equal=True,
                complete_loop_anchor_ID_mapping=True,
            )
        )
        print(
            cancer,
            len(loops),
            "loops",
            len(t),
            "valid unique anchors",
            int(t.CDS_overlap_bp.gt(0).sum()),
            "CDS-overlapping",
            flush=True,
        )
    pd.DataFrame(summary).to_csv(
        OUT / "anchor_region_classification_summary.tsv", sep="\t", index=False
    )
    pd.DataFrame(audits).to_csv(OUT / "input_anchor_audit.tsv", sep="\t", index=False)
    pd.DataFrame(refaudit).to_csv(
        OUT / "CDS_reference_audit.tsv", sep="\t", index=False
    )
    pd.concat(allanchors).to_csv(
        OUT / "all_cancers_unique_anchor_region_annotations.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    plot()
    assert all(sha(Path(p)) == v for p, v in before.items())
    params = dict(
        loop_scope="Current HiNT CN-neutral differential loops, res_100kb; both loop sides, each cancer separately",
        anchor_definition="Exact original BEDPE anchor coordinates, no expansion, no center replacement. Deduplicate equal chromosome/start/end within cancer. Overlapping but unequal anchors remain separate. Zero-length/negative anchors excluded and saved.",
        coding_definition="At least 1bp overlap with union of protein_coding gene CDS features across all transcripts, regardless of strand. Partly overlapping anchors count as coding; unique anchor counted once.",
        noncoding_definition="No overlap with annotated protein-coding CDS. Includes introns, UTRs, noncoding-gene regions, intergenic and unannotated genomic regions. NOT a gene-biotype classification.",
        denominator="All valid unique anchors per cancer; no exclusion based on TSS, gene annotation, DEG, or expression.",
        coordinate_system="BED 0-based half-open; GTF 1-based inclusive -> [start-1,end). Normalize chr prefix.",
        builds=BUILD,
        annotations={k: str(v) for k, v in GTF.items()},
        cross_cancer_pooling="Not pooled across cancer/genome builds; each cancer has one set of both-sided unique anchors.",
        colors={"coding": "#bda6ce", "noncoding": "#bfa28c"},
        plot_order=CANCERS,
        source_sha256=sourcehash,
        annotation_audits=refaudit,
        script_sha256=sha(Path(__file__)),
    )
    (OUT / "analysis_parameters.json").write_text(json.dumps(params, indent=2) + "\n")
    (OUT / "validation.json").write_text(
        json.dumps(
            dict(
                status="passed",
                original_parent_files_unchanged=True,
                independent_checks=validation,
            ),
            indent=2,
        )
        + "\n"
    )
    (OUT / "README.md").write_text(
        """# CN-neutral Diff-loop anchor编码区域分类\n\n将NSCLC、BRCA、LAML各自当前HiNT CN-neutral Diff loops两侧原始anchor放入一个集合，按chrom/start/end完全相同坐标去重。不外扩，不替换为TSS窗口或中心窗口，不合并坐标不同的重叠anchor；三个癌种分别统计，不混合hg19/hg38坐标。输入res_100kb是CNV过滤尺度，anchor原始宽度见input_anchor_audit.tsv。\n\nBRCA和NSCLC：hg19 GENCODE v19完整GTF；LAML：原hg38 Homo_sapiens.GRCh38.104.gtf。提取gene_type/gene_biotype=protein_coding的CDS区间（全部转录本），GTF [start,end]转换为BED [start-1,end)，合并CDS区间得到参考union。每个有效unique anchor只计一次：与CDS至少1bp重叠归编码区；完全不重叠归仅非编码区。跨编码与非编码区的anchor归编码。比例以anchor数量为单位，不是基因数量、loop数量或覆盖碱基比例。\n\n非编码区在此指非CDS，包含UTR、内含子、非编码基因区、基因间区及未注释区；即使与protein-coding gene body/TSS有重叠，只要未触及CDS，仍归非编码。这不同于前面的protein_coding/non_protein_coding基因分类。\n\n零长度/负坐标anchor排除并保存；另一端有效anchor仍可纳入，因为本次统计单位为anchor而非成对loop。完整loop ID、两侧配对和去重映射保留，不按输出行序配对。\n\n保存三癌种100%堆叠柱状图PDF和600dpi PNG、所有anchor明细、分类BED、原始有效anchor BED、CDS union、原始loop到anchor映射、输入/注释审计和参数。使用独立bedtools coverage逐anchor核验重叠碱基数。原父目录分析和图片未修改。\n\n复现：`python analyze_anchor_regions.py`\n\n仅重画：同命令加`--plot-only`。\n"""
    )
    print(pd.DataFrame(summary).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
