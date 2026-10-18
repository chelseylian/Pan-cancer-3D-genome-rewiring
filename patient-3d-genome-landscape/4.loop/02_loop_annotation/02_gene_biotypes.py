#!/usr/bin/env python3
"""Annotate gene biotypes using TSS +/-2 kb overlap with original neutral-loop anchors."""

import argparse
import bisect
from collections import Counter
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams.update({"font.family":"Liberation Sans", "pdf.fonttype":42,
                           "ps.fonttype":42, "axes.unicode_minus":False})
import matplotlib.pyplot as plt
import pandas as pd
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.paths import ANNOTATION_ROOT as OUT, BIOTYPE_GTF, CN_NEUTRAL_ROOT, FINAL_ROOT, GENE_TSS

ROOT = CN_NEUTRAL_ROOT.parent
TARGET = FINAL_ROOT
CANCERS = ("BRCA", "LAML", "NSCLC")
COORD = ("chr1","x1","x2","chr2","y1","y2")
SOURCE = GENE_TSS
ATTR = re.compile(r'(gene_name|gene_type|gene_biotype) "([^"]+)"')


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda:handle.read(1024*1024),b""):
            h.update(block)
    return h.hexdigest()


def gtf_reference(path):
    biotypes, rows, alternatives = {}, [], {}
    with path.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields)!=9 or fields[2]!="gene":
                continue
            attributes = dict(ATTR.findall(fields[8]))
            name = attributes.get("gene_name")
            if not name:
                continue
            biotype = attributes.get("gene_type") or attributes.get("gene_biotype","unknown")
            biotypes.setdefault(name,biotype)
            alternatives.setdefault(name,set()).add(biotype)
            chrom = "chr"+fields[0].removeprefix("chr")
            tss = int(fields[3] if fields[6]=="+" else fields[4]) - 1
            rows.append((chrom,tss,name))
    conflicts = {name:sorted(values) for name,values in alternatives.items() if len(values)>1}
    return biotypes,rows,conflicts


def plot(summary):
    fig,ax = plt.subplots(figsize=(6.8,5.5))
    bottom = [0.,0.,0.]
    for category,label,color in (("protein_coding","Protein-coding","#4C78A8"),
                                 ("non_protein_coding","Other (non-protein-coding)","#F58518")):
        rows = [summary.loc[summary.cancer.eq(c)&summary.biotype.eq(category)].iloc[0] for c in CANCERS]
        heights = [row.share_among_annotated_direct_genes*100 for row in rows]
        ax.bar(range(3),heights,bottom=bottom,width=.58,color=color,edgecolor="white",linewidth=.8,label=label)
        for x,row,b,h in zip(range(3),rows,bottom,heights):
            ax.text(x,b+h/2,f"{int(row.direct_loop_genes):,}\n{h:.1f}%",ha="center",va="center",
                    color="white",fontsize=11,fontweight="bold")
        bottom = [b+h for b,h in zip(bottom,heights)]
    totals = [int(summary.loc[summary.cancer.eq(c),"annotated_direct_genes"].iloc[0]) for c in CANCERS]
    ax.set_xticks(range(3),[f"{c}\n(n={n:,} genes)" for c,n in zip(CANCERS,totals)])
    ax.set_ylim(0,100)
    ax.set_yticks([0,25,50,75,100])
    ax.set_ylabel("Percentage of annotated direct genes (%)")
    ax.set_title("Biotypes of genes targeted by CN-neutral Diff loops\nTSS ±2 kb overlaps original anchors",
                 fontsize=11,fontweight="bold",pad=16)
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,-.18),ncol=2,fontsize=10)
    fig.subplots_adjust(left=.14,right=.98,top=.86,bottom=.25)
    fig.savefig(OUT/"direct_loop_biotype_100pct_stacked_bar.pdf",bbox_inches="tight")
    fig.savefig(OUT/"direct_loop_biotype_100pct_stacked_bar.png",dpi=600,bbox_inches="tight")
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--plot-only",action="store_true");args=parser.parse_args()
    if args.plot_only:
        plot(pd.read_csv(OUT/"direct_loop_biotype_summary.tsv",sep="\t"));return
    OUT.mkdir(parents=True,exist_ok=True)
    cache,summary,audits,gene_rows,loop_rows,anchor_rows = {},[],[],[],[],[]
    sources = {Path(__file__)}
    for cancer in CANCERS:
        gtf = BIOTYPE_GTF[cancer]
        if gtf not in cache:
            cache[gtf] = gtf_reference(gtf)
        biotypes,gtf_rows,conflicts = cache[gtf]
        if cancer=="LAML":
            reference_rows = gtf_rows
        else:
            ref = pd.read_csv(SOURCE[cancer],sep="\t",usecols=["seqnames","start","end","strand","type","gene_name"])
            ref = ref.loc[ref.type.eq("gene") & ref.gene_name.notna() & ~ref.gene_name.isin(["","NA"])]
            ref["tss"] = ref.start.where(ref.strand.eq("+"),ref.end).astype(int) - 1
            reference_rows = list(zip(ref.seqnames,ref.tss,ref.gene_name))
        index = {}
        for chrom,tss,name in reference_rows:
            index.setdefault(chrom,[]).append((tss,name))
        for chrom in index:
            index[chrom].sort()
        positions = {chrom:[row[0] for row in records] for chrom,records in index.items()}
        loop_path = ROOT/f"03_CN_neutral_loops/{cancer}/res_100kb/CN_neutral_differential_loops.bedpe"
        loops = pd.read_csv(loop_path,sep="\t")
        assert not loops.duplicated(list(COORD)).any()
        membership = {}
        anchor_cache = {}
        annotated_loops = 0
        for loop_id,row in enumerate(loops.itertuples(index=False)):
            keys = (tuple(getattr(row,k) for k in COORD[:3]),tuple(getattr(row,k) for k in COORD[3:]))
            assigned = []
            for anchor_id,(chrom,start,end) in enumerate(keys,1):
                key = (chrom,int(start),int(end))
                if key not in anchor_cache:
                    pos = positions.get(chrom,[])
                    left,right = bisect.bisect_right(pos,int(start)-2000),bisect.bisect_left(pos,int(end)+2000)
                    if int(start) < 0 or int(end) <= int(start):
                        left = right = 0
                    hits = {name.strip().rstrip(".") for _,name in index.get(chrom,[])[left:right] if name.strip()}
                    anchor_cache[key] = hits
                    anchor_rows.append(dict(cancer=cancer,chrom=chrom,start=start,end=end,window_bp=2000,
                                            gene_symbols=",".join(sorted(hits)),gene_n=len(hits)))
                hits = anchor_cache[key]
                assigned.append(",".join(sorted(hits)) or ".")
                for gene in hits:
                    membership.setdefault(gene,set()).add((loop_id,anchor_id))
            annotated_loops += any(x!="." for x in assigned)
            loop_rows.append(dict(cancer=cancer,loop_id=loop_id,**{k:getattr(row,k) for k in COORD},
                                  anchor1_genes=assigned[0],anchor2_genes=assigned[1]))
        direct = set(membership)
        known = {gene for gene in direct if gene in biotypes and biotypes[gene] not in ("","unknown")}
        unknown = direct-known
        counts = Counter("protein_coding" if biotypes[g]=="protein_coding" else "non_protein_coding" for g in known)
        assert sum(counts.values())==len(known)>0
        for label in ("protein_coding","non_protein_coding"):
            summary.append(dict(cancer=cancer,biotype=label,direct_loop_genes=counts[label],
                                share_among_annotated_direct_genes=counts[label]/len(known),
                                percentage=100*counts[label]/len(known),annotated_direct_genes=len(known),
                                unknown_direct_genes=len(unknown),cn_neutral_loops=len(loops)))
        for gene in sorted(direct):
            bt = biotypes.get(gene,"unknown")
            label = "unknown" if gene not in known else "protein_coding" if bt=="protein_coding" else "non_protein_coding"
            gene_rows.append(dict(cancer=cancer,gene_name=gene,gene_biotype=bt,category=label,
                                  loop_n=len({x[0] for x in membership[gene]}),anchor_instance_n=len(membership[gene]),
                                  symbol_biotype_conflict=gene in conflicts))
        audits.append(dict(cancer=cancer,genome_build="hg38" if cancer=="LAML" else "hg19",loop_source=str(loop_path),
                           TSS_annotation_source=str(SOURCE[cancer]),biotype_source=str(gtf),window_bp=2000,
                           cn_neutral_loops=len(loops),loops_with_targeted_gene=annotated_loops,
                           all_direct_gene_symbols=len(direct),annotated_direct_gene_symbols=len(known),
                           unknown_symbols=len(unknown),targeted_symbols_with_biotype_conflict=len(direct&set(conflicts))))
        sources.update([loop_path,SOURCE[cancer],gtf])
        print(cancer,"loops",len(loops),"direct symbols",len(direct),"biotypes",dict(counts),"unknown",len(unknown),flush=True)
    summary = pd.DataFrame(summary)
    for _,sub in summary.groupby("cancer"):
        assert abs(sub.percentage.sum()-100)<1e-8
    pd.DataFrame(loop_rows).to_csv(OUT/"CN_neutral_targeted_TSS_2kb_loop_annotation.tsv.gz",sep="\t",index=False,compression="gzip")
    pd.DataFrame(anchor_rows).to_csv(OUT/"unique_anchor_targeted_TSS_2kb_annotation.tsv.gz",sep="\t",index=False,compression="gzip")
    pd.DataFrame(gene_rows).to_csv(OUT/"direct_gene_biotype_annotations_TSS_2kb.tsv",sep="\t",index=False)
    pd.DataFrame(audits).to_csv(OUT/"input_and_annotation_audit_TSS_2kb.tsv",sep="\t",index=False)
    summary.to_csv(OUT/"direct_loop_biotype_summary.tsv",sep="\t",index=False)
    plot(summary)
    parameters = dict(created=datetime.now().isoformat(),scope="current 100kb HiNT CN-neutral Diff loops",
                      method="gene-symbol biotype method from direct_loop_biotype_pie_gencode_build_specific, TSS +/-2000 bp windows overlap original anchors by at least 1 bp; stacked-bar display",
                      window_bp=2000,TSS="0-based gene TSS: GTF/BED-table gene start-1 on + strand; gene end-1 on - strand; window [max(0,TSS-2000),TSS+2000)",
                      query="valid anchor AND anchor_start < TSS+2000 AND anchor_end > TSS-2000",deduplication="gene symbol per cancer, combining both anchors and all loops",
                      biotype="exact protein_coding vs all other known types; unrecognized symbols excluded from denominator",
                      denominator="unique direct gene symbols with biotype annotation",expression_filter="none; DE status not required",
                      duplicate_symbol_biotype_rule="first gene record in build-specific GTF, matching the prior analysis",
                      gene_symbols_without_names="excluded, matching the prior gene-symbol method",liftover=False,
                      input_sha256={str(p):sha(p) for p in sorted(sources)},validation="passed: unique input loops, gene categories sum to 100%, complete provenance")
    (OUT/"direct_loop_biotype_TSS_2kb_parameters.json").write_text(json.dumps(parameters,indent=2)+"\n")
    (OUT/"direct_loop_biotype_TSS_2kb_METHODS.md").write_text("""# Diff-loop关联基因类型：TSS上下游2 kb

原始anchor不外扩。正链gene start、负链gene end定位TSS，转换为0-based；构建[max(0,TSS-2000),TSS+2000)窗口。窗口与任一有效原始anchor至少重叠1 bp即关联。不要求完整4 kb窗口包含在anchor内。

所有基因类型使用相同窗口；每癌种按gene symbol去重，再分protein_coding与其他已知类型，未知类型不进入比例分母。BRCA/NSCLC使用hg19 gtf_new.bed的gene-level TSS与GENCODE v19类型；LAML使用hg38 GRCh38.104，未liftover。原loop集合不变，长度非正或负起点的anchor不关联基因。

PDF/PNG和direct_loop_biotype_summary.tsv已替换为本次结果。带TSS_2kb后缀的逐loop、anchor、gene注释及参数属于此图。无外扩版本的gene注释和analysis_parameters.json继续供既有cell cycle热图使用，该热图本次未重算。

重算：python analyze_direct_loop_biotype_TSS_2kb.py
仅重画：同命令加 --plot-only。
""")
    print(summary.to_string(index=False))
    print("Output:",OUT)


if __name__=="__main__":
    main()
