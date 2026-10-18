#!/usr/bin/env python3
"""Pathway-first GO comparison with the reference's reduction and theme display."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import subprocess
import textwrap
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams.update({"font.family":"Liberation Sans","pdf.fonttype":42,"ps.fonttype":42})
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,Normalize
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.paths import GO_ROOT

OUT=GO_ROOT
CANCERS=["BRCA","LAML","LUAD"]
GROUPS=["Common"]+[c+"_unique" for c in CANCERS]
THEMES=[(r"DNA.*replication","DNA replication"),
        (r"cell cycle","Cell cycle"),
        (r"chromosome segregation|chromatid separation","Chromosome segregation"),
        (r"transcription","RNA transcription/regulation")]


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def prepare():
    OUT.mkdir(parents=True,exist_ok=True)
    provenance=json.loads((OUT/"analysis_parameters.json").read_text())
    for source in provenance["DEG_sources"]:
        if sha(Path(source["file"]))!=source["sha256"]:
            raise ValueError("DEG source changed; complete-DEG enrichment must be refreshed first")
    raw=pd.read_csv(OUT/"per_cancer_GO_BP_all_tested.tsv",sep="\t")
    assert raw.BgRatio.str.split('/').str[0].astype(int).le(500).all()
    raw["p.adjust"]=raw["BH_FDR_diagnostic"]
    tables={c:raw[raw.Cancer.eq(c)].set_index("ID") for c in CANCERS}
    sets={c:set(tables[c].index[tables[c].pvalue.le(.1)]) for c in CANCERS}
    regions={"Common":set.intersection(*sets.values()),
             **{c+"_unique":sets[c]-set.union(*(sets[d] for d in CANCERS if d!=c)) for c in CANCERS}}
    membership=pd.DataFrame({"ID":sorted(set.union(*(set(t.index) for t in tables.values())))})
    for c in CANCERS:
        membership[c+"_enriched"]=membership.ID.isin(sets[c])
        membership[c+"_P"]=membership.ID.map(tables[c].pvalue)
        membership[c+"_BH_FDR_diagnostic"]=membership.ID.map(tables[c]["p.adjust"])
    membership.to_csv(OUT/"GO_pathway_membership.tsv",sep="\t",index=False)
    raw["BH_FDR_diagnostic"]=raw["p.adjust"]
    raw["p.adjust"]=raw.pvalue
    raw["passes_reference_P_cutoff"]=raw.pvalue.le(.1)
    raw.to_csv(OUT/"per_cancer_GO_BP_all_tested.tsv",sep="\t",index=False)
    rows=[]
    for group,ids in regions.items():
        for term in sorted(ids):
            row={"Group":group,"ID":term}
            for c in CANCERS:
                if term in tables[c].index:
                    t=tables[c].loc[term]
                    row.update({"Description":t.Description,c+"_P":t.pvalue,
                                c+"_BH_FDR_diagnostic":t["p.adjust"],c+"_Count":int(t.Count),c+"_geneID":t.geneID})
                row[c+"_enriched"]=term in sets[c]
            if group=="Common":
                row["pvalue"]=max(row[c+"_P"] for c in CANCERS)
                row["Count"]=min(row[c+"_Count"] for c in CANCERS)
                row["display_score_rule"]="maximum P and minimum Count across three cancers; not a pooled enrichment test"
            else:
                c=group.split('_')[0];row["pvalue"]=row[c+"_P"];row["Count"]=row[c+"_Count"]
                row["display_score_rule"]="P and Count of the uniquely enriched cancer"
            row["p.adjust"]=row["pvalue"]
            rows.append(row)
    pd.DataFrame(rows).to_csv(OUT/"GO_common_unique_before_simplify.tsv",sep="\t",index=False)
    parameters={"analysis_order":"separate complete-DEG GO enrichment -> compare enriched GO ID sets -> within-group semantic reduction -> reference theme display",
                "cancers":CANCERS,"DEG_counts":provenance["DEG_counts"],"DEG_sources":provenance["DEG_sources"],
                "ontology":"BP","pAdjustMethod":"none","pvalueCutoff":.1,"qvalueCutoff":1,
                "minGSSize":10,"maxGSSize":500,"background":provenance["background"],
                "Wang_similarity_cutoff":.7,"simplify_representative_rule":"minimum p.adjust (same as raw P under none)",
                "Common":"GO IDs with raw P <= 0.1 in all three separately enriched full DEG sets",
                "unique":"GO IDs with raw P <= 0.1 in one cancer and not the other two",
                "Common_plot_selection":"best available representative for DNA replication, Cell cycle, Chromosome segregation, RNA transcription/regulation; fill remaining slots by P to 5",
                "unique_plot_selection":"top5 simplified terms sorted by raw P",
                "Common_display_statistic":"max cancer-specific P; minimum Count, no pooled P test",
                "theme_labels":"display shorthand only; exact representative GO ID and Description retained in plot table",
                "cached_enrichment_reuse":"per-cancer raw P and gene statistics reused from the verified complete-DEG enrichment with identical OrgDb, background and size limits; no DEG intersection performed before enrichment",
                "cache_source":str(OUT/"per_cancer_GO_BP_all_tested.tsv"),
                "cache_sha256":sha(OUT/"per_cancer_GO_BP_all_tested.tsv"),
                "reference_scripts":provenance["reference_scripts"]}
    (OUT/"analysis_parameters.json").write_text(json.dumps(parameters,indent=2)+"\n")
    print('Pathway groups before simplify:',{g:len(v) for g,v in regions.items()},flush=True)


def draw(data):
    labels=list(dict.fromkeys(data.label))
    data["x"]=data.label.map({label:i for i,label in enumerate(labels)})
    ypos={g:1.62-i*.54 for i,g in enumerate(GROUPS)}
    data["y"]=data.Group.map(ypos)
    data["neglog10"]=-np.log10(data.pvalue.clip(lower=1e-300))
    fig,ax=plt.subplots(figsize=(12.5,4.5))
    cmap=LinearSegmentedColormap.from_list("deep_red",["#E58F8F","#C94D4D","#8E1F1F"])
    norm=Normalize(vmin=0,vmax=max(1.,data.neglog10.max()))
    scale=lambda count:115+42*np.sqrt(count)
    ax.scatter(data.x,data.y,s=scale(data.Count),c=data.neglog10,cmap=cmap,norm=norm,alpha=.92,edgecolors="none")
    ax.set_xlim(-.55,max(.55,len(labels)-.45));ax.set_ylim(-.22,1.86)
    ax.set_xticks(range(len(labels)),[textwrap.fill(s,width=48,break_long_words=False) for s in labels],rotation=45,ha="right",va="top",fontsize=9)
    ax.set_yticks([ypos[g] for g in GROUPS],GROUPS,fontsize=12)
    ax.tick_params(axis="y",length=0,pad=8);ax.spines[["top","right"]].set_visible(False)
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),ax=ax,pad=.025,fraction=.045)
    cb.set_label("-log10(P value)",fontsize=11)
    counts=list(dict.fromkeys([int(data.Count.min()),int(data.Count.median()),int(data.Count.max())]))
    handles=[ax.scatter([],[],s=scale(n),color="#A52E2E",alpha=.92,label=str(n)) for n in counts]
    fig.legend(handles=handles,title="Gene count",frameon=False,loc="center left",bbox_to_anchor=(.84,.32),fontsize=8,title_fontsize=9,labelspacing=1.5)
    fig.subplots_adjust(left=.16,right=.77,bottom=.42,top=.96)
    fig.savefig(OUT/"pathway_first_common_unique_GO_reference_style_bubble.pdf",bbox_inches="tight")
    fig.savefig(OUT/"pathway_first_common_unique_GO_reference_style_bubble.png",dpi=600,bbox_inches="tight")
    plt.close(fig)
    data.to_csv(OUT/"GO_bubble_plot_data.tsv",sep="\t",index=False)


def plot():
    go=pd.read_csv(OUT/"GO_common_unique_simplified.tsv",sep="\t")
    common=go[go.Group.eq("Common")].copy()
    selected=[];used=set()
    for pattern,label in THEMES:
        hits=common.loc[common.Description.str.contains(pattern,case=False,regex=True,na=False)&~common.ID.isin(used)].sort_values(["pvalue","Description"])
        if len(hits):
            row=hits.iloc[0].copy();row["label"]=label;row["selection_reason"]="reference_common_theme";selected.append(row);used.add(row.ID)
    extra=common[~common.ID.isin(used)].sort_values(["pvalue","Description"]).head(5-len(selected))
    for _,row in extra.iterrows():
        row=row.copy();row["label"]=row.Description;row["selection_reason"]="fill_common_to_five_by_P";selected.append(row)
    parts=[pd.DataFrame(selected)]
    for group in GROUPS[1:]:
        part=go[go.Group.eq(group)].sort_values(["pvalue","Description"]).head(5).copy()
        part["label"]=part.Description;part["selection_reason"]="unique_top5_by_P";parts.append(part)
    data=pd.concat(parts,ignore_index=True)
    if data.empty:raise ValueError("No enriched GO terms")
    draw(data)
    audit=pd.read_csv(OUT/"GO_simplify_audit.tsv",sep="\t")
    lines=["# 参照原图规则的 pathway-first GO 富集和展示", "",
           "输入为 BRCA、LAML、LUAD 各自的全部 DEG。先分别做 GO BP 富集，再按完整 GO ID 定义共同和独有通路；不先取共同或独有 DEG。",
           "参照原图的富集参数：org.Hs.eg.db，GO BP，pAdjustMethod=none，原始 P <= 0.1，qvalueCutoff=1，minGSSize=10、maxGSSize=500，默认 GO BP 背景。BH FDR 仅作为诊断列保留，不用于本图分组阈值。",
           "三癌种富集缓存及原始 DEG 来源保留于本目录；缓存和原始 DEG 的 SHA256 见 analysis_parameters.json。",
           "Common 为三癌种均满足原始 P 阈值的 GO ID；各 unique 为仅在一个癌种满足阈值的 GO ID。先分组，再在各组内按 Wang similarity > 0.7 去冗余，保留 P 最小的代表项。",
           "Common 的展示 P 为三癌种 P 的最大值，Count 为三癌种 Count 的最小值，是保守展示汇总，不是合并统计检验。unique 使用该癌种本身的 P 和 Count。",
           "共同通路按参考图优先选择 DNA replication、Cell cycle、Chromosome segregation、RNA transcription/regulation 四个主题的最佳可用代表，并以剩余最小 P 条目补足5个；各 unique 展示去冗余后按原始 P 排序的 top5。Common 因此是主题代表5项，不称为严格显著性前5。",
           "Cell cycle 等为显示简写；具体 GO ID、原始 Description 和各癌种统计量保存在 GO_bubble_plot_data.tsv。参考图的 Cell cycle 本身也是 cell cycle checkpoint signaling 的简写，而不是 GO:0007049。",
           "绘图沿用红色气泡、四行分组、45度标签；颜色为 -log10(P value)，大小为基因数。不累加不同通路基因数或合并 P 值。", "",
           "| 组别 | 分组后 | 去冗余后 | 展示 |", "|---|---:|---:|---:|"]
    for r in audit.itertuples():lines.append(f"| {r.Group} | {r.before_terms} | {r.after_terms} | {int(data.Group.eq(r.Group).sum())} |")
    lines.extend(["", "## 展示标签与原始 GO 对应", "", "| 组别 | 显示标签 | GO ID | 原始名称 | 展示 P |", "|---|---|---|---|---:|"])
    for r in data.itertuples():lines.append(f"| {r.Group} | {r.label} | {r.ID} | {r.Description} | {r.pvalue:.5g} |")
    lines.extend(["", "所有测试 GO、三癌种 membership、分组前后 GO 表、语义去冗余保留状态和软件版本均在本目录。", "",
                  "工作目录为本结果目录的上一级 5.tcga_rnaseq。", "",
                  "仅重画：`python 03_go_bubble_plot.py --plot-only`。",
                  "从保留的富集缓存重新分类、去冗余和绘图：`python 03_go_bubble_plot.py`。",
                  "重新运行三癌种全部 DEG 富集：先运行 `Rscript 01_go_enrichment.R <GO输出目录>`，再运行上述完整 Python 命令。",
                  "保留的代码为 01_go_enrichment.R、03_go_bubble_plot.py、04_go_simplify.R；原始 RNA-seq DEG 输入路径记录于 analysis_parameters.json，inputs/ 保存当时实际使用的 DEG symbols。"])
    (OUT/"README.md").write_text("\n".join(lines)+"\n")
    print(data[["Group","label","ID","Description","pvalue","Count"]].to_string(index=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("--plot-only",action="store_true")
    parser.add_argument("--prepare-only",action="store_true");args=parser.parse_args()
    if args.prepare_only:
        prepare()
        raise SystemExit(0)
    if not args.plot_only:
        prepare()
        subprocess.run(["Rscript",str(Path(__file__).resolve().parent/"04_go_simplify.R"),str(OUT)],check=True)
    plot()
