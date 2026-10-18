#!/usr/bin/env python3
"""Tumor-only cell-cycle correlations for coding/noncoding neutral-loop genes."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams.update({"font.family":"Liberation Sans","pdf.fonttype":42,
                           "ps.fonttype":42,"axes.unicode_minus":False})
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.paths import ANNOTATION_ROOT, CELL_CYCLE_REFERENCE, CN_NEUTRAL_ROOT, EXPRESSION_ROOT, FINAL_ROOT, GENE_TSS

ROOT=CN_NEUTRAL_ROOT.parent
BASE=FINAL_ROOT
OUT=ANNOTATION_ROOT
ANNOTATION=OUT/"direct_gene_biotype_annotations.tsv"
ANNOTATION_PARAMETERS=ANNOTATION.parent/"analysis_parameters.json"
REFERENCE=CELL_CYCLE_REFERENCE
RNA=EXPRESSION_ROOT
OLD_REFERENCE=Path("reference-history")
CANCERS=["BRCA","LAML","NSCLC"]
COHORT={"BRCA":"brca","LAML":"laml","NSCLC":"luad"}
CATEGORIES=["protein_coding","non_protein_coding"]
PREFIX="cell_cycle_protein_coding_non_protein_coding"


def path(suffix):return OUT/(PREFIX+suffix)


def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as handle:
        for block in iter(lambda:handle.read(1024*1024),b""):h.update(block)
    return h.hexdigest()


def load_ids(p):
    ids=defaultdict(list)
    if p.suffix==".gtf":
        pattern=re.compile(r'(gene_id|gene_name) "([^"]+)"')
        with p.open() as handle:
            for line in handle:
                if line.startswith('#'):continue
                fields=line.rstrip().split('\t')
                if len(fields)==9 and fields[2]=="gene":
                    a=dict(pattern.findall(fields[8]))
                    if a.get('gene_name') and a.get('gene_id'):
                        ids[a['gene_name']].append(a['gene_id'].split('.')[0])
    else:
        with p.open(newline='') as handle:
            for row in csv.DictReader(handle,delimiter='\t'):
                if row['type']=='gene' and row['gene_name'] not in ('','NA'):
                    ids[row['gene_name']].append(row['gene_id'].split('.')[0])
    return ids


def read_expression(cancer,wanted,ids):
    cohort=COHORT[cancer];folder=RNA/cohort/'limma_result'
    groups=pd.read_csv(folder/'t_and_n_limma.csv')
    samples=[];seen=set()
    for sample in groups.loc[groups.group.astype(str).str.lower().eq('tumor'),'sample'].astype(str):
        if sample[:12] not in seen:samples.append(sample);seen.add(sample[:12])
    wanted_ids={gid for gene in wanted for gid in ids.get(gene,())}
    rows={}
    matrix=folder/f'{cohort}_tumor_normal_log2_matrix.csv'
    with matrix.open(newline='') as handle:
        reader=csv.reader(handle);header=next(reader)
        lookup={s:i for i,s in enumerate(header)}
        samples=[s for s in samples if s in lookup];positions=[lookup[s] for s in samples]
        for row in reader:
            if not row or row[0].split('.')[0] not in wanted_ids:continue
            rows[row[0].split('.')[0]]=np.array([float(row[i]) if row[i] not in ('','NA','NaN') else np.nan for i in positions])
    values={};selected={}
    for gene in sorted(wanted):
        choices=[(np.nanmedian(rows[gid]),gid) for gid in ids.get(gene,())
                 if gid in rows and np.isfinite(rows[gid]).any()]
        if choices:
            gid=max(choices)[1];values[gene]=rows[gid];selected[gene]=gid
    return samples,values,selected,[matrix,folder/'t_and_n_limma.csv']


def bh(values):
    values=np.asarray(values,float);order=np.argsort(values)
    adjusted=np.minimum.accumulate((values[order]*len(values)/np.arange(1,len(values)+1))[::-1])[::-1]
    result=np.empty(len(values));result[order]=np.minimum(adjusted,1)
    return result


def row_order(stats):
    rows=[]
    for category in CATEGORIES:
        genes=list(dict.fromkeys(g for c in CANCERS for g in stats.loc[
            stats.cancer.eq(c)&stats.category.eq(category),'gene_name']))
        for i,gene in enumerate(genes):rows.append({'category':category,'row_order':i,'gene_name':gene})
    return pd.DataFrame(rows)


def draw(stats,order):
    norm=TwoSlopeNorm(vmin=-.65,vcenter=0,vmax=.65)
    cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#eeeeee')
    fig=plt.figure(figsize=(10.5,10.5))
    panels=[(.55,.32,"Protein-coding"),(.13,.32,"Non-protein-coding")]
    lookup={(r.category,r.gene_name,r.cancer):(r.rho,r.FDR) for r in stats.itertuples()}
    all_values=[]
    for category,(bottom,height,title) in zip(CATEGORIES,panels):
        genes=order.loc[order.category.eq(category)].sort_values('row_order').gene_name.tolist()
        grid=np.full((len(genes),3),np.nan);sigx=[];sigy=[]
        for i,gene in enumerate(genes):
            for j,cancer in enumerate(CANCERS):
                rho,fdr=lookup.get((category,gene,cancer),(np.nan,np.nan))
                grid[i,j]=rho
                if np.isfinite(rho) and fdr<.05:sigx.append(j);sigy.append(i)
        ax=fig.add_axes([.18,bottom,.66,height])
        ax.imshow(np.ma.masked_invalid(grid),aspect='auto',interpolation='none',origin='upper',cmap=cmap,norm=norm)
        if sigx:ax.scatter(sigx,sigy,s=4,c='black',linewidths=0)
        ax.set_xticks(range(3),CANCERS,fontsize=10);ax.xaxis.tick_top();ax.tick_params(axis='x',length=0,pad=5)
        ax.set_yticks(range(len(genes)),[g if g in {'LINC00656','SDHAP3'} else '' for g in genes],fontsize=8)
        ax.tick_params(axis='y',length=0)
        for spine in ax.spines.values():spine.set_visible(False)
        ax.set_title(f'{title} (n = {len(genes):,} unique symbols)',fontsize=11,fontweight='bold',pad=28)
        v=pd.DataFrame(grid,columns=CANCERS);v.insert(0,'gene_name',genes);v.insert(0,'category',category)
        all_values.append(v)
    cax=fig.add_axes([.88,.22,.023,.53])
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax)
    cb.set_label('Spearman rho',fontsize=9);cb.ax.tick_params(labelsize=8)
    fig.suptitle('Cell cycle',x=.52,y=.972,fontsize=14,fontweight='bold')
    fig.text(.52,.945,'CN-neutral Diff loop anchor genes; cell-cycle reference genes: 1,823',ha='center',fontsize=9)
    fig.text(.52,.924,'Tumor-only Spearman correlation; black dot: BH-FDR < 0.05',ha='center',fontsize=8)
    fig.legend(handles=[Patch(facecolor='#eeeeee',edgecolor='none',label='Not a candidate / not evaluated')],
               loc='lower right',bbox_to_anchor=(.99,.025),frameon=False,fontsize=8)
    fig.savefig(path('_heatmap.pdf'))
    fig.savefig(path('_heatmap.png'),dpi=400)
    plt.close(fig)
    pd.concat(all_values,ignore_index=True).to_csv(path('_heatmap_values.tsv'),sep='\t',index=False)


def write_methods(summary):
    lines=['# CN-neutral Diff loop 关联基因的 cell cycle 相关性', '',
           '输入为当前 HiNT CNV 筛选后 Diff loop 的直接关联基因：TSS 在原始 anchor 内，不外扩；不另筛 DEG，不设置额外表达量阈值。',
           '按现有 build-specific 注释分 protein_coding 与其他已知类型；BRCA/NSCLC 使用 hg19 的基因注释，LAML 使用 Homo_sapiens.GRCh38.104.gtf。8个 symbol 在癌种间有不同类型，保留每癌种本身分类，可在上下两个面板分别出现。',
           'NSCLC 的表达数据对应 LUAD 队列。只使用 TCGA tumor，按 t_and_n_limma.csv 顺序，每个患者取第一份可用样本（与参考脚本一致）。',
           '沿用参考图 Figure J 的1,823个 Cell_cycle_reference_genes.txt 基因；用正链/负链基因组版本对应的 gene ID 映射到原始 log2 表达矩阵。同 symbol 多 ID 时取肿瘤样本表达中位数最高的 ID，并按原参考脚本的 ID 字典序处理并列。',
           '参考基因在每癌种内进行 z-score（ddof=0），排除无法映射和无方差的参考基因，再对各参考基因的 z-score 求样本均值得到 cell-cycle score。',
           '逐候选基因表达与 score 计算 tumor-only Spearman rho；至少3个有限值样本，并要求表达向量有方差。参考集与候选集重叠的基因保留在 score 中，与参考图一致，重叠数记于审计表。',
           'BH 校正按癌种对全部候选基因一起进行（同时包含两种 biotype）；无法评价的 P 以1计入校正，但输出 rho/P 仍保留缺失值，与参考脚本规则一致。',
           '最终绘图使用 scripts/22_plot_cell_cycle_mixed_biotypes_grouped.py：两类基因混合、按癌种归属分组、coolwarm 配色、缺失白色、无显著性黑点。' ,
           '原始相关性结果保留全部候选；最终图移除三列均无法评价的行，详细绘图方法见 grouped_METHODS.md。', '',
           '| 癌种 | 类型 | 直接关联基因 | 可评价 | 显著正相关 | 显著负相关 |',
           '|---|---|---:|---:|---:|---:|']
    for r in summary.itertuples():lines.append(f'| {r.cancer} | {r.category} | {r.candidate_n} | {r.evaluated_n} | {r.significant_positive_n} | {r.significant_negative_n} |')
    lines.extend(['','中间文件包括逐基因相关性/biotype、肿瘤样本通路分数、表达映射和参考基因审计、summary、参数与来源 SHA256。文件直接保存在本目录，不创建新子目录。','',
                  '重算：使用 `01_cell_cycle_correlations.py --compute-only`。',
                  '仅重画最终图：使用 scripts/22_plot_cell_cycle_mixed_biotypes_grouped.py。'])
    path('_METHODS.md').write_text('\n'.join(lines)+'\n')


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--plot-only',action='store_true');parser.add_argument('--compute-only',action='store_true');args=parser.parse_args()
    if args.plot_only:
        stats=pd.read_csv(path('_correlations.tsv'),sep='\t')
        order=pd.read_csv(path('_row_order.tsv'),sep='\t');draw(stats,order);return
    annotation=pd.read_csv(ANNOTATION,sep='\t')
    assert not annotation.duplicated(['cancer','gene_name']).any()
    assert annotation.category.isin(CATEGORIES).all()
    parameters=json.loads(ANNOTATION_PARAMETERS.read_text());assert parameters['window_bp']==0
    source_paths={ANNOTATION,ANNOTATION_PARAMETERS,REFERENCE,Path(__file__)}
    for source,expected in parameters['input_sha256'].items():
        p=Path(source)
        if p.suffix!='.py':
            if sha(p)!=expected:raise ValueError(f'Loop/gene annotation source changed: {p}')
            source_paths.add(p)
    refs=set(REFERENCE.read_text().split());assert len(refs)==1823
    correlations=[];scores=[];reference_mapping=[];coverage=[];expression_mapping=[];id_cache={}
    for cancer in CANCERS:
        candidates=annotation[annotation.cancer.eq(cancer)]
        if SOURCE[cancer] not in id_cache:id_cache[SOURCE[cancer]]=load_ids(SOURCE[cancer])
        samples,values,selected,sources=read_expression(cancer,set(candidates.gene_name)|refs,id_cache[SOURCE[cancer]])
        source_paths.update(sources);source_paths.add(SOURCE[cancer])
        standard=[];used=set()
        for gene in sorted(refs):
            vector=values.get(gene);sd=np.nanstd(vector) if vector is not None else np.nan
            status='used' if np.isfinite(sd) and sd>0 else 'constant_expression' if vector is not None else 'not_mapped_to_expression'
            reference_mapping.append({'cancer':cancer,'gene_name':gene,'gene_id':selected.get(gene,''),'status':status})
            if status=='used':standard.append((vector-np.nanmean(vector))/sd);used.add(gene)
        if not standard:raise ValueError(f'{cancer}: no usable cell cycle references')
        score=np.nanmean(np.vstack(standard),axis=0)
        for sample,value in zip(samples,score):scores.append({'cancer':cancer,'sample':sample,'score':value,'n_reference_genes':len(used)})
        for r in candidates.itertuples():
            vector=values.get(r.gene_name)
            mask=np.isfinite(vector)&np.isfinite(score) if vector is not None else np.zeros(len(samples),dtype=bool)
            n=int(mask.sum());rho=pvalue=np.nan
            status='not_mapped_to_expression' if vector is None else 'insufficient_samples' if n<3 else 'constant_expression' if np.std(vector[mask])==0 else 'evaluated'
            if status=='evaluated':rho,pvalue=spearmanr(vector[mask],score[mask])
            correlations.append({'cancer':cancer,'gene_name':r.gene_name,'gene_biotype':r.gene_biotype,
                                 'category':r.category,'gene_id':selected.get(r.gene_name,''),'rho':rho,
                                 'p_value':pvalue,'n_samples':n,'n_reference_genes_used':len(used),
                                 'status':status,'gene_in_score_reference':r.gene_name in used})
            expression_mapping.append({'cancer':cancer,'category':r.category,'gene_name':r.gene_name,
                                       'gene_id':selected.get(r.gene_name,''),'status':status})
        coverage.append({'cancer':cancer,'reference_gene_n':len(refs),'used_reference_gene_n':len(used),
                         'tumor_sample_n':len(samples),'candidate_n':len(candidates),
                         'mapped_candidate_n':sum(g in values for g in candidates.gene_name),
                         'candidate_in_reference_n':len(set(candidates.gene_name)&used)})
        print(cancer,'tumor samples',len(samples),'candidates',len(candidates),'usable references',len(used),flush=True)
    stats=pd.DataFrame(correlations)
    for _,idx in stats.groupby('cancer').groups.items():stats.loc[idx,'FDR']=bh(stats.loc[idx,'p_value'].fillna(1))
    summary=[]
    for (cancer,category),sub in stats.groupby(['cancer','category']):
        finite=sub.rho.notna();significant=finite&sub.FDR.lt(.05)
        summary.append({'cancer':cancer,'category':category,'candidate_n':len(sub),'evaluated_n':int(finite.sum()),
                        'significant_positive_n':int((significant&sub.rho.gt(0)).sum()),
                        'significant_negative_n':int((significant&sub.rho.lt(0)).sum()),
                        'median_rho':sub.loc[finite,'rho'].median()})
    summary=pd.DataFrame(summary);order=row_order(stats)
    stats.to_csv(path('_correlations.tsv'),sep='\t',index=False)
    summary.to_csv(path('_summary.tsv'),sep='\t',index=False)
    pd.DataFrame(scores).to_csv(path('_sample_scores.tsv'),sep='\t',index=False)
    pd.DataFrame(reference_mapping).to_csv(path('_reference_mapping.tsv'),sep='\t',index=False)
    pd.DataFrame(expression_mapping).to_csv(path('_expression_mapping.tsv'),sep='\t',index=False)
    pd.DataFrame(coverage).to_csv(path('_input_audit.tsv'),sep='\t',index=False)
    if not args.compute_only:
        order.to_csv(path('_row_order.tsv'),sep='\t',index=False)
        draw(stats,order)
    write_methods(summary)
    provenance={'gene_scope':'all current HiNT CN-neutral Diff loop genes, TSS inside original anchors, no flank, no additional DEG or expression filter',
                'cell_cycle_reference_gene_n':len(refs),'score':'mean within-cohort z-scores, ddof=0',
                'correlation':'tumor-only Spearman, one sample per patient',
                'multiple_testing':'BH per cancer across all candidate genes of both biotypes; unavailable P filled with 1',
                'heatmap_range':[-.65,.65],'panel_order':CATEGORIES,
                'annotation_category_conflicts_between_cancers':int(annotation.groupby('gene_name').category.nunique().gt(1).sum()),
                'reference_plot_script':str(OLD_REFERENCE/'build_seven_program_heatmaps.py'),
                'input_sha256':{str(p):sha(p) for p in sorted(source_paths)},
                'reference_script_sha256':sha(OLD_REFERENCE/'build_seven_program_heatmaps.py')}
    path('_parameters.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(summary.to_string(index=False));print('Figure:',path('_heatmap.pdf'))


if __name__=='__main__':main()
