#!/usr/bin/env python3
"""Annotate CN-neutral cell-line loop genes by TSS +/-2 kb overlap."""
from pathlib import Path
from collections import defaultdict,Counter
import argparse,bisect,hashlib,json,re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams.update({'font.family':'Liberation Sans','pdf.fonttype':42,'axes.unicode_minus':False})
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
import sys
sys.path.insert(0, str(OUT.parent / 'config'))
from paths import CELL_LINE_LOOP_ROOT, CELL_GROUP, GENCODE_V19_BED, PREVIOUS_CELL_LINE_ANALYSIS
BASE=CELL_LINE_LOOP_ROOT
GROUP=CELL_GROUP
REF=GENCODE_V19_BED
PREVIOUS=PREVIOUS_CELL_LINE_ANALYSIS
CANCERS=['BRCA','GBM','LAML','NSCLC','OS','OV','PRAD','MCL','T-ALL']
COLORS={'protein_coding':'#bda6ce','non_protein_coding':'#bfa28c'}
COORD=['chr1','x1','x2','chr2','y1','y2']
FLANK=2000

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for x in iter(lambda:f.read(1048576),b''):h.update(x)
 return h.hexdigest()
def norm(x):return re.sub(r'[^a-z0-9]','',str(x).lower())

def plot(summary):
 fig,ax=plt.subplots(figsize=(12.8,5.8));bottom=np.zeros(9)
 for category,label in [('protein_coding','Protein-coding'),('non_protein_coding','Other (non-protein-coding)')]:
  rows=summary[summary.category.eq(category)].set_index('cancer').loc[CANCERS]
  heights=rows.percentage.to_numpy()
  ax.bar(range(9),heights,bottom=bottom,width=.62,color=COLORS[category],edgecolor='white',linewidth=.8,label=label)
  for x,n,b,h in zip(range(9),rows.unique_gene_n,bottom,heights):
   ax.text(x,b+h/2,f'{n:,}\n{h:.1f}%',ha='center',va='center',fontsize=10,fontweight='bold',color='#252525')
  bottom+=heights
 totals=summary.groupby('cancer').annotated_unique_gene_n.first()
 ax.set_xticks(range(9),[f'{c}\n(n={totals[c]:,} genes)' for c in CANCERS],fontsize=9)
 ax.set_ylim(0,100);ax.set_yticks([0,25,50,75,100]);ax.set_ylabel('Percentage of annotated direct genes (%)')
 ax.set_title('Biotypes of genes targeted by CN-neutral cell-line loops\nTSS ±2 kb overlaps original anchors',fontweight='bold',fontsize=12,pad=16)
 ax.spines[['top','right']].set_visible(False)
 ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.18),ncol=2,fontsize=10)
 fig.subplots_adjust(left=.08,right=.985,top=.85,bottom=.25)
 fig.savefig(OUT/'direct_loop_biotype_100pct_stacked_bar.pdf',bbox_inches='tight')
 fig.savefig(OUT/'direct_loop_biotype_100pct_stacked_bar.png',dpi=600,bbox_inches='tight');plt.close(fig)

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--plot-only',action='store_true');args=parser.parse_args()
 if args.plot_only:plot(pd.read_csv(OUT/'direct_loop_biotype_summary.tsv',sep='\t'));return
 genes=pd.read_csv(REF,sep='\t',usecols=['seqnames','start','end','strand','type','gene_id','gene_name','gene_type'])
 genes=genes[genes.type.eq('gene')&genes.gene_name.notna()&~genes.gene_name.isin(['','NA'])].copy()
 # Convert the strand-specific gene TSS to a zero-based genomic position.
 genes['TSS']=np.where(genes.strand.eq('+'),genes.start,genes.end).astype(int)-1
 # Preserve the original pie's alphabetical gene_id tie-breaking for a shared symbol.
 bysymbol=genes.sort_values(['gene_name','gene_id']).drop_duplicates('gene_name').set_index('gene_name')
 index={};positions={}
 for chrom,sub in genes.groupby('seqnames'):
  records=sorted(set(zip(sub.TSS,sub.gene_name)));index[chrom]=records;positions[chrom]=[p for p,g in records]
 cache={}
 def annotate(chrom,start,end,flank=FLANK):
  key=(str(chrom),int(start),int(end),flank)
  if key not in cache:
   if end<=start or start<0:cache[key]=frozenset()
   else:
    p=positions.get(str(chrom),[]);r=index.get(str(chrom),[])
    # [TSS-flank,TSS+flank) overlaps [start,end) iff
    # TSS > start-flank and TSS < end+flank.
    lo=bisect.bisect_right(p,int(start)-flank);hi=bisect.bisect_left(p,int(end)+flank)
    cache[key]=frozenset(g for _,g in r[lo:hi])
  return cache[key]
 groups=pd.read_csv(GROUP,header=None,names=['cell_line','cancer'],encoding='utf-8-sig')
 groups['cell_line']=groups.cell_line.str.strip();groups=groups[groups.cancer.isin(CANCERS)]
 assert set(groups.cancer)==set(CANCERS) and groups.cell_line.is_unique
 dirs=defaultdict(list)
 for p in (BASE/'03_CN_neutral_loops').iterdir():
  if p.is_dir() and (p/'merged_loops.bedpe').is_file():dirs[norm(p.name)].append(p)
 (OUT/'loop_annotations').mkdir(exist_ok=True)
 pooled={c:set() for c in CANCERS};one_kb={c:set() for c in CANCERS}
 membership=[];audit=[];inputs={str(REF):sha(REF),str(GROUP):sha(GROUP),str(Path(__file__)):sha(Path(__file__))}
 for r in groups.itertuples(index=False):
  matches=dirs[norm(r.cell_line)];assert len(matches)==1,(r.cell_line,matches)
  source=matches[0]/'merged_loops.bedpe'
  with source.open() as f:header=next(line for line in f if line.startswith('#chr1')).lstrip('#').rstrip().split('\t')
  frame=pd.read_csv(source,sep='\t',comment='#',header=None,names=header,usecols=COORD)
  records=[];cellgenes=defaultdict(set);invalid=0
  for i,row in enumerate(frame.itertuples(index=False),1):
   aid=f'{matches[0].name}_loop_{i:06d}'
   a=annotate(row.chr1,row.x1,row.x2);b=annotate(row.chr2,row.y1,row.y2)
   invalid+=int(row.x2<=row.x1 or row.y2<=row.y1 or row.x1<0 or row.y1<0)
   pooled[r.cancer].update(a|b)
   one_kb[r.cancer].update(annotate(row.chr1,row.x1,row.x2,1000)|annotate(row.chr2,row.y1,row.y2,1000))
   for g in a|b:cellgenes[g].add(aid)
   records.append({'loop_id':aid,**{c:getattr(row,c) for c in COORD},'anchor1_genes':','.join(sorted(a)) or '.',
                   'anchor2_genes':','.join(sorted(b)) or '.',
                   'anchor1_valid':row.x2>row.x1>=0,'anchor2_valid':row.y2>row.y1>=0})
  pd.DataFrame(records).to_csv(OUT/'loop_annotations'/f'{matches[0].name}_original_anchor_genes.tsv.gz',sep='\t',index=False,compression='gzip')
  for g,loops in sorted(cellgenes.items()):
   ref=bysymbol.loc[g]
   membership.append({'cancer':r.cancer,'cell_line':r.cell_line,'gene_name':g,'gene_id':ref.gene_id,'gene_type':ref.gene_type,
                      'category':'protein_coding' if ref.gene_type=='protein_coding' else 'non_protein_coding',
                      'associated_loop_n':len(loops)})
  audit.append({'cell_line':r.cell_line,'cancer':r.cancer,'genome':'hg19','CN_neutral_loop_file':str(source),
                'loop_n':len(frame),'loop_with_invalid_anchor_n':invalid,'unique_direct_gene_n':len(cellgenes),'window_bp':FLANK,
                'loop_with_any_gene_n':sum(x['anchor1_genes']!='.' or x['anchor2_genes']!='.' for x in records),
                'input_sha256':sha(source)})
  inputs[str(source)]=audit[-1]['input_sha256']
  print(r.cancer,r.cell_line,'loops',len(frame),'genes',len(cellgenes),flush=True)
 members=pd.DataFrame(membership);members.to_csv(OUT/'cell_line_direct_gene_biotype_annotations.tsv',sep='\t',index=False)
 audit=pd.DataFrame(audit);audit.to_csv(OUT/'input_and_annotation_audit.tsv',sep='\t',index=False)
 details=[];summary=[];comparison=[]
 old=(pd.read_csv(PREVIOUS/'cell_line_direct_loop_gene_details.tsv',sep='\t') if PREVIOUS and (PREVIOUS/'cell_line_direct_loop_gene_details.tsv').is_file() else None)
 for c in CANCERS:
  counts=Counter();sub=members[members.cancer.eq(c)]
  for g in sorted(pooled[c]):
   ref=bysymbol.loc[g];category='protein_coding' if ref.gene_type=='protein_coding' else 'non_protein_coding'
   known=pd.notna(ref.gene_type) and ref.gene_type not in ['','unknown'];counts[category if known else 'unknown']+=1
   gm=sub[sub.gene_name.eq(g)]
   details.append({'cancer':c,'gene_name':g,'gene_id':ref.gene_id,'gene_type':ref.gene_type,'category':category if known else 'unknown',
                   'cell_line_n':gm.cell_line.nunique(),'cell_lines':','.join(sorted(gm.cell_line.unique()))})
  total=counts['protein_coding']+counts['non_protein_coding'];assert total>0
  for category in ['protein_coding','non_protein_coding']:
   summary.append({'cancer':c,'category':category,'unique_gene_n':counts[category],'annotated_unique_gene_n':total,
                   'percentage':100*counts[category]/total,'unknown_gene_n':counts['unknown'],
                   'cell_line_n':int(groups.cancer.eq(c).sum()),'CN_neutral_loop_instances':int(audit.loc[audit.cancer.eq(c),'loop_n'].sum())})
  previous=set(old.loc[old.cancer.eq(c),'gene_name']) if old is not None else set()
  assert one_kb[c]<=pooled[c]
  comparison.append({'cancer':c,'new_TSS_2kb_gene_n':len(pooled[c]),'recomputed_1kb_gene_n':len(one_kb[c]),
                     'previous_pie_gene_n':len(previous),'new_genes_not_in_previous_pie':len(pooled[c]-previous),
                     'previous_pie_genes_absent_from_TSS_2kb':len(previous-pooled[c]),
                     'recomputed_1kb_matches_previous_pie':one_kb[c]==previous if old is not None else None})
 summary=pd.DataFrame(summary);summary.to_csv(OUT/'direct_loop_biotype_summary.tsv',sep='\t',index=False)
 pd.DataFrame(details).to_csv(OUT/'cancer_direct_gene_biotype_annotations.tsv',sep='\t',index=False)
 if old is not None:
  pd.DataFrame(comparison).to_csv(OUT/'comparison_to_previous_1kb_pie.tsv',sep='\t',index=False)
 assert np.allclose(summary.groupby('cancer').percentage.sum(),100)
 plot(summary)
 params={'input_scope':'union of cell-line CN-neutral called merged_loops per cancer; not HiC-DC+ differential loops',
         'cancers':CANCERS,'genome':'hg19','gene_annotation_source':str(REF),'reference':'GENCODE v19',
         'window_bp':FLANK,
         'TSS':'0-based gene TSS: gene start-1 on + strand, gene end-1 on - strand; window [max(0,TSS-2000),TSS+2000)',
         'query':'valid anchor AND anchor_start < TSS+2000 AND anchor_end > TSS-2000; at least 1 bp overlap',
         'gene_deduplication':'gene symbol per cancer after union over all cell lines and both anchors',
         'duplicate_symbol_type':'sort by gene_name and gene_id, retain first per symbol, matching original pie R script',
         'invalid_anchors':'no annotation assigned to nonpositive/negative intervals; paired valid anchor may still associate a gene; counts audited',
         'biotype':'protein_coding vs other known gene types; unknown excluded from denominator',
         'extra_filters':'none for DEG, FDR or expression; Control cell lines excluded',
         'colors':COLORS,'original_requested_coding_color':'#bda6cebda6ce interpreted as repeated #bda6ce',
         'figure_png_dpi':600,'cell_line_n':len(groups),'input_sha256':inputs,
         'original_pie_source_script':str(PREVIOUS.parent/'run_cell_line_loop_TCGA_program_analysis.R') if PREVIOUS else None}
 (OUT/'analysis_parameters.json').write_text(json.dumps(params,indent=2)+'\n')
 lines=['# 9癌种细胞系CNV-neutral loop直接关联基因类型比例（TSS上下游2 kb）','',
 '输入与原cell_line_direct_loop_biotype_pie.pdf一致：各癌种细胞系的HiNT CNV-neutral merged_loops.bedpe。它们是单细胞系called loops，而非HiC-DC+癌症与对照差异loop。共有41个癌症细胞系、9个癌种，不包含4个Control。',
 '所有输入为hg19；沿用原图GENCODE v19的gtf_new.bed。以gene feature的+链start、-链end定位TSS并转换为0-based，构建[TSS-2000,TSS+2000)窗口。原始anchor不外扩；只要TSS窗口与任一端原始anchor至少重叠1 bp，即将该基因注释为loop直接关联基因。之后跨两端、所有loop和同癌种所有细胞系按gene symbol去重。',
 '分母为能识别类型的全部唯一直接关联基因；protein_coding一类，其他已知gene_type合并为non-protein-coding。symbol多gene_id按gene_id排序取第一条，与原R脚本一致。不筛DEG、表达量或FDR。同一基因可分别计入不同癌种，每癌种内只计一次。无效anchor单独记录、不给它注释；如果另一端有效，仍可产生关联基因。',
 '堆叠柱表示基因数量比例，不是loop数量或anchor数量。protein-coding为#bda6ce（原12位颜色码视为重复输入），其他为#bfa28c。PDF矢量、PNG600dpi。','',
 '| Cancer | Protein-coding | Non-protein-coding | Unique gene denominator |','|---|---:|---:|---:|']
 for c in CANCERS:
  a=summary[summary.cancer.eq(c)].set_index('category');x=a.loc['protein_coding'];y=a.loc['non_protein_coding']
  lines.append(f'| {c} | {int(x.unique_gene_n):,} ({x.percentage:.2f}%) | {int(y.unique_gene_n):,} ({y.percentage:.2f}%) | {int(x.annotated_unique_gene_n):,} |')
 lines+=['','loop_annotations/逐细胞系保存loop ID、坐标与两端基因。两张gene annotation表分别保存细胞系级和癌种级去重结果；summary用于直接重画。输入哈希、参考注释和参数均已保存。comparison_to_previous_1kb_pie.tsv比较重新计算的±1kb集合与原饼图，验证只有外扩范围改变。','',
         '重新计算并绘图：`python analyze_direct_loop_biotypes.py`',
         '仅重画：同一命令加`--plot-only`。']
 (OUT/'direct_loop_biotype_METHODS.md').write_text('\n'.join(lines)+'\n')
 print(summary.to_string(index=False));print(pd.DataFrame(comparison).to_string(index=False))

if __name__=='__main__':main()

