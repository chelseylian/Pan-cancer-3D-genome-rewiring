from pathlib import Path
import sys
import json,csv,hashlib
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.paths import ANNOTATION_ROOT, FUNCTIONAL_ROOT, GO_ROOT

OUT=FUNCTIONAL_ROOT
SOURCE=ANNOTATION_ROOT/"direct_gene_biotype_annotations_TSS_2kb.tsv"
ANNOTATION_PARAMETERS=SOURCE.parent/"direct_loop_biotype_TSS_2kb_parameters.json"
GO=GO_ROOT/"GO_bubble_plot_data.tsv"
PREFIX='per_cancer_coding_loop_genes_vs_three_pathway_common_degs'
CANCERS=['NSCLC','BRCA','LAML'];COHORTS=['BRCA','LAML','LUAD'];TERMS=['GO:0000075','GO:0006260','GO:0007059']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,gs):(OUT/(PREFIX+'_'+name+'.txt')).write_text(''.join(g+'\n' for g in sorted(gs)))
def main():
 OUT.mkdir(parents=True,exist_ok=True)
 parameters=json.loads(ANNOTATION_PARAMETERS.read_text());assert parameters['window_bp']==2000
 before={p:sha(p) for p in OUT.iterdir() if p.is_file() and not p.name.startswith(PREFIX)}
 a=pd.read_csv(SOURCE,sep='\t')
 source={r['ID']:r for r in csv.DictReader(GO.open(),delimiter='\t') if r['Group']=='Common'}
 termsets={};audit=[]
 for go in TERMS:
  hits={c:set(source[go][c+'_geneID'].split('/')) for c in COHORTS}
  assert all(len(hits[c])==int(source[go][c+'_Count']) for c in COHORTS)
  termsets[go]=set.intersection(*hits.values());save(go.replace(':','')+'_common_DEGs',termsets[go])
  for g in sorted(set.union(*hits.values())):audit.append(dict(GO_ID=go,description=source[go]['Description'],gene_name=g,**{c:g in hits[c] for c in COHORTS},common_DEG=g in termsets[go]))
 b=set.union(*termsets.values());save('reference_union',b)
 pd.DataFrame(audit).to_csv(OUT/(PREFIX+'_pathway_DEG_membership.tsv'),sep='\t',index=False)
 summary=[];membership=[];details=[]
 plt.rcParams.update({'font.family':'Liberation Sans','pdf.fonttype':42,'ps.fonttype':42})
 fig,axes=plt.subplots(1,3,figsize=(13.5,5.7))
 for cancer,ax in zip(CANCERS,axes):
  sub=a[a.cancer.eq(cancer)&a.category.eq('protein_coding')];genes=set(sub.gene_name);common=genes&b
  save(cancer+'_intersection',common);save(cancer+'_coding_only',genes-b);save(cancer+'_pathway_only',b-genes);save(cancer+'_protein_coding_loop_genes',genes)
  details.append(sub[sub.gene_name.isin(common)])
  summary.append(dict(cancer=cancer,coding_loop_gene_n=len(genes),common_three_pathway_DEG_union_n=len(b),intersection_n=len(common),coding_loop_only_n=len(genes-b),pathway_union_only_n=len(b-genes),intersection_pct_of_pathway_union=len(common)/len(b)*100,**{go.replace(':','')+'_intersection_n':len(genes&termsets[go]) for go in TERMS}))
  for g in sorted(genes|b):membership.append(dict(cancer=cancer,gene_name=g,in_coding_loop_genes=g in genes,in_reference_union=g in b,**{go:g in termsets[go] for go in TERMS}))
  d=1.15
  ax.add_patch(Circle((0,0),1,facecolor='#bda6ce',edgecolor='none',alpha=.8));ax.add_patch(Circle((d,0),1,facecolor='#d46767',edgecolor='none',alpha=.8))
  for x,n in [(-.425,len(genes-b)),(d/2,len(common)),(d+.425,len(b-genes))]:ax.text(x,0,str(n),ha='center',va='center',fontsize=17,fontweight='bold' if x==d/2 else 'normal')
  ax.text(d,1.12,f'Three-pathway common DEGs\n(n = {len(b)})',ha='center',va='bottom',fontsize=10)
  ax.text(0,-1.13,f'Diff-loop protein-coding genes\n(n = {len(genes):,})',ha='center',va='top',fontsize=10)
  ax.text(.5,-.02,f'Overlap: {len(common)} genes\n({len(common)/len(b)*100:.2f}% of the {len(b)} genes)',transform=ax.transAxes,ha='center',va='top',fontsize=10)
  ax.set_xlim(-1.12,d+1.13);ax.set_ylim(-1.62,1.65);ax.set_aspect('equal');ax.axis('off');ax.set_title(cancer,fontsize=14,fontweight='bold',pad=12)
  assert len(common)+len(genes-b)==len(genes) and len(common)+len(b-genes)==len(b)
 fig.suptitle('CN-neutral Diff-loop protein-coding genes vs three-pathway common DEGs (TSS ±2 kb)',fontsize=15,y=.98)
 fig.text(.5,.91,'Cell cycle checkpoint signaling + DNA replication + chromosome segregation',ha='center',fontsize=11)
 fig.subplots_adjust(left=.03,right=.98,bottom=.18,top=.83,wspace=.25)
 fig.text(.5,.025,'Shared DEG hits across BRCA/LAML/LUAD within each pathway, then union. Equal circles; areas do not encode counts.',ha='center',fontsize=9,color='#555555')
 for ext in ['pdf','png']:fig.savefig(OUT/(PREFIX+'_Venn.'+ext),dpi=400,bbox_inches='tight')
 plt.close(fig)
 summary=pd.DataFrame(summary);summary.to_csv(OUT/(PREFIX+'_summary.tsv'),sep='\t',index=False)
 pd.DataFrame(membership).to_csv(OUT/(PREFIX+'_membership.tsv'),sep='\t',index=False)
 pd.concat(details).to_csv(OUT/(PREFIX+'_overlap_gene_details.tsv'),sep='\t',index=False)
 assert all(sha(p)==h for p,h in before.items())
 params=dict(status='passed',reference_definition='Union of per-pathway BRCA/LAML/LUAD DEG intersections; identical reference across all three panels',pathways=[dict(GO_ID=g,description=source[g]['Description'],common_DEG_n=len(termsets[g])) for g in TERMS],reference_union_n=len(b),loop_gene_definition='Current HiNT CN-neutral Diff loops; protein-coding gene TSS +/-2 kb window overlaps either original anchor by at least 1 bp; original anchors are not expanded; no extra DEG or significance filter',counts=summary.to_dict('records'),source_sha256={str(p):sha(p) for p in [SOURCE,ANNOTATION_PARAMETERS,GO,Path(__file__)]},validation='All set partitions validated for the three pathway-specific DEG intersections and their union')
 (OUT/(PREFIX+'_parameters.json')).write_text(json.dumps(params,indent=2)+'\n')
 (OUT/(PREFIX+'_METHODS.md')).write_text('''# 三通路共同DEG与各癌种Diff-loop编码基因\n\n使用参考气泡图GO_bubble_plot_data.tsv的Common组GO:0000075（cell cycle checkpoint signaling）、GO:0006260（DNA replication）及GO:0007059（chromosome segregation）。每个GO条目分别对BRCA_geneID、LAML_geneID、LUAD_geneID取交集，得到各通路的三癌种共同DEG，再将这三个交集取并集去重，构成三个面板共用的参考基因集。NSCLC的RNA-seq队列对应LUAD。\n\n各癌种loop基因来自direct_gene_biotype_annotations_TSS_2kb.tsv的protein_coding分类。protein-coding基因TSS上下游2 kb窗口与任一HiNT CN-neutral Diff-loop原始anchor至少重叠1 bp；原anchor不外扩，不另加DEG、表达或显著性筛选。按基因符号精确匹配。图中同样大小的圆不编码数量，红色#d46767，紫色#bda6ce，透明度0.8。PDF/400dpi PNG、每通路共同DEG、并集、各面板交集/差集、成员及注释明细、源文件哈希均保留。\n\n复现：python analyze_per_cancer_coding_genes_venn.py。\n''')
 print(json.dumps(params,indent=2))
if __name__=='__main__':main()
