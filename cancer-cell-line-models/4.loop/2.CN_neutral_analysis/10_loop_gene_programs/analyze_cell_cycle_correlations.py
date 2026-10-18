#!/usr/bin/env python3
"""Cell-line loop gene candidates and cohort expression: reference-style cell-cycle correlations."""
from pathlib import Path
import argparse,json,sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr,rankdata,t as student_t,false_discovery_control
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy.cluster.hierarchy import linkage,leaves_list
import cell_cycle_expression_helpers as h
OUT=Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent / 'config'))
from paths import GENCODE_V19_BED
ID_SOURCE=GENCODE_V19_BED
CANCERS=['NSCLC','BRCA','LAML','GBM','OS','OV','PRAD','MCL','T-ALL']
ANNOT=OUT/'cancer_direct_gene_biotype_annotations.tsv'
REF=OUT/'cell_cycle_reference_genes.txt'
PREFIX='cell_cycle_mixed_biotypes_grouped'
CODING=['MYC','MET','PTPRC','PLCB4','IDH1','KRAS','PIK3CA','TP53','CD79B','CEBPA','MECOM','PIM1','SOX17','ERBB2','RET']
NONCODING=['SDHAP3','KRT18P13','LINC00887','ATP6V1E1P1','CCAT1','FTH1P10','PSMD10P2','PVT1','RN7SL40P','RPL34P6','RPS2P32','ST13P19','AP003068.18','MALAT1']
COLORS={'protein_coding':'#A52A2A','non_protein_coding':'#6B3FA0'}
def p(s):return OUT/(PREFIX+s)

def choose_labels(stats,genes):
 chosen={};audit=[]
 for category,pref in [('protein_coding',CODING),('non_protein_coding',NONCODING)]:
  sub=stats[stats.category.eq(category)&stats.rho.notna()];valid=set(sub.gene_name)&set(genes)
  candidates=[g for g in pref if g in valid]
  # Supplement using evaluated cohort coverage, then name; no false correlation claims.
  extra=sub[sub.gene_name.isin(valid)].groupby('gene_name').size().sort_index().sort_values(ascending=False,kind='stable').index
  candidates+= [g for g in extra if g not in candidates]
  picked=candidates[:5];chosen.update({g:category for g in picked})
  for g in pref:audit.append(dict(gene_name=g,category=category,in_loop_candidates=bool(stats.gene_name.eq(g).any()),evaluated_in_any_cohort=g in valid,selected=g in picked))
 pd.DataFrame(audit).to_csv(p('_label_selection_audit.tsv'),sep='\t',index=False)
 return chosen

def draw(stats):
 assert not stats.duplicated(['cancer','gene_name']).any()
 grid=stats.pivot(index='gene_name',columns='cancer',values='rho').reindex(columns=CANCERS)
 member=pd.crosstab(stats.gene_name,stats.cancer).reindex(index=grid.index,columns=CANCERS,fill_value=0).gt(0)
 pattern=member.astype(int).astype(str).agg(''.join,axis=1);shared=member.sum(axis=1)
 remove=grid.isna().all(axis=1)
 pd.DataFrame({'gene_name':grid.index[remove],'membership_pattern':pattern[remove].values,'reason':'No evaluable correlation in any supported expression cohort'}).to_csv(p('_removed_all_missing_rows.tsv'),sep='\t',index=False)
 grid=grid.loc[~remove];order=[];blocks=[];trees={};macro=[]
 # Exact membership is retained for clustering; macro groups summarize sharing count.
 patterns=sorted(pattern.loc[grid.index].unique(),key=lambda x:(-x.count('1'),tuple(-int(v) for v in x)))
 for pat in patterns:
  sub=grid.loc[pattern.reindex(grid.index).eq(pat)]
  if len(sub)>1:
   tree=linkage(sub.fillna(0).to_numpy(),method='ward',metric='euclidean');names=sub.index[leaves_list(tree)].tolist();trees[pat]=tree
  else:names=sub.index.tolist()
  n=pat.count('1');label=f'Shared by {n} cancers' if n>1 else CANCERS[pat.index('1')]+' only'
  if not macro or macro[-1]['label']!=label:macro.append(dict(label=label,start_row=len(order),end_row_exclusive=len(order)+len(names)))
  else:macro[-1]['end_row_exclusive']+=len(names)
  blocks.append(dict(membership_pattern=pat,shared_cancer_n=n,cancers=','.join(c for c,v in zip(CANCERS,pat) if v=='1'),gene_n=len(names),start_row=len(order),end_row_exclusive=len(order)+len(names)))
  order.extend(names)
 grid=grid.reindex(order);grid.to_csv(p('_heatmap_values.tsv'),sep='\t',index_label='gene_name')
 pd.DataFrame(blocks).to_csv(p('_membership_group_summary.tsv'),sep='\t',index=False)
 np.savez(p('_within_group_linkage.npz'),**trees)
 pd.DataFrame({'row_order':range(len(order)),'gene_name':order,'membership_pattern':pattern.reindex(order).values,'shared_cancer_n':shared.reindex(order).values}).to_csv(p('_row_order.tsv'),sep='\t',index=False)
 cats=stats.pivot(index='gene_name',columns='cancer',values='category').reindex(index=order,columns=CANCERS);cats.to_csv(p('_biotype_by_cancer.tsv'),sep='\t',index_label='gene_name')
 labels=choose_labels(stats,order)
 plt.rcParams.update({'font.family':'Liberation Sans','pdf.fonttype':42,'ps.fonttype':42})
 fig=plt.figure(figsize=(14,11));ax=fig.add_axes([.18,.15,.58,.70]);norm=TwoSlopeNorm(vmin=-.65,vcenter=0,vmax=.65);cmap=plt.get_cmap('coolwarm').copy();cmap.set_bad('#efefef')
 ax.imshow(np.ma.masked_invalid(grid.to_numpy()),aspect='auto',interpolation='none',cmap=cmap,norm=norm)
 ax.set_xticks(range(len(CANCERS)),['OS*' if c=='OS' else c for c in CANCERS],fontsize=11);ax.xaxis.tick_top();ax.tick_params(length=0,pad=6);ax.set_yticks([])
 for spine in ax.spines.values():spine.set_visible(False)
 ys=np.array([1-(g['start_row']+g['end_row_exclusive'])/(2*len(order)) for g in macro]);tys=ys.copy();gap=.05
 for i in range(1,len(tys)):tys[i]=min(tys[i],tys[i-1]-gap)
 if len(tys) and tys[-1]<.025:tys+=.025-tys[-1]
 for i in range(len(tys)-2,-1,-1):tys[i]=max(tys[i],tys[i+1]+gap)
 for g,y,ty in zip(macro,ys,tys):
  if g['end_row_exclusive']<len(order):ax.axhline(g['end_row_exclusive']-.5,color='#666666',lw=.5)
  ax.text(1.055,ty,f"{g['label']}\n(n={g['end_row_exclusive']-g['start_row']:,})",transform=ax.transAxes,ha='left',va='center',fontsize=8)
  ax.plot([1.005,1.025,1.025,1.045],[y,y,ty,ty],transform=ax.transAxes,color='#666666',lw=.5,clip_on=False)
 label_order=sorted(labels,key=order.index);true=np.array([1-(order.index(g)+.5)/len(order) for g in label_order]);pos=np.clip(true,.02,.98);gap=.024
 for i in range(1,len(pos)):pos[i]=min(pos[i],pos[i-1]-gap)
 if len(pos) and pos[-1]<.02:pos[-1]=.02
 for i in range(len(pos)-2,-1,-1):pos[i]=max(pos[i],pos[i+1]+gap)
 if len(pos) and pos[0]>.985:pos-=pos[0]-.985
 saved=[]
 for g,y,ty in zip(label_order,true,pos):
  category=labels[g];color=COLORS[category];ax.text(-.06,ty,g,transform=ax.transAxes,ha='right',va='center',fontsize=9,fontweight='bold',color=color,clip_on=False)
  ax.plot([-.05,-.025,-.025,-.005],[ty,ty,y,y],transform=ax.transAxes,color=color,lw=.65,clip_on=False)
  saved.append(dict(gene_name=g,category=category,font_color=color,row_order=order.index(g),true_y=y,label_y=ty))
 pd.DataFrame(saved).to_csv(p('_selected_labels.tsv'),sep='\t',index=False)
 cax=fig.add_axes([.93,.25,.018,.45]);cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax);cb.set_label('Spearman rho')
 fig.suptitle('Cell cycle',x=.51,y=.97,fontsize=16,fontweight='bold')
 fig.text(.51,.94,f'Cell-line CN-neutral loop genes; mixed biotypes (n = {len(order):,})',ha='center',fontsize=11)
 fig.text(.51,.915,'Tumor-cohort expression correlation; 1,823 reference genes; TSS ±2 kb overlaps original anchors',ha='center',fontsize=10)
 fig.text(.51,.89,'Shared across more cancers → fewer cancers → cancer-specific; Ward within membership groups',ha='center',fontsize=9)
 fig.text(.5,.095,'Light gray: not a loop candidate / unavailable expression / not evaluable. All-missing rows omitted.',ha='center',fontsize=9)
 fig.text(.5,.073,'MCL and T-ALL: no matching expression cohort.  OS*: local OS expression is a Sarcoma proxy.',ha='center',fontsize=9)
 fig.text(.30,.04,'Protein-coding gene labels',ha='center',fontsize=10,color=COLORS['protein_coding']);fig.text(.70,.04,'Non-protein-coding gene labels',ha='center',fontsize=10,color=COLORS['non_protein_coding'])
 fig.savefig(p('_heatmap.pdf'));fig.savefig(p('_heatmap.png'),dpi=400);plt.close(fig)
 return len(order)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--plot-only',action='store_true');args=ap.parse_args()
 if args.plot_only:draw(pd.read_csv(p('_correlations.tsv'),sep='\t'));return
 # Existing annotation artifacts must remain unchanged.
 original=[f for f in OUT.iterdir() if f.is_file() and not f.name.startswith(('cell_cycle','analyze_cell_cycle'))]
 before={str(f):h.sha(f) for f in original}
 settings=json.loads((OUT/'analysis_parameters.json').read_text());assert settings['window_bp']==2000
 for source,digest in settings['input_sha256'].items():
  if Path(source).suffix!='.py':assert h.sha(Path(source))==digest,source
 annot=pd.read_csv(ANNOT,sep='\t').rename(columns={'gene_type':'gene_biotype'});assert not annot.duplicated(['cancer','gene_name']).any()
 refs=set(REF.read_text().split());assert len(refs)==1823
 ids=h.load_ids(ID_SOURCE);stats=[];scores=[];mappings=[];coverage=[];checks=[];sources={ANNOT,REF,ID_SOURCE,Path(__file__),OUT/'cell_cycle_expression_helpers.py',OUT/'analysis_parameters.json'}
 for cancer in CANCERS:
  sub=annot[annot.cancer.eq(cancer)]
  if cancer not in h.COHORT:
   for r in sub.itertuples():stats.append(dict(cancer=cancer,gene_name=r.gene_name,gene_biotype=r.gene_biotype,category=r.category,gene_id='',rho=np.nan,p_value=np.nan,n_samples=0,n_reference_genes_used=0,status='no_matching_expression_cohort',gene_in_score_reference=False))
   coverage.append(dict(cancer=cancer,cohort='',tumor_sample_n=0,candidate_n=len(sub),reference_gene_n=len(refs),used_reference_gene_n=0,mapped_candidate_n=0,candidate_in_reference_n=0,status='no_matching_expression_cohort'));continue
  samples,values,selected,src=h.read_expression(cancer,set(sub.gene_name)|refs,ids);sources.update(src)
  used=[];standard=[]
  for g in sorted(refs):
   v=values.get(g);sd=np.nanstd(v) if v is not None else np.nan;status='used' if np.isfinite(sd) and sd>0 else 'constant_expression' if v is not None else 'not_mapped_to_expression'
   mappings.append(dict(cancer=cancer,role='reference',gene_name=g,gene_id=selected.get(g,''),status=status))
   if status=='used':used.append(g);standard.append((v-np.nanmean(v))/sd)
  assert len(samples)>=3 and standard
  score=np.nanmean(np.vstack(standard),axis=0)
  for sample,value in zip(samples,score):scores.append(dict(cancer=cancer,sample=sample,score=value,n_reference_genes_used=len(used)))
  local=[]
  for r in sub.itertuples():
   v=values.get(r.gene_name);mask=np.isfinite(v)&np.isfinite(score) if v is not None else np.zeros(len(samples),bool);n=int(mask.sum())
   status='not_mapped_to_expression' if v is None else 'insufficient_samples' if n<3 else 'constant_expression' if np.std(v[mask])==0 else 'evaluated'
   rho=pval=np.nan
   if status=='evaluated':rho,pval=spearmanr(v[mask],score[mask])
   local.append(dict(cancer=cancer,gene_name=r.gene_name,gene_biotype=r.gene_biotype,category=r.category,gene_id=selected.get(r.gene_name,''),rho=rho,p_value=pval,n_samples=n,n_reference_genes_used=len(used),status=status,gene_in_score_reference=r.gene_name in used))
   mappings.append(dict(cancer=cancer,role='candidate',gene_name=r.gene_name,gene_id=selected.get(r.gene_name,''),status=status))
  # Independent vectorized rank correlation check of finite, variable candidates.
  complete=[r for r in local if r['status']=='evaluated' and np.isfinite(values[r['gene_name']]).all()]
  if complete:
   xx=rankdata(np.vstack([values[r['gene_name']] for r in complete]),axis=1);xx-=xx.mean(axis=1,keepdims=True);yy=rankdata(score);yy-=yy.mean()
   rho=xx@yy/np.sqrt((xx*xx).sum(axis=1)*(yy*yy).sum());np.testing.assert_allclose(rho,[r['rho'] for r in complete],atol=1e-12,rtol=1e-12)
   checks.append(dict(cancer=cancer,independently_rank_checked_genes=len(complete),status='passed'))
  stats.extend(local)
  coverage.append(dict(cancer=cancer,cohort=h.COHORT[cancer],tumor_sample_n=len(samples),candidate_n=len(sub),reference_gene_n=len(refs),used_reference_gene_n=len(used),mapped_candidate_n=sum(g in values for g in sub.gene_name),candidate_in_reference_n=len(set(sub.gene_name)&set(used)),status='evaluated'))
  print(cancer,'samples',len(samples),'candidates',len(sub),'references',len(used),flush=True)
 stats=pd.DataFrame(stats)
 for cancer,idx in stats.groupby('cancer').groups.items():
  vals=stats.loc[idx,'p_value'].fillna(1).to_numpy();stats.loc[idx,'FDR']=h.bh(vals);np.testing.assert_allclose(stats.loc[idx,'FDR'],false_discovery_control(vals,method='bh'))
 assert len(stats)==len(annot)
 stats.to_csv(p('_correlations.tsv'),sep='\t',index=False);pd.DataFrame(scores).to_csv(p('_sample_scores.tsv'),sep='\t',index=False);pd.DataFrame(mappings).to_csv(p('_expression_and_reference_mapping.tsv'),sep='\t',index=False);pd.DataFrame(coverage).to_csv(p('_input_audit.tsv'),sep='\t',index=False)
 summaries=[]
 for (c,cat),t in stats.groupby(['cancer','category']):
  sig=t.FDR.lt(.05)&t.rho.notna();summaries.append(dict(cancer=c,category=cat,candidate_n=len(t),evaluated_n=int(t.rho.notna().sum()),significant_positive_n=int((sig&t.rho.gt(0)).sum()),significant_negative_n=int((sig&t.rho.lt(0)).sum()),median_rho=t.rho.median() if t.rho.notna().any() else np.nan))
 pd.DataFrame(summaries).to_csv(p('_summary.tsv'),sep='\t',index=False)
 n=draw(stats)
 assert all(h.sha(Path(f))==digest for f,digest in before.items())
 params=dict(scope='Cell-line CN-neutral called-loop genes whose TSS +/-2 kb window overlaps either original anchor by at least 1 bp; original anchors are not expanded; not differential loops; no extra DEG/expression/FDR filtering',annotation_window_bp=2000,expression='Existing matched tumor cohort log2 matrices; first sample per participant; NSCLC->LUAD; OS->local os (Sarcoma proxy); MCL/T-ALL no matching cohort',expression_is_cell_line=False,reference_gene_n=1823,score='Within-cohort reference gene z-scores ddof0, then mean across genes. Exclude unmapped/constant references; retain candidate/reference overlaps.',mapping='GENCODE v19 hg19 symbols to version-stripped Ensembl IDs; highest tumor median expression ID per symbol, lexical ID breaks ties',correlation='Spearman; minimum 3 finite samples and nonconstant expression',BH='Separately within cancer, all coding and noncoding candidates together; missing P=1',grouping='Nine-cancer loop candidate membership, decreasing sharing count then binary pattern; exact-membership Ward clustering; missing=0 only for distances; all-rho-missing rows omitted',columns=CANCERS,color='coolwarm',range=[-.65,.65],missing='#efefef',significance_dots=False,plotted_gene_n=n,input_sha256={str(f):h.sha(f) for f in sorted(sources)})
 p('_parameters.json').write_text(json.dumps(params,indent=2)+'\n');p('_validation.json').write_text(json.dumps(dict(status='passed',original_analysis_files_unchanged=True,Spearman_checks=checks,BH_vs_scipy='passed',all_candidates_preserved=len(stats),plotted_gene_n=n),indent=2)+'\n')
 p('_METHODS.md').write_text('''# 细胞系loop关联基因的cell cycle相关性\n\n候选来自本目录cancer_direct_gene_biotype_annotations.tsv，9癌种41细胞系当前HiNT CNV-neutral called merged loops（不是Diff loop）。采用统一的TSS上下游2 kb注释：以GENCODE v19 gene feature的正链start、负链end定位TSS并转换为0-based，构建TSS ±2 kb窗口；窗口与任一端原始anchor至少重叠1 bp即关联，原始anchor不外扩。跨两端、全部loop和同癌种细胞系按gene symbol去重。全部编码/非编码候选混合；不另筛DEG、表达阈值或显著性。\n\n本次“细胞系数据”指loop来源；表达相关性沿用本地既有细胞系-loop/TCGA方案，使用对应癌种的肿瘤表达矩阵，不是细胞系RNA-seq测得的相关性。BRCA->brca，GBM->gbm，LAML->laml，NSCLC->luad，OV->ov，PRAD->prad。OS沿用本地os文件夹，但phenotype确认其样本属Sarcoma，因此标为OS*代理队列，不能称骨肉瘤特异表达结果。MCL和T-ALL无对应表达队列，全部标记缺失，不代用其他癌种。\n\n与三癌种指定参考图同一1,823个cell-cycle参考基因（已复制到cell_cycle_reference_genes.txt），不是旧细胞系分析的Hallmark均分。各癌种参考基因z-score ddof0求均值，去除无映射/恒定参考；候选与参考重叠仍保留。只用Tumor，每患者一份，symbol多Ensembl ID取肿瘤中位数最高者，字典序ID解决并列。候选与score Spearman；至少3有限样本和表达有方差。BH按癌种对全部两类候选校正，缺失P以1计入。\n\n列NSCLC、BRCA、LAML、GBM、OS*、OV、PRAD、MCL、T-ALL。行按loop候选共享癌种数由多至少排列，最后各癌种特有；同一共享数内按二进制归属模式排列，每个精确membership块内Ward/Euclidean聚类，距离计算缺失填0但图保留缺失。所有癌种rho均缺失的基因不画，明细保存。coolwarm范围±0.65，缺失#efefef，无显著性黑点。\n\n优先沿用参考图和此前指定候选标签，但不标注本轮候选中不存在的基因；不足5个时按可评价癌种数及symbol补足，每类5个，完整选择审计保存。编码字体棕红、非编码紫色，水平/直角引线。共享基因块由九癌种loop候选归属定义，与相关性显著性无关。\n\n既有biotype柱状图和数据未修改。PDF、400dpi PNG、全候选相关性/P/FDR、样本分数、表达及参考映射、输入审计、分组聚类与行序、标签、参数和验证均保存。\n\n复现：`python analyze_cell_cycle_correlations.py`；仅重画追加`--plot-only`。表达辅助函数独立保存在cell_cycle_expression_helpers.py，无需原三癌种脚本才能运行。\n''')
 print(pd.DataFrame(coverage).to_string(index=False),flush=True)
 print('Plotted',n,'genes',flush=True)
if __name__=='__main__':main()

