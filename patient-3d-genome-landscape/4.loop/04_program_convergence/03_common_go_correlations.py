#!/usr/bin/env python3
"""Four GO program scores and neutral-loop-gene correlations, matching cell-cycle method."""
from pathlib import Path
import argparse,importlib.util,json,sys,subprocess,shutil
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr,t,false_discovery_control

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.paths import ANNOTATION_ROOT, CELL_CYCLE_REFERENCE, CN_NEUTRAL_ROOT, GO_ROOT, PROGRAM_ROOT

OUT=PROGRAM_ROOT;PARENT=ANNOTATION_ROOT;ROOT=CN_NEUTRAL_ROOT.parent
sys.path.insert(0,str(Path(__file__).resolve().parent))
spec=importlib.util.spec_from_file_location('cellcycle_helpers',Path(__file__).resolve().parent/'expression_helpers.py');helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
import plot_grouped_program_heatmaps as plotting
GO_SOURCE=GO_ROOT/'GO_bubble_plot_data.tsv'
ANNOTATION=ANNOTATION_ROOT/'direct_gene_biotype_annotations_TSS_2kb.tsv'
ANNOTATION_PARAMS=ANNOTATION_ROOT/'direct_loop_biotype_TSS_2kb_parameters.json'

def redraw(programs):
 for p in programs.itertuples():
  plotting.OUT=OUT;plotting.SOURCE=OUT/(p.slug+'_correlations.tsv');plotting.PREFIX=p.slug+'_mixed_biotypes_grouped'
  plotting.PROGRAM_TITLE=f'{p.display_label} ({p.GO_ID})';plotting.PROGRAM_DESCRIPTION=p.Description
  plotting.main()

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--plot-only',action='store_true');args=parser.parse_args()
 OUT.mkdir(parents=True,exist_ok=True)
 if not (OUT/'program_definitions.tsv').exists():
  shutil.copyfile(Path(__file__).resolve().parents[1]/'config/program_definitions.tsv',OUT/'program_definitions.tsv')
 programs=pd.read_csv(OUT/'program_definitions.tsv',sep='\t')
 if args.plot_only:
  sys.argv=[sys.argv[0]];redraw(programs);return
 if not (OUT/'GO_reference_gene_mapping.tsv').exists():
  subprocess.run(['Rscript',str(Path(__file__).resolve().parent/'05_build_go_reference_sets.R'),str(OUT)],check=True)
 before={str(p):helper.sha(p) for p in PARENT.iterdir() if p.is_file()}
 source_go=pd.read_csv(GO_SOURCE,sep='\t');common=source_go[source_go.Group.eq('Common')&source_go.ID.ne('GO:0000075')]
 assert set(common.ID)==set(programs.GO_ID)
 for p in programs.itertuples():assert common.set_index('ID').loc[p.GO_ID,'Description']==p.Description
 annotation=pd.read_csv(ANNOTATION,sep='\t');assert not annotation.duplicated(['cancer','gene_name']).any()
 anno_params=json.loads(ANNOTATION_PARAMS.read_text());assert anno_params['window_bp']==2000
 for name,expected in anno_params['input_sha256'].items():
  if not name.endswith('.py'):assert helper.sha(Path(name))==expected,name
 refs={p.slug:set((OUT/(p.slug+'_reference_genes.txt')).read_text().split()) for p in programs.itertuples()}
 all_refs=set.union(*refs.values());corr={slug:[] for slug in refs};scores=[];mapping=[];coverage=[];expr_mapping=[];validations=[]
 sources={GO_SOURCE,ANNOTATION,ANNOTATION_PARAMS,Path(__file__),Path(__file__).resolve().parent/'expression_helpers.py',Path(__file__).resolve().parent/'plot_grouped_program_heatmaps.py',Path(__file__).resolve().parent/'05_build_go_reference_sets.R',OUT/'GO_reference_gene_mapping.tsv'}
 sources.update(OUT/(p.slug+'_reference_genes.txt') for p in programs.itertuples())
 for cancer in helper.CANCERS:
  candidates=annotation[annotation.cancer.eq(cancer)]
  ids=helper.load_ids(helper.SOURCE[cancer])
  samples,values,selected,files=helper.read_expression(cancer,set(candidates.gene_name)|all_refs,ids)
  sources.update(files);sources.add(helper.SOURCE[cancer]);sources.add(ROOT/f'03_CN_neutral_loops/{cancer}/res_100kb/CN_neutral_differential_loops.bedpe')
  names=candidates.gene_name.tolist();vectors=[values.get(g) for g in names]
  finite=[i for i,v in enumerate(vectors) if v is not None and np.isfinite(v).all() and len(v)>=3 and np.std(v)>0]
  matrix=np.vstack([vectors[i] for i in finite]);ranks=rankdata(matrix,axis=1);ranks-=ranks.mean(axis=1,keepdims=True)
  norms=np.linalg.norm(ranks,axis=1)
  for gene in sorted(set(candidates.gene_name)|all_refs):expr_mapping.append({'cancer':cancer,'gene_name':gene,'gene_id':selected.get(gene,''),'mapped':gene in values,'is_candidate':gene in set(names)})
  for p in programs.itertuples():
   used=[];standard=[]
   for gene in sorted(refs[p.slug]):
    vector=values.get(gene);sd=np.nanstd(vector) if vector is not None else np.nan
    status='used' if np.isfinite(sd) and sd>0 else 'constant_expression' if vector is not None else 'not_mapped_to_expression'
    mapping.append({'program':p.slug,'GO_ID':p.GO_ID,'cancer':cancer,'gene_name':gene,'gene_id':selected.get(gene,''),'status':status})
    if status=='used':used.append(gene);standard.append((vector-np.nanmean(vector))/sd)
   assert len(used)>=3,(p.slug,cancer,len(used))
   score=np.nanmean(np.vstack(standard),axis=0)
   assert np.isfinite(score).all() and np.std(score)>0
   score_rank=rankdata(score);score_rank-=score_rank.mean()
   rho=np.clip((ranks@score_rank)/(norms*np.linalg.norm(score_rank)),-1,1)
   n=len(samples)
   with np.errstate(divide='ignore',invalid='ignore'):
    statistic=rho*np.sqrt((n-2)/((1+rho)*(1-rho)));pvalues=2*t.sf(np.abs(statistic),n-2)
   fast={idx:(rho[j],pvalues[j]) for j,idx in enumerate(finite)}
   for i,r in enumerate(candidates.itertuples()):
    vector=vectors[i];mask=np.isfinite(vector)&np.isfinite(score) if vector is not None else np.zeros(n,dtype=bool)
    count=int(mask.sum());rv=pv=np.nan
    status='not_mapped_to_expression' if vector is None else 'insufficient_samples' if count<3 else 'constant_expression' if np.std(vector[mask])==0 else 'evaluated'
    if status=='evaluated':
     if i in fast:rv,pv=fast[i]
     else:rv,pv=spearmanr(vector[mask],score[mask])
    corr[p.slug].append({'program':p.slug,'GO_ID':p.GO_ID,'cancer':cancer,'gene_name':r.gene_name,'gene_biotype':r.gene_biotype,
                         'category':r.category,'gene_id':selected.get(r.gene_name,''),'rho':rv,'p_value':pv,'n_samples':count,
                         'n_reference_genes_used':len(used),'status':status,'gene_in_score_reference':r.gene_name in used})
   for sample,value in zip(samples,score):scores.append({'program':p.slug,'GO_ID':p.GO_ID,'cancer':cancer,'sample':sample,'score':value,'n_reference_genes':len(used)})
   coverage.append({'program':p.slug,'GO_ID':p.GO_ID,'cancer':cancer,'tumor_sample_n':n,'reference_gene_n':len(refs[p.slug]),'used_reference_gene_n':len(used),
                    'candidate_n':len(candidates),'candidate_in_reference_n':len(set(names)&set(used))})
   # Independent scipy comparison, including every requested gene label plus a reproducible broad sample.
   check=set(np.linspace(0,len(finite)-1,min(100,len(finite)),dtype=int))
   label_names=set(plotting.CODING+plotting.NONCODING)
   check.update(j for j,i in enumerate(finite) if names[i] in label_names)
   for j in check:
    rr,pp=spearmanr(vectors[finite[j]],score)
    np.testing.assert_allclose(rho[j],rr,rtol=1e-12,atol=1e-12)
    np.testing.assert_allclose(pvalues[j],pp,rtol=1e-9,atol=1e-300)
   validations.append({'program':p.slug,'cancer':cancer,'independent_scipy_gene_tests':len(check),'status':'passed'})
   print(cancer,p.slug,'samples',n,'reference genes',len(used),flush=True)
 summaries=[]
 for p in programs.itertuples():
  stats=pd.DataFrame(corr[p.slug]);assert len(stats)==len(annotation)
  for cancer,idx in stats.groupby('cancer').groups.items():
   vals=stats.loc[idx,'p_value'].fillna(1).to_numpy();stats.loc[idx,'FDR']=helper.bh(vals)
   np.testing.assert_allclose(stats.loc[idx,'FDR'],false_discovery_control(vals,method='bh'),rtol=1e-12,atol=1e-12)
  stats.to_csv(OUT/(p.slug+'_correlations.tsv'),sep='\t',index=False)
  for (c,category),sub in stats.groupby(['cancer','category']):
   sig=sub.rho.notna()&sub.FDR.lt(.05)
   summaries.append({'program':p.slug,'GO_ID':p.GO_ID,'cancer':c,'category':category,'candidate_n':len(sub),'evaluated_n':int(sub.rho.notna().sum()),
                     'significant_positive_n':int((sig&sub.rho.gt(0)).sum()),'significant_negative_n':int((sig&sub.rho.lt(0)).sum()),'median_rho':sub.rho.median()})
 pd.DataFrame(scores).to_csv(OUT/'program_sample_scores.tsv',sep='\t',index=False)
 pd.DataFrame(mapping).to_csv(OUT/'program_reference_mapping.tsv',sep='\t',index=False)
 pd.DataFrame(expr_mapping).to_csv(OUT/'expression_gene_mapping.tsv',sep='\t',index=False)
 pd.DataFrame(coverage).to_csv(OUT/'program_input_audit.tsv',sep='\t',index=False)
 pd.DataFrame(summaries).to_csv(OUT/'program_correlation_summary.tsv',sep='\t',index=False)
 sys.argv=[sys.argv[0]];redraw(programs)
 assert all(helper.sha(Path(p))==v for p,v in before.items())
 params={'program_source':str(GO_SOURCE),'programs':programs.to_dict('records'),
         'score_reference':'full org.Hs.eg.db GOALL symbol set for each exact displayed GO ID, including descendant GO annotations; not enrichment-hit DEGs or union of simplified GO clusters',
         'candidate_scope':'current CN-neutral Diff-loop genes whose TSS +/-2 kb window overlaps either original anchor by at least 1 bp; original anchors are not expanded; no additional DEG or expression filter',
         'candidate_annotation':str(ANNOTATION),'candidate_annotation_parameters':str(ANNOTATION_PARAMS),
         'expression_mapping':'reuse original cell-cycle helper; genome-specific gene_name->gene_id, highest median tumor expression if multiple IDs',
         'samples':'TCGA tumor only, first sample per patient, BRCA/brca LAML/laml NSCLC/luad',
         'score':'mean within-cohort reference-gene z scores (ddof0), unmapped and constant reference genes omitted',
         'correlation':'Spearman; candidate-score reference overlaps retained, matching reference analysis',
         'multiple_testing':'BH separately per cancer and per program over all candidate genes including both biotypes; missing P contributes 1',
         'plot':'mixed gene rows; 111,110,101,011,100,010,001 blocks (bit order BRCA LAML NSCLC), Ward within block, missing=0 only for clustering, all-missing rows removed',
         'columns':['NSCLC','BRCA','LAML'],'colormap':'coolwarm','color_range':[-.65,.65],'missing_color':'#efefef','significance_dots':False,
         'coding_labels':plotting.CODING,'noncoding_labels':plotting.NONCODING,'sha256':{str(p):helper.sha(p) for p in sorted(sources)}}
 (OUT/'analysis_parameters.json').write_text(json.dumps(params,indent=2)+'\n')
 (OUT/'validation.json').write_text(json.dumps({'status':'passed','original_parent_files_unchanged':True,'same_candidate_n_per_program':len(annotation),
  'vectorized_Spearman_vs_independent_scipy_checks':validations,'independent_BH_checks':'passed'},indent=2)+'\n')
 text='# Common GO通路的CN-neutral Diff loop关联基因相关性\n\n复刻父目录cell_cycle_mixed_biotypes_grouped_heatmap.pdf的分析和绘图，通路替换为指定GO气泡图中除Cell cycle外的四个Common代表条目。\n\n候选采用统一的TSS上下游2 kb注释：对每个基因构建TSS ±2 kb窗口，该窗口与任一端原始HiNT CN-neutral Diff-loop anchor至少重叠1 bp即建立关联；原始anchor不外扩，不额外筛DEG或表达。BRCA/NSCLC使用hg19映射，LAML使用GRCh38.104。NSCLC表达队列为LUAD。肿瘤样本每患者一份，表达symbol多ID选中位表达最高者。\n\n每个GO条目的完整人类GOALL符号集合（含其子条目注释）作为评分参考，不用富集命中的DEG子集，也不将语义合并簇的所有GO条目相加。每癌种参考基因z-score后取样本均值（ddof0），缺失映射/无方差参考基因排除。候选表达与score做Spearman；候选若本身属于score参考仍保留。BH按每癌种、每通路全部候选校正；无法评价的P以1计入。\n\n显示标签RNA transcription/regulation实际对应GO:0060148，positive regulation of post-transcriptional gene silencing；图中明确注明实际条目。其余GO ID与实际描述见program_definitions.tsv，数据库版本见GO_reference_R_sessionInfo.txt。\n\n行按候选归属分块111、110、101、011、100、010、001（位序BRCA/LAML/NSCLC），每块Ward/Euclidean聚类；缺失仅在距离计算时填0，图中#efefef；全缺失行移除。列NSCLC、BRCA、LAML。coolwarm范围±0.65，无显著性黑点。保留CDC6及既定编码、非编码标签，直角引线指向真实行。各图按本通路重算的相关系数独立聚类。\n\n完整相关性、FDR、基因映射、样本分数、GO参考基因、分组和行顺序均保留。主图为各通路的*_mixed_biotypes_grouped_heatmap.pdf及400dpi PNG。\n\n复现全部：`python 03_common_go_correlations.py`\n\n仅重画：同命令加`--plot-only`。\n'
 (OUT/'README.md').write_text(text)
 print(pd.DataFrame(coverage).to_string(index=False),flush=True)

if __name__=='__main__':main()
