#!/usr/bin/env python3
"""Draw a separate mixed-biotype figure from existing correlation results."""
from pathlib import Path
import hashlib
import json
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams.update({'font.family':'Liberation Sans','pdf.fonttype':42,'ps.fonttype':42,'axes.unicode_minus':False})
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.paths import ANNOTATION_ROOT
from scipy.cluster.hierarchy import linkage, leaves_list

OUT=ANNOTATION_ROOT
SOURCE=OUT/'cell_cycle_protein_coding_non_protein_coding_correlations.tsv'
PREFIX='cell_cycle_mixed_biotypes_grouped'
CANCERS=['NSCLC','BRCA','LAML']
MEMBERSHIP_CANCERS=['BRCA','LAML','NSCLC']
CODING=['MYC','PTPRC','PLCB4','MET','IDH1','CDC6']
REQUESTED_CODING=['CDC6','MKI67','KRAS','PIK3CA','TP53','PTPRC','CD79B','PLCB4','CEBPA','MECOM','PIM1','MET','IDH1','SOX17','ERBB2','RET']
NONCODING=['SDHAP3','KRT18P13','AP003068.18','RPS2P32','MALAT1']
REQUESTED=['KRT18P13','LINC00887','ATP6V1E1P1','CCAT1','FTH1P10','PSMD10P2','PVT1','RN7SL40P','RPL34P6','RPS2P32','ST13P19']
COLORS={'protein_coding':'#A52A2A','non_protein_coding':'#6B3FA0'}
SOURCES={'MYC':'https://pubmed.ncbi.nlm.nih.gov/2682663/'}

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def output(suffix):return OUT/(PREFIX+suffix)

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    original=list(OUT.glob('cell_cycle_protein_coding_non_protein_coding*'))+list(OUT.glob('direct_loop_biotype*'))
    original=[p for p in original if not p.name.startswith(PREFIX)]
    original_hashes={str(p):sha(p) for p in original}
    stats=pd.read_csv(SOURCE,sep='\t')
    coding_audit=[]
    for gene in REQUESTED_CODING:
        sub=stats.loc[stats.gene_name.eq(gene)]
        coding_audit.append({'gene_name':gene,'present_in_candidates':len(sub)>0,
                             'cancers':','.join(sub.cancer),'categories':','.join(sorted(sub.category.unique())),
                             'evaluated_cancers':','.join(sub.loc[sub.rho.notna(),'cancer']),
                             'selected_label':gene in CODING})
    pd.DataFrame(coding_audit).to_csv(output('_requested_coding_audit.tsv'),sep='\t',index=False)
    assert not stats.duplicated(['cancer','gene_name']).any()
    labels={g:'protein_coding' for g in CODING}|{g:'non_protein_coding' for g in NONCODING}
    for gene,category in labels.items():
        sub=stats[stats.gene_name.eq(gene)]
        assert len(sub) and sub.category.eq(category).all() and sub.rho.notna().any(),gene
    genes=sorted(stats.gene_name.unique())
    grid=stats.pivot(index='gene_name',columns='cancer',values='rho').reindex(index=genes,columns=CANCERS)
    membership=pd.crosstab(stats.gene_name,stats.cancer).reindex(index=genes,columns=MEMBERSHIP_CANCERS).gt(0)
    patterns=membership.astype(int).astype(str).agg(''.join,axis=1)
    group_names={'111':'Common','100':'BRCA only','010':'LAML only','001':'NSCLC only',
                 '110':'BRCA + LAML','101':'BRCA + NSCLC','011':'LAML + NSCLC'}
    group_order=['111','110','101','011','100','010','001']
    removed=grid.index[~grid.notna().any(axis=1)].tolist()
    pd.DataFrame({'gene_name':removed,'membership_pattern':patterns.reindex(removed).values,'reason':'rho missing in all three cancers'}).to_csv(output('_removed_all_white_rows.tsv'),sep='\t',index=False)
    grid=grid.loc[grid.notna().any(axis=1)]
    genes=[];groups=[];trees={}
    for pattern in group_order:
        sub=grid.loc[patterns.reindex(grid.index).eq(pattern)]
        observed=sub.loc[sub.notna().any(axis=1)]
        if len(observed)>1:
            tree=linkage(observed.reindex(columns=MEMBERSHIP_CANCERS).fillna(0).to_numpy(),method='ward',metric='euclidean',optimal_ordering=False)
            block=observed.index[leaves_list(tree)].tolist();trees[pattern]=tree
        else:block=observed.index.tolist()
        groups.append({'pattern':pattern,'group':group_names[pattern],'gene_n':len(block),
                       'start_row':len(genes),'end_row_exclusive':len(genes)+len(block)})
        genes.extend(block)
    grid=grid.reindex(genes)
    np.savez(output('_within_group_linkage.npz'),**trees)
    pd.DataFrame(groups).to_csv(output('_group_summary.tsv'),sep='\t',index=False)
    requested_audit=[]
    for gene in REQUESTED:
        sub=stats.loc[stats.gene_name.eq(gene)]
        requested_audit.append({'gene_name':gene,'present_in_candidates':len(sub)>0,
                                'cancers':','.join(sub.cancer),'biotypes':','.join(sorted(sub.category.unique())),
                                'evaluated_cancers':','.join(sub.loc[sub.rho.notna(),'cancer']),
                                'selected_label':gene in NONCODING})
    pd.DataFrame(requested_audit).to_csv(output('_requested_noncoding_audit.tsv'),sep='\t',index=False)
    cats=stats.pivot(index='gene_name',columns='cancer',values='category').reindex(index=genes,columns=CANCERS)
    fig=plt.figure(figsize=(12,10.5),facecolor='white')
    ax=fig.add_axes([.23,.13,.53,.73])
    norm=TwoSlopeNorm(vmin=-.65,vcenter=0,vmax=.65)
    cmap=plt.get_cmap('coolwarm').copy();cmap.set_bad('#efefef')
    ax.imshow(np.ma.masked_invalid(grid.to_numpy()),aspect='auto',interpolation='none',origin='upper',cmap=cmap,norm=norm)
    ax.set_xticks(range(3),CANCERS,fontsize=11);ax.xaxis.tick_top();ax.tick_params(axis='x',length=0,pad=6)
    ax.set_yticks([])
    for spine in ax.spines.values():spine.set_visible(False)
    group_y=np.array([1-(g['start_row']+g['end_row_exclusive'])/(2*len(genes)) for g in groups])
    text_y=group_y.copy()
    for i in range(1,len(text_y)):text_y[i]=min(text_y[i],text_y[i-1]-.045)
    if text_y[-1]<.025:text_y+=.025-text_y[-1]
    for i in range(len(text_y)-2,-1,-1):text_y[i]=max(text_y[i],text_y[i+1]+.045)
    if text_y[0]>.98:text_y-=text_y[0]-.98
    for group,y,ty in zip(groups,group_y,text_y):
        boundary=group['end_row_exclusive']-.5
        if group['end_row_exclusive']<len(genes):ax.axhline(boundary,color='#666666',lw=.55)
        ax.annotate(f"{group['group']}\n(n={group['gene_n']:,})",xy=(1,y),xycoords='axes fraction',
                    xytext=(1.055,ty),textcoords='axes fraction',ha='left',va='center',fontsize=8,
                    arrowprops={'arrowstyle':'-','color':'#666666','lw':.5},annotation_clip=False)
    # Labels use their true row coordinates; leader lines prevent overlapping text.
    label_order=sorted(labels,key=genes.index)
    true_y=np.array([1-(genes.index(g)+.5)/len(genes) for g in label_order])
    label_y=np.clip(true_y,.02,.98);gap=.022
    for i in range(1,len(label_y)):
        label_y[i]=min(label_y[i],label_y[i-1]-gap)
    if len(label_y) and label_y[-1]<.02:label_y[-1]=.02
    for i in range(len(label_y)-2,-1,-1):
        label_y[i]=max(label_y[i],label_y[i+1]+gap)
    annotations=[]
    for gene,real_y,text_y in zip(label_order,true_y,label_y):
        category=labels[gene];color=COLORS[category]
        ax.text(-.065,text_y,gene,transform=ax.transAxes,ha='right',va='center',
                fontsize=9 if gene=='AP003068.18' else 10,fontweight='bold',color=color,clip_on=False)
        if np.isclose(real_y,text_y):
            ax.plot([-.055,-.005],[real_y,real_y],transform=ax.transAxes,color=color,lw=.65,clip_on=False)
        else:
            ax.plot([-.055,-.030,-.030,-.005],[text_y,text_y,real_y,real_y],
                    transform=ax.transAxes,color=color,lw=.65,clip_on=False)
        annotations.append({'gene_name':gene,'category':category,'font_color':color,'row_order':genes.index(gene),
                            'label_y_axes_fraction':text_y,'row_y_axes_fraction':real_y,
                            'oncogene_source':SOURCES.get(gene,'')})
    cax=fig.add_axes([.91,.22,.020,.53])
    cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=cax)
    cb.set_label('Spearman rho',fontsize=10);cb.ax.tick_params(labelsize=9)
    fig.suptitle('Cell cycle',x=.54,y=.962,fontsize=15,fontweight='bold')
    fig.text(.54,.932,f'Protein-coding and non-protein-coding genes (n = {len(genes):,})',ha='center',fontsize=10)
    fig.text(.54,.910,'Common → pairwise shared → BRCA only → LAML only → NSCLC only',ha='center',fontsize=9)
    fig.text(.54,.890,'Light gray: not a candidate / not evaluated; all-missing rows omitted',ha='center',fontsize=8)
    fig.legend(handles=[Line2D([],[],color=COLORS['protein_coding'],lw=0,marker=None,label='Protein-coding gene labels'),
                        Line2D([],[],color=COLORS['non_protein_coding'],lw=0,marker=None,label='Non-protein-coding gene labels')],
               loc='lower center',bbox_to_anchor=(.54,.035),ncol=2,frameon=False,fontsize=9,labelcolor='linecolor',handlelength=0,handletextpad=0)
    fig.savefig(output('_heatmap.pdf'))
    fig.savefig(output('_heatmap.png'),dpi=400)
    plt.close(fig)
    grid.to_csv(output('_heatmap_values.tsv'),sep='\t',index_label='gene_name')
    cats.to_csv(output('_biotype_by_cancer.tsv'),sep='\t',index_label='gene_name')
    pd.DataFrame(annotations).to_csv(output('_selected_labels.tsv'),sep='\t',index=False)
    pd.DataFrame({'row_order':range(len(genes)),'gene_name':genes,'membership_pattern':patterns.reindex(genes).values,'group':[group_names[p] for p in patterns.reindex(genes)]}).to_csv(output('_row_order.tsv'),sep='\t',index=False)
    assert all(sha(Path(p))==v for p,v in original_hashes.items())
    audit={'status':'passed','source':str(SOURCE),'source_sha256':sha(SOURCE),'script_sha256':sha(Path(__file__)),
           'row_order':'111,110,101,011,100,010,001; Ward clustering within each membership block; all-missing rows removed',
           'clustering_missing_values':'0 only for distance calculation; original missing values retained in heatmap',
           'group_counts':{g['pattern']:g['gene_n'] for g in groups},
           'membership_definition':'candidate association by TSS +/-2 kb overlap with original cancer-specific CN-neutral Diff loop anchors, independent of rho significance or expression availability',
           'optimal_ordering':False,'requested_noncoding':REQUESTED,
           'display_column_order':CANCERS,'membership_bit_order':MEMBERSHIP_CANCERS,
           'all_white_rows_removed_n':len(removed),'significance_dots':False,
           'noncoding_label_replacement':{'replaced':'FTH1P10','replacement':'AP003068.18','reason':'NSCLC-only candidate, evaluated noncoding pseudogene; strong correlation and sufficient label spacing'},
           'colormap':'coolwarm','gene_label_leaders':'horizontal; orthogonal elbow only for adjacent overlapping labels, targeting true gene row',
           'unique_gene_n':len(genes),'candidate_gene_cancer_n':len(stats),'evaluated_cells':int(grid.notna().sum().sum()),
           'coding_labels':CODING,'noncoding_labels':NONCODING,'missing_color':'#efefef','label_colors':COLORS,
           'statistics':'recomputed Spearman rho and per-cancer BH FDR for TSS +/-2 kb candidates','original_files_unchanged':True,
           'coding_label_selection':'Previous five labels retained; CDC6 added. Requested MIK67 interpreted as MKI67; absent from all current candidate sets, so no row was added',
           'requested_coding':REQUESTED_CODING,
           'biotype_conflicts':'retain cancer-specific categories in biotype_by_cancer.tsv; each symbol appears once',
           'input_original_sha256':original_hashes}
    output('_parameters.json').write_text(json.dumps(audit,indent=2)+'\n')
    counts='、'.join(f"{g['group']} {g['gene_n']}个" for g in groups)
    output('_METHODS.md').write_text('# Cell cycle 按癌种归属分组热图\n\n图列顺序为NSCLC、BRCA、LAML；membership_pattern的位顺序仍为BRCA、LAML、NSCLC。候选、分组、缺失值处理和聚类规则保持最终图对应的 TSS ±2 kb 实现。\n\n复现：`python 02_cell_cycle_heatmap.py`。\n')
    print(json.dumps({k:audit[k] for k in ['status','unique_gene_n','evaluated_cells','original_files_unchanged']}))
    print(output('_heatmap.pdf'))

if __name__=='__main__':main()
