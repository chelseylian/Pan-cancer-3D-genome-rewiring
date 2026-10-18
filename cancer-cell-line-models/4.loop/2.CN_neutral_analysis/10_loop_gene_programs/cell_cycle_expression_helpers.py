from collections import defaultdict
from pathlib import Path
import csv,re,hashlib,sys
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'config'))
from paths import EXPRESSION_ROOT
RNA=EXPRESSION_ROOT
COHORT={"BRCA":"brca","GBM":"gbm","LAML":"laml","NSCLC":"luad","OS":"os","OV":"ov","PRAD":"prad"}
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

