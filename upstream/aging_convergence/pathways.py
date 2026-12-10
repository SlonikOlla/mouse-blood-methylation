from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
from scipy import sparse

r=Path(__file__).resolve().parent
out=r/'results'
reg=pd.read_csv(out/'primary_windows.csv.gz')
scores=np.load(r/'pathway_inputs.npz')
info=pd.read_csv(r/'intervention_manifest.csv')
t=pd.read_csv(r/'ref/ncbiRefSeq.txt.gz',sep='\t',header=None,usecols=[1,2,3,4,5,12],names=['ref','chr','strand','txStart','txEnd','symbol'])
links=pd.read_csv(r/'ref/ncbiRefSeqLink.txt.gz',sep='\t',header=None,usecols=[0,6],names=['ref','entrez']).dropna().drop_duplicates()
trans=t.merge(links,on='ref')
trans['entrez']=pd.to_numeric(trans.entrez,errors='coerce')
trans=trans[trans.entrez.gt(0)].copy()
trans['tss']=np.where(trans.strand.eq('+'),trans.txStart,trans.txEnd)
trans['start']=np.where(trans.strand.eq('+'),trans.tss-2000,trans.tss-500)
trans['end']=np.where(trans.strand.eq('+'),trans.tss+500,trans.tss+2000)
trans=trans[['chr','start','end','symbol','entrez']].drop_duplicates()
entries=[]
for chrom,windows in reg.groupby('chr'):
    sb=windows.sort_values('start')
    a,b=sb.start.to_numpy(),sb.end.to_numpy()
    idx=sb.index.to_numpy()
    g=trans[trans.chr.eq(chrom)]
    left=np.searchsorted(b,g.start,side='right')
    right=np.searchsorted(a,g.end,side='left')
    for i,(l,u) in enumerate(zip(left,right)):
        if l<u:
            gene=g.iloc[i]
            entries.extend((j,int(gene.entrez),gene.symbol) for j in idx[l:u])
pairs=pd.DataFrame(entries,columns=['window_index','entrez','gene']).drop_duplicates()
pairs.join(reg[['chr','start','end','age_q','in_age_atlas']],on='window_index').to_csv(out/'promoter_annotations.csv.gz',index=False)
react=pd.read_csv(r/'ref/reactome_ncbi.tsv',sep='\t',header=None,usecols=[0,1,3,5],names=['entrez','pathway','term','organism'],dtype={'entrez':str})
react=react[react.organism.eq('Mus musculus')].copy()
react['entrez']=pd.to_numeric(react.entrez)
react=react[['entrez','pathway','term']].drop_duplicates()

def permute(m,y,v):
    age_age=m.age_months.to_numpy()
    n=pd.get_dummies(m[['flow','gender']],drop_first=True,dtype=float).to_numpy()
    if m.age_months.nunique()>1: n=np.column_stack((n,age_age-age_age.mean()))
    n=np.column_stack((np.ones(len(y)),n))
    elim=np.eye(len(y))-n@np.linalg.pinv(n)
    rng=np.random.default_rng(72512)
    n_perm=9999
    labels=np.repeat(y[:,None],n_perm,axis=1)
    strata=(m.flow+'_'+m.gender+'_'+m.age_months.astype(str)).to_numpy()
    for s in np.unique(strata):
        index=np.flatnonzero(strata==s)
        order=np.argsort(rng.random((len(index),n_perm)),axis=0)
        labels[index]=y[index][order]
    labels=np.column_stack((y,labels))
    resid=elim@labels
    weights=resid/np.sum(resid**2,axis=0)
    vals=v.T@weights
    observed=vals[:,0]
    p=(1+np.count_nonzero(vals[:,1:]>=observed[:,None]-1e-12,axis=1))/(n_perm+1)
    return observed,p

models={
 'GHR':('genetic condition','GHRKO','GHRKO WT'),
 'Snell':('genetic condition','Snell Dwarf','Snell Dwarf Control'),
 'B6D2F1_CR':('diet','Calorie Restricted','standard')}
def pathways(role,mask,min_genes):
    fill=pairs[pairs.window_index.map(mask)].drop_duplicates(['window_index','entrez'])
    factor,genes=pd.factorize(fill.entrez,sort=True)
    counts=np.bincount(factor)
    gi=sparse.csr_matrix((1/counts[factor],(factor,fill.window_index)),shape=(len(genes),len(reg)))
    rr=react[react.entrez.isin(genes)].copy()
    rr=rr[rr.pathway.map(rr.groupby('pathway').entrez.nunique()).between(min_genes,500)]
    groups=list(rr.groupby('pathway'))
    if not groups: return None
    P=np.stack([np.isin(genes,g.entrez) for _,g in groups])
    W=P/P.sum(axis=1)[:,None]-(~P)/(~P).sum(axis=1)[:,None]
    terms=pd.DataFrame([(path,g.term.iloc[0],len(g)) for path,g in groups],columns=['pathway','term','n_genes'])
    for name,(c,e,control) in models.items():
        sample=info[info[c].isin([e,control])]
        if name=='B6D2F1_CR': sample=sample[sample.strain.eq('B6D2F1')]
        y=sample[c].eq(e).to_numpy(dtype=float)
        x=scores[name]
        oriented=np.where(mask.to_numpy(),-np.sign(reg.age_beta.to_numpy())*x,0)
        if not np.isfinite(oriented).all(): raise ValueError(name)
        genescores=(gi@oriented.T).T
        beta,p=permute(sample,y,genescores@W.T)
        terms[name+'_beta']=beta
        terms[name+'_p']=p
        terms[name+'_q']=false_discovery_control(p)
    for name,m in [('geno',['GHR','Snell']),('all',list(models))]:
        terms[name+'_conjunction_p']=terms[[x+'_p' for x in m]].max(axis=1)
        terms[name+'_conjunction_q']=false_discovery_control(terms[name+'_conjunction_p'])
    terms['tested_gene_universe']=len(genes)
    terms['gene_symbols']=[','.join(sorted(set(fill[fill.entrez.isin(g.entrez)].gene))) for _,g in groups]
    terms.sort_values(['geno_conjunction_q','geno_conjunction_p']).to_csv(out/(role+'_Reactome.csv'),index=False)
    print(role,len(terms),len(genes),terms[['GHR_q','Snell_q','B6D2F1_CR_q','geno_conjunction_q','all_conjunction_q']].le(.05).sum().to_dict(),flush=True)
    return terms
shared=reg[['GHR_p','Snell_p','B6D2F1_CR_p']].notna().all(axis=1)
pathways('large_age_regions',shared&reg.in_age_atlas,3)
pathways('all_significant_age_regions',shared&reg.age_q.le(.05),8)
