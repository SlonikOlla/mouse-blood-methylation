from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

r=Path(__file__).resolve().parent
p=r/'results'
m=pd.read_csv(r/'GSE120132_blood_manifest.csv').set_index('gsm')
m=m[m.strain.eq('C57BL/6J') & m.age_months.ge(3)]
a=pd.read_csv(p/'primary_B6_adult_male_replication.csv').set_index('window_index')
f=pd.read_csv(p/'secondary_B6_adult_female_replication.csv').set_index('window_index')
s=pd.read_csv(r/'frozen/region_cpgs.csv')
k=a.index[a.q_directional.le(.05)]
def coverage_matched_beta(gsm):
    calls=pd.read_csv(r/'external_calls'/f'{gsm}.tsv',sep='\t',names=['chr','pos','meth','depth'])
    calls=calls[calls.depth.ge(5)].set_index(['chr','pos'])
    return calls.meth/calls.depth

y=pd.concat({gsm:coverage_matched_beta(gsm) for gsm in m.index},axis=1)
rows=[]
for i in k:
    coords=s[s.window_index.eq(i)][['chr','pos']]
    cp=y.reindex(pd.MultiIndex.from_frame(coords)).dropna(how='any')
    for sex in ['Male','Female']:
        sel=m.sex.eq(sex)
        ages=m.loc[sel,'age_months']
        v=cp.loc[:,sel].mean(axis=0)
        x=np.column_stack([np.ones(len(v)),ages])
        inv=np.linalg.pinv(x)
        b=inv@v
        resid=v-x@b
        h=(x*inv.T).sum(1)
        se=np.sqrt((inv[1]**2)@((resid/(1-h))**2))
        initial=a if sex=='Male' else f
        rows.append((i,a.chr[i],a.start[i],a.end[i],len(coords),len(cp),sex,len(v),a.age_beta[i],initial.external_beta[i],initial.q_directional[i],b[1],stats.t.sf(np.sign(a.age_beta[i])*b[1]/se,len(v)-2)))
o=pd.DataFrame(rows,columns=['window_index','chr','start','end','original_n_CpGs','common_5x_CpGs','sex','n','discovery_beta','original_external_beta','original_directional_q','common_CpGs_beta','common_CpGs_directional_p'])
o.to_csv(p/'three_male_hits_fixed_CpGs.csv',index=False)
print(o.to_string(index=False))
