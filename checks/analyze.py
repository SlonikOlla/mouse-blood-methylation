from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

out=Path(__file__).resolve().parent/'results'
x=pd.read_csv(out/'eight_cpg_mouse_counts.tsv',sep='\t')
x['beta']=100*x.methylated/x.depth
assert x.depth.ge(5).all()
def hc3(y,a,blocks=None):
    # A singleton fixed-effect block is fitted exactly and contributes no
    # information to the age/treatment coefficient. Dropping it and its
    # intercept preserves the coefficient and residual degrees of freedom.
    if blocks is not None:
        keep=blocks.map(blocks.value_counts()).gt(1).to_numpy()
        y,a,blocks=y[keep],a[keep],blocks.iloc[keep]
    cols=[np.ones(len(a)),a]
    if blocks is not None and blocks.nunique()>1:
        cols.extend(pd.get_dummies(blocks,drop_first=True,dtype=float).to_numpy().T)
    d=np.column_stack(cols)
    assert np.linalg.matrix_rank(d)==d.shape[1]
    p=np.linalg.pinv(d)
    coef=p@y
    h=(d*p.T).sum(1)
    assert max(h)<1
    se=np.sqrt((p[1]**2)@(((y-d@coef)/(1-h))**2))
    df=len(y)-d.shape[1]
    t=stats.t.ppf(.975,df)
    return coef[1],coef[1]-se*t,coef[1]+se*t,se,df,2*stats.t.sf(abs(coef[1]/se),df)
index=['group','stage','gsm','age','batch','exposure']
w=x.assign(stage=x.stage.fillna('control'),batch=x.batch.fillna('unspecified'),exposure=x.exposure.fillna('control'))
rows=[]
for region,sub in w.groupby('region'):
    q=sub.pivot(index=index,columns='pos',values='beta').reset_index()
    sites=sub.pos.drop_duplicates().sort_values().tolist()
    assert q[sites].notna().all().all()
    q['region_mean']=q[sites].mean(axis=1)
    outcomes=[('regional','all','region_mean')]
    for pos in sites:
        omit=f'omit_{pos}'
        q[omit]=q[[s for s in sites if s!=pos]].mean(axis=1)
        outcomes.extend([('CpG',pos,pos),('leave_one_out',pos,omit)])
    for name,g in q.groupby('group'):
        if name=='GSE224442':
            g=g[g.exposure.str.contains('isochronic')].copy()
            g['block']=g.stage+' '+g.batch
            subsets=[('stages combined',g),*g.groupby('stage')]
        else:
            g=g.assign(block=g.batch)
            subsets=[('age series',g)]
        for stage,t in subsets:
            if name=='GSE224442':
                age=t.exposure.str.startswith('Old').astype(float).to_numpy()*1.8
            else:
                age=t.age.to_numpy()/10
            for typ,site,k in outcomes:
                y=t[k].to_numpy()
                res=hc3(y,age,t.block)
                rows.append([region,name,stage,typ,site,len(t),t.age.min(),t.age.max(),*res])
r=pd.DataFrame(rows,columns=['region','cohort','stage','outcome','site','n_mice','youngest_month','oldest_month','effect_pp_per_10months','CI_low','CI_high','HC3_SE','df','P_two_sided'])
r.to_csv(out/'common_scale_regional_and_CpG_effects.tsv',sep='\t',index=False)
print(r[r.outcome.eq('regional')].to_string(index=False))
print(r[r.outcome.eq('CpG')].groupby(['region','cohort']).effect_pp_per_10months.agg(['min','max']))
print(r[r.outcome.eq('leave_one_out')].groupby(['region','cohort','stage']).effect_pp_per_10months.agg(['min','max']))
sample=w[w.group.eq('GSE224442')&w.region.eq('Frmd5')&w.exposure.str.startswith('Old')].groupby(['gsm','mouseid','stage','batch','exposure'],as_index=False).beta.mean()
sample['young_partner']=sample.exposure.str.contains('heterochronic')
s=[]
for stage,q in [('stages combined',sample),*sample.groupby('stage')]:
    res=hc3(q.beta.to_numpy(),q.young_partner.to_numpy(dtype=float),q.stage+' '+q.batch)
    s.append([stage,len(q),*res])
res=pd.DataFrame(s,columns=['stage','n_mice','effect_pp','CI_low','CI_high','HC3_SE','df','P_HC3'])
res.to_csv(out/'Frmd5_parabiosis_mouse_effects.tsv',sep='\t',index=False)
sample.to_csv(out/'Frmd5_old_mouse_region_means.tsv',sep='\t',index=False)
print(res.to_string(index=False))
