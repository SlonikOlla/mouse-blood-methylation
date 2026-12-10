from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from io import StringIO
import numpy as np
import pandas as pd
from scipy import stats
import subprocess

here=Path(__file__).resolve().parent
parent=here.parent
out=parent/'results'
manifest=pd.read_csv(here/'sorted_manifest.csv')
manifest['age_months']=manifest.age.str.removesuffix('M').astype(float)
assert manifest.groupby('tissue').mouse.nunique().eq(10).all()
manifest['library_pool']=manifest.title.str.extract(r'plate1_pool(\d+)').astype(int)
assert manifest.library_pool.notna().all()
shared=pd.read_csv(out/'three_male_hits_fixed_CpGs.csv').groupby('window_index').original_directional_q.max().loc[lambda x:x<=.05].index
cpg=pd.read_csv(parent/'frozen/region_cpgs.csv').query('window_index in @shared').copy()
cpg['ch']=cpg.chr.str.removeprefix('chr')
target=pd.concat([cpg[['ch','pos']],cpg[['ch','pos']].assign(pos=lambda d:d.pos+1)])
target.to_csv(here/'sorted_targets.tsv',sep='\t',index=False,header=False)
keys=['ch','pos']
def extract(gsm):
    raw=here/'sorted_raw'/f'{gsm}.gz'
    script=r'BEGIN{OFS="\t"} NR==FNR{want[$1,$2]=1;next} {sub(/^chr/,"",$1); if(($1,$2) in want) print $1,$2,$5,$6}'
    with subprocess.Popen(['gzip','-dc',raw],stdout=subprocess.PIPE) as gz:
        scan=subprocess.run(['awk',script,here/'sorted_targets.tsv','-'],stdin=gz.stdout,check=True,capture_output=True,text=True)
        assert gz.wait()==0
    x=pd.read_csv(StringIO(scan.stdout),sep='\t',names=keys+['meth','unmeth'],dtype={'ch':str})
    assert not x.duplicated(keys).any()
    x=x.set_index(keys)
    res=cpg.copy()
    for delta,suffix in [(0,'C'),(1,'G')]:
        z=x.reindex(pd.MultiIndex.from_arrays([cpg.ch,cpg.pos+delta])).fillna(0)
        res[f'meth_{suffix}']=z.meth.to_numpy()
        res[f'unmeth_{suffix}']=z.unmeth.to_numpy()
    return res.assign(gsm=gsm)

if (here/'sorted_targeted_calls.csv').exists():
    counts=pd.read_csv(here/'sorted_targeted_calls.csv')
else:
    with ThreadPoolExecutor(max_workers=8) as pool:
        counts=pd.concat(list(pool.map(extract,manifest.geo_accession)),ignore_index=True)
    counts.to_csv(here/'sorted_targeted_calls.csv',index=False)

results=[]
meas=[]
for label,ms,ds in [('reference_C',counts.meth_C,counts.meth_C+counts.unmeth_C),('both_strands',counts.meth_C+counts.meth_G,counts.meth_C+counts.unmeth_C+counts.meth_G+counts.unmeth_G)]:
    v=counts.assign(beta=ms.divide(ds.where(ds.ge(5))))
    z=v.groupby(['gsm','window_index']).beta.agg(['size','count','mean']).reset_index()
    z['mean']=z['mean'].where(z['count']>=np.ceil(z['size']*2/3))
    z=z.merge(manifest[['geo_accession','mouse','tissue','age_months','library_pool']],left_on='gsm',right_on='geo_accession',validate='many_to_one')
    meas.append(z.assign(mode=label))
    for (i,tissue),u in z.dropna(subset=['mean']).groupby(['window_index','tissue']):
        if len(u)<6 or u.age_months.nunique()<3:continue
        x=np.column_stack([np.ones(len(u)),u.age_months])
        y=u['mean'].to_numpy()
        inv=np.linalg.pinv(x)
        eff=inv@y
        h=(x*inv.T).sum(1)
        se=np.sqrt((inv[1]**2)@((y-x@eff)/(1-h))**2)
        p=stats.t.sf(-eff[1]/se,len(y)-2) if se>0 else np.nan
        by_age=u.groupby('age_months')['mean'].mean()
        monotone=stats.spearmanr(by_age.index,by_age).statistic
        results.append([label,i,tissue,len(u),u.age_months.nunique(),eff[1],se,p,monotone])
res=pd.DataFrame(results,columns=['mode','window_index','tissue','n','n_ages','beta_month','HC3_SE','p_decreases_with_age','age_group_spearman'])
res['q_within_mode']=res.groupby('mode').p_decreases_with_age.transform(lambda p:stats.false_discovery_control(p) if p.notna().all() else np.nan)
res.to_csv(out/'sorted_immune_cell_targeted_tests.csv',index=False)
pd.concat(meas).to_csv(out/'sorted_immune_cell_targeted_methylation.csv',index=False)
print(res.to_string(index=False))
