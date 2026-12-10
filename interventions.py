from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from pathlib import Path
import subprocess
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

r=Path(__file__).resolve().parent
root=r.parent
av=root/'aging_validation'
out=r/'results'
meta=pd.read_csv(av/'source/geo_all.csv')
meta['age_months']=pd.to_numeric(meta['age (years)'],errors='coerce')
groups=pd.read_csv(root/'aging_convergence/intervention_manifest.csv')
groups=groups.set_index('geo_accession')
test=pd.read_csv(out/'three_male_hits_fixed_CpGs.csv')
shared=test.groupby('window_index').original_directional_q.max().loc[lambda x:x<=.05].index
targets=pd.read_csv(r/'frozen/region_cpgs.csv').query('window_index in @shared').copy()
targets['nc']=targets.chr.str.removeprefix('chr').astype(int)+66
keys=pd.MultiIndex.from_frame(targets[['nc','pos']])
targets[['nc','pos']].to_csv(r/'intervention_target.tsv',sep='\t',index=False,header=False)
pB6=meta[meta.strain.eq('C57BL/6')&meta.gender.eq('Male')&meta.age_months.eq(10)&meta.diet.isin(['standard','Calorie Restricted'])].set_index('geo_accession')
assert len(pB6)==14
rows=list(openpyxl.load_workbook(av/'supp/publisher3.xlsx',data_only=True).active.values)
lookup={}
for i,row in enumerate(rows):
    if row[0]=='Adaptor':
        stop=next(j for j in range(i+1,len(rows)) if rows[j][0]=='Flow Cell(s)')
        for j in range(i+1,stop):
            for k,entry in enumerate(rows[j][1:],1):
                if isinstance(entry,str):
                    lookup[entry.casefold()]=rows[stop][k]
pB6['flow']=pB6.title.str.casefold().map(lookup)
adult_flow=pd.read_csv(av/'source/manifest.csv').set_index('geo_accession').flow_cells
pB6['flow']=pB6['flow'].fillna(adult_flow.reindex(pB6.index))
assert pB6.flow.notna().all()
pB6[['title','age_months','diet','flow']].to_csv(out/'C57BL6_10_month_diet_design.csv')
x=np.load(root/'GSE80672_C57BL6_Methylation_and_Coverage.npz')
orig=x['geo_accession'].tolist()
ids=pd.Series(x['ID_REF']).str.extract(r'NC_000(\d+)\.\d+\|:(\d+)$').dropna().astype(int)
i=pd.Series(ids.index,index=pd.MultiIndex.from_frame(ids)).loc[keys].to_numpy()
d=x['coverage'][:,i]
b=np.divide(x['methylated_reads'][:,i],d,out=np.full(d.shape,np.nan),where=d>=5)
src=(av/'source')
def extract(gsm):
    if gsm in orig:
        return b[orig.index(gsm)]
    candidates=list(src.glob(gsm+'_*.gz'))+[p for p in [r/'diet_raw'/f'{gsm}.gz'] if p.exists()]
    assert len(candidates)==1
    cmd=r'BEGIN{OFS="\t"} NR==FNR{want[$1,$2]=1;next} {split($1,a,"|"); if(a[4] ~ /^NC_000/){n=substr(a[4],7,3)+0;p=substr(a[5],2)+0;if((n,p) in want)print n,p,$2,$3}}'
    with subprocess.Popen(['gzip','-dc',candidates[0]],stdout=subprocess.PIPE) as gz:
        result=subprocess.run(['awk',cmd,r/'intervention_target.tsv','-'],stdin=gz.stdout,capture_output=True,text=True,check=True)
        assert gz.wait()==0
    q=pd.read_csv(StringIO(result.stdout),sep='\t',names=['nc','pos','methylation','depth']).set_index(['nc','pos']).reindex(keys)
    return q.methylation.where(q.depth.ge(5)).to_numpy()/100
all_ids=groups.index.tolist()+pB6.index.tolist()
with ThreadPoolExecutor(max_workers=8) as pool:
    vals=pd.DataFrame(list(pool.map(extract,all_ids)),index=all_ids)
vals.columns=pd.MultiIndex.from_frame(targets[['window_index','chr','pos']])
means=vals.T.groupby(level=0).mean().where(vals.T.groupby(level=0).count()>=np.ceil(vals.T.groupby(level=0).size()*2/3).to_numpy()[:,None]).T
means.to_csv(out/'two_regions_intervention_measurements.csv')
rows=[]
for name,m,treatment in [
    ('C57BL6_CR_10_months',pB6,pB6.diet.eq('Calorie Restricted')),
    ('B6D2F1_CR_27_months',groups[groups.strain.eq('B6D2F1')],groups.loc[groups.strain.eq('B6D2F1'),'diet'].eq('Calorie Restricted')),
    ('GHR',groups[groups['genetic condition'].str.startswith('GHR')],groups.loc[groups['genetic condition'].str.startswith('GHR'),'genetic condition'].eq('GHRKO')),
    ('Snell',groups[groups['genetic condition'].str.startswith('Snell')],groups.loc[groups['genetic condition'].str.startswith('Snell'),'genetic condition'].eq('Snell Dwarf')),
]:
    print(name,pd.crosstab(m.flow,treatment).to_dict())
    for i in shared:
        y=means.loc[m.index,i].dropna()
        sub=m.loc[y.index]
        z=treatment.loc[y.index]
        n_treated=z.sum()
        n_control=len(z)-n_treated
        nx=sub[['flow','gender']]
        nuisance=pd.get_dummies(nx,drop_first=True,dtype=float)
        dsg=np.column_stack((np.ones(len(z)),z,nuisance))
        estimate,se,p=np.nan,np.nan,np.nan
        if len(z)>dsg.shape[1] and np.linalg.matrix_rank(dsg)==dsg.shape[1] and min(n_treated,n_control)>=3:
            inv=np.linalg.pinv(dsg)
            coeff=inv@y
            h=(dsg*inv.T).sum(axis=1)
            if np.max(h)<1-1e-8:
                estimate=coeff[1]
                se=np.sqrt(inv[1]**2@((y-dsg@coeff)/(1-h))**2)
                p=stats.t.sf(estimate/se,len(y)-dsg.shape[1])
        rows.append((name,i,n_control,n_treated,estimate,se,p))
result=pd.DataFrame(rows,columns=['contrast','window_index','n_control','n_treated','beta','HC3_SE','p_opposes_age'])
z=result.p_opposes_age.notna()
result.loc[z,'q_across_testable_comparisons']=stats.false_discovery_control(result.loc[z,'p_opposes_age'])
result.to_csv(out/'two_regions_intervention_tests.csv',index=False)
print(result.to_string(index=False))
