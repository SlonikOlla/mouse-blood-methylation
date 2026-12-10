from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

root=Path(__file__).resolve().parent
out=root/'results'
reg=pd.read_csv(out/'primary_windows.csv.gz')
met=np.load(root/'pathway_inputs.npz')
m=pd.read_csv(root/'intervention_manifest.csv')
a=pd.read_csv(out/'promoter_annotations.csv.gz')
deeper=pd.read_csv(out/'depth10_windows.csv.gz')
shifted=pd.read_csv(out/'shifted_windows.csv.gz')
ghr=reg[reg.GHR_q.le(.05)].copy()
ghr['index']=ghr.index
for label,other in [('depth10',deeper),('shifted',shifted)]:
    def overlap(row):
        q=other[other.chr.eq(row.chr)&other.start.lt(row.end)&other.end.gt(row.start)&other.GHR_q.le(.05)]
        return (np.sign(row.GHR_beta)==np.sign(q.GHR_beta)).any()
    ghr[label+'_same_direction_q05_overlap']=ghr.apply(overlap,axis=1)
ghr['overlapping_promoter']=ghr.index.map(a.groupby('window_index').gene.agg(lambda x:', '.join(sorted(set(x)))))
ghr['distance_from_Ghr_bp']=np.where(ghr.chr.eq('chr15'),ghr.start-3583352,np.nan)
s=m[m['genetic condition'].isin(['GHRKO','GHRKO WT'])].reset_index(drop=True)
single=s.flow.eq('F')
s=s[single]
t=s['genetic condition'].eq('GHRKO').to_numpy(dtype=float)
covariate=s.gender.eq('Male').to_numpy(dtype=float)
g=np.column_stack((np.ones(len(t)),t,covariate))
inv=np.linalg.pinv(g)
h=np.sum(g*inv.T,axis=1)
x=met['GHR'][single]
valid=np.isfinite(x).all(axis=0)
b=inv@x[:,valid]
res=x[:,valid]-g@b
se=np.sqrt((inv[1]**2)@((res/(1-h[:,None]))**2))
z=np.divide(b[1],se,out=np.zeros_like(se),where=se>1e-10)
pval=2*stats.t.sf(abs(z),len(t)-g.shape[1])
refit=pd.DataFrame({'F_only_beta':b[1],'F_only_p':pval,'F_only_q':stats.false_discovery_control(pval)},index=np.flatnonzero(valid))
ghr=ghr.join(refit)
ghr.to_csv(out/'GHR_significant_windows_sensitivity.csv',index=False)
tested=reg.GHR_p.notna()
print('GHR on chr15:',sum(ghr.chr.eq('chr15')),len(ghr),'denominator:',sum(tested&reg.chr.eq('chr15')),sum(tested))
print('distance min max',ghr.distance_from_Ghr_bp.min(),ghr.distance_from_Ghr_bp.max())
print('F-only n',len(t),int(t.sum()),'primary windows that remain',ghr.F_only_q.le(.05).sum(), 'same sign',sum(np.sign(ghr.F_only_beta)==np.sign(ghr.GHR_beta)))
sig=reg.in_age_atlas
shared=reg[['GHR_p','Snell_p','B6D2F1_CR_p']].notna().all(axis=1)
print('common atlas all',sum(sig&shared),'Reactome eligible genes',a[a.window_index.map(sig&shared)].entrez.nunique())
for z,h in [('chr15',reg.chr.ne('chr15')),('chr15_and_16',~reg.chr.isin(['chr15','chr16']))]:
    for name,labels,lab in [('GHR',('GHRKO','GHRKO WT'),'genetic condition'),('Snell',('Snell Dwarf','Snell Dwarf Control'),'genetic condition'),('B6D2F1_CR',('Calorie Restricted','standard'),'diet')]:
        sample=m[m[lab].isin(labels)]
        if name=='B6D2F1_CR': sample=sample[sample.strain.eq('B6D2F1')]
        indices=sig&h&reg[name+'_p'].notna()
        x=met[name][:,indices]@(-np.sign(reg.loc[indices,'age_beta'].to_numpy()))/indices.sum()
        d=pd.get_dummies(sample[['gender','flow']],drop_first=True,dtype=float).to_numpy()
        a=sample.age_months.to_numpy()
        if len(set(a))>1:d=np.column_stack((d,a-a.mean()))
        d=np.column_stack((np.ones(len(a)),d))
        proj=np.eye(len(a))-d@np.linalg.pinv(d)
        treatment=sample[lab].eq(labels[0]).to_numpy(dtype=float)
        resid=proj@treatment
        strata=(sample.flow+'_'+sample.gender+'_'+sample.age_months.astype(str)).to_numpy()
        rand=np.random.default_rng(7405)
        sims=np.repeat(treatment[:,None],9999,axis=1)
        for st in np.unique(strata):
            i=np.flatnonzero(strata==st)
            if len(i)>1:sims[i]=treatment[i][np.argsort(rand.random((len(i),9999)),axis=0)]
        perm=proj@sims
        effect=(resid@x)/(resid@resid)
        sim=(x@perm)/(perm**2).sum(axis=0)
        print(z,name,indices.sum(),effect,(sum(sim>=effect)+1)/10000)
