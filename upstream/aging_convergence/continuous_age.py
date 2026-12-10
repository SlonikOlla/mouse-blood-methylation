from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,t as student_t
from sklearn.linear_model import Ridge, LinearRegression
from sklearn.metrics import mean_absolute_error,mean_squared_error,r2_score
from sklearn.preprocessing import StandardScaler

r=Path(__file__).resolve().parent
av=r.parent/'aging_validation'
out=r/'results'
m=pd.read_csv(av/'source/manifest.csv')
m=m[m.adult].reset_index(drop=True)
a=m.age_months.to_numpy()
flow=m.flow_cells.to_numpy()
X=np.load(r/'pathway_inputs.npz')['age']
w=pd.read_csv(out/'primary_windows.csv.gz',usecols=['chr','start','end'])
c=pd.read_csv(av/'results/published_clock_scores.csv').set_index('geo_accession').loc[m.geo_accession]
assert X.shape==(len(m),len(w)) and c.adult.all()

def model_fit(tr,te):
    x=X[tr]
    eligible=np.isfinite(x).mean(axis=0)>=.9
    ix=np.flatnonzero(eligible)
    sample=pd.get_dummies(pd.Series(flow[tr]),drop_first=True,dtype=float).to_numpy()
    block=np.column_stack((np.ones(len(tr)),a[tr],sample))
    unique,mask_group=np.unique(np.isfinite(x[:,ix]).T,axis=0,return_inverse=True)
    rank=np.full(len(w),np.nan)
    for k,mask in enumerate(unique):
        cols=ix[mask_group==k]
        A=block[mask]
        if np.linalg.matrix_rank(A)!=A.shape[1]:continue
        B=x[np.ix_(mask,cols)]
        pinv=np.linalg.pinv(A)
        coef=pinv @ B
        res=B-A@coef
        hat=np.sum(A*pinv.T,axis=1)
        scale=np.sqrt((pinv[1]**2)@((res/(1-hat[:,None]))**2))
        rank[cols]=np.divide(abs(coef[1]),scale,out=np.zeros(len(cols)),where=scale>1e-10)
    order=np.argsort(-np.nan_to_num(rank,nan=-1),kind='stable')
    features=[]
    for i in order:
        if not np.isfinite(rank[i]):break
        if any(w.chr.iat[i]==w.chr.iat[j] and abs(w.start.iat[i]-w.start.iat[j])<1000 for j in features):continue
        features.append(i)
        if len(features)==20:break
    if len(features)!=20: raise ValueError('Insufficient training features')
    xx=x[:,features]
    z=X[np.ix_(te,features)]
    imp=np.nanmean(xx,axis=0)
    scaler=StandardScaler()
    xtr=scaler.fit_transform(np.where(np.isfinite(xx),xx,imp))
    xt=scaler.transform(np.where(np.isfinite(z),z,imp))
    model=Ridge(alpha=10).fit(xtr,a[tr])
    return model.predict(xt),features

def folds(sets):
    return [(np.flatnonzero(~test),np.flatnonzero(test)) for test in sets]

schemes={
 'age_cohort_holdout':folds([np.isin(a,h) for h in [[3,10,22,34],[4,12,24,35],[6,16,26,30],[8,20,28,32]]]),
 'disjoint_flow_cell_holdout':folds([flow=='A, B',flow!='A, B'])
}
rs=[]
fs=[]
metrics=[]
for design,splits in schemes.items():
    for fold,(train,test) in enumerate(splits,1):
        pred,sites=model_fit(train,test)
        historical=c.published_clock_age_months.to_numpy()
        clock_score=c.published_DNAm_score.to_numpy()
        calibration=LinearRegression().fit(clock_score[train,None],a[train])
        calibrated=calibration.predict(clock_score[test,None])
        rs.append(pd.DataFrame(dict(design=design,fold=fold,geo_accession=m.geo_accession.iloc[test].to_numpy(),
                                    observed_age=a[test],ridge_20_regions=pred,
                                    published_clock_age=historical[test],training_recalibrated_clock=calibrated)))
        fs.append(w.iloc[sites].assign(design=design,fold=fold,selection_rank=np.arange(1,len(sites)+1)))
p=pd.concat(rs,ignore_index=True)
p.to_csv(out/'continuous_age_predictions.csv',index=False)
pd.concat(fs,ignore_index=True).to_csv(out/'continuous_age_selected_regions.csv',index=False)
for (design,fold),v in pd.concat([p,p.assign(fold='pooled')]).groupby(['design','fold']):
    assert v.geo_accession.is_unique
    for model in ['ridge_20_regions','published_clock_age','training_recalibrated_clock']:
        metrics.append(dict(design=design,fold=fold,model=model,n=len(v),
                            MAE=mean_absolute_error(v.observed_age,v[model]),
                            RMSE=mean_squared_error(v.observed_age,v[model])**.5,
                            r=pearsonr(v.observed_age,v[model]).statistic,
                            R2=r2_score(v.observed_age,v[model])))
met=pd.DataFrame(metrics)
met.to_csv(out/'continuous_age_metrics.csv',index=False)
print(met[met.fold.eq('pooled')].to_string(index=False),flush=True)
