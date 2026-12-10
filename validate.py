from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

root=Path(__file__).resolve().parent
frozen=root/'frozen'
settings=json.loads((frozen/'design.json').read_text())
out=root/'results'
out.mkdir(exist_ok=True)
panel=pd.read_csv(frozen/'predictor_regions.csv').set_index('window_index')
atlas=pd.read_csv(frozen/'age_atlas.csv').set_index('window_index')
sites=pd.read_csv(frozen/'region_cpgs.csv')
c=pd.read_csv(frozen/'clock90.csv')
meta=pd.read_csv(root/'GSE120132_blood_manifest.csv')
targets=pd.concat([sites[['chr','pos']],c[['chr','pos']]]).drop_duplicates()
keys=pd.MultiIndex.from_frame(targets)
counts=[]
depth=[]
for gsm in meta.gsm:
    x=pd.read_csv(root/'external_calls'/f'{gsm}.tsv',sep='\t',names=['chr','pos','meth','depth']).set_index(['chr','pos'])
    assert x.index.is_unique and (x.depth>=x.meth).all()
    x=x.reindex(keys).fillna(0)
    counts.append(x.meth.to_numpy())
    depth.append(x.depth.to_numpy())
counts=pd.DataFrame(counts,columns=keys)
depth=pd.DataFrame(depth,columns=keys)
cov=settings['per_cpg_min_depth']
beta=counts.divide(depth.where(depth>=cov))
r=beta.loc[:,pd.MultiIndex.from_frame(sites[['chr','pos']])].T
r.index=sites.window_index
measure=r.groupby(level=0).mean().where(r.groupby(level=0).count()>=np.ceil(r.groupby(level=0).size()*settings['min_cpg_fraction']).to_numpy()[:,None]).T
measure.insert(0,'gsm',meta.gsm)
measure.to_csv(out/'external_region_beta.csv',index=False)
measure=measure.drop(columns='gsm')
features=measure[panel.index]
meta['regions_covered']=features.notna().sum(axis=1)
ridge=((features.fillna(panel.training_mean)-panel.training_mean)/panel.training_scale)@panel.ridge_weight+settings['intercept_months']
meta['ridge_months']=ridge.where(meta.regions_covered>=settings['predictor_min_regions'])
meta['ridge_months_sensitivity_12_of_20']=ridge.where(meta.regions_covered>=12)
clock_cols=pd.MultiIndex.from_frame(c[['chr','pos']])
clock_beta=beta.loc[:,clock_cols]
meta['clock_CpGs_5x']=clock_beta.notna().sum(axis=1)
meta['clock_CpGs_1x']=depth.loc[:,clock_cols].gt(0).sum(axis=1)
clock_score=clock_beta.to_numpy()@c.weight.to_numpy()
clock_score_1x=counts.loc[:,clock_cols].divide(depth.loc[:,clock_cols].replace(0,np.nan)).to_numpy()@c.weight.to_numpy()
def convert(score):
    return (np.maximum(score+1.712,0)/.1666)**(1/.4185)/(365.25/12)
meta['clock90_months']=np.where(clock_score>-1.712,convert(clock_score),np.nan)
meta['clock90_months_1x_sensitivity']=np.where(clock_score_1x>-1.712,convert(clock_score_1x),np.nan)
meta.to_csv(out/'external_mouse_predictions.csv',index=False)

b6=meta.strain.eq('C57BL/6J')
male=meta.sex.eq('Male')
adult=meta.age_months.ge(settings['min_adult_months'])
strata={'primary_B6_adult_male':b6&male&adult,'secondary_B6_adult_female':b6&~male&adult,
        'sensitivity_B6_male_ages_2_plus':b6&male&meta.age_months.ge(2),
        'sensitivity_B6_female_ages_2_plus':b6&~male&meta.age_months.ge(2),
        'exploratory_BALB_adult':~b6&adult}
summary=[]
prediction=[]
for name, selection in strata.items():
    sample=meta.loc[selection].copy()
    atlas_beta=measure.loc[selection,atlas.index]
    coverage=atlas_beta.notna().mean()
    tests=atlas.copy()
    tests['n_external']=atlas_beta.notna().sum()
    tests['external_coverage']=coverage
    res=[]
    for k in atlas.index:
        y=atlas_beta[k].dropna()
        a=sample.loc[y.index,'age_months']
        if coverage[k]<settings['replication_min_fraction_with_window'] or len(y)<8 or a.nunique()<3:
            res.append((np.nan,np.nan,np.nan))
            continue
        x=np.column_stack([np.ones(len(a)),a])
        if name=='exploratory_BALB_adult':
            x=np.column_stack([x,sample.loc[y.index,'sex'].eq('Male')])
        inv=np.linalg.pinv(x)
        if np.linalg.matrix_rank(x)<x.shape[1]:
            res.append((np.nan,np.nan,np.nan))
            continue
        b=inv@y
        leverage=(x*inv.T).sum(axis=1)
        err=y-x@b
        se=np.sqrt((inv[1]**2)@((err/(1-leverage))**2))
        res.append((b[1],se,stats.t.sf(np.sign(tests.age_beta[k])*b[1]/se,len(a)-x.shape[1]) if se>0 else np.nan))
    tests[['external_beta','external_SE','p_directional']]=res
    tested=tests.p_directional.notna()
    tests.loc[tested,'q_directional']=stats.false_discovery_control(tests.loc[tested,'p_directional'])
    tests['same_direction']=tested&(tests.external_beta*tests.age_beta>0)
    tests.to_csv(out/f'{name}_replication.csv')
    effect_corr=stats.spearmanr(tests.loc[tested,'external_beta'],tests.loc[tested,'age_beta']).statistic if tested.sum()>2 else np.nan
    summary.append([name,len(sample),sample.age_months.min(),sample.age_months.max(),tested.sum(),tests.same_direction.sum(),tests.q_directional.le(.05).sum(),effect_corr])
    sample['discovery_median_age']=20.0
    models=['ridge_months','clock90_months','clock90_months_1x_sensitivity','ridge_months_sensitivity_12_of_20']
    sets={key:sample[[key,'age_months']].dropna() for key in models}
    matched=sample[['age_months','ridge_months','clock90_months']].dropna()
    for model, paired in [*((m,False) for m in models),('ridge_months',True),('clock90_months',True)]:
        s=matched if paired else sets[model]
        if not len(s):
            prediction.append([name,model,paired,0,np.nan,np.nan,np.nan,np.nan,np.nan])
            continue
        error=s[model]-s.age_months
        r=stats.pearsonr(s[model],s.age_months).statistic if len(s)>2 and s.age_months.nunique()>1 else np.nan
        auc_set=s[s.age_months.le(6)|s.age_months.ge(15)]
        y=auc_set.age_months.ge(15)
        auc=roc_auc_score(y,auc_set[model]) if y.nunique()==2 else np.nan
        prediction.append([name,model,paired,len(s),error.abs().mean(),error.mean(),r,auc,(s.age_months-sample.discovery_median_age.iloc[0]).abs().mean()])
pd.DataFrame(summary,columns=['stratum','mice','age_min','age_max','regions_tested','regions_same_direction','regions_q_le_05','spearman_effects']).to_csv(out/'region_summary.csv',index=False)
pd.DataFrame(prediction,columns=['stratum','model','common_primary_coverage','n','MAE_months','bias_months','pearson_r','young_old_AUROC','constant_20m_MAE_months']).to_csv(out/'prediction_summary.csv',index=False)
print(pd.read_csv(out/'region_summary.csv').to_string(index=False))
print(pd.read_csv(out/'prediction_summary.csv').to_string(index=False))
