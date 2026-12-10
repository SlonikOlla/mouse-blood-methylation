"""Reproduce targeted genetic and matched-age diet outputs from archived regional means."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

root = Path(__file__).resolve().parent
out = root / "inputs/external/age_external/results"
groups = pd.read_csv(root / "upstream/aging_convergence/intervention_manifest.csv").set_index("geo_accession")
pB6 = pd.read_csv(out / "C57BL6_10_month_diet_design.csv").set_index("geo_accession")
pB6["gender"] = "Male"
means = pd.read_csv(out / "two_regions_intervention_measurements.csv", index_col=0)
rows=[]
for name,m,treatment in [
    ('C57BL6_CR_10_months',pB6,pB6.diet.eq('Calorie Restricted')),
    ('B6D2F1_CR_27_months',groups[groups.strain.eq('B6D2F1')],groups.loc[groups.strain.eq('B6D2F1'),'diet'].eq('Calorie Restricted')),
    ('GHR',groups[groups['genetic condition'].str.startswith('GHR')],groups.loc[groups['genetic condition'].str.startswith('GHR'),'genetic condition'].eq('GHRKO')),
    ('Snell',groups[groups['genetic condition'].str.startswith('Snell')],groups.loc[groups['genetic condition'].str.startswith('Snell'),'genetic condition'].eq('Snell Dwarf')),
]:
    print(name,pd.crosstab(m.flow,treatment).to_dict())
    for i in means.columns:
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
