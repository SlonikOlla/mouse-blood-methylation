from pathlib import Path
import ast
import json
import struct

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

here = Path(__file__).resolve().parent
root = here.parent
regional = root / 'aging_convergence'
training = root / 'aging_validation'
frozen = here / 'frozen'
frozen.mkdir(exist_ok=True)

# Reuse the exact discovery reference and region-membership implementations.
source = (regional / 'analyze.py').read_text()
functions = {node.name: node for node in ast.parse(source).body if isinstance(node, ast.FunctionDef)}
for name in ['reference_mask', 'group_sites']:
    exec(compile(ast.Module(body=[functions[name]], type_ignores=[]), str(regional / 'analyze.py'), 'exec'))

with np.load(root / 'GSE80672_C57BL6_Methylation_and_Coverage.npz') as archive:
    ids = archive['ID_REF']
    gsm = archive['geo_accession']
    coverage = archive['coverage']
    meth = archive['methylated_reads']
m0 = pd.read_csv(training / 'source/manifest.csv').set_index('geo_accession').loc[gsm].reset_index()
parts = pd.Series(ids).str.extract(r'NC_000(\d+)\.\d+\|:(\d+)$')
index = np.flatnonzero(parts[0].astype(float).between(67,85))
chrom = ('chr'+(parts.iloc[index,0].astype(int)-66).astype(str)).to_numpy()
pos = parts.iloc[index,1].astype(int).to_numpy()
canonical = reference_mask(regional / 'ref/mm10.2bit', chrom, pos)
index = index[canonical]
sites = pd.DataFrame({'chr':chrom[canonical], 'pos':pos[canonical]})
adult = np.flatnonzero(m0.adult)
m0 = m0.iloc[adult].reset_index(drop=True)
m1 = pd.read_csv(regional / 'intervention_manifest.csv')
depth = np.stack([np.fromfile(regional/'calls'/f'{g}.bin', dtype=[('b','<f4'),('d','<u4')])[index]['d'] for g in m1.geo_accession])
models = {'age':(m0,None,coverage[np.ix_(adult,index)],None,None,False)}
for name, labels, condition in [
    ('GHR',('GHRKO','GHRKO WT'),'genetic condition'),
    ('Snell',('Snell Dwarf','Snell Dwarf Control'),'genetic condition'),
    ('B6D2F1_CR',('Calorie Restricted','standard'),'diet'),
]:
    select = m1[condition].isin(labels)
    if name == 'B6D2F1_CR':
        select &= m1.strain.eq('B6D2F1')
    m = m1[select]
    models[name] = (m,None,depth[select],m[condition].eq(labels[0]).to_numpy(dtype=float),name,True)
built, members, cols = group_sites(500,0,5)
screen = pd.read_csv(regional/'results/primary_windows.csv.gz')
pd.testing.assert_frame_equal(built,screen[built.columns])
sites = sites.iloc[cols].reset_index(drop=True)
sites['window_index'] = members.tocsc().indices
discovery_x = np.load(regional/'pathway_inputs.npz')['age']
assert discovery_x.shape == (len(m0),len(screen))
# The complete-case regional atlas provides the discovery HC3 statistics and ranking.
rank = (screen.age_beta.abs()/screen.age_SE).sort_values(ascending=False, kind='stable').dropna()
chosen = []
for i in rank.index:
    if any(screen.chr[i]==screen.chr[j] and abs(screen.start[i]-screen.start[j])<1000 for j in chosen):
        continue
    chosen.append(i)
    if len(chosen)==20:
        break
features = discovery_x[:,chosen]
assert np.isfinite(features).all()
standard = StandardScaler().fit(features)
model = Ridge(alpha=10).fit(standard.transform(features),m0.age_months)
panel = screen.loc[chosen,['chr','start','end','n_CpGs','age_beta','age_SE','age_q']].copy()
panel.index.name = 'window_index'
panel['training_mean'] = standard.mean_
panel['training_scale'] = standard.scale_
panel['ridge_weight'] = model.coef_
panel.to_csv(frozen/'predictor_regions.csv')
atlas = screen.loc[screen.in_age_atlas,['chr','start','end','n_CpGs','age_beta','age_SE','age_q']].copy()
atlas.index.name = 'window_index'
atlas.to_csv(frozen/'age_atlas.csv')
keep = set(chosen) | set(atlas.index)
sites[sites.window_index.isin(keep)].to_csv(frozen/'region_cpgs.csv',index=False)
original_depth = coverage[np.ix_(adult,index[cols])]
original_meth = meth[np.ix_(adult,index[cols])]
observed = original_depth>=5
values = np.divide(original_meth,original_depth,out=np.zeros_like(original_depth,dtype='f4'),where=observed)
amount = members @ observed.T
calculated = np.divide(members @ values.T,amount,out=np.full(amount.shape,np.nan),where=amount>0).T
np.testing.assert_allclose(calculated[:,chosen],features,atol=2e-7,rtol=0)
(frozen/'design.json').write_text(json.dumps({
    'n_discovery':len(m0),'ridge_alpha':10,'intercept_months':float(model.intercept_),
    'per_cpg_min_depth':5,'min_cpg_fraction':2/3,
    'min_adult_months':3,
    'predictor_min_regions':16,
    'replication_min_fraction_with_window':.8,
    'atlas_rule':'original age FDR <= .05 and at least 8 methylation percentage points per 24 months',
    'primary_stratum':'independent untreated adult male C57BL/6J whole blood',
    'secondary':'female and other verified strains analyzed separately when age series permits',
    'replication_test':'directional HC3 age slope; BH across analyzable frozen atlas; test eligibility based on coverage before looking at outcomes; adjust recorded sequencing batch if identifiable',
    'missing_predictor':'frozen discovery training mean',
},indent=2)+'\n')
print('frozen predictor',len(panel),'atlas',len(atlas),'CpGs',sites.window_index.isin(keep).sum())
