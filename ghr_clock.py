from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import subprocess
from scipy import stats

here=Path(__file__).resolve().parent
root=here.parent
c=pd.read_csv(here/'frozen/clock90.csv')
manifest=pd.read_csv(root/'aging_ancestry/results/run_manifest.csv')
def chrom_accession(chrom):
    label=chrom.removeprefix('chr')
    code={'X':86,'Y':87}.get(label)
    return code if code else int(label)+66
pairs=c.assign(nc=c.chr.map(chrom_accession))[['nc','pos']]
pairs.to_csv(here/'ghr_clock_target.tsv',index=False,header=False,sep='\t')
keys=pd.MultiIndex.from_frame(pairs)
def extract(gsm):
    raw=list((root/'aging_validation/source').glob(gsm+'_*.gz'))
    assert len(raw)==1
    script=r'BEGIN{OFS="\t"} NR==FNR{want[$1,$2]=1;next} {split($1,a,"|"); if(a[4] ~ /^NC_000/){n=substr(a[4],7,3)+0;p=substr(a[5],2)+0;if((n,p) in want)print n,p,$2,$3}}'
    with subprocess.Popen(['gzip','-dc',raw[0]],stdout=subprocess.PIPE) as gz:
        scan=subprocess.run(['awk',script,here/'ghr_clock_target.tsv','-'],stdin=gz.stdout,capture_output=True,text=True,check=True)
        assert gz.wait()==0
    from io import StringIO
    x=pd.read_csv(StringIO(scan.stdout),sep='\t',names=['nc','pos','percent','depth']).set_index(['nc','pos'])
    assert x.index.is_unique
    return x.reindex(keys)
with ThreadPoolExecutor(max_workers=8) as pool:
    records=list(pool.map(extract,manifest.geo_accession))
D=np.stack([x.depth for x in records])
B=np.stack([x.percent for x in records])/100
m=manifest.copy()
m['clock_CpGs_1x']=(D>=1).sum(axis=1)
m['clock_CpGs_5x']=(D>=5).sum(axis=1)
m['clock_score_all90']=B@c.weight
is15=c.chr.eq('chr15')
m['chr15_weighted_contribution']=B[:,is15]@c.weight[is15]
m['clock_score_without_chr15_terms']=B[:,~is15]@c.weight[~is15]
m.to_csv(here/'results/GHR_clock_chr15_scores.csv',index=False)
print(m[['clock_CpGs_1x','clock_CpGs_5x','clock_score_all90']].describe())
print('Clock chr15 positions',c[is15].pos.tolist())
# Hold the comparison sample set constant when omitting the chromosome 15 terms.
m=m[m.clock_score_all90.notna()]
g=m['genetic condition'].eq('GHRKO')
if len(m) and g.nunique()==2:
    x=np.column_stack([np.ones(len(m)),g,m.gender.eq('Male'),m.flow.ne('F')])
    inv=np.linalg.pinv(x)
    if np.linalg.matrix_rank(x)==x.shape[1] and len(m)>x.shape[1]:
        rows=[]
        for label in ['clock_score_all90','clock_score_without_chr15_terms','chr15_weighted_contribution']:
            y=m[label].to_numpy()
            beta=inv@y
            residual=y-x@beta
            h=(x*inv.T).sum(axis=1)
            se=np.sqrt((inv[1]**2)@((residual/(1-h))**2))
            rows.append((label,len(m),g.sum(),beta[1],se,2*stats.t.sf(abs(beta[1]/se),len(m)-x.shape[1])))
        s=pd.DataFrame(rows,columns=['outcome','n','n_KO','adjusted_KO_contrast','HC3_SE','p'])
        s.to_csv(here/'results/GHR_clock_chr15_mask_comparison.csv',index=False)
        print(s.to_string(index=False))
