from pathlib import Path
from itertools import combinations, product
import numpy as np
import pandas as pd
from scipy import stats
from analyze import hc3

p=Path(__file__).resolve().parent/'results'
x=pd.read_csv(p/'eight_cpg_mouse_counts.tsv',sep='\t')
meta=pd.read_csv(p/'parabiosis_public_sample_crosswalk.tsv',sep='\t')
x=x[x.group.eq('GSE224442')].merge(meta[['geo_accession','publisher_RRBS_outlier']],left_on='gsm',right_on='geo_accession',validate='many_to_one')
x['beta']=100*x.methylated/x.depth
x['old']=x.exposure.str.startswith('Old')
x['het']=x.exposure.str.contains('heterochronic')
scope=[]
for filter_flag in [False,True]:
    base=x[~x.publisher_RRBS_outlier] if filter_flag else x
    for (region,comparison),v in pd.concat([base[~base.het].assign(comparison='age'),base[base.old].assign(comparison='old_heterochronic')]).groupby(['region','comparison']):
        flag='old' if comparison=='age' else 'het'
        tab=v.pivot(index=['gsm','stage','batch',flag],columns='pos',values='beta').reset_index()
        cpgs=sorted(v.pos.unique())
        outputs=[('region','all',tab[cpgs].mean(axis=1))]
        for k in cpgs:
            outputs.extend([('CpG',k,tab[k]),('leave_one_out',k,tab[[i for i in cpgs if i!=k]].mean(axis=1))])
        for typ,pos,y0 in outputs:
            for stage,data in [('combined',tab),*tab.groupby('stage')]:
                y=y0.loc[data.index].to_numpy()
                status=data[flag].to_numpy(dtype=float)
                block=data.stage+' '+data.batch
                fit=hc3(y,status,block)
                # Exact conditional permutations reproducing the preceding lane-blocked analysis.
                d=pd.get_dummies(block,dtype=float).to_numpy()
                q=y-d@np.linalg.lstsq(d,y,rcond=None)[0]
                g=[np.flatnonzero(block.eq(b)) for b in block.unique()]
                combos=[list(combinations(i,int(status[i].sum()))) for i in g]
                perms=np.zeros((len(data),int(np.prod([len(c) for c in combos]))))
                for j,z in enumerate(product(*combos)):
                    for indices in z:perms[list(indices),j]=1
                pp=perms-d@np.linalg.lstsq(d,perms,rcond=None)[0]
                dist=q@pp/(pp**2).sum(0)
                exact=np.mean(np.abs(dist)>=abs(fit[0])-1e-8)
                scope.append([filter_flag,region,comparison,stage,typ,pos,len(data),*fit,exact,len(dist)])
r=pd.DataFrame(scope,columns=['exclude_publisher_outliers','region','comparison','stage','outcome','site','n_mice','effect_pp','CI_low','CI_high','HC3_SE','df','P_HC3','P_lane_exact','n_permutations'])
r['q_exact_across_two_regions']=np.nan
i=r.outcome.eq('region')
r.loc[i,'q_exact_across_two_regions']=r[i].groupby(['exclude_publisher_outliers','comparison','stage']).P_lane_exact.transform(stats.false_discovery_control)
r.to_csv(p/'parabiosis_outliers_and_CpG_sensitivity.tsv',sep='\t',index=False)

def partitions(seq):
    if not seq:
        yield ()
        return
    a,*rest=seq
    for z in partitions(rest):yield ((a,),)+z
    for i,b in enumerate(rest):
        for z in partitions(rest[:i]+rest[i+1:]):yield ((a,b),)+z
def stats_group(ar):
    return len(ar),np.mean(ar),np.var(ar,ddof=1)/len(ar)
def combo_fit(contrasts):
    w=1/len(contrasts)
    eff=w*sum(a[1]-b[1] for a,b in contrasts)
    parts=[(w*w*x[2],x[0]-1) for c in contrasts for x in c]
    se2=sum(v for v,_ in parts)
    df=se2**2/sum(v*v/k for v,k in parts)
    t=stats.t.ppf(.975,df)
    se=np.sqrt(se2)
    return eff,eff-t*se,eff+t*se,2*stats.t.sf(abs(eff/se),df)
trials=[]
for exclude in [False,True]:
    a=x[x.region.eq('Frmd5')&x.old]
    if exclude:a=a[~a.publisher_RRBS_outlier]
    a=a.groupby(['stage','het','gsm'],as_index=False).beta.mean()
    stage_options={}
    for stage,b in a.groupby('stage'):
        iso=b[~b.het].set_index('gsm').beta.to_dict()
        het=stats_group(b[b.het].beta.to_numpy())
        opts=[]
        for partition in partitions(list(iso)):
            control=stats_group([np.mean([iso[i] for i in j]) for j in partition])
            stats_tuple=(het,control)
            map_label='|'.join('+'.join(v) for v in partition)
            trials.append([exclude,stage,map_label,control[0],het[0],*combo_fit([stats_tuple])])
            opts.append((map_label,stats_tuple))
        stage_options[stage]=opts
    for left,right in product(*stage_options.values()):
        sts=[left[1],right[1]]
        trials.append([exclude,'combined',left[0]+' / '+right[0],sum(k[1][0] for k in sts),sum(k[0][0] for k in sts),*combo_fit(sts)])
trial=pd.DataFrame(trials,columns=['exclude_publisher_outliers','stage','hypothetical_iso_partition','n_iso_units','n_het_units','effect_pp','CI_low','CI_high','P_Welch'])
trial.to_csv(p/'Frmd5_hypothetical_pair_assignments.tsv',sep='\t',index=False)
summary=trial.groupby(['exclude_publisher_outliers','stage']).agg(n_partitions=('effect_pp','size'),effect_min=('effect_pp','min'),effect_max=('effect_pp','max'),lowest_CI_limit=('CI_low','min'),highest_CI_limit=('CI_high','max'),p_min=('P_Welch','min'),p_max=('P_Welch','max'),CI_baseline_crosses_zero=('CI_low',lambda z:int((z<=0).sum()))).reset_index()
summary.to_csv(p/'Frmd5_hypothetical_pair_summary.tsv',sep='\t',index=False)
print(r[r.outcome.eq('region')].to_string(index=False))
print(summary.to_string(index=False))
