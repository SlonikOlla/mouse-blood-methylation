from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent.parent
p=root/'manuscript_checks'
audit=root/'locus_audit'
ext=audit/'recovered/age_external'
sites=pd.read_csv(audit/'output/frozen_CpGs_and_MspI.tsv', sep='\t')[['chrom','CpG_C']].rename(columns={'CpG_C':'pos'})
sites['region']=sites.chrom.map({'chr1':'Pfkfb2','chr2':'Frmd5'})
targets=pd.MultiIndex.from_frame(sites[['chrom','pos']])
source=next(root.glob('library-read-cpk*/*.npz'))
z=np.load(source)
ids=pd.Series(z['ID_REF'])
parts=ids.str.extract(r'NC_000(\d+)\.\d+\|:(\d+)$').dropna().astype(int)
lookup=pd.Series(parts.index.to_numpy(),index=pd.MultiIndex.from_arrays(['chr'+(parts[0]-66).astype(str),parts[1]]))
assert lookup.index.is_unique
idx=lookup.loc[targets].to_numpy()
depth=z['coverage'][:,idx]
meth=z['methylated_reads'][:,idx]
a=pd.read_csv(audit/'raw/adult_manifest.csv').set_index('geo_accession').loc[z['geo_accession']]
tables=[]
for k,(gsm,t) in enumerate(a.iterrows()):
    if t.adult:
        tables.append(sites.assign(gsm=gsm,age=t.age_months,group='GSE80672 adult males',batch=t.flow_cells,stage='',methylated=meth[k],depth=depth[k]))
meta=pd.read_csv(ext/'GSE120132_blood_manifest.csv')
for t in meta[meta.strain.eq('C57BL/6J')&meta.age_months.ge(3)].itertuples():
    x=pd.read_csv(ext/'external_calls'/f'{t.gsm}.tsv',sep='\t',names=['chrom','pos','methylated','depth']).set_index(['chrom','pos']).reindex(targets).fillna(0).reset_index()
    tables.append(x.merge(sites,validate='one_to_one').assign(gsm=t.gsm,age=t.age_months,group=f'GSE120132 {t.sex.lower()}s',batch='',stage=''))
q=pd.read_csv(audit/'output/GSE224442_targeted_counts.tsv',sep='\t').rename(columns={'CpG_C':'pos'})
q=q.merge(sites,validate='many_to_one')
q['stage']=q.group.str.rsplit(' ',n=1).str[-1]
q['age']=np.select([q.group.str.startswith('Old')&q.stage.eq('recovery'),q.group.str.startswith('Old'),q.stage.eq('recovery')],[26,24,8],default=6)
q['exposure']=q.group
q['group']='GSE224442'
q['methylated']=q.meth_C
q['depth']=q.meth_C+q.unmeth_C
q=q.rename(columns={'geo_accession':'gsm','flow_lane':'batch'})
tables.append(q)
cols=['group','stage','gsm','mouseid','exposure','age','batch','region','chrom','pos','methylated','depth']
out=pd.concat(tables,ignore_index=True).reindex(columns=cols)
assert not out.duplicated(['gsm','chrom','pos']).any()
assert (out.methylated<=out.depth).all()
out.to_csv(p/'results/eight_cpg_mouse_counts.tsv',sep='\t',index=False)
print(out.groupby(['group','region']).depth.agg(['min','median','max']))
print(out[out.depth.lt(5)].groupby(['group','region','pos']).size())
