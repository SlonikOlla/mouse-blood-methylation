from pathlib import Path
from collections import defaultdict
import csv
import gzip
import pandas as pd
r=Path(__file__).resolve().parent
rows=defaultdict(list)
with gzip.open(r.parent/'GSE225166.matrix.gz','rt') as f:
    for row in csv.reader(f,delimiter='\t'):
        if row and row[0].startswith('!Sample_'):
            rows[row[0]].append(row[1:])
d={x[0].split(': ',1)[0]:[y.split(': ',1)[-1] for y in x] for x in rows['!Sample_characteristics_ch1']}
for key in ['title','geo_accession','supplementary_file_1']:
    d[key]=rows['!Sample_'+key][0]
m=pd.DataFrame(d)
m=m[m.tissue.isin(['CD4_T_Cells','CD8_T_Cells','B_cells'])].copy()
m['mouse']=m.title.str.extract(r'^(.*?)_\d+M_')
m['sex']=m.title.str.extract(r'(?:_|\b)(male|female|M|F)(?:_|\b)',flags=2,expand=False)
m['url']=m.supplementary_file_1.str.replace('ftp://','https://',n=1)
print(m[['tissue','age','title','mouse','sex','geo_accession']].to_string(index=False))
m.to_csv(r/'sorted_manifest.csv',index=False)
with (r/'sorted_download.tsv').open('w') as f:
 for t in m.itertuples(): print(t.geo_accession,t.url,sep='\t',file=f)
