from pathlib import Path
from collections import defaultdict
import csv
import gzip
import pandas as pd

root = Path(__file__).resolve().parent
with gzip.open(root/'GSE120132-GPL21103.matrix.gz', 'rt') as f:
    rows = defaultdict(list)
    for row in csv.reader(f, delimiter='\t'):
        if row and row[0].startswith('!Sample_'):
            rows[row[0]].append(row[1:])
get = lambda field: rows['!Sample_'+field][0]
meta = pd.DataFrame(dict(gsm=get('geo_accession'), title=get('title'), tissue=get('source_name_ch1'), ftp=get('supplementary_file_1')))
for row in rows['!Sample_characteristics_ch1'] + rows['!Sample_relation']:
    key = row[0].split(': ',1)[0].lower()
    assert all(x.split(': ',1)[0].lower()==key for x in row)
    meta[key] = [x.split(': ',1)[1] for x in row]
meta = meta[meta.tissue.eq('Blood')].copy()
meta['age_months'] = pd.to_numeric(meta.age.str.removesuffix('mo'))
meta['mouse'] = meta.title.str.removeprefix('Mouse_Blood_')
meta['protocol'] = [x for x,t in zip(get('extract_protocol_ch1'),get('source_name_ch1')) if t=='Blood']
assert meta.gsm.is_unique and meta.mouse.is_unique and meta.biosample.is_unique and meta.sra.is_unique
# UCLA in-house data: a distinct BioProject and individual identifiers.
assert meta.protocol.str.startswith('(UCLA Data)').all()
meta['url'] = meta.ftp.str.replace('ftp://','https://',n=1)
meta = meta.drop(columns=['ftp','protocol'])
meta.to_csv(root/'GSE120132_blood_manifest.csv',index=False)
print(meta.groupby(['strain','sex','age_months']).size().to_string())
